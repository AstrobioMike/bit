"""
Core logic for `bit normalize-reads`.

Caps read depth for assembly while keeping reads (or pairs) that hold sequence still under
the target depth, including from low-abundance members and minority variants. Builds on
shifia's normalizer (github.com/AstrobioMike/shifia, shifia/modules/normalize.py); the passes
over the reads are in the compiled core (rust/src/normrun.rs).

Each read, or each pair (both mates together), is reduced to sampled canonical k-mers
("anchors": by default 25-mers, about 1 in 2 of them). Median-depth normalization (bbnorm,
khmer) keeps or drops a read by its median k-mer depth, so a read from a rare genome or a
minority variant that is mostly shared, deep sequence has a high median and is thinned like
the rest. Here a read is judged by its least-covered part instead.

Two passes:
  1. counting: every read's distinct anchors go into a count-min sketch (`--memory`, or sized
     from the input: it starts small, and after 5% and 20% of it (or sooner, once half full) the
     distinct anchors so far are extrapolated to the whole along their growth curve and counting
     starts over with a sketch big enough to end about 65% full, up to 90% of the free memory or
     `--max-memory`), with the strands its mates hold each on in the same cells, so each
     anchor's read count in the whole input is known before any read is judged. (shifia judges its long reads in one pass: a HiFi read is long and accurate enough
     to tell new sequence from its errors on its own, and kept reads are few at the depths it
     works at. A 150 bp read holding one SNP looks like an error until the count is known, and
     in a metagenome most reads are kept.)
  2. judging and writing: an anchor is solid when it's in at least 2 reads and at least 1% of
     the median read count of the anchors within 2k bases of it, leaving out those under 1% of
     the deepest of them (an error's
     neighbors are the same sequence without it); others are errors and count for nothing. A
     read's depth is that of its solid anchors at the `novel_fraction` quantile (its 25% least
     covered). At or under the target it's kept and written. Over it (a little over: the aim is
     target * (depth / target)^0.05, so deeper genomes stay slightly deeper) it's kept by a coin
     from its own sequence at about aim / depth, with reads holding an error anchor at a tenth of
     the rate of clean ones (clean ones a little more, so the count stays the same; reads with
     errors make up the rest only where clean ones are all kept). With retain_rare_variants (the quantile then 10% by default), a read with 2 or more
     solid anchors on a minor branch (in 3+ reads, at 2-50% of the read's typical depth: a
     minority variant) is kept with at least probability (target / 2) / the branch's depth (target as a k-mer depth here). A read with anchors but none solid (at most a read or
     two's worth of anything) is kept. The coin comes from a hash of each read's own
     sequence, so what's kept doesn't depend on read order or threads (but for the sketch's
     measured size, which the input's order moves a little). Besides the sketch,
     the counting pass holds a hash of every distinct read (or pair) seen, to count exact
     duplicates once, and the writing pass one of every thinned read written (so a duplicate is
     written once): about DUP_SET_PER_GZ_BYTE bytes per byte of gzipped input between them.
  3. three guards on the judging (Nov 2026; see normalize()): a read's low quantile is never
     taken below rank 1.5k / density (so one SNP's, error's or chimeric junction's footprint
     can't set a short read's depth); a run of equally low anchors spanning 2.5k bases is never
     called an error (a low-abundance genome's sequence next to a far deeper element); and a
     read whose low anchors are scattered SNP footprints against an abundant close relative is
     kept so the minor strain ends near 0.3x the target rather than at it (strain blending at
     bbnorm default's level, recovery unchanged).
"""

import math
import os
import re
import subprocess
import sys
import threading

from tqdm import tqdm # type: ignore

from bit.modules.find_overrep import BUILTIN_ADAPTERS

# Nextera read-through up to the index, on its i7 and i5 sides: the 19 bases the built-in one has
# (the transposon end both share) allow only 2 errors, and adapter at the low-quality end of a
# read often has more
NEXTERA_READ_THROUGH = {
    "illumina_nextera_i7": "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC",
    "illumina_nextera_i5": "CTGTCTCTTATACACATCTGACGCTGCCGACGA",
}
from bit.modules.general import (check_if_output_dir_exists, check_read_files, full_prefix, is_fastq, read_file_problem,
                                 log_command_run,
                                 notify_premature_exit, report_message)

TARGET_DEPTH = 100
KMER_SIZE = 25
DENSITY = 2
# the quantile of a read's anchor depths it's judged by (Nov 2026; it was 0.1 with minor branches on, which is now
# retain_rare_variants): 0.25 matched bbnorm mindepth=1's recovery on a gut subset and an in silico gut, kept close
# strains from blending into the abundant one's contigs (0.1 gave 4-20x the mismatches), and brought MEGAHIT
# misassemblies to bbnorm's level; 0.1 with minor branches keeps more minority-variant reads
NOVEL_FRACTION = 0.25
RARE_VARIANT_NOVEL_FRACTION = 0.1
MIN_READS = 2
SEED = 1
ERROR_SHARE = 0.01
# bytes of sketch per byte of gzipped input to start from when sizing from the input: small, so
# the size checks (count_anchors) set the size from the k-mers the input holds instead of its file
# size, and memory is never taken that isn't needed (0.75 until Nov 2026: a deep isolate kept an
# 18 GB sketch 23% full); the checks grow it, early if it fills before 5% of the input
SKETCH_PER_GZ_BYTE = 0.1
# the sets of read hashes for telling duplicates (see the module docstring): about 16 bytes per
# read (or pair) at a hash set's load, and a 150-bp read gzips to about 80 bytes
DUP_SET_PER_GZ_BYTE = 0.1
PLAIN_PER_GZ = 4
MIN_SKETCH = 256 * 2**20
# a sketch past FULL_SKETCH full gets a warning after the summary, with the --memory that would
# help: counts of rare k-mers run high, so errors can pass as sequence and rare sequence can look
# deeper than it is. The reads are kept regardless, so the run's time isn't lost (Nov 2026: a
# diverse marine sample, 98% kept with a 61 GB sketch 53% full, kept 99.2% at 15 GB, 95% full;
# a saturated sketch makes every k-mer look deep and thins reads under the target too)
FULL_SKETCH = 0.85
SUGGESTED_FILL = 0.65
# over this full, the warning no longer calls the loss of accuracy slight
VERY_FULL_SKETCH = 0.95
# for tests: the sketch's initial size (bytes) when sized from the input, to force a restart
INITIAL_SKETCH_ENV = "BIT_NORMALIZE_INITIAL_SKETCH_BYTES"
# the share of the memory free that a sketch sized from the input may take (the duplicate sets
# come out of it)
MEMORY_SHARE = 0.9


def output_paths(output_dir, output_prefix="", paired=True, fastq=True):
    """Output locations within `output_dir`, with `output_prefix` (see full_prefix) prepended to each name."""
    ext = "fastq.gz" if fastq else "fasta.gz"
    p = os.path.join(output_dir, full_prefix(output_prefix))
    out = {"summary": f"{p}summary.txt", "summary_table": f"{p}detailed-summary.tsv", "log": f"{p}command-execution-info.txt",
           "depth_table": f"{p}depths.tsv.gz", "trimming": f"{p}adapters-trimmed.tsv"}
    if paired:
        out.update(r1=f"{p}normalized_R1.{ext}", r2=f"{p}normalized_R2.{ext}")
    else:
        out.update(reads=f"{p}normalized.{ext}")
    return out


def all_output_names(output_prefix=""):
    """Every name a run can write in its output directory, whatever its input and settings."""
    names = set()
    for paired in (True, False):
        for fastq in (True, False):
            paths = output_paths("", output_prefix, paired, fastq)
            names.update(os.path.basename(p) for p in paths.values())
    return sorted(names)


def setup_output_dir(output_dir, output_prefix, force_overwrite, full_cmd_executed, inputs=()):
    """
    Stops if `output_dir` exists, unless forced: then this program's own earlier outputs there
    are removed (so, e.g., a depth table or trimming table from an earlier run can't be left
    beside new reads) and anything else in the directory is kept. Then creates it and logs the
    command run there.
    """
    log = output_paths(output_dir, output_prefix)["log"]
    check_if_output_dir_exists(output_dir, force_overwrite, all_output_names(output_prefix),
                               os.path.basename(log), inputs)
    os.makedirs(output_dir, exist_ok=True)
    log_command_run(full_cmd_executed, output_dir, log)


def samples_in_dir(reads_dir, single_end=False):
    """ {sample ID: (read 1, read 2 or None)} of the gzipped fastq files in `reads_dir`, mates paired by their R1/R2
    designations (see bit.modules.input_parsing), or one file per sample when `single_end`; stops with a message when
    the directory isn't there or holds none """
    from bit.modules.input_parsing import get_input_reads_dict_from_dir, accepted_read_extensions
    if not os.path.isdir(reads_dir):
        report_message(f"The reads directory given isn't there: {reads_dir}", initial_indent="    ", subsequent_indent="    ")
        notify_premature_exit()
    found = get_input_reads_dict_from_dir(reads_dir, SE=single_end)
    samples = {s: (pair["SE"], None) if single_end else (pair["R1"], pair["R2"]) for s, pair in found.items() if s}
    if not samples:
        what = ("files" if single_end else "pairs of files with R1/R2 designations (e.g., sample-1_R1.fastq.gz and "
                "sample-1_R2.fastq.gz; add --single-end for single-end reads)")
        report_message(f"No reads were found in '{reads_dir}': it needs gzipped fastq {what}, ending in "
                       f"{' or '.join(accepted_read_extensions)}.", initial_indent="    ", subsequent_indent="    ")
        notify_premature_exit()
    return samples


READ_EXTENSIONS = (".fastq.gz", ".fq.gz", ".fasta.gz", ".fa.gz", ".fna.gz", ".fas.gz",
                   ".fastq", ".fq", ".fasta", ".fa", ".fna", ".fas")


def sample_id_of(read_1, read_2=None):
    """ the sample ID an input's outputs are named by when no prefix is given: what comes before the R1 designation
    (as with a reads directory, see bit.modules.input_parsing), or, without one, the part both mates' names share (a
    trailing '-', '_' or '.' dropped), or the file name without its extension """
    from bit.modules.input_parsing import parse_read_filename
    name = os.path.basename(read_1)
    stem = next((name[:-len(e)] for e in READ_EXTENSIONS if name.lower().endswith(e)), name)
    if read_2 is not None:
        sample, which = parse_read_filename(name)
        if sample and which == "R1":
            return sample
        shared = os.path.commonprefix([stem, os.path.basename(read_2)]).rstrip("-_.")
        if shared:
            return shared
    return stem


def setup_output_dir_for_samples(output_dir, sample_prefixes, force_overwrite, full_cmd_executed, inputs=()):
    """
    setup_output_dir for a directory of samples: checked once for every sample's outputs (so a run doesn't stop part of
    the way through, or, with -F, leave an earlier run's outputs of one of them), and the command logged for each
    sample under its own name, so every output name holds its sample ID: a run of other samples into the same
    directory then needs no -F.
    """
    logs = [output_paths(output_dir, p)["log"] for p in sample_prefixes]
    names = [n for p in sample_prefixes for n in all_output_names(p)]
    check_if_output_dir_exists(output_dir, force_overwrite, names, os.path.basename(logs[0]), inputs)
    os.makedirs(output_dir, exist_ok=True)
    for log in logs:
        log_command_run(full_cmd_executed, output_dir, log)


# what the compiled core says about an input file it can't read as given; reported without a traceback
INPUT_PROBLEMS = ("Read names", "ran out before", "ends early", "Unexpected fastq format", "doesn't look like fasta or fastq",
                  "deflate stream", "gzip header")


def _is_gzipped(path):
    with open(path, "rb") as f:
        return f.read(2) == b"\x1f\x8b"


def _gz_bytes(read_paths):
    return sum(os.path.getsize(p) / (1 if _is_gzipped(p) else PLAIN_PER_GZ) for p in read_paths)


def default_sketch_bytes(read_paths, max_memory=None):
    """ the sketch's size to start from when sized from the input: SKETCH_PER_GZ_BYTE bytes per
    byte of gzipped input, at least MIN_SKETCH, at most max_sketch_bytes (or INITIAL_SKETCH_ENV's
    value, for tests) """
    if os.environ.get(INITIAL_SKETCH_ENV):
        return int(os.environ[INITIAL_SKETCH_ENV])
    size = max(SKETCH_PER_GZ_BYTE * _gz_bytes(read_paths), MIN_SKETCH)
    cap = max_sketch_bytes(read_paths, max_memory)
    return int(min(size, cap) if cap else size)


def max_sketch_bytes(read_paths, max_memory=None):
    """ the biggest sketch to size from the input: max_memory (bytes, --max-memory) if given, or
    else MEMORY_SHARE of the memory free less the duplicate sets (at least MIN_SKETCH); None when
    neither is known """
    if max_memory:
        return sketch_bytes_within(max_memory, read_paths)
    free = available_memory()
    if not free:
        return None
    return int(max(free * MEMORY_SHARE - duplicate_set_bytes(read_paths), MIN_SKETCH))


def memory_args_within_assemble(memory=None, max_memory=None, concurrent=1):
    """ the memory options `bit assemble --normalize` passes on: its --normalize-memory (GB) as --memory, or
    its --normalize-max-memory as --max-memory; with neither, and concurrent > 1 samples being run at a time,
    a --max-memory of this run's share of what the default would take (MEMORY_SHARE of the memory free now),
    so that samples normalized side by side don't each size up to most of the machine """
    if memory:
        return f"--memory {memory:g}"
    if max_memory:
        return f"--max-memory {max_memory:g}"
    free = available_memory()
    if concurrent > 1 and free:
        return f"--max-memory {MEMORY_SHARE * free / concurrent / 2**30:.2f}"
    return ""


def duplicate_set_bytes(read_paths):
    """ about what the sets of read hashes for telling duplicates take: DUP_SET_PER_GZ_BYTE per
    byte of gzipped input """
    return DUP_SET_PER_GZ_BYTE * _gz_bytes(read_paths)


def sketch_bytes_within(memory, read_paths):
    """ the sketch that memory (bytes, for the counting: --memory or --max-memory) leaves room for
    beside the duplicate sets; at least half of it """
    return int(max(memory - duplicate_set_bytes(read_paths), memory / 2))


def available_memory():
    """ bytes of memory free for use (MemAvailable on Linux; free, inactive, speculative and
    purgeable pages on macOS), or else half the computer's memory, or None """
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    try:
        out = subprocess.run(["vm_stat"], capture_output=True, text=True, timeout=10).stdout
        free = _vm_stat_bytes(out)
        if free:
            return free
    except (OSError, subprocess.SubprocessError):
        pass
    try:  # pragma: no cover
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") // 2
    except (ValueError, OSError, AttributeError):  # pragma: no cover
        return None


def _vm_stat_bytes(text):
    """ the bytes free for use in macOS's vm_stat output, or None """
    page = re.search(r"page size of (\d+) bytes", text)
    if not page:
        return None
    pages = 0
    for kind in ("free", "inactive", "speculative", "purgeable"):
        m = re.search(rf"Pages {kind}:\s+(\d+)", text)
        if m:
            pages += int(m.group(1))
    return pages * int(page.group(1)) or None


def suggested_memory_gb(sketch_bytes, fill, other_bytes=0):
    """ --memory (GB, up to the next half) for a sketch about SUGGESTED_FILL full, from one of
    sketch_bytes that came out fill full, plus other_bytes (the duplicate sets). A sketch's fill
    is about 1 - e^(-anchors / counters in a row), so the counters needed scale with
    -ln(1 - fill); from a sketch all but full, it can't tell how many anchors there were, and
    what it gives is a least """
    f = min(fill, 0.999)
    need = sketch_bytes * math.log(1 - f) / math.log(1 - SUGGESTED_FILL) + other_bytes
    return math.ceil(need / 2**30 * 2) / 2


def total_memory():
    """ bytes of memory the computer has, or None """
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):  # pragma: no cover
        return None


def less_accurate(fill):
    """ how the warnings put the loss of accuracy from a k-mer count table that came out fill full """
    return "less accurate" if fill > VERY_FULL_SKETCH else "slightly less accurate"


def memory_advice(sketch_bytes, fill, other_bytes=0):
    """ the sentence(s) saying what --memory would have a k-mer count table of sketch_bytes that came out
    fill full end about SUGGESTED_FILL full instead; when that's more than this machine has, they say so
    and point to a machine with more """
    gb = suggested_memory_gb(sketch_bytes, fill, other_bytes)
    at_least = "at least " if fill > 0.99 else ""
    total = total_memory()
    if total and gb * 2**30 > total:
        return (f"Full accuracy would take {at_least}--memory {gb:g}, which is more than this machine's "
                f"{total / 2**30:.0f} GB. If you can run it on a machine with more memory, that would be ideal. "
                f"If not, the results produced here are {less_accurate(fill)}, as mentioned, but still usable.")
    return f"Rerun with {at_least}--memory {gb:g} for full accuracy."


def _run(desc, total, show_progress, fn, *args, **kwargs):
    """
    Runs one pass of the compiled core in a thread of its own (it lets go of the GIL) while
    this one draws bit's usual capped, kept progress bar over the input's bytes.
    """
    from bit import _native as native
    if not show_progress:
        return fn(*args, **kwargs)
    prog = native.Progress()
    result, error = [None], [None]

    def work():
        try:
            result[0] = fn(*args, progress=prog, **kwargs)
        except BaseException as e:  # passed on below
            error[0] = e

    print()
    thread = threading.Thread(target=work, daemon=True)
    thread.start()
    # (the label padded so the bars of both passes line up: "Counting: ", "Writing:  ")
    with tqdm(total=total, unit="B", unit_scale=True, unit_divisor=1024, ncols=80,
              file=sys.stdout,
              bar_format=f"    {desc + ':':<10}{{percentage:3.0f}}%|{{bar}}| {{n_fmt}}/{{total_fmt}} [{{elapsed}}{{postfix}}]") as bar:
        while thread.is_alive():
            thread.join(0.2)
            if prog.bytes < bar.n:  # counting started over with a bigger sketch
                bar.reset(total=total)
            bar.update(min(prog.bytes, total) - bar.n)
            bar.set_postfix_str(f"{prog.reads:,} reads", refresh=False)
        if error[0] is None:
            bar.set_postfix_str(f"{prog.reads:,} reads", refresh=False)
            bar.update(total - bar.n)
            bar.refresh()
    if error[0] is not None:
        raise error[0]
    return result[0]


class Counts:
    """ what was done, for the summary """

    FIELDS = ["reads_or_pairs_in", "bases_in", "reads_or_pairs_out", "bases_out",
              "reads_adapter_trimmed", "reads_poly_g_trimmed", "bases_trimmed", "too_short_after_trimming",
              "no_anchors", "duplicates_removed", "duplicates_not_counted", "normalized_again_over_count_ceiling",
              "kept_without_solid_kmers", "reads_footprint_capped", "kmer_occurrences",
              "kmer_occurrences_judged_errors", "kmer_occurrences_rare_by_quality", "mean_read_length", "kmer_depth_aimed_at",
              "median_depth_in", "median_depth_out",
              "depth_low_median_in", "depth_low_median_out",
              "sketch_bytes", "sketch_initial_bytes", "sketch_restarts",
              "sketch_fill", "duplicate_set_bytes",
              "thinned_reads_with_errors",
              "quality_rule_on", "quality_check_error_kmers_above_q20", "quality_check_solid_kmers_above_q20"]

    def __init__(self, totals):
        for f in self.FIELDS:
            setattr(self, f, totals.get(f))
        # {name: sequence} of adapters found in the reads themselves and trimmed besides the built-in ones
        self.adapters_found = {}
        # [(what cut the reads, reads, bases)], most reads first (see _write_trimming)
        self.trimmed_for = []
        # sized from the input, whether the sketch it wanted was more than max_sketch_bytes
        self.sketch_capped = False

    # how the k-mer counting went (the table's size and how it was arrived at): not in detailed-summary.tsv
    NOT_IN_SUMMARY = {"sketch_bytes", "sketch_initial_bytes", "sketch_restarts", "sketch_fill", "duplicate_set_bytes"}
    # detailed-summary.tsv's names where they differ from the fields'
    SUMMARY_NAMES = {"normalized_again_over_count_ceiling": "normalized_a_second_time"}

    @property
    def sketch_too_full(self):
        return self.sketch_fill is not None and self.sketch_fill > FULL_SKETCH

    @property
    def suggested_memory_gb(self):
        return suggested_memory_gb(self.sketch_bytes, self.sketch_fill, self.duplicate_set_bytes or 0)

    @property
    def error_share(self):
        if not self.kmer_occurrences:
            return 0.0
        return self.kmer_occurrences_judged_errors / self.kmer_occurrences

    def rows(self):
        rows = []
        for f in self.FIELDS:
            v = getattr(self, f)
            if v is None or f in self.NOT_IN_SUMMARY:
                continue
            rows.append((self.SUMMARY_NAMES.get(f, f), v))
            if f == "too_short_after_trimming":
                rows += [(f"adapter_{name}", seq) for name, seq in self.adapters_found.items()]
            if f == "kmer_occurrences_judged_errors":
                rows.append(("share_of_kmers_judged_errors", round(self.error_share, 4)))
        return rows


def normalize(read_1, read_2=None, output_dir="normalize-reads", output_prefix="",
              target_depth=TARGET_DEPTH, k=KMER_SIZE, density=DENSITY,
              novel_fraction=None, retain_rare_variants=False, min_reads=MIN_READS,
              sketch_bytes=None, memory=None, max_memory=None, depth_table=False, seed=SEED,
              error_share=ERROR_SHARE, trim_adapters=True, detailed_summary_table=False, show_progress=True):
    """
    Writes the normalized reads to output_dir and returns (Counts, output paths). With
    read_2, mates are judged and kept together. Without sketch_bytes the sketch is sized from
    the input (see count_anchors in the compiled core), starting from default_sketch_bytes and
    growing, by starting the counting over, to what should end about 65% full, up to
    max_sketch_bytes (what max_memory bytes leave beside the duplicate sets, if given); with
    sketch_bytes, or memory (bytes for the sketch and the duplicate sets together), the size is fixed. A sketch over FULL_SKETCH full gets a
    warning after the summary (see the command line's print_summary). Exact duplicates (pairs whose sequences
    both match an earlier pair's) are counted once, and written once where reads are thinned
    (all copies are written of reads kept outright, at or under the target).
    With trim_adapters, adapter read-through and poly-G tails are cut off reads in both passes,
    so they're judged and written without them; a read (or pair) with a mate left under k
    bases is dropped. The adapters are the built-in Illumina ones, matched as in
    find-overrep-seqs (trim_read), plus NEXTERA_READ_THROUGH. A pair's mates are also cut to
    the insert where they overlap past it and what follows in either starts like one of those
    adapters (which catches read-through of a few bases, and adapters with too many errors to
    match), and to where the other mate's adapter starts if all of it is there. For pairs, the
    first 250,000 are first checked for an adapter that isn't among those: what follows the
    insert where mates overlap starts the same way in pair after pair if it's an adapter
    (found_adapters in the compiled core); one found is trimmed like the others and reported
    (Counts.adapters_found, summary rows adapter_found_in_read_1/2). If anything was trimmed,
    paths["trimming"] (adapters-trimmed.tsv) has the reads and bases cut by each adapter or
    other reason (_write_trimming). Before Nov 11, 2026 any exact
    10-base stretch of an adapter cut a read, and so did overlapping mates whatever followed:
    on 1M gut pairs that cut ~1,500 reads by over 20 bases at genome sequence, always at the
    same sequences, and cost the full-gut metaSPAdes assembly 0.2-1.3 points of recovery in
    every depth bin (trimcheck/findings.md).
    Untrimmed, every insert's junction with an adapter is a k-mer seen once, kept with its
    read, and the adapter joins them all into one tangle in an assembly graph (Nov 2026: a gut
    sample's metaSPAdes assembly took hours over it where minutes did once trimmed).

    Three guards on the judging (Nov 2026):
      - the low quantile's rank is at least 1.5k / density solid k-mers (19 at k 25, density 2:
        one and a half footprints), so a single footprint, of a SNP, an error or a chimeric
        junction, can't set a short read's depth; a read with fewer solid k-mers is judged by its
        median. Kept-read errors fell 3x on an 8,000x isolate, rare genomes untouched. Off with
        retain_rare_variants, whose 10% rule means to keep a read for a single variant footprint.
      - a k-mer the neighbour-ratio rule (ERROR_SHARE of the depth around it) would call an
        error isn't one when it's in a run of k-mers within 2x of each other's counts (all in
        min_reads+ reads) spanning 2.5k bases: a low-abundance genome's sequence next to a far
        deeper element (16S, a mobile element) in the same read. Junction-spanning pairs of a
        20x genome beside a 3,000x element kept went from 76% to 90%.
      - a "mixed" read (its typical depth at or over the target, its low quantile at most half
        its typical depth) whose low k-mers form no run spanning 2.5k bases along a mate holds
        scattered footprints (a close strain's SNPs, each spanning under 2k) rather than a
        stretch of its own sequence; it's kept with probability max(target / typical,
        0.3 * target / low), so the minor strain ends near 0.3x the target rather than at it (a
        strain over the target is otherwise thinned to the target, the same as the abundant one).
        Reads with a stretch are judged as usual, and the cap is off with retain_rare_variants
        (which trades exactly this blending for more recovery). detailed-summary.tsv's
        reads_footprint_capped counts the reads it applied to. Mismatches in an abundant strain's contigs from a 1:10 relative
        at 0.5% divergence fell to bbnorm default's level with recovery unchanged.
    """
    from bit import _native as native

    paired = read_2 is not None
    adapters = {**BUILTIN_ADAPTERS, **NEXTERA_READ_THROUGH} if trim_adapters else None
    check_read_files(read_1, read_2)
    fastq = is_fastq(read_1)
    paths = output_paths(output_dir, output_prefix, paired, fastq)
    inputs = [read_1] + ([read_2] if paired else [])
    total = sum(os.path.getsize(p) for p in inputs)
    out_1 = paths["r1"] if paired else paths["reads"]
    out_2 = paths["r2"] if paired else None
    table = paths["depth_table"] if depth_table else None
    if not depth_table:
        del paths["depth_table"]
    if not detailed_summary_table:
        del paths["summary_table"]
    # retain_rare_variants: minor branches from 2 anchors at 2-50% of the typical depth, with reads judged by their 10%
    # least-covered anchors; it kept 2-36 points more of close relatives' variant reads and, on a gut subset normalized
    # to 8x, metaSPAdes covered more of the all-reads assembly at >= 20x (95.9 / 86.7% vs 92.2 / 79.1%), but contigs
    # blend closely related strains and MEGAHIT made more misassemblies (Nov 2026)
    if novel_fraction is None:
        novel_fraction = RARE_VARIANT_NOVEL_FRACTION if retain_rare_variants else NOVEL_FRACTION
    minor_anchors = 2 if retain_rare_variants else 0

    max_bytes = None
    if sketch_bytes is None and memory is not None:
        sketch_bytes = sketch_bytes_within(memory, inputs)
    if sketch_bytes is None:
        sketch_bytes = default_sketch_bytes(inputs, max_memory)
        # (without a known memory, the sketch can grow to 8 times its start)
        max_bytes = max_sketch_bytes(inputs, max_memory) or 8 * sketch_bytes
        max_bytes = max(max_bytes, sketch_bytes)
    found = {}
    try:
        if adapters is not None and paired:
            # adapters the pairs themselves show that aren't among those (see found_adapters in the compiled core)
            found = dict(native.find_adapters(read_1, read_2, list(adapters.items())))
            adapters.update(found)
        counted = _run("Counting", total, show_progress, native.count_anchors,
                       read_1, read_2, k, density, int(sketch_bytes),
                       adapters=None if adapters is None else list(adapters.items()),
                       max_sketch_bytes=max_bytes)
        _check_sketch(counted, max_bytes, max_memory, duplicate_set_bytes(inputs))
        settings = dict(novel_fraction=novel_fraction, minor_anchors=minor_anchors, min_reads=min_reads, seed=seed,
                        error_share=error_share)
        over_1, over_2 = out_1 + OVER_SUFFIX, (out_2 + OVER_SUFFIX if paired else None)
        totals = _run("Writing", total, show_progress, counted.normalize,
                      read_1, read_2, out_1, out_2, target_depth,
                      depth_table=table, over_1=over_1, over_2=over_2, **settings)
        projection_capped = counted.projection_capped
        del counted
        _normalize_again(native, totals, out_1, out_2, over_1, over_2, k, density, target_depth, settings, show_progress)
    except (ValueError, OSError) as e:
        if any(problem in str(e) for problem in INPUT_PROBLEMS):
            print(f"\n    {read_file_problem(e)}", file=sys.stderr)
            notify_premature_exit()
        raise

    counts = Counts(totals)
    counts.sketch_capped = max_bytes is not None and projection_capped
    counts.adapters_found = found
    counts.trimmed_for = totals.get("trimmed_for") or []
    if counts.trimmed_for:
        _write_trimming(paths["trimming"], counts.trimmed_for, adapters, found)
    else:
        del paths["trimming"]
    with open(paths["summary"], "w") as out:
        out.write("\n".join(summary_lines(counts, paired)) + "\n")
    if detailed_summary_table:
        _write_summary(paths["summary_table"], counts.rows())
    return counts, paths


# kept reads from sequence deeper than the counters go (see COUNT_CEILING in the compiled core) are first written to
# the outputs' names with this added, then normalized again and appended to the outputs
OVER_SUFFIX = ".over-count-ceiling.tmp"
# rounds of that at most (each takes what's left down by the ceiling over the target, several hundred-fold)
OVER_ROUNDS = 4


def _normalize_again(native, totals, out_1, out_2, over_1, over_2, k, density, target_depth, settings, show_progress):
    """
    The counts stop at 65,535, so reads from sequence deeper than that all look 65,535 deep and too many
    are kept: about true depth / 65,535 times the target (3 times at 200,000x, Dec 2026). The compiled core
    writes those kept reads apart (over_1, over_2); here they are counted and normalized again on their own,
    where what's left of them is far under the ceiling, and appended to the outputs (gzip members, so the
    files are joined as they are). Each round has its own seed: a read's coin comes from its sequence and the
    seed, and every read here already won the first round's, so with the same seed all of them would win again. Only those reads are judged again: the rest of the output is as the first
    round left it. totals' reads_or_pairs_out and bases_out are corrected, and
    normalized_again_over_count_ceiling gets the reads (or pairs) the first round sent here.
    """
    import shutil
    overs = [p for p in (over_1, over_2) if p]
    sent = totals.pop("kept_over_count_ceiling", 0)
    totals["normalized_again_over_count_ceiling"] = sent
    try:
        for again_round in range(1, OVER_ROUNDS + 1):
            if not sent:
                break
            size = sum(os.path.getsize(p) for p in overs)
            counted = _run("Counting", size, show_progress, native.count_anchors, over_1, over_2, k, density,
                           int(default_sketch_bytes(overs)), adapters=None, max_sketch_bytes=None)
            again_1, again_2 = over_1 + ".out", (over_2 + ".out" if over_2 else None)
            next_1, next_2 = over_1 + ".next", (over_2 + ".next" if over_2 else None)
            again = _run("Writing", size, show_progress, counted.normalize, over_1, over_2, again_1, again_2,
                         target_depth, over_1=next_1, over_2=next_2, **{**settings, "seed": settings["seed"] + again_round})
            del counted
            for out, part in ((out_1, again_1), (out_2, again_2)):
                if out:
                    with open(out, "ab") as to, open(part, "rb") as src:
                        shutil.copyfileobj(src, to, 1 << 24)
                    os.remove(part)
            still = again.get("kept_over_count_ceiling", 0)
            for key in ("depth_out_counts", "low_out_counts"):
                totals[key] = list(totals[key]) + list(again[key])
            totals["reads_or_pairs_out"] += again["reads_or_pairs_out"] - sent
            totals["bases_out"] += again["bases_out"] - again["bases_in"]
            for nxt, over in ((next_1, over_1), (next_2, over_2)):
                if over:
                    os.replace(nxt, over)
            sent = still
        if sent:
            # still at the ceiling after OVER_ROUNDS rounds (it would take a depth beyond any real input): kept as they are
            for out, over in ((out_1, over_1), (out_2, over_2)):
                if out:
                    with open(out, "ab") as to, open(over, "rb") as src:
                        shutil.copyfileobj(src, to, 1 << 24)
        for key, measure in (("depth_out_counts", "median_depth_out"), ("low_out_counts", "depth_low_median_out")):
            totals[measure] = _median_of_counts(totals[key])
    finally:
        for p in overs:
            for q in (p, p + ".out", p + ".next"):
                if os.path.exists(q):
                    os.remove(q)


def _median_of_counts(pairs):
    """ the median of values given as (value, how many) pairs (0 for none), as the compiled core takes it """
    counts = {}
    for value, n in pairs:
        counts[value] = counts.get(value, 0) + n
    total, seen = sum(counts.values()), 0
    for value in sorted(counts):
        seen += counts[value]
        if 2 * seen >= total:
            return value
    return 0


def _check_sketch(counted, max_bytes, max_memory=None, other_bytes=0):
    """ after the counting pass: warns when sizing from the input wanted more than the cap, with the --memory
    projected as needed (other_bytes: the duplicate sets) if this machine has that much """
    from bit.modules.general import report_message
    if max_bytes is not None and counted.projection_capped:
        cap = "--max-memory" if max_memory else f"{100 * MEMORY_SHARE:.0f}% of the memory free"
        gb = suggested_memory_gb(counted.sketch_bytes, counted.projected_fill, other_bytes)
        total = total_memory()
        if total and gb * 2**30 > total:
            advice = (f"Since about {gb:g} GB is projected as needed, running this on a machine with more memory "
                      f"would be ideal if possible. Otherwise you can set --memory as high as this machine can "
                      f"spare (it has {total / 2**30:.0f} GB in total), and the results will be a bit less "
                      f"accurate, but still usable.")
        else:
            advice = f"If this machine can spare it, running with --memory {gb:g} would avoid that."
        report_message(f"The k-mer counting was projected to need more than {cap}, which can lead to less "
                       f"accurate results. {advice}", initial_indent="    ", subsequent_indent="    ")


TRIMMED_FOR = {
    "mates_overlap": ("the pair's two reads overlap past the end of the DNA fragment, and what follows loosely matches a "
                      "known or found adapter (too few bases or too many errors for a regular match to have caught it)"),
    "mates_adapter": ("the pair's other read has a regular adapter match; this read was cut at the same position, since the "
                      "fragment ends at the same place in both (its own adapter likely had too many errors to match)"),
    "poly-G": "run of G's at the read's end (no signal on two-color instruments)",
}


def _write_trimming(path, trimmed_for, adapters, found):
    """ what was trimmed off the reads, a row per adapter (or other reason; see TRIMMED_FOR) that
    cut any, most reads first: its name (names joined by "|" where reads ended too soon to
    tell adapters with the same start apart), reads cut, bases cut, where the adapter is from
    (built-in, or found in the reads), its sequence (joined the same way; "-" for the other
    reasons), and a note saying what the row is; written only if something was trimmed """
    with open(path, "w") as out:
        out.write("recognized_by\treads\tbases\tsource\tsequence\tnote\n")
        for name, reads, bases in trimmed_for:
            if name in TRIMMED_FOR:
                source, seq, note = "-", "-", TRIMMED_FOR[name]
            else:
                names = name.split("|")
                source = "found in the reads" if all(n in found for n in names) else "built-in"
                seq = "|".join(adapters.get(n, "?") for n in names)
                note = ("adapter following the DNA fragment in the read" if len(names) == 1 else
                        "one of these adapters, which start the same: the read ended too soon into it to tell which")
            out.write(f"{name}\t{reads}\t{bases}\t{source}\t{seq}\t{note}\n")


def summary_lines(counts, paired):
    """ the run in a few lines (summary.txt; the first two are also printed): reads in and kept, what was trimmed and
    dropped, the depth aimed at, and how many k-mers were judged errors """
    unit = "pairs" if paired else "reads"
    n = max(counts.reads_or_pairs_in, 1)
    b = max(counts.bases_in, 1)
    lines = [f"{counts.reads_or_pairs_in:,} {unit} in ({counts.bases_in:,} bases)",
             f"{counts.reads_or_pairs_out:,} {unit} kept ({100 * counts.reads_or_pairs_out / n:.2f}%; "
             f"{100 * counts.bases_out / b:.2f}% of bases)"]
    if counts.reads_adapter_trimmed or counts.reads_poly_g_trimmed:
        lines.append(f"{counts.reads_adapter_trimmed:,} reads trimmed of adapter read-through, "
                     f"{counts.reads_poly_g_trimmed:,} of poly-G tails ({counts.bases_trimmed:,} bases)")
    for name, seq in counts.adapters_found.items():
        lines.append(f"adapter found in the reads and trimmed too ({name.rsplit('_', 2)[-2]} {name[-1]}): {seq}")
    if counts.too_short_after_trimming:
        lines.append(f"{counts.too_short_after_trimming:,} {unit} too short after trimming dropped")
    if counts.normalized_again_over_count_ceiling:
        lines.append(f"{counts.normalized_again_over_count_ceiling:,} {unit} from sequence over 65,535-fold deep were "
                     f"normalized a second time for accuracy's sake")
    if counts.reads_footprint_capped:
        lines.append(f"{counts.reads_footprint_capped:,} {unit} with scattered low k-mers (a close strain's) kept at a lower rate")
    if counts.no_anchors:
        lines.append(f"{counts.no_anchors:,} {unit} with no usable k-mers (too short, or Ns) dropped")
    if counts.mean_read_length and counts.kmer_depth_aimed_at:
        lines.append(f"mean read length {counts.mean_read_length:.1f}, so the target read depth is a k-mer depth of "
                     f"{counts.kmer_depth_aimed_at:.1f}")
    lines.append(f"median k-mer depth {counts.median_depth_in:,} in the input, about {counts.median_depth_out:,} in what was kept")
    lines.append(f"{100 * counts.error_share:.2f}% of k-mers judged sequencing errors")
    if counts.quality_rule_on == 0:
        lines.append(f"the reads' quality scores don't tell errors from the rest ({100 * counts.quality_check_error_kmers_above_q20:.0f}% of "
                     f"error k-mers are above Q20, {100 * counts.quality_check_solid_kmers_above_q20:.0f}% of the others), so they weren't used")
    return lines


def _write_summary(path, rows):
    with open(path, "w") as out:
        out.write("measure\tvalue\n")
        for name, value in rows:
            out.write(f"{name}\t{value}\n")
