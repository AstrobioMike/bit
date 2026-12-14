import gzip
import os
import random
import statistics

import pytest # type: ignore

from bit import _native as native
from bit.modules import normalize_reads as nr
from bit.modules.normalize_reads import default_sketch_bytes, normalize, output_paths
from bit.tests.utils import run_cli, run_cli_here


_COMP = str.maketrans("ACGT", "TGCA")
READ = 150


def rc(s):
    return s.translate(_COMP)[::-1]


def rand_seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def with_errors(seq, rate, rng):
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


def sample_reads(genome, depth, name, rng, error_rate=0.0):
    """ single reads at `depth`, random positions and strands, as (name, seq, qual) """
    reads = []
    for i in range(int(depth * len(genome) / READ)):
        s = rng.randrange(len(genome) - READ)
        seq = genome[s:s + READ]
        if rng.random() < 0.5:
            seq = rc(seq)
        reads.append((f"{name}_{i}_{s}", with_errors(seq, error_rate, rng), "I" * READ))
    return reads


def sample_pairs(genome, depth, name, rng, insert=350):
    r1s, r2s = [], []
    for i in range(int(depth * len(genome) / (2 * READ))):
        s = rng.randrange(len(genome) - insert)
        frag = genome[s:s + insert]
        if rng.random() < 0.5:
            frag = rc(frag)
        r1s.append((f"{name}_{i}/1", frag[:READ], "I" * READ))
        r2s.append((f"{name}_{i}/2", rc(frag)[:READ], "I" * READ))
    return r1s, r2s


def shuffled_pairs(rng, *sets):
    r1 = [r for s in sets for r in s[0]]
    r2 = [r for s in sets for r in s[1]]
    order = list(range(len(r1)))
    rng.shuffle(order)
    return [r1[i] for i in order], [r2[i] for i in order]


def variant(genome, every, rng):
    """ (genome with a SNP every `every` bp, the SNP positions) """
    out, snps = list(genome), list(range(30, len(genome) - 30, every))
    for p in snps:
        out[p] = rng.choice([b for b in "ACGT" if b != out[p]])
    return "".join(out), snps


def write_fastq(path, recs):
    with open(path, "w") as f:
        for name, seq, qual in recs:
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def read_names(path):
    with gzip.open(path, "rt") as f:
        return [l[1:].strip() for i, l in enumerate(f) if i % 4 == 0]


def read_seqs(path):
    with gzip.open(path, "rt") as f:
        return [l.strip() for i, l in enumerate(f) if i % 4 == 1]


def run(tmp_path, recs, recs2=None, **kwargs):
    tmp_path.mkdir(parents=True, exist_ok=True)
    write_fastq(tmp_path / "r1.fq", recs)
    if recs2 is not None:
        write_fastq(tmp_path / "r2.fq", recs2)
    out = tmp_path / "out"
    out.mkdir(exist_ok=True)
    return normalize(str(tmp_path / "r1.fq"), str(tmp_path / "r2.fq") if recs2 is not None else None,
                     str(out), show_progress=False, **kwargs)


def depth_by_name(path, glen, prefix):
    return sum(READ for n in read_names(path) if n.startswith(prefix)) / glen


def covered(path, genome):
    """ fraction of the genome's positions covered by the kept reads (error-free reads) """
    hit = bytearray(len(genome))
    for name in read_names(path):
        s = int(name.split("_")[-1])
        for p in range(s, s + READ):
            hit[p] = 1
    return sum(hit) / len(genome)


def minor_allele_reads(paths, minor, snps):
    """ kept reads (either mate) holding the minor allele, at each SNP """
    seqs = read_seqs(paths["r1"]) + read_seqs(paths["r2"]) if "r1" in paths else read_seqs(paths["reads"])
    probes = [minor[p - 10:p + 11] for p in snps]
    return [sum(1 for s in seqs if pr in s or rc(pr) in s) for pr in probes]


@pytest.fixture
def rng():
    return random.Random(11)


def test_deep_genome_capped_and_fully_covered(tmp_path, rng):
    genome = rand_seq(5000, rng)
    reads = sample_reads(genome, 300, "g", rng)
    rng.shuffle(reads)
    counts, paths = run(tmp_path, reads, target_depth=20)
    depth = depth_by_name(paths["reads"], len(genome), "g_")
    assert 15 <= depth <= 45
    assert covered(paths["reads"], genome) > 0.99
    assert counts.reads_or_pairs_in == len(reads)
    assert counts.reads_or_pairs_out == len(read_names(paths["reads"]))


def test_rare_genome_kept_whole(tmp_path, rng):
    deep, rare = rand_seq(5000, rng), rand_seq(5000, rng)
    reads = sample_reads(deep, 300, "deep", rng) + sample_reads(rare, 3, "rare", rng)
    rng.shuffle(reads)
    _, paths = run(tmp_path, reads, target_depth=20)
    n_rare = sum(1 for r in reads if r[0].startswith("rare_"))
    assert sum(1 for n in read_names(paths["reads"]) if n.startswith("rare_")) == n_rare


def test_rare_part_of_a_read_keeps_it(tmp_path, rng):
    # a rare replicon that is mostly a common backbone: its reads are mostly deep sequence,
    # so their median depth is high, but their own stretch keeps them
    backbone, own = rand_seq(4000, rng), rand_seq(1000, rng)
    common = backbone + rand_seq(1000, rng)
    rare = backbone + own
    reads = sample_reads(common, 400, "common", rng) + sample_reads(rare, 8, "rare", rng)
    rng.shuffle(reads)
    _, paths = run(tmp_path, reads, target_depth=20)
    # every rare read reaching 40+ bp into its own stretch is kept
    wanted = [r for r in reads if r[0].startswith("rare_") and int(r[0].split("_")[-1]) + READ >= 4040]
    kept_names = set(read_names(paths["reads"]))
    assert wanted and all(r[0] in kept_names for r in wanted)


def test_minor_variant_kept(tmp_path, rng):
    # with retain_rare_variants, a variant at a tenth of the depth, one SNP every 100 bp: kept up
    # to about the cap
    major = rand_seq(5000, rng)
    minor, _ = variant(major, 100, rng)
    reads = sample_reads(major, 400, "major", rng) + sample_reads(minor, 40, "minor", rng)
    rng.shuffle(reads)
    _, paths = run(tmp_path, reads, target_depth=20, retain_rare_variants=True)
    assert depth_by_name(paths["reads"], 5000, "minor_") >= 15


def test_minor_branches_keep_sparse_variants(tmp_path, rng):
    # pairs, one SNP every 300 bp: a pair holding one SNP has under 10% of its anchors on the
    # variant, so with retain_rare_variants it's kept for the minor branch; by default (judged by
    # its 25% least-covered anchors, no minor branches) it's thinned like the major's
    major = rand_seq(6000, rng)
    minor, snps = variant(major, 300, rng)
    r1, r2 = shuffled_pairs(rng, sample_pairs(major, 400, "major", rng),
                            sample_pairs(minor, 40, "minor", rng))
    _, on = run(tmp_path / "on", r1, r2, target_depth=20, retain_rare_variants=True)
    _, off = run(tmp_path / "off", r1, r2, target_depth=20)
    with_branches = minor_allele_reads(on, minor, snps)
    without = minor_allele_reads(off, minor, snps)
    assert statistics.median(with_branches) > statistics.median(without)


def test_every_sparse_variant_kept(tmp_path, rng):
    # judged in one pass, a lone SNP's anchors look like an error's until enough reads with it
    # have come by, and its minor allele could be lost altogether. Counted first, it isn't (with
    # retain_rare_variants, which keeps minor alleles)
    major = rand_seq(6000, rng)
    minor, snps = variant(major, 600, rng)
    r1, r2 = shuffled_pairs(rng, sample_pairs(major, 400, "major", rng),
                            sample_pairs(minor, 40, "minor", rng))
    _, paths = run(tmp_path, r1, r2, target_depth=20, retain_rare_variants=True)
    kept = minor_allele_reads(paths, minor, snps)
    seqs_in = [r[1] for r in r1 + r2]
    had = [sum(1 for s in seqs_in if pr in s or rc(pr) in s) for pr in (minor[p - 10:p + 11] for p in snps)]
    # every SNP keeps its minor allele: about half the target (the minor branch's cap) where the
    # input had plenty, and most of it where it had few (the first SNP, near the genome's end)
    # (a one-pass version, Oct 2026, same reads: one SNP of the ten kept none)
    assert all(k >= min(5, h - 1) for k, h in zip(kept, had))


def test_same_reads_kept_whatever_the_order(tmp_path, rng):
    genome = rand_seq(5000, rng)
    reads = sample_reads(genome, 300, "g", rng)
    by_pos = sorted(reads, key=lambda r: int(r[0].split("_")[-1]))
    shuffled = reads[:]
    rng.shuffle(shuffled)
    _, p_sorted = run(tmp_path / "a", by_pos, target_depth=20)
    _, p_shuf = run(tmp_path / "b", shuffled, target_depth=20)
    # sequences, not names: where reads are thinned, the first copy of an exact duplicate in
    # input order is the one written
    assert sorted(read_seqs(p_sorted["reads"])) == sorted(read_seqs(p_shuf["reads"]))


def test_reads_with_errors_not_favored(tmp_path, rng):
    genome = rand_seq(5000, rng)
    clean = sample_reads(genome, 300, "clean", rng)
    noisy = sample_reads(genome, 100, "noisy", rng, error_rate=0.01)
    reads = clean + noisy
    rng.shuffle(reads)
    _, paths = run(tmp_path, reads, target_depth=20)
    names = read_names(paths["reads"])
    share_in = len(noisy) / len(reads)
    share_out = sum(1 for n in names if n.startswith("noisy_")) / len(names)
    assert share_out <= 1.25 * share_in


def test_deep_isolate_errors_not_kept(tmp_path, rng):
    # 1,000x with Illumina-like errors: what's kept is no more error-rich than the input, and
    # the errors are counted as such
    genome = rand_seq(3000, rng)
    reads = sample_reads(genome, 1000, "g", rng, error_rate=0.003)
    counts, paths = run(tmp_path, reads, target_depth=50)

    def mismatches(name, seq):
        s = int(name.split("_")[-1])
        ref = genome[s:s + READ]
        return min(sum(a != b for a, b in zip(seq, ref)), sum(a != b for a, b in zip(rc(seq), ref)))

    rate_in = sum(mismatches(n, s) for n, s, _ in reads) / (READ * len(reads))
    kept = list(zip(read_names(paths["reads"]), read_seqs(paths["reads"])))
    rate_out = sum(mismatches(n, s) for n, s in kept) / (READ * len(kept))
    assert rate_out <= 1.2 * rate_in
    assert 0.02 < counts.error_share < 0.2
    assert len(kept) < 0.15 * len(reads)


def test_reads_with_clustered_errors_not_favored(tmp_path, rng):
    # 1,000x with Illumina-like errors, a sixth of the reads with three more within 30 bp: at this depth each error
    # recurs in a few reads, and errors close together once passed as sequence (their
    # neighbors being errors too), set those reads' least-covered depth, and got them kept
    # at about 1.4 times the rate of the rest
    genome = rand_seq(20_000, rng)
    reads = sample_reads(genome, 1000, "clean", rng, error_rate=0.003)
    for i in range(0, len(reads), 6):
        name, seq, qual = reads[i]
        at = rng.randrange(10, READ - 40)
        out = list(seq)
        for p in rng.sample(range(at, at + 30), 3):
            out[p] = rng.choice([b for b in "ACGT" if b != out[p]])
        reads[i] = (name.replace("clean_", "clustered_"), "".join(out), qual)
    _, paths = run(tmp_path, reads, target_depth=100)
    names = read_names(paths["reads"])
    n_in = sum(1 for n, _, _ in reads if n.startswith("clustered_"))
    clustered = sum(1 for n in names if n.startswith("clustered_")) / n_in
    clean = sum(1 for n in names if n.startswith("clean_")) / (len(reads) - n_in)
    assert clustered <= 1.2 * clean


def test_clean_reads_are_chosen_first(tmp_path, rng):
    # where reads are thinned, clean ones are taken first: what's kept has far fewer errors than the input
    genome = rand_seq(5000, rng)
    reads = sample_reads(genome, 1000, "g", rng, error_rate=0.003)

    def mismatches(name, seq):
        s = int(name.split("_")[-1])
        ref = genome[s:s + READ]
        return min(sum(a != b for a, b in zip(seq, ref)), sum(a != b for a, b in zip(rc(seq), ref)))

    counts, paths = run(tmp_path, reads, target_depth=50)
    names, seqs = read_names(paths["reads"]), read_seqs(paths["reads"])
    rate_in = sum(mismatches(n, s) for n, s, _ in reads) / (READ * len(reads))
    rate_out = sum(mismatches(n, s) for n, s in zip(names, seqs)) / (READ * len(names))
    assert rate_out < 0.5 * rate_in
    assert 0.2 < counts.thinned_reads_with_errors < 0.8


# (recurrent errors at high depth are covered by test_one_footprint_cannot_set_a_short_reads_depth: with the
# rank floor they no longer set a read's depth at any error_share)


def _deep_with_hot_sites(rng, strand_specific, depth=3000, rate=0.03):
    """ reads at `depth` of a 5 kb genome with a recurrent substitution at every 120th position,
    in `rate` of the reads holding it: only reads running forward along the genome when
    strand_specific (as for Illumina context errors), reads on both strands otherwise (as
    for a real variant). Lengths vary (100-150) so few reads are exact duplicates, which are
    counted once: at this depth, reads all 150 long would be ~10 copies of each start and
    strand, and only the error-free copies would collapse """
    genome = rand_seq(5000, rng)
    hot = {p: rng.choice([b for b in "ACGT" if b != genome[p]]) for p in range(20, 4980, 120)}
    reads = []
    for i in range(int(depth * len(genome) / READ)):
        n = rng.randrange(100, READ + 1)
        s = rng.randrange(len(genome) - n)
        fwd = rng.random() < 0.5
        out = list(genome[s:s + n])
        if fwd or not strand_specific:
            for p, b in hot.items():
                if s <= p < s + n and rng.random() < rate:
                    out[p - s] = b
        seq = "".join(out)
        reads.append((f"g_{i}_{s}", seq if fwd else rc(seq), "I" * n))
    return reads


def _kept_vs_clean(tmp_path, rng, strand_specific, **kwargs):
    """ reads kept from a genome with recurrent substitutions, and from the same genome without
    them """
    seed = rng.randrange(2**32)
    kept = {}
    for rate in (0.0, 0.03):
        reads = _deep_with_hot_sites(random.Random(seed), strand_specific, rate=rate)
        _, paths = run(tmp_path / str(rate), reads, target_depth=100, **kwargs)
        kept[rate] = len(read_names(paths["reads"]))
    return kept[0.03], kept[0.0]


def test_strand_specific_recurrent_errors_dont_keep_reads(tmp_path, rng):
    hot, clean = _kept_vs_clean(tmp_path, rng, strand_specific=True)
    assert hot < 1.05 * clean


def test_variants_read_off_both_strands_keep_reads(tmp_path, rng):
    # with retain_rare_variants (by default these minority variants are thinned with the rest)
    hot, clean = _kept_vs_clean(tmp_path, rng, strand_specific=False, retain_rare_variants=True)
    assert hot > 1.3 * clean


@pytest.mark.parametrize("n1, n2, message", [
    (9000, 8999, "Read-2 file ran out"),      # read 2s run out mid-batch
    (8192, 9000, "Read-1 file ran out"),      # read 1s run out at a batch's end
    (100, 8192, "Read-1 file ran out"),
])
def test_pairs_of_unequal_files_are_refused(tmp_path, rng, capsys, n1, n2, message):
    r1, r2 = sample_pairs(rand_seq(5000, rng), 2000, "g", rng)
    with pytest.raises(SystemExit):
        run(tmp_path, r1[:n1], r2[:n2])
    assert message in capsys.readouterr().err


def test_pairs_out_of_order_are_refused(tmp_path, rng, capsys):
    r1, r2 = sample_pairs(rand_seq(5000, rng), 2000, "g", rng)
    r2 = r2[:9000]
    r2[8500], r2[8501] = r2[8501], r2[8500]
    with pytest.raises(SystemExit):
        run(tmp_path, r1[:9000], r2)
    assert "Read names don't match" in capsys.readouterr().err


def test_a_truncated_fastq_is_reported_without_a_traceback(tmp_path, rng, capsys):
    r1, r2 = sample_pairs(rand_seq(5000, rng), 2000, "g", rng)
    one, two = tmp_path / "r1.fq", tmp_path / "r2.fq"
    (tmp_path / "out").mkdir()
    write_fastq(one, r1[:500]); write_fastq(two, r2[:500])
    text = one.read_text().rstrip("\n").split("\n")
    one.write_text("\n".join(text[:-1]) + "\n")  # the last record loses its quality line
    with pytest.raises(SystemExit):
        normalize(str(one), str(two), str(tmp_path / "out"), show_progress=False)
    assert "ends early" in capsys.readouterr().err


def test_a_cut_off_gzip_is_reported_without_a_traceback(tmp_path, rng, capsys):
    r1, _ = sample_pairs(rand_seq(5000, rng), 2000, "g", rng)
    plain, cut = tmp_path / "r1.fq", tmp_path / "r1.fq.gz"
    write_fastq(plain, r1[:5000])
    whole = gzip.compress(plain.read_bytes())
    cut.write_bytes(whole[:len(whole) // 2])
    (tmp_path / "out").mkdir()
    with pytest.raises(SystemExit):
        normalize(str(cut), None, str(tmp_path / "out"), show_progress=False)
    assert "incomplete or damaged" in capsys.readouterr().err


def test_mates_in_different_formats_are_refused(tmp_path, rng, capsys):
    r1, r2 = sample_pairs(rand_seq(5000, rng), 2000, "g", rng)
    one, two = tmp_path / "r1.fq", tmp_path / "r2.fa"
    (tmp_path / "out").mkdir()
    write_fastq(one, r1[:500])
    two.write_text("".join(f">{name}\n{seq}\n" for name, seq, *_ in r2[:500]))
    with pytest.raises(SystemExit):
        normalize(str(one), str(two), str(tmp_path / "out"), show_progress=False)
    captured = capsys.readouterr()
    assert "different formats" in captured.out + captured.err


def test_cli_refuses_the_same_file_for_both_mates(tmp_path, rng):
    r1, _ = sample_pairs(rand_seq(5000, rng), 2000, "g", rng)
    one = tmp_path / "r1.fq"
    write_fastq(one, r1[:500])
    import subprocess
    done = subprocess.run(["bit", "normalize-reads", "-i", str(one), "-I", str(one), "-o", str(tmp_path / "out")],
                          capture_output=True, text=True)
    assert done.returncode != 0 and "same file" in done.stdout + done.stderr


def test_pairs_filling_whole_batches_are_read(tmp_path, rng):
    r1, r2 = sample_pairs(rand_seq(5000, rng), 2000, "g", rng)
    counts, _ = run(tmp_path, r1[:2 * 8192], r2[:2 * 8192])
    assert counts.reads_or_pairs_in == 2 * 8192


def test_pairs_kept_together_in_order(tmp_path, rng):
    genome = rand_seq(5000, rng)
    r1s, r2s = shuffled_pairs(rng, sample_pairs(genome, 200, "g", rng))
    counts, paths = run(tmp_path, r1s, r2s, target_depth=20)
    n1, n2 = read_names(paths["r1"]), read_names(paths["r2"])
    assert [n[:-2] for n in n1] == [n[:-2] for n in n2]
    assert 0 < len(n1) < len(r1s) and counts.reads_or_pairs_out == len(n1)
    pos = {r[0]: i for i, r in enumerate(r1s)}
    assert [pos[n] for n in n1] == sorted(pos[n] for n in n1)


def test_records_written_as_they_were(tmp_path, rng):
    genome = rand_seq(3000, rng)
    recs = [(f"{n} some comment", s, "".join(rng.choice("#5?I") for _ in s))
            for n, s, _ in sample_reads(genome, 5, "g", rng)]
    _, paths = run(tmp_path, recs, trim_adapters=False)   # (a random read can hold an adapter probe)
    with gzip.open(paths["reads"], "rt") as f:
        out = f.read()
    with open(tmp_path / "r1.fq") as f:
        assert out == f.read()


def test_reads_without_anchors_dropped(tmp_path, rng):
    genome = rand_seq(3000, rng)
    reads = sample_reads(genome, 5, "g", rng) + [("short", "ACGTACGT", "IIIIIIII"),
                                                 ("ns", "N" * 150, "I" * 150)]
    counts, paths = run(tmp_path, reads, target_depth=20, trim_adapters=False)   # (trimming drops "short" first)
    names = read_names(paths["reads"])
    assert "short" not in names and "ns" not in names
    assert counts.no_anchors == 2


def test_fasta_in_fasta_out(tmp_path, rng):
    genome = rand_seq(3000, rng)
    with open(tmp_path / "r.fa", "w") as f:
        for name, seq, _ in sample_reads(genome, 5, "g", rng):
            f.write(f">{name}\n{seq[:70]}\n{seq[70:]}\n")
    (tmp_path / "out").mkdir()
    _, paths = normalize(str(tmp_path / "r.fa"), None, str(tmp_path / "out"), show_progress=False,
                         trim_adapters=False)
    assert paths["reads"].endswith("normalized.fasta.gz")
    with gzip.open(paths["reads"], "rt") as f, open(tmp_path / "r.fa") as g:
        assert f.read() == g.read()


def test_depth_table(tmp_path, rng):
    genome = rand_seq(3000, rng)
    reads = sample_reads(genome, 60, "g", rng)
    counts, paths = run(tmp_path, reads, target_depth=20, depth_table=True)
    with gzip.open(paths["depth_table"], "rt") as f:
        rows = [l.rstrip("\n").split("\t") for l in f]
    assert rows[0] == ["read", "depth"]
    assert [r[0] for r in rows[1:]] == read_names(paths["reads"])
    # the whole input's depth (60x of 150 bp reads, ~0.84 of positions starting a 25-mer)
    assert 35 <= statistics.median(int(r[1]) for r in rows[1:]) <= 65


def test_no_depth_table_unless_asked(tmp_path, rng):
    _, paths = run(tmp_path, sample_reads(rand_seq(3000, rng), 5, "g", rng))
    assert "depth_table" not in paths
    assert not (tmp_path / "out" / "depths.tsv.gz").exists()


def test_mismatched_mates_stop_the_run(tmp_path, rng):
    genome = rand_seq(3000, rng)
    r1s, r2s = sample_pairs(genome, 5, "g", rng)
    r2s[3] = ("other/2", r2s[3][1], r2s[3][2])
    with pytest.raises(SystemExit):
        run(tmp_path, r1s, r2s)


def test_read_2_short_stops_the_run(tmp_path, rng):
    genome = rand_seq(3000, rng)
    r1s, r2s = sample_pairs(genome, 5, "g", rng)
    with pytest.raises(SystemExit):
        run(tmp_path, r1s, r2s[:-1])


def test_empty_input(tmp_path):
    counts, paths = run(tmp_path, [])
    assert counts.reads_or_pairs_in == 0 and read_names(paths["reads"]) == []


def test_summary_rows(tmp_path, rng):
    counts, paths = run(tmp_path, sample_reads(rand_seq(3000, rng), 20, "g", rng), detailed_summary_table=True)
    rows = dict(l.rstrip("\n").split("\t") for l in open(paths["summary_table"]))
    assert rows["measure"] == "value" and int(rows["reads_or_pairs_in"]) == counts.reads_or_pairs_in
    assert "median_depth_in" in rows and not [r for r in rows if "sketch" in r or "count_table" in r]
    assert counts.sketch_bytes > 0 and 0 < counts.sketch_fill < 1 and counts.duplicate_set_bytes > 0


def test_counting_pass_counts(tmp_path, rng):
    genome = rand_seq(3000, rng)
    reads = sample_reads(genome, 50, "g", rng)
    write_fastq(tmp_path / "r.fq", reads)
    counted = native.count_anchors(str(tmp_path / "r.fq"), None, 25, 2, 1 << 20)
    assert counted.reads == len(reads)
    # each anchor of a stretch is in about (reads starting within 150 - 25 bp before it)
    mid = counted.counts_of(genome[1400:1600])
    assert 30 <= statistics.median(mid) <= 55


def test_native_rejects_bad_settings(tmp_path):
    write_fastq(tmp_path / "r.fq", [("a", "ACGT" * 40, "I" * 160)])
    with pytest.raises(ValueError):
        native.count_anchors(str(tmp_path / "r.fq"), None, 40, 2, 1 << 20)
    counted = native.count_anchors(str(tmp_path / "r.fq"), None, 25, 2, 1 << 20)
    with pytest.raises(ValueError):
        counted.normalize(str(tmp_path / "r.fq"), None, str(tmp_path / "o.fq.gz"), None, 0)


def test_default_sketch_bytes(tmp_path, monkeypatch):
    monkeypatch.delenv(nr.INITIAL_SKETCH_ENV, raising=False)
    p = tmp_path / "r.fq"
    p.write_text("@a\nACGT\n+\nIIII\n")
    assert default_sketch_bytes([str(p)]) == 256 * 2**20
    gz = tmp_path / "r.fq.gz"
    gz.write_bytes(b"\x1f\x8b")
    monkeypatch.setattr(nr.os.path, "getsize", lambda path: 20 * 2**30)
    monkeypatch.setattr(nr, "available_memory", lambda: 2**40)
    # 0.1 bytes per gzipped byte to start from (the size checks grow it from there)
    assert default_sketch_bytes([str(gz)]) == int(2 * 2**30)      # no ceiling, with memory free
    assert default_sketch_bytes([str(p)]) == int(0.5 * 2**30)     # plain input counts for a quarter
    monkeypatch.setattr(nr, "available_memory", lambda: 5 * 2**30)
    # 90% of 5, less the duplicate sets' 0.1 per GB of input (2 GB): the cap
    assert nr.max_sketch_bytes([str(gz)]) == int(2.5 * 2**30)
    assert default_sketch_bytes([str(gz)]) == int(2 * 2**30)     # 2 GB wanted, under the cap
    # --max-memory replaces it, the duplicate sets taken from it too (at least half is left for the sketch)
    assert nr.max_sketch_bytes([str(gz)], max_memory=5 * 2**30) == 3 * 2**30
    assert nr.max_sketch_bytes([str(gz)], max_memory=3 * 2**30) == int(1.5 * 2**30)    # half, not 1
    assert default_sketch_bytes([str(gz)], max_memory=3 * 2**30) == int(1.5 * 2**30)   # 2 GB wanted, capped
    # and so does --memory
    assert nr.sketch_bytes_within(5 * 2**30, [str(gz)]) == 3 * 2**30
    monkeypatch.setattr(nr, "available_memory", lambda: 3 * 2**30)
    assert default_sketch_bytes([str(gz)]) == int(0.7 * 2**30)   # 2.7 - 2: capped
    monkeypatch.setattr(nr.os.path, "getsize", lambda path: 5 * 2**30)
    assert default_sketch_bytes([str(gz)]) == int(0.5 * 2**30)   # 0.5 wanted, 2.7 - 0.5 isn't binding
    monkeypatch.setenv(nr.INITIAL_SKETCH_ENV, "4096")
    assert default_sketch_bytes([str(gz)]) == 4096
    monkeypatch.setattr(nr, "available_memory", lambda: None)
    assert nr.max_sketch_bytes([str(gz)]) is None


def test_suggested_memory_gb():
    # from a 0.5 GB sketch 87.6% full: 0.99 GB for SUGGESTED_FILL (65%) full, up to the next half GB
    assert nr.suggested_memory_gb(2**29, 0.876) == 1.0
    # 3 GB 80% full: 4.6 GB, so 5
    assert nr.suggested_memory_gb(3 * 2**30, 0.8) == 5.0
    assert nr.suggested_memory_gb(2**28, 1.0) < 10


def test_vm_stat_bytes():
    out = """Mach Virtual Memory Statistics: (page size of 16384 bytes)
Pages free:                               10000.
Pages active:                             50000.
Pages inactive:                           20000.
Pages speculative:                         3000.
Pages purgeable:                           1000.
"""
    assert nr._vm_stat_bytes(out) == 34000 * 16384
    assert nr._vm_stat_bytes("nothing useful") is None


def test_output_paths_prefix():
    p = output_paths("d", "s1-", paired=True, fastq=False)
    assert p["r1"].endswith("d/s1-normalized_R1.fasta.gz") and p["summary"].endswith("d/s1-summary.txt")
    assert p["summary_table"].endswith("d/s1-detailed-summary.tsv")


def test_output_prefix_gets_a_dash_unless_it_ends_in_one():
    from bit.modules import find_overrep, match_reads, normalize_reads
    for module in (find_overrep, match_reads, normalize_reads):
        assert module.output_paths("d", "s1")["summary"].endswith("d/s1-summary.txt")
        assert module.output_paths("d", "s1_")["summary"].endswith("d/s1_summary.txt")
        assert module.output_paths("d", "")["summary"].endswith("d/summary.txt")


def test_cli(tmp_path, rng):
    genome = rand_seq(3000, rng)
    r1s, r2s = sample_pairs(genome, 100, "g", rng)
    write_fastq(tmp_path / "sample-1_R1.fq", r1s)
    write_fastq(tmp_path / "sample-1_R2.fq", r2s)
    out = tmp_path / "cli"
    result = run_cli(["bit", "normalize-reads", "-i", str(tmp_path / "sample-1_R1.fq"), "-I", str(tmp_path / "sample-1_R2.fq"),
                      "-o", str(out), "-d", "20", "-j", "1", "--depth-table", "-m", "0.01"])
    # only reads in and kept on the screen; those and the rest in summary.txt, the table only when asked for
    assert "pairs kept" in result.stdout and "judged sequencing errors" not in result.stdout
    # (named with the input's sample ID, without -O)
    summary = (out / "sample-1-summary.txt").read_text()
    assert "pairs kept" in summary and "judged sequencing errors" in summary and "k-mer depth of" in summary
    assert sorted(p.name for p in out.iterdir()) == ["sample-1-command-execution-info.txt", "sample-1-depths.tsv.gz",
                                                     "sample-1-normalized_R1.fastq.gz", "sample-1-normalized_R2.fastq.gz",
                                                     "sample-1-summary.txt"]
    result = run_cli(["bit", "normalize-reads", "-i", str(tmp_path / "sample-1_R1.fq"), "-I", str(tmp_path / "sample-1_R2.fq"),
                      "-o", str(tmp_path / "cli2"), "-d", "20", "-j", "1", "--detailed-summary-table", "-m", "0.01"])
    assert "Detailed summary table written to" in result.stdout
    assert (tmp_path / "cli2" / "sample-1-detailed-summary.tsv").read_text().startswith("measure\tvalue\nreads_or_pairs_in")


def test_cli_warns_when_counting_runs_out_of_room(tmp_path, rng):
    # a fixed --memory far too small: the run keeps its reads and warns after the summary, with the
    # --memory to use
    write_fastq(tmp_path / "r.fq", sample_reads(rand_seq(20000, rng), 30, "g", rng))
    result = run_cli(["bit", "normalize-reads", "-i", str(tmp_path / "r.fq"), "-o", str(tmp_path / "o"),
                      "-j", "1", "-d", "5", "-m", "0.00001"])
    text = " ".join(result.stdout.split())
    assert "k-mer count table ended up too small for this input" in text and "as set by --memory" in text
    # (this table is completely full: not "slightly")
    assert "output is less accurate than it otherwise would have been" in text
    assert result.stdout.rindex("--memory") > result.stdout.index("Summary written to")
    assert (tmp_path / "o" / "r-normalized.fastq.gz").exists() and (tmp_path / "o" / "r-summary.txt").exists()
    # with room, no warning
    result = run_cli(["bit", "normalize-reads", "-i", str(tmp_path / "r.fq"), "-o", str(tmp_path / "o2"),
                      "-j", "1", "-d", "5", "-m", "0.01"])
    assert "--memory" not in result.stdout


def test_memory_advice_minds_the_computer(monkeypatch):
    # a sketch 2 GB and 95% full wants about 6 GB (5.7, up to the next half) to be 65% full: fine on a 64 GB computer
    # and a 6 GB one, more than a 4 GB one has
    monkeypatch.setattr(nr, "total_memory", lambda: 64 * 2**30)
    assert nr.memory_advice(2 * 2**30, 0.95) == "Rerun with --memory 6 for full accuracy."
    monkeypatch.setattr(nr, "total_memory", lambda: 6 * 2**30)
    assert nr.memory_advice(2 * 2**30, 0.95).startswith("Rerun with --memory 6")
    monkeypatch.setattr(nr, "total_memory", lambda: 4 * 2**30)
    assert nr.memory_advice(2 * 2**30, 0.95) == (
        "Full accuracy would take --memory 6, which is more than this machine's 4 GB. If you can run it on a machine "
        "with more memory, that would be ideal. If not, the results produced here are slightly less accurate, as mentioned, "
        "but still usable.")
    assert "are less accurate, as mentioned" in nr.memory_advice(2 * 2**30, 0.97)
    monkeypatch.setattr(nr, "total_memory", lambda: None)
    assert nr.memory_advice(2 * 2**30, 0.995).startswith("Rerun with at least --memory")
    # the duplicate sets are added: 5.7 + 1 GB -> 7
    assert nr.memory_advice(2 * 2**30, 0.95, 2**30).startswith("Rerun with --memory 7 ")


def test_full_sketch_keeps_the_reads(tmp_path, rng):
    # a saturated sketch: every k-mer looks deep, so reads under the target are thinned too, but the
    # run goes on (the command line warns)
    reads = sample_reads(rand_seq(20000, rng), 30, "g", rng)
    counts, paths = run(tmp_path / "full", reads, sketch_bytes=4096)
    assert counts.sketch_fill > nr.FULL_SKETCH and counts.sketch_too_full and counts.sketch_restarts == 0
    assert os.path.exists(paths["reads"]) and os.path.exists(paths["summary"])


def test_max_memory_caps_the_sketch_sized_from_the_input(tmp_path, rng, monkeypatch):
    # started far too small, the counting wants a bigger sketch, but no bigger than max_memory
    reads = sample_reads(rand_seq(20000, rng), 100, "g", rng, error_rate=0.003)
    # (a sketch is at least 4,096 cells, 16 KB)
    monkeypatch.setenv(nr.INITIAL_SKETCH_ENV, "16384")
    counts, _ = run(tmp_path / "capped", reads, target_depth=20, max_memory=65536)
    assert counts.sketch_restarts >= 1 and counts.sketch_bytes <= 65536 and counts.sketch_capped
    import subprocess
    write_fastq(tmp_path / "r.fq", reads)
    result = subprocess.run(["bit", "normalize-reads", "-i", str(tmp_path / "r.fq"), "-o", str(tmp_path / "o"),
                             "-m", "1", "-M", "2"], capture_output=True, text=True)
    assert result.returncode != 0 and "they can't both be specified" in result.stderr


def test_sketch_sized_from_the_input_restarts(tmp_path, rng, monkeypatch):
    # started far too small, the counting measures the input, starts over with a sketch sized to
    # end about half full, and gives the same reads as that size given directly
    genome = rand_seq(20000, rng)
    reads = sample_reads(genome, 100, "g", rng, error_rate=0.003)
    monkeypatch.setenv(nr.INITIAL_SKETCH_ENV, "4096")
    auto, a = run(tmp_path / "auto", reads, target_depth=20)
    assert auto.sketch_restarts >= 1 and auto.sketch_initial_bytes == 4096
    assert auto.sketch_bytes > 4096 and 0.2 < auto.sketch_fill <= nr.SUGGESTED_FILL + 0.05
    monkeypatch.delenv(nr.INITIAL_SKETCH_ENV)
    fixed, f = run(tmp_path / "fixed", reads, target_depth=20, sketch_bytes=auto.sketch_bytes)
    assert fixed.sketch_restarts == 0 and fixed.sketch_bytes == auto.sketch_bytes
    assert read_names(a["reads"]) == read_names(f["reads"])
    assert auto.reads_or_pairs_out == fixed.reads_or_pairs_out


def test_same_input_same_sketch_and_reads_every_run(tmp_path, rng, monkeypatch):
    # sizing the sketch from the input goes by where in the files each batch was read, not by how
    # far the reading threads happen to have got: gzipped pairs over several batches, a sketch
    # started far too small, and every run measures the same, restarts the same and keeps the same
    genome = rand_seq(60000, rng)
    r1, r2 = sample_pairs(genome, 150, "g", rng)
    for name, recs in (("r1.fq.gz", r1), ("r2.fq.gz", r2)):
        with gzip.open(tmp_path / name, "wt", compresslevel=1) as f:
            for n, seq, qual in recs:
                f.write(f"@{n}\n{seq}\n+\n{qual}\n")
    monkeypatch.setenv(nr.INITIAL_SKETCH_ENV, "4096")
    runs = []
    for i in range(4):
        out = tmp_path / f"out{i}"
        out.mkdir()
        counts, paths = normalize(str(tmp_path / "r1.fq.gz"), str(tmp_path / "r2.fq.gz"), str(out),
                                  target_depth=20, detailed_summary_table=True, show_progress=False)
        rows = dict(l.rstrip("\n").split("\t") for l in open(paths["summary_table"]))
        runs.append((counts.sketch_bytes, counts.sketch_restarts, counts.sketch_fill, rows["thinned_reads_with_errors"],
                     read_names(paths["r1"]), read_names(paths["r2"])))
    assert runs[0][1] >= 1 and len(runs[0][4]) > 0
    assert all(r == runs[0] for r in runs[1:])


def test_cli_rejects_bad_kmer_size(tmp_path):
    import subprocess
    write_fastq(tmp_path / "r.fq", [("a", "ACGT" * 40, "I" * 160)])
    for k in ("40", "24"):   # too long; even (an even k-mer can be its own reverse complement)
        result = subprocess.run(["bit", "normalize-reads", "-i", str(tmp_path / "r.fq"), "-o",
                                 str(tmp_path / "o"), "-k", k], capture_output=True, text=True)
        assert result.returncode != 0 and "kmer-size" in result.stderr


def test_cli_detailed_help_shows_fine_tuning():
    result = run_cli(["bit", "normalize-reads", "-H"])
    assert "--novel-fraction" in result.stderr and "HOW IT WORKS" in result.stderr


# --- the three judging guards (Nov 2026), always on


def test_scattered_variants_are_capped_but_stretches_are_not(tmp_path, rng):
    # a close strain at a tenth of the depth, one SNP every 100 bp: a read with 1-2 SNPs has
    # 25-50% of its k-mers on the variant, so its 25% quantile is the strain's depth (40x, over
    # the target) while its median is the shared depth; it's kept at 0.3 * target / its depth,
    # so the strain ends well under the target and far under the abundant strain's kept depth
    # (unjudged it would be thinned to the target like the abundant one, and the two come out
    # even: mosaic contigs). With SNPs every 60 bp most reads' medians are the strain's own
    # depth and the cap doesn't apply: it's for the 0.5-1.5% divergence range
    major = rand_seq(6000, rng)
    minor, _ = variant(major, 100, rng)
    reads = sample_reads(major, 400, "major", rng) + sample_reads(minor, 40, "minor", rng)
    rng.shuffle(reads)
    counts, paths = run(tmp_path / "strains", reads, target_depth=20)
    d_minor, d_major = depth_by_name(paths["reads"], 6000, "minor_"), depth_by_name(paths["reads"], 6000, "major_")
    assert 2 <= d_minor <= 12 and d_minor < 0.5 * d_major
    assert counts.reads_footprint_capped > 50
    # a rare replicon's own stretch (see test_rare_part_of_a_read_keeps_it) is kept whole
    backbone, own = rand_seq(4000, rng), rand_seq(1000, rng)
    common, rare = backbone + rand_seq(1000, rng), backbone + own
    reads = sample_reads(common, 400, "common", rng) + sample_reads(rare, 8, "rare", rng)
    rng.shuffle(reads)
    counts, paths = run(tmp_path / "rare", reads, target_depth=20)
    wanted = [r for r in reads if r[0].startswith("rare_") and int(r[0].split("_")[-1]) + READ >= 4040]
    kept_names = set(read_names(paths["reads"]))
    assert wanted and all(r[0] in kept_names for r in wanted)


def _deep_with_marked_hot_sites(rng, depth=3000, rate=0.03):
    """ as _deep_with_hot_sites (both strands), with reads holding a substitution named hot_ """
    genome = rand_seq(5000, rng)
    hot = {p: rng.choice([b for b in "ACGT" if b != genome[p]]) for p in range(20, 4980, 120)}
    reads = []
    for i in range(int(depth * len(genome) / READ)):
        n = rng.randrange(100, READ + 1)
        s = rng.randrange(len(genome) - n)
        out = list(genome[s:s + n])
        marked = False
        for p, b in hot.items():
            if s <= p < s + n and rng.random() < rate:
                out[p - s] = b
                marked = True
        seq = "".join(out)
        reads.append((f"{'hot' if marked else 'clean'}_{i}_{s}", seq if rng.random() < 0.5 else rc(seq), "I" * n))
    return reads


def test_one_footprint_cannot_set_a_short_reads_depth(tmp_path, rng):
    # 3,000x with a recurrent substitution (3% of reads, both strands) every 120 bp: in a
    # 100-bp read one such footprint is over a quarter of the anchors, and without the rank
    # floor it set the read's depth, so reads holding one were kept outright (several times
    # the clean reads' rate); with the floor they're kept about like clean reads
    reads = _deep_with_marked_hot_sites(rng)
    _, paths = run(tmp_path / "deep", reads, target_depth=100)
    names = read_names(paths["reads"])
    n_hot = sum(1 for n, _, _ in reads if n.startswith("hot_"))
    hot = sum(1 for n in names if n.startswith("hot_")) / n_hot
    clean = sum(1 for n in names if n.startswith("clean_")) / (len(reads) - n_hot)
    # (reads holding one may be kept somewhat more than clean ones; kept outright, they were 20x)
    assert hot <= 1.6 * clean
    # rare genomes are kept whole
    deep, rare = rand_seq(5000, rng), rand_seq(5000, rng)
    reads = sample_reads(deep, 300, "deep", rng) + sample_reads(rare, 3, "rare", rng)
    rng.shuffle(reads)
    _, paths = run(tmp_path / "rare", reads, target_depth=20)
    n_rare = sum(1 for r in reads if r[0].startswith("rare_"))
    assert sum(1 for n in read_names(paths["reads"]) if n.startswith("rare_")) == n_rare


def _sample_varied(genome, depth, name, rng):
    """ single reads of 100-150 bp at `depth`, named {name}_{i}_{start}_{length} (lengths vary
    so few are exact duplicates, which are counted once: see _deep_with_hot_sites) """
    reads = []
    for i in range(int(depth * len(genome) / 125)):
        n = rng.randrange(100, READ + 1)
        s = rng.randrange(len(genome) - n)
        seq = genome[s:s + n]
        if rng.random() < 0.5:
            seq = rc(seq)
        reads.append((f"{name}_{i}_{s}_{n}", seq, "I" * n))
    return reads


def _rare_genome_sharing_a_deep_element(rng):
    """ reads of a 15x genome holding a 300-bp element that a 3,000x genome holds too; returns
    (reads, the rare reads reaching 30+ bp either side of the element's junctions) """
    element = rand_seq(300, rng)
    deep = rand_seq(1500, rng) + element + rand_seq(1500, rng)
    rare = rand_seq(2500, rng) + element + rand_seq(2500, rng)
    reads = _sample_varied(deep, 3000, "deep", rng) + _sample_varied(rare, 15, "rare", rng)
    rng.shuffle(reads)
    junction = []
    for name, _, _ in reads:
        if not name.startswith("rare_"):
            continue
        s, n = int(name.split("_")[-2]), int(name.split("_")[-1])
        if (s + 30 <= 2500 <= s + n - 30) or (s + 30 <= 2800 <= s + n - 30):
            junction.append(name)
    return reads, junction


def test_junction_reads_of_a_rare_genome_are_kept(tmp_path, rng):
    # a rare genome's k-mers next to a 2,000x element in the same read are under 1% of the
    # read's deepest, and the median around them is the element's, so the neighbour-ratio rule
    # alone called them errors and judged the read by the element (and thinned it: about half
    # of these reads were lost); as a run of their own depth spanning 2.5k they're protected
    reads, junction = _rare_genome_sharing_a_deep_element(rng)
    _, paths = run(tmp_path, reads, target_depth=20)
    names = set(read_names(paths["reads"]))
    assert sum(1 for n in junction if n in names) / len(junction) > 0.9


def test_clustered_errors_are_still_errors(tmp_path, rng):
    # as test_reads_with_clustered_errors_not_favored: three errors within 30 bp span under
    # 2.5k, so stretch protection leaves them as errors
    genome = rand_seq(20_000, rng)
    reads = sample_reads(genome, 1000, "clean", rng, error_rate=0.003)
    for i in range(0, len(reads), 6):
        name, seq, qual = reads[i]
        at = rng.randrange(10, READ - 40)
        out = list(seq)
        for p in rng.sample(range(at, at + 30), 3):
            out[p] = rng.choice([b for b in "ACGT" if b != out[p]])
        reads[i] = (name.replace("clean_", "clustered_"), "".join(out), qual)
    _, paths = run(tmp_path, reads, target_depth=100)
    names = read_names(paths["reads"])
    n_in = sum(1 for n, _, _ in reads if n.startswith("clustered_"))
    clustered = sum(1 for n in names if n.startswith("clustered_")) / n_in
    clean = sum(1 for n in names if n.startswith("clean_")) / (len(reads) - n_in)
    assert clustered <= 1.2 * clean


def test_summary_has_the_new_measures(tmp_path, rng):
    counts, paths = run(tmp_path, sample_reads(rand_seq(3000, rng), 60, "g", rng), target_depth=20,
                        detailed_summary_table=True)
    rows = dict(l.rstrip("\n").split("\t") for l in open(paths["summary_table"]))
    # the deciding depth (the 25th percentile) is at or under the typical one (the median)
    assert int(rows["depth_low_median_in"]) <= int(rows["median_depth_in"])
    assert int(rows["depth_low_median_out"]) <= int(rows["median_depth_out"])
    assert rows["reads_footprint_capped"] == "0"   # one genome: nothing mixed


def test_cli_help_describes_the_judging(tmp_path, rng):
    result = run_cli(["bit", "normalize-reads", "-H"])
    # (the help is wrapped to the terminal's width, so a phrase can be split over two lines)
    said = " ".join(result.stderr.split())
    assert "25th percentile" in said and "--footprint-cap" not in said
    # the memory options and the depth table are in the detailed help only
    brief = run_cli(["bit", "normalize-reads", "-h"])
    brief = brief.stdout + brief.stderr
    assert "--target-depth" in brief
    assert "--max-memory" in said and "--depth-table" in said
    assert "--memory" not in brief and "--depth-table" not in brief


def test_adapters_not_built_in_are_found_in_the_pairs(tmp_path, rng):
    """ pairs reading past short inserts into adapters that aren't built in: the adapters are
    found from what follows the inserts, reported, and trimmed, all of each read-through """
    comp = str.maketrans("ACGT", "TGCA")
    a1, a2 = "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA", "AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG"
    genome = rand_seq(20000, rng)
    r1, r2, inserts = [], [], {}
    for i in range(3000):
        n = rng.randrange(60, 260)
        s = rng.randrange(len(genome) - n)
        frag = genome[s:s + n]
        inserts[f"p{i}"] = n
        r1.append((f"p{i}", (frag + a1)[:100], "F" * len((frag + a1)[:100])))
        back = frag.translate(comp)[::-1] + a2
        r2.append((f"p{i}", back[:100], "F" * len(back[:100])))
    counts, paths = run(tmp_path, r1, r2, target_depth=1000, detailed_summary_table=True)
    # (read 2's as far as at least 20 pairs read into it)
    assert counts.adapters_found["found_in_read_1"] == a1
    assert a2.startswith(counts.adapters_found["found_in_read_2"]) and len(counts.adapters_found["found_in_read_2"]) >= 30
    rows = dict(l.rstrip("\n").split("\t") for l in open(paths["summary_table"]))
    assert rows["adapter_found_in_read_1"] == a1
    for path, adapter in ((paths["r1"], a1), (paths["r2"], a2)):
        names, seqs = read_names(path), read_seqs(path)
        assert len(names) > 2500
        for name, seq in zip(names, seqs):
            n = inserts[name.split()[0]]
            # (a read without read-through can still end in a few bases that match an adapter's start)
            assert len(seq) == n if n < 100 else len(seq) > 88, name
    # what cut reads is tallied, in a table that's written only if something was trimmed
    rows = [l.rstrip("\n").split("\t") for l in open(paths["trimming"])]
    assert rows[0] == ["recognized_by", "reads", "bases", "source", "sequence", "note"]
    by = {r[0]: r for r in rows[1:]}
    assert by["found_in_read_1"][3:5] == ["found in the reads", a1]
    assert all(len(r) == 6 and r[5] for r in rows[1:])
    assert all(r[4] == "-" for r in rows[1:] if r[0].startswith("mates_"))
    short = sum(1 for n in inserts.values() if n < 100)
    assert sum(int(r[1]) for r in rows[1:] if r[0].startswith("found_in") or r[0].startswith("mates_")) == 2 * short
    assert sum(int(r[2]) for r in rows[1:]) == counts.bases_trimmed
    assert [int(r[1]) for r in rows[1:]] == sorted((int(r[1]) for r in rows[1:]), reverse=True)
    # without trimming, nothing is looked for
    counts, paths = run(tmp_path / "untrimmed", r1, r2, target_depth=1000, trim_adapters=False)
    assert counts.adapters_found == {} and "trimming" not in paths
    assert not (tmp_path / "untrimmed" / "out" / "adapters-trimmed.tsv").exists()


def test_cli_force_replaces_only_its_own_outputs(tmp_path, rng):
    write_fastq(tmp_path / "r.fq", sample_reads(rand_seq(20000, rng), 30, "g", rng))
    out = tmp_path / "out"
    base = ["bit", "normalize-reads", "-i", str(tmp_path / "r.fq"), "-o", str(out), "-j", "1"]

    run_cli_here(base + ["--depth-table"])
    assert sorted(p.name for p in out.iterdir()) == ["r-command-execution-info.txt", "r-depths.tsv.gz",
                                                     "r-normalized.fastq.gz", "r-summary.txt"]

    # an existing output dir stops the run without -F
    rerun = run_cli_here(base, check=False)
    assert rerun.returncode != 0
    assert (out / "r-depths.tsv.gz").exists()

    # -F replaces this program's earlier outputs (so the earlier run's depth table doesn't linger),
    # and leaves what it doesn't write
    (out / "my-notes.txt").write_text("mine")
    (out / "my-dir").mkdir()
    (out / "my-dir" / "keep.txt").write_text("mine")
    (out / "r-summary.txt").write_text("stale")
    run_cli_here(base + ["-F"])
    assert sorted(p.name for p in out.iterdir()) == ["my-dir", "my-notes.txt", "r-command-execution-info.txt",
                                                     "r-normalized.fastq.gz", "r-summary.txt"]
    assert (out / "my-dir" / "keep.txt").read_text() == "mine"
    assert (out / "r-summary.txt").read_text() != "stale"

    # -O prepends to every output name; another prefix's outputs aren't this run's, so they stay too, and with none of
    # this prefix's there yet, -F isn't needed
    run_cli_here(base + ["-O", "s1-"])
    assert sorted(p.name for p in out.iterdir()) == [
        "my-dir", "my-notes.txt", "r-command-execution-info.txt", "r-normalized.fastq.gz", "r-summary.txt",
        "s1-command-execution-info.txt", "s1-normalized.fastq.gz", "s1-summary.txt"]


def test_cli_force_keeps_inputs_in_the_output_dir(tmp_path, rng):
    out = tmp_path / "out"
    out.mkdir()
    write_fastq(out / "r.fq", sample_reads(rand_seq(20000, rng), 30, "g", rng))
    before = (out / "r.fq").read_text()

    result = run_cli_here(["bit", "normalize-reads", "-i", str(out / "r.fq"), "-o", str(out), "-F", "-j", "1"],
                          check=False)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (out / "r.fq").read_text() == before
    assert (out / "r-normalized.fastq.gz").exists()


def test_cli_refuses_to_force_overwrite_current_dir(tmp_path, rng):
    write_fastq(tmp_path / "r.fq", sample_reads(rand_seq(20000, rng), 30, "g", rng))
    work = tmp_path / "work"
    work.mkdir()
    (work / "keep.txt").write_text("x")

    result = run_cli_here(["bit", "normalize-reads", "-i", str(tmp_path / "r.fq"), "-o", ".", "-F", "-j", "1"],
                          cwd=work, check=False)
    assert result.returncode != 0
    assert "Not overwriting" in result.stdout
    assert (work / "keep.txt").exists()


def _deep_reads_with_scored_errors(genome, depth, rng, rate=0.005):
    """ reads of a deep genome whose errors mostly fall on bases with a low quality score (9 in 10 of them), as real ones
    do, with a few low scores on correct bases too """
    reads = []
    for name, seq, _ in sample_reads(genome, depth, "deep", rng):
        out, qual = list(seq), ["I"] * READ
        for i in range(READ):
            if rng.random() < rate:
                out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
                if rng.random() < 0.9:
                    qual[i] = "#"
            elif rng.random() < 0.01:
                qual[i] = "#"
        reads.append((name, "".join(out), "".join(qual)))
    return reads


def _reads_part_deep_part_seen_once(genome, n, rng, tail_quality):
    """ reads starting with 60 bases of the deep genome and going on into 90 bases seen nowhere else """
    reads = []
    for i in range(n):
        s = rng.randrange(len(genome) - 60)
        reads.append((f"once_{i}", genome[s:s + 60] + rand_seq(90, rng), "I" * 60 + tail_quality * 90))
    return reads


def test_well_read_sequence_seen_once_keeps_a_read(tmp_path, rng):
    # a k-mer seen in one read is an error by its count, and a read that is 60 bases of a 400x genome and 90 bases of
    # sequence seen once was judged by the 60 and thinned with the genome (Dec 2026: 1.4% of a marine metagenome's
    # pairs, which bbnorm kept). Where the reads' quality scores tell errors from the rest, a k-mer whose bases all
    # have high scores is taken for rare sequence, not an error, and the read is kept for it
    genome = rand_seq(20_000, rng)
    reads = _deep_reads_with_scored_errors(genome, 400, rng) + _reads_part_deep_part_seen_once(genome, 300, rng, "I")
    rng.shuffle(reads)
    counts, paths = run(tmp_path, reads, target_depth=50)
    names = read_names(paths["reads"])
    assert sum(1 for n in names if n.startswith("once_")) >= 0.95 * 300
    assert counts.quality_rule_on == 1 and counts.kmer_occurrences_rare_by_quality > 0
    assert counts.quality_check_error_kmers_above_q20 < 0.5 * counts.quality_check_solid_kmers_above_q20
    # the deep genome is still thinned to about the target
    deep = sum(1 for n in names if n.startswith("deep_")) * READ / len(genome)
    assert 40 < deep < 75


def test_badly_read_sequence_seen_once_is_still_an_error(tmp_path, rng):
    # the same reads with low scores on the 90 bases: errors as before, and the reads thinned with the genome
    genome = rand_seq(20_000, rng)
    reads = _deep_reads_with_scored_errors(genome, 400, rng) + _reads_part_deep_part_seen_once(genome, 300, rng, "#")
    rng.shuffle(reads)
    _, paths = run(tmp_path, reads, target_depth=50)
    assert sum(1 for n in read_names(paths["reads"]) if n.startswith("once_")) <= 0.4 * 300


def test_one_well_read_error_does_not_spare_a_deep_read(tmp_path, rng):
    # a deep read with a single error on a base with a high score is still a read with an error: such reads are kept
    # no more often than the clean ones (the first cut of the rule lifted their penalty, and on an isolate three in
    # four of the extra pairs it kept held exactly one mismatch)
    genome = rand_seq(20_000, rng)
    reads = _deep_reads_with_scored_errors(genome, 400, rng, rate=0.0)
    for i in range(0, len(reads), 4):
        name, seq, qual = reads[i]
        p = rng.randrange(30, READ - 30)
        seq = seq[:p] + rng.choice([b for b in "ACGT" if b != seq[p]]) + seq[p + 1:]
        reads[i] = (name.replace("deep_", "oneerror_"), seq, qual[:p - 12] + "I" * 25 + qual[p + 13:])
    _, paths = run(tmp_path, reads, target_depth=50)
    names = read_names(paths["reads"])
    n_err = sum(1 for n, _, _ in reads if n.startswith("oneerror_"))
    kept_err = sum(1 for n in names if n.startswith("oneerror_")) / n_err
    kept_clean = sum(1 for n in names if n.startswith("deep_")) / (len(reads) - n_err)
    assert kept_err <= kept_clean


def test_scores_that_tell_nothing_are_not_used(tmp_path, rng):
    # every base with the same score (as in some archives' downloads): errors and the rest can't be told apart, so the
    # scores aren't used and the reads are judged by their counts alone, as from a FASTA file
    genome = rand_seq(20_000, rng)
    reads = [(n, s, "I" * READ) for n, s, _ in _deep_reads_with_scored_errors(genome, 400, rng)]
    reads += _reads_part_deep_part_seen_once(genome, 300, rng, "I")
    rng.shuffle(reads)
    counts, paths = run(tmp_path, reads, target_depth=50)
    assert counts.quality_rule_on == 0 and counts.kmer_occurrences_rare_by_quality == 0
    assert sum(1 for n in read_names(paths["reads"]) if n.startswith("once_")) <= 0.4 * 300


def test_sequence_deeper_than_the_counts_go_is_normalized_again(tmp_path, rng):
    # a k-mer's count stops at 65,535, so reads from sequence deeper than that all look 65,535-fold deep and one round
    # keeps (true depth / 65,535) times the target of them (Dec 2026: 334x for a target of 115 on a plasmid at
    # 200,000x). The kept reads at that ceiling are counted and normalized again on their own
    genome, n, target = rand_seq(1_000, rng), 450_000, 50
    circle = genome + genome
    r1s, r2s = [], []
    for i in range(n):
        s, insert = rng.randrange(len(genome)), rng.randrange(READ, 950)
        frag = circle[s:s + insert]
        if rng.random() < 0.5:
            frag = rc(frag)
        r1s.append((f"deep_{i}/1", frag[:READ], "I" * READ))
        r2s.append((f"deep_{i}/2", rc(frag)[:READ], "I" * READ))
    low, _ = sample_pairs(rand_seq(20_000, rng), 10, "low", rng), None
    r1, r2 = shuffled_pairs(rng, (r1s, r2s), low)
    counts, paths = run(tmp_path, r1, r2, target_depth=target)
    n1, n2 = read_names(paths["r1"]), read_names(paths["r2"])
    assert [x[:-2] for x in n1] == [x[:-2] for x in n2] and len(set(n1)) == len(n1)
    deep = sum(1 for x in n1 if x.startswith("deep_")) * 2 * READ / len(genome)
    assert counts.normalized_again_over_count_ceiling > 0
    assert int(dict(counts.rows())["normalized_a_second_time"]) == counts.normalized_again_over_count_ceiling
    assert 0.8 * target < deep < 1.3 * target
    assert counts.reads_or_pairs_out == len(n1)
    # sequence under the ceiling is left as the first round had it
    assert sum(1 for x in n1 if x.startswith("low_")) == len(low[0])


def _write_fastq_gz(path, recs):
    with gzip.open(path, "wt") as f:
        for name, seq, qual in recs:
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def test_cli_reads_dir_normalizes_each_sample_under_its_own_name(tmp_path, rng):
    reads = tmp_path / "reads"
    reads.mkdir()
    for sample in ("s1", "s2"):
        r1s, r2s = sample_pairs(rand_seq(3000, rng), 30, sample, rng)
        _write_fastq_gz(reads / f"{sample}_R1.fastq.gz", r1s)
        _write_fastq_gz(reads / f"{sample}_R2.fastq.gz", r2s)
    (reads / "notes.txt").write_text("not reads")
    out = tmp_path / "out"
    result = run_cli_here(["bit", "normalize-reads", "-r", str(reads), "-o", str(out), "-j", "1", "-m", "0.01"])
    assert "2 samples found" in result.stdout
    assert sorted(p.name for p in out.iterdir()) == [
        "s1-command-execution-info.txt", "s1-normalized_R1.fastq.gz", "s1-normalized_R2.fastq.gz", "s1-summary.txt",
        "s2-command-execution-info.txt", "s2-normalized_R1.fastq.gz", "s2-normalized_R2.fastq.gz", "s2-summary.txt"]
    assert all(n.startswith("s1") for n in read_names(out / "s1-normalized_R1.fastq.gz"))
    assert all(n.startswith("s2") for n in read_names(out / "s2-normalized_R2.fastq.gz"))
    # any of the samples' outputs there already stops the run before any sample is done, without -F
    (out / "s1-normalized_R1.fastq.gz").unlink()
    rerun = run_cli_here(["bit", "normalize-reads", "-r", str(reads), "-o", str(out), "-j", "1"], check=False)
    assert rerun.returncode != 0 and not (out / "s1-normalized_R1.fastq.gz").exists()
    # other samples into the same directory, with no -O: nothing of theirs is there, so no -F is needed
    more = tmp_path / "more"
    more.mkdir()
    r1s, r2s = sample_pairs(rand_seq(3000, rng), 30, "s3", rng)
    _write_fastq_gz(more / "s3_R1.fastq.gz", r1s)
    _write_fastq_gz(more / "s3_R2.fastq.gz", r2s)
    run_cli_here(["bit", "normalize-reads", "-r", str(more), "-o", str(out), "-j", "1", "-m", "0.01"])
    assert (out / "s3-summary.txt").exists() and (out / "s3-command-execution-info.txt").exists()


def test_cli_reads_dir_single_end(tmp_path, rng):
    reads = tmp_path / "reads"
    reads.mkdir()
    _write_fastq_gz(reads / "a.fq.gz", sample_reads(rand_seq(3000, rng), 20, "a", rng))
    out = tmp_path / "out"
    run_cli_here(["bit", "normalize-reads", "-r", str(reads), "--single-end", "-o", str(out), "-O", "x", "-j", "1",
                  "-m", "0.01"])
    assert sorted(p.name for p in out.iterdir()) == ["x-a-command-execution-info.txt", "x-a-normalized.fastq.gz",
                                                     "x-a-summary.txt"]


def test_cli_reads_dir_problems(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    (reads / "s1_R1.fastq.gz").write_bytes(gzip.compress(b""))
    for extra, says in ((["-i", "x.fq"], "either as files"), (["-I", "x.fq"], "-I goes with -i"), ([], "s1' didn't have an R2")):
        result = run_cli_here(["bit", "normalize-reads", "-r", str(reads), "-o", str(tmp_path / "o")] + extra, check=False)
        assert result.returncode != 0 and says in result.stdout + result.stderr
    result = run_cli_here(["bit", "normalize-reads", "-r", str(tmp_path / "empty"), "-o", str(tmp_path / "o")], check=False)
    assert result.returncode != 0 and "isn't there" in result.stdout
    (tmp_path / "empty").mkdir()
    result = run_cli_here(["bit", "normalize-reads", "-r", str(tmp_path / "empty"), "-o", str(tmp_path / "o")], check=False)
    assert result.returncode != 0 and "No reads were found" in " ".join(result.stdout.split())


def test_sample_id_of():
    assert nr.sample_id_of("a/sample-1_R1.fastq.gz", "a/sample-1_R2.fastq.gz") == "sample-1"
    assert nr.sample_id_of("SRR8365224_1.fastq.gz", "SRR8365224_2.fastq.gz") == "SRR8365224"
    assert nr.sample_id_of("x/ecoli.R1.fasta", "x/ecoli.R2.fasta") == "ecoli"
    # no designation: the part both mates' names share, or the file name without its extension
    assert nr.sample_id_of("r1.fq", "r2.fq") == "r"
    assert nr.sample_id_of("mate1.fq", "other.fq") == "mate1"
    assert nr.sample_id_of("d/reads.fq.gz") == "reads"
