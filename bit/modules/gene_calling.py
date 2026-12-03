"""
Gene calling in-process with pyrodigal, in place of the `prodigal` program (as GToTree does)

pyrodigal is a Cython port of Prodigal 2.6.3 that calls the same genes (same coordinates, translations and header
fields), faster, without a subprocess or the extra pass over prodigal's output to rename genes and strip `*` stop
characters.

Two modes, chosen by what the input is:
  - sequences that aren't one genome (contigs of a metagenome, long reads): metagenomic mode, as `prodigal -p meta`
    (call_genes, which can also write the genes' nucleotides and a GFF, as prodigal's -d and -f gff -o do)
  - a whole genome (an isolate genome, a MAG or a bin): single mode, trained on that genome, as `prodigal`, when the
    genome holds at least MIN_SINGLE_MODE_LENGTH bases to train on; otherwise metagenomic mode. Prodigal can't train
    on less than 20,000 bases at all (it exits with an error), and below 100,000 it warns that training may be poor and
    that -p meta may do better, so a genome smaller than that is called in metagenomic mode rather than trained on

One deliberate difference from prodigal: its single mode trains on at most the first 32,000,000 bases of the input,
while here training always uses the whole genome. For any real prokaryotic genome (well under 32 Mb) the two are
identical.
"""

import io
import os
import re
from collections import deque
from concurrent.futures import ThreadPoolExecutor


# a genome with less than this to train on is called in metagenomic mode (see above). Measured as prodigal (and
# pyrodigal) measure the training sequence: the contigs joined by a 12-base stop-codon linker
MIN_SINGLE_MODE_LENGTH = 100_000
TRAINING_LINKER_LENGTH = 12        # (pyrodigal's and prodigal's "TTAATTAATTAA")

PROTEIN_LINE_WIDTH = 60            # (as prodigal writes them)
GENE_LINE_WIDTH = 70

# the fields of prodigal's outputs numbering a sequence by its place in the input (in the protein and nucleotide fasta
# headers, " # ID=<sequence>_<gene>"; in a GFF, "\tID=<sequence>_<gene>" and "seqnum=<sequence>;")
_ID_FIELD = re.compile(r"([ \t]ID=)\d+_")
_SEQNUM_FIELD = re.compile(r"(# Sequence Data: seqnum=)\d+;")
_SEQHDR_FIELD = re.compile(r'(;seqhdr=)"[^\n]*"$', flags=re.MULTILINE)
UNWRAPPED = 10 ** 12               # (a line width no sequence reaches)


def read_contigs(path, full_headers=None):
    """
    [(ID, sequence bytes)] from a fasta file (gzipped or not); the ID is the header up to the first whitespace, as
    prodigal takes it, and whitespace within the sequence is dropped

    full_headers: a list given each sequence's whole header line (without the ">"), in the same order
    """

    import gzip
    from bit.modules.general import is_gzipped

    contigs, header, chunks = [], None, []
    with (gzip.open(path, "rb") if is_gzipped(path) else open(path, "rb")) as fasta:
        for line in fasta:
            if line[:1] == b">":
                if header is not None:
                    contigs.append((header, b"".join(chunks)))
                fields = line[1:].split()
                header = fields[0].decode(errors="replace") if fields else ""
                if full_headers is not None:
                    full_headers.append(line[1:].strip().decode(errors="replace"))
                chunks = []
            elif header is not None:
                chunks.append(b"".join(line.split()))
    if header is not None:
        contigs.append((header, b"".join(chunks)))
    return contigs


def training_length(contigs):
    """ the length single mode would train on: the contigs joined by prodigal's linker """
    seqs = [seq for _, seq in contigs if seq]
    return sum(len(seq) for seq in seqs) + TRAINING_LINKER_LENGTH * max(len(seqs) - 1, 0)


def gene_finder(contigs, whole_genome):
    """
    The pyrodigal gene finder for these contigs, and the mode it is in ("single" or "meta"): metagenomic mode unless
    they're a whole genome with enough sequence to train on (then trained on all of it)
    """

    import pyrodigal  # type: ignore

    seqs = [seq for _, seq in contigs if seq]
    if whole_genome and training_length(contigs) >= MIN_SINGLE_MODE_LENGTH:
        finder = pyrodigal.GeneFinder()
        try:
            finder.train(*seqs)
            return finder, "single"
        except ValueError as err:
            # (too little sequence to train on, which the length check above should already have caught)
            if "at least" not in str(err):
                raise
    return pyrodigal.GeneFinder(meta=True), "meta"


def _genes_of(finder, contigs, pool=None):
    """ [(contig ID, genes)] in the contigs' order (empty sequences have none), found across the pool's threads if given """

    seqs = [seq for _, seq in contigs]
    found = pool.map(_find, [finder] * len(seqs), seqs) if pool else map(_find, [finder] * len(seqs), seqs)
    return [(contig_id, genes) for (contig_id, _), genes in zip(contigs, found)]


def _find(finder, seq):
    return finder.find_genes(seq) if seq else []


def _wrapped(seq, width=PROTEIN_LINE_WIDTH):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def call_genes(fasta, out_path, threads=1, closed=False, stops=False, genes_out=None, gff_out=None, wrap=True):
    """
    Calls the genes of the sequences of a fasta file that aren't one genome (metagenomic mode, as `prodigal -p meta`)
    and writes their proteins to out_path as prodigal does with -a (same names and header fields). An empty input gives
    empty outputs. Each output is written atomically. Returns the number of genes.

    threads:   the sequences are spread across this many threads
    closed:    sequence ends are closed, so no gene runs off one (prodigal's -c)
    stops:     the proteins of complete genes end with prodigal's "*" (left off otherwise)
    genes_out: also written, the genes' nucleotides (as prodigal's -d)
    gff_out:   also written, the genes as GFF (as prodigal's -f gff -o)
    wrap:      sequence lines wrapped as prodigal wraps them (60 for proteins, 70 for nucleotides), or not at all
    """

    import pyrodigal  # type: ignore

    headers = []
    contigs = read_contigs(fasta, full_headers=headers)
    finder = pyrodigal.GeneFinder(meta=True, closed=closed)
    num_genes = 0
    outputs = [path for path in (out_path, genes_out, gff_out) if path]
    with _atomic_all(outputs) as files:
        out = files[str(out_path)]
        genes_file = files.get(str(genes_out)) if genes_out else None
        gff_file = files.get(str(gff_out)) if gff_out else None
        with ThreadPoolExecutor(threads) if threads > 1 else _no_pool() as pool:
            for ordinal, (contig_id, genes) in enumerate(_genes_of(finder, contigs, pool), start=1):
                if not isinstance(genes, pyrodigal.Genes):     # (an empty sequence, which has no genes)
                    continue
                num_genes += len(genes)
                # the fields numbering the sequence follow the order the finder got them, which with several threads
                # isn't the file's: each is set to the sequence's place in the file, as prodigal has it
                if len(genes):
                    out.write(_renumbered(genes.write_translations, ordinal, sequence_id=contig_id,
                                          width=PROTEIN_LINE_WIDTH if wrap else UNWRAPPED, include_stop=stops))
                    if genes_file is not None:
                        genes_file.write(_renumbered(genes.write_genes, ordinal, sequence_id=contig_id,
                                                     width=GENE_LINE_WIDTH if wrap else UNWRAPPED))
                if gff_file is not None:
                    # (prodigal writes a sequence's comment lines even when it has no genes, and the GFF header once)
                    gff = _renumbered(genes.write_gff, ordinal, sequence_id=contig_id, header=(ordinal == 1), full_id=False)
                    gff_file.write(_SEQHDR_FIELD.sub(lambda m: m.group(1) + '"' + headers[ordinal - 1] + '"', gff, count=1))
    return num_genes


def _renumbered(write, ordinal, **kwargs):
    """ what a pyrodigal writer writes, with the fields numbering the sequence set to ordinal """
    text = io.StringIO()
    write(text, **kwargs)
    return _SEQNUM_FIELD.sub(rf"\g<1>{ordinal};", _ID_FIELD.sub(rf"\g<1>{ordinal}_", text.getvalue()))


def call_genome_genes(genomes, out_path, threads=1, log=None):
    """
    Calls the genes of whole genomes (single mode trained on each genome, or metagenomic mode for one too small to
    train on; see the module's description), writing all their proteins to out_path, each named
    <genome name>__<contig ID>_<gene number> (the gene numbered as prodigal does), without `*` stop characters.
    Written atomically, in the order given.

    genomes: [(genome name, fasta path)]
    threads: the genomes are called this many at a time
    log:     an open text file given a line per genome: its gene count and the mode they were called in
    Returns {genome name: (number of genes, mode)}
    """

    def one_genome(name, fasta):
        contigs = read_contigs(fasta)
        finder, mode = gene_finder(contigs, whole_genome=True)
        records = []
        for contig_id, genes in _genes_of(finder, contigs):
            for number, gene in enumerate(genes, start=1):
                records.append(f">{name}__{contig_id}_{number}\n{_wrapped(gene.translate(include_stop=False))}\n")
        return name, mode, training_length(contigs), records

    summary = {}
    with _atomic(out_path) as out, ThreadPoolExecutor(max(threads, 1)) as pool:
        # a window of genomes in flight, written in order as they finish (so the proteins held at once are bounded)
        pending = deque()
        todo = iter(genomes)
        for name, fasta in todo:
            pending.append(pool.submit(one_genome, name, fasta))
            if len(pending) >= 2 * max(threads, 1):
                break
        while pending:
            name, mode, length, records = pending.popleft().result()
            out.writelines(records)
            summary[name] = (len(records), mode)
            if log is not None:
                why = ("" if mode == "single" else ": no sequence" if not length else
                       f": its {length:,} bases are less than the {MIN_SINGLE_MODE_LENGTH:,} single mode is given to train on")
                log.write(f"{name}: {len(records)} genes ({mode} mode{why})\n")
            for name, fasta in todo:
                pending.append(pool.submit(one_genome, name, fasta))
                break
    return summary


def read_genomes_table(path):
    """ [(genome name, fasta path)] from a tab-delimited table of them (as the k-mer step writes the undecided ones) """
    with open(path) as table:
        return [tuple(line.rstrip("\n").split("\t")[:2]) for line in table if line.strip()]


class _no_pool:
    """ (stands in for a thread pool when there's one thread) """
    def __enter__(self):
        return None

    def __exit__(self, *exc):
        return False


class _atomic_all:
    """ text files each written to <path>.part and all moved into place only once they're complete (removed if not) """

    def __init__(self, paths):
        self.paths = [str(path) for path in paths]

    def __enter__(self):
        self.files = {}
        for path in self.paths:
            self.files[path] = open(path + ".part", "w")
        return self.files

    def __exit__(self, exc_type, *exc):
        for file in self.files.values():
            file.close()
        if exc_type is None:
            for path in self.paths:
                os.replace(path + ".part", path)
        else:
            for path in self.files:
                try:
                    os.remove(path + ".part")
                except OSError:
                    pass
        return False


class _atomic:
    """ a text file written to <path>.part and moved into place only once it's complete (removed if not) """

    def __init__(self, path):
        self.path = str(path)
        self.part = self.path + ".part"

    def __enter__(self):
        self.file = open(self.part, "w")
        return self.file

    def __exit__(self, exc_type, *exc):
        self.file.close()
        if exc_type is None:
            os.replace(self.part, self.path)
        else:
            try:
                os.remove(self.part)
            except OSError:
                pass
        return False
