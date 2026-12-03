import gzip
import re
from pathlib import Path
import pytest # type: ignore
from bit.modules.general import get_package_path
from bit.modules import gene_calling as gc

pytest.importorskip("pyrodigal")

# a 20 kb contig (KK037166.1), and the proteins prodigal 2.6.3 called on it in each mode (from pyrodigal's test data)
GENOME = get_package_path("tests/data/gene-calling-KK037166.fna.gz")
PRODIGAL_META = get_package_path("tests/data/gene-calling-KK037166.prodigal-meta.faa.gz")
PRODIGAL_SINGLE = get_package_path("tests/data/gene-calling-KK037166.prodigal-single.faa.gz")


def records(text):
    """ [(header, sequence)] of fasta text """
    out, header, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                out.append((header, "".join(seq)))
            header, seq = line, []
        else:
            seq.append(line)
    if header is not None:
        out.append((header, "".join(seq)))
    return out


def prodigal_records(path):
    """ prodigal's proteins, without the '*' it puts at the end of complete genes """
    with gzip.open(path, "rt") as f:
        return [(header, seq.rstrip("*")) for header, seq in records(f.read())]


def genome_seq():
    return "".join(line.strip() for line in gzip.open(GENOME, "rt") if not line.startswith(">"))


def test_metagenomic_mode_calls_what_prodigal_does(tmp_path):
    out = tmp_path / "genes.faa"
    assert gc.call_genes(GENOME, out) == 19
    text = out.read_text()
    # the same genes, names and header fields as `prodigal -p meta -a`, without the '*' stop characters
    assert records(text) == prodigal_records(PRODIGAL_META)
    assert "*" not in text
    assert max(len(line) for line in text.splitlines() if not line.startswith(">")) == 60
    assert not (tmp_path / "genes.faa.part").exists()


def test_several_contigs_give_the_same_output_with_any_number_of_threads(tmp_path):
    seq = genome_seq()
    fasta = tmp_path / "contigs.fasta"
    # (an empty sequence, and whitespace in a sequence and after an ID, along the way)
    fasta.write_text(f">first some description\n{seq[:10000]}\n>empty\n>second\n{seq[10000:15000]}\n  {seq[15000:]}\n"
                     f">third\n{seq}\n")
    outputs = []
    for threads in (1, 2, 4, 4):
        out = tmp_path / f"genes-{threads}.faa"
        gc.call_genes(fasta, out, threads=threads)
        outputs.append(out.read_text())
    assert len(set(outputs)) == 1

    # the "ID=" field numbers each contig by its place in the file, as prodigal does
    found = {}
    for header, _ in records(outputs[0]):
        name = header[1:].split()[0]
        found.setdefault(name.rsplit("_", 1)[0], set()).add(re.search(r" # ID=(\d+)_", header).group(1))
    assert found == {"first": {"1"}, "second": {"3"}, "third": {"4"}}

    # and each contig's genes are those found on it alone (the 'third' one is the whole genome)
    third = [(re.sub(r"ID=\d+_", "ID=1_", h).replace(">third_", ">KK037166.1_"), s)
             for h, s in records(outputs[0]) if h.startswith(">third_")]
    assert third == prodigal_records(PRODIGAL_META)


def test_an_input_without_sequences_gives_an_empty_file(tmp_path):
    empty = tmp_path / "empty.fasta"
    empty.write_text("")
    out = tmp_path / "genes.faa"
    assert gc.call_genes(empty, out, threads=2) == 0
    assert out.read_text() == ""


def test_a_genome_too_small_to_train_on_is_called_in_metagenomic_mode(tmp_path):
    out = tmp_path / "genes.faa"
    log = tmp_path / "log.txt"
    with open(log, "w") as log_file:
        summary = gc.call_genome_genes([("g1", GENOME)], out, log=log_file)
    # (20 kb: prodigal could train on it, but recommends -p meta below 100 kb)
    assert summary == {"g1": (19, "meta")}
    assert records(out.read_text()) == [(">g1__" + h[1:].split()[0], s) for h, s in prodigal_records(PRODIGAL_META)]
    assert log.read_text() == ("g1: 19 genes (meta mode: its 20,000 bases are less than the 100,000 single mode is "
                               "given to train on)\n")


def test_a_whole_genome_is_trained_on_as_prodigal_does(monkeypatch, tmp_path):
    # (the test genome is under the 100 kb that single mode needs here, so that's lowered to reach it)
    monkeypatch.setattr(gc, "MIN_SINGLE_MODE_LENGTH", 20_000)
    out = tmp_path / "genes.faa"
    with pytest.warns(UserWarning, match="at least 100000"):     # (pyrodigal's own, as prodigal's, below 100 kb)
        summary = gc.call_genome_genes([("g1", GENOME)], out)
    single = [(">g1__" + h[1:].split()[0], s) for h, s in prodigal_records(PRODIGAL_SINGLE)]
    assert summary == {"g1": (len(single), "single")}
    assert records(out.read_text()) == single
    assert single != [(">g1__" + h[1:].split()[0], s) for h, s in prodigal_records(PRODIGAL_META)]   # (it matters)


def test_a_genome_pyrodigal_cant_train_on_still_gets_its_genes(monkeypatch, tmp_path):
    # past the length check (lowered), pyrodigal itself refuses under 20 kb: metagenomic mode then too
    monkeypatch.setattr(gc, "MIN_SINGLE_MODE_LENGTH", 1_000)
    fasta = tmp_path / "small.fasta"
    fasta.write_text(">small\n" + genome_seq()[:15000] + "\n")
    finder, mode = gc.gene_finder(gc.read_contigs(fasta), whole_genome=True)
    assert mode == "meta" and finder.meta


def test_training_length_is_measured_as_prodigal_does():
    # the contigs joined by its 12-base linker (empty ones left out)
    assert gc.training_length([("a", b"A" * 100), ("b", b""), ("c", b"C" * 50)]) == 162
    assert gc.training_length([("a", b"A" * 100)]) == 100
    assert gc.training_length([]) == 0


def test_genomes_are_written_in_the_order_given_whatever_the_threads(tmp_path):
    seq = genome_seq()
    genomes = []
    for i in range(7):
        fasta = tmp_path / f"g{i}.fasta"
        fasta.write_text(f">c{i}\n{seq[i * 1000:]}\n")
        genomes.append((f"g{i}", str(fasta)))
    outputs = []
    for threads in (1, 2, 3):
        out = tmp_path / f"genes-{threads}.faa"
        summary = gc.call_genome_genes(genomes, out, threads=threads)
        assert list(summary) == [name for name, _ in genomes]
        outputs.append(out.read_text())
    assert len(set(outputs)) == 1
    names = [h[1:].split("__")[0] for h, _ in records(outputs[0])]
    assert names == sorted(names) and set(names) == {name for name, _ in genomes}


def test_a_failure_leaves_no_output(tmp_path):
    out = tmp_path / "genes.faa"
    with pytest.raises(FileNotFoundError):
        gc.call_genome_genes([("g1", GENOME), ("g2", str(tmp_path / "missing.fasta"))], out, threads=2)
    assert not out.exists() and not (tmp_path / "genes.faa.part").exists()


def test_contigs_are_read_gzipped_or_not(tmp_path):
    plain = tmp_path / "x.fasta"
    plain.write_text(">a desc\nAC GT\nAA\n>b\n\n>c\nT\n")
    zipped = tmp_path / "x.fasta.gz"
    zipped.write_bytes(gzip.compress(plain.read_bytes()))
    expected = [("a", b"ACGTAA"), ("b", b""), ("c", b"T")]
    assert gc.read_contigs(plain) == expected
    assert gc.read_contigs(zipped) == expected


def test_the_genomes_table_is_read_as_the_kmer_step_writes_it(tmp_path):
    table = tmp_path / "undecided.tsv"
    table.write_text("g1\t/a/g1.fasta\n\ng2\t/b c/g2.fa\n")
    assert gc.read_genomes_table(table) == [("g1", "/a/g1.fasta"), ("g2", "/b c/g2.fa")]


def test_no_genomes_gives_an_empty_file(tmp_path):
    out = tmp_path / "genes.faa"
    assert gc.call_genome_genes([], out, threads=4) == {}
    assert out.read_text() == ""


def test_the_rules_call_genes_within_bit_rather_than_with_prodigal():
    smk = Path(get_package_path("smk"))
    for rel in ("workflows/classify_seqs/Snakefile", "rules/classify-seqs.smk", "rules/genome-tax.smk",
                "workflows/metagenomics/Snakefile"):
        text = (smk / rel).read_text()
        assert not re.search(r"^\s*prodigal ", text, flags=re.MULTILINE), rel
        assert "bit.modules.gene_calling import" in text, rel
    assert "prodigal" not in (smk / "envs" / "classify-seqs.yaml").read_text()
    assert not (smk / "envs" / "prodigal.yaml").exists()
    # (and none keep prodigal's "*" stop characters)
    assert "stops = True" not in (smk / "workflows" / "metagenomics" / "Snakefile").read_text()
    recipe = smk.parent.parent / "conda-recipe" / "meta.yaml"
    if recipe.is_file():                    # (in the repo, not an installed package)
        assert re.search(r"^\s*- pyrodigal", recipe.read_text(), flags=re.MULTILINE)


############ the metagenomics workflow's outputs (as `prodigal -c -p meta -a -d -f gff -o`) ############

PRODIGAL_META_GENES = get_package_path("tests/data/gene-calling-KK037166.prodigal-meta.fna.gz")
# a 80 kb contig (an assembled one, NODE_23...), and the GFF prodigal 2.6.3 wrote of it in metagenomic mode
CONTIG = get_package_path("tests/data/gene-calling-SRR492066.fna.gz")
PRODIGAL_META_GFF = get_package_path("tests/data/gene-calling-SRR492066.prodigal-meta.gff.gz")
SCORE_FIELDS = {"conf", "score", "cscore", "sscore", "rscore", "uscore", "tscore"}


def test_proteins_with_stops_and_gene_nucleotides_are_written_as_prodigal_does(tmp_path):
    out, genes = tmp_path / "genes.faa", tmp_path / "genes.fasta"
    gc.call_genes(GENOME, out, stops=True, genes_out=genes)
    assert out.read_text() == gzip.open(PRODIGAL_META, "rt").read()
    assert genes.read_text() == gzip.open(PRODIGAL_META_GENES, "rt").read()


def test_unwrapped_outputs_are_prodigals_with_the_wraps_removed(tmp_path):
    out, genes = tmp_path / "genes.faa", tmp_path / "genes.fasta"
    gc.call_genes(GENOME, out, stops=True, genes_out=genes, wrap=False)
    for path, expected in ((out, PRODIGAL_META), (genes, PRODIGAL_META_GENES)):
        unwrapped = "".join(f"{header}\n{seq}\n" for header, seq in records(gzip.open(expected, "rt").read()))
        assert path.read_text() == unwrapped


def test_the_gff_holds_what_prodigals_does(tmp_path):
    gff = tmp_path / "genes.gff"
    gc.call_genes(CONTIG, tmp_path / "genes.faa", gff_out=gff)
    mine, theirs = gff.read_text().splitlines(), gzip.open(PRODIGAL_META_GFF, "rt").read().splitlines()
    assert len(mine) == len(theirs) == 73
    assert mine[:2] == theirs[:2]                                        # the GFF header, and the sequence's data
    assert mine[2].split(";")[1:] == theirs[2].split(";")[1:]            # the model chosen (all but the version)
    differing_scores = 0
    for line, expected in zip(mine[3:], theirs[3:]):
        row, expected_row = line.split("\t"), expected.split("\t")
        # the same genes: contig, type, coordinates, score, strand, phase and attributes, the source aside (pyrodigal)
        assert row[0] == expected_row[0] and row[2:8] == expected_row[2:8] and row[1].startswith("pyrodigal_v")
        attributes = dict(field.split("=", 1) for field in row[8].split(";") if field)
        expected_attributes = dict(field.split("=", 1) for field in expected_row[8].split(";") if field)
        assert list(attributes) == list(expected_attributes)
        assert ({k: v for k, v in attributes.items() if k not in SCORE_FIELDS} ==
                {k: v for k, v in expected_attributes.items() if k not in SCORE_FIELDS})
        differing_scores += attributes != expected_attributes
    # (pyrodigal reports some genes' start scores a bit differently: althonos/pyrodigal#19)
    assert 0 < differing_scores < 70


def test_closed_ends_keep_genes_from_running_off_the_sequence(tmp_path):
    open_out, closed_out = tmp_path / "open.faa", tmp_path / "closed.faa"
    gc.call_genes(GENOME, open_out)
    gc.call_genes(GENOME, closed_out, closed=True)
    partial = lambda path: {re.search(r"partial=(\d\d)", h).group(1) for h, _ in records(path.read_text())}
    assert partial(open_out) != {"00"}
    assert partial(closed_out) == {"00"}


def test_the_outputs_of_several_contigs_number_them_by_their_place_in_the_file(tmp_path):
    seq = genome_seq()
    fasta = tmp_path / "contigs.fasta"
    # (the second, too short for any gene, still gets its lines in the GFF, as with prodigal)
    fasta.write_text(f">first flag=1 multi=2.0 len=10000\n{seq[:10000]}\n>short\nACGTACGTAC\n>third\n{seq[10000:]}\n")
    runs = []
    for threads in (1, 3, 3):
        out = {name: tmp_path / f"{threads}-{name}" for name in ("faa", "fasta", "gff")}
        gc.call_genes(fasta, out["faa"], threads=threads, stops=True, genes_out=out["fasta"], gff_out=out["gff"])
        runs.append(tuple(path.read_text() for path in out.values()))
    assert len(set(runs)) == 1

    faa, fasta_out, gff = runs[0]
    for text in (faa, fasta_out):
        numbers = {h[1:].split()[0].rsplit("_", 1)[0]: re.search(r" # ID=(\d+)_", h).group(1) for h, _ in records(text)}
        assert numbers == {"first": "1", "third": "3"}
    assert gff.count("##gff-version") == 1 and gff.startswith("##gff-version")
    assert re.findall(r"# Sequence Data: seqnum=(\d+);seqlen=\d+;seqhdr=\"(.*)\"", gff) == \
        [("1", "first flag=1 multi=2.0 len=10000"), ("2", "short"), ("3", "third")]
    gff_numbers = {line.split("\t")[0]: re.search(r"\tID=(\d+)_", line).group(1)
                   for line in gff.splitlines() if not line.startswith("#")}
    assert gff_numbers == {"first": "1", "third": "3"}
