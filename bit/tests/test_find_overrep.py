import random
from collections import Counter
import numpy as np
import pytest # type: ignore
from bit.modules.find_overrep import (BUILTIN_ADAPTERS,
                                      adapter_cuts,
                                      probe_offsets,
                                      Matcher,
                                      encode,
                                      window_codes,
                                      rc_codes,
                                      seq_to_code,
                                      code_to_seq,
                                      revcomp,
                                      revcomp_iupac,
                                      not_error_variants,
                                      trim_read,
                                      extend_by_reads,
                                      is_variant,
                                      low_complexity,
                                      load_adapters,
                                      load_seqs_to_count,
                                      expand_degenerate,
                                      find_overrep,
                                      write_outputs,
                                      summary_lines)
from bit.tests.utils import run_cli, run_cli_here


A1 = BUILTIN_ADAPTERS["illumina_truseq_r1"]
A2 = BUILTIN_ADAPTERS["illumina_truseq_r2"]
P1 = "GTGCCAGCAGCCGCGGTAATAC"
P2 = "GGACTACACGGGTTTCTAAT"
DIMER = P1 + revcomp(P2)[4:]


def rand_seq(n, rng):
    return "".join(rng.choices("ACGT", k=n))


def mutate(seq, rng, rate=0.003):
    return "".join(rng.choice([x for x in "ACGT" if x != b]) if rng.random() < rate else b for b in seq)


def simulate(path_1, path_2, n, seed=7, read_len=50):
    """
    2x50 reads of a mostly-primer library: P1 (30% of molecules), P2 (15%), a P1-P2 dimer
    (2%), and the rest pieces of a 1-Mb random genome. Inserts go in either orientation, R1
    reads the insert then the R1 adapter, R2 its reverse complement then the R2 adapter.
    """
    rng = random.Random(seed)
    genome = rand_seq(1_000_000, rng)
    with open(path_1, "w") as o1, open(path_2, "w") as o2:
        for i in range(n):
            r = rng.random()
            if r < 0.30:
                insert = P1
            elif r < 0.45:
                insert = P2
            elif r < 0.47:
                insert = DIMER
            else:
                length = rng.randint(30, 200)
                start = rng.randint(0, len(genome) - length)
                insert = genome[start:start + length]
            if rng.random() < 0.5:
                insert = revcomp(insert)
            a = mutate((insert + A1)[:read_len], rng)
            b = mutate((revcomp(insert) + A2)[:read_len], rng)
            o1.write(f"@r{i}/1\n{a}\n+\n{'I' * len(a)}\n")
            o2.write(f"@r{i}/2\n{b}\n+\n{'I' * len(b)}\n")


@pytest.fixture(scope="module")
def reads(tmp_path_factory):
    d = tmp_path_factory.mktemp("overrep")
    r1, r2 = d / "r1.fq", d / "r2.fq"
    simulate(r1, r2, 20_000)
    return r1, r2


# each find_overrep call takes a couple of seconds whatever the number of reads (its tables hold every possible k-mer),
# so what it gives for these reads with the default settings is worked out once, for the tests that only read it
@pytest.fixture(scope="module")
def paired_result(reads):
    return find_overrep([str(p) for p in reads])


@pytest.fixture(scope="module")
def r1_result(reads):
    return find_overrep([str(reads[0])])


def found_counts(result):
    """{sequence (either strand, as canon gives it): (reads holding it per file, pairs)}"""
    out = {}
    for i in result["order"]:
        f = result["found"][i]
        per_file = tuple(t["reads_with"][i] for t in result["tallies"].values())
        out[canon(f["insert"])] = (per_file, result["pairs"]["pairs_with"][i] if result["pairs"] else None)
    return out


def canon(seq):
    return min(seq, revcomp(seq))


### k-mer basics ###

def test_window_codes_match_sequences():
    seqs = ["ACGTACGTAC", "TTNAAACCC", "GG"]
    enc, starts, lengths = encode(seqs)
    codes, valid = window_codes(enc, 3)
    got = [code_to_seq(int(c), 3) for c, v in zip(codes, valid) if v]
    want = [s[i:i + 3] for s in seqs for i in range(len(s) - 2) if "N" not in s[i:i + 3]]
    assert got == want
    assert starts.tolist() == [0, 11, 21]
    assert lengths.tolist() == [10, 9, 2]


def test_rc_codes():
    rng = random.Random(1)
    kmers = [rand_seq(11, rng) for _ in range(50)]
    codes = np.array([seq_to_code(s) for s in kmers], dtype=np.int64)
    assert [code_to_seq(int(c), 11) for c in rc_codes(codes, 11)] == [revcomp(s) for s in kmers]


def test_not_error_variants_drops_rare_one_offs():
    k = 5
    both = np.zeros(4 ** k, dtype=np.int64)
    main, one_off, other = seq_to_code("ACGTA"), seq_to_code("ACTTA"), seq_to_code("GGGCC")
    both[main], both[one_off], both[other] = 1000, 20, 20
    kept = not_error_variants(np.array([main, one_off, other], dtype=np.int64), both, k, ratio=20)
    assert kept.tolist() == [main, other]
    # not a variant if not rare enough next to it
    both[one_off] = 100
    kept = not_error_variants(np.array([main, one_off], dtype=np.int64), both, k, ratio=20)
    assert kept.tolist() == [main, one_off]


### trimming ###

def test_trim_read():
    probes = list(BUILTIN_ADAPTERS.items())
    # adapter read-through
    assert trim_read(P1 + A1[:28], probes) == (P1, "illumina_truseq_r1")
    assert trim_read(revcomp(P1) + A2[:28], probes) == (revcomp(P1), "illumina_truseq_r2")
    # an error in the adapter's first stretch, found by its next one
    assert trim_read(P1 + "AGTTCGGAAG" + A1[10:28], probes) == (P1, "illumina_truseq_r1")
    # a read starting partway into the adapter (missing its first few bases), cut from its start
    assert trim_read(A1[8:] + "AAGTCCAAATCTCGTATG", probes) == ("", "illumina_truseq_r1")
    assert trim_read("C" + A1[3:], probes) == ("", "illumina_truseq_r1")
    # further in, found by a later stretch of it (like an i7 primer's end: adapter, index, P7)
    junk = "CAAGTCCAAATCTGGTATTCCG"
    assert trim_read(A1[13:] + junk, probes) == ("", "illumina_truseq_r1")
    assert trim_read(A1[21:] + junk, probes) == ("", "illumina_truseq_r1")
    # (cut where the adapter would start, if that's in the read)
    assert trim_read("ACG" + A1[2:], probes) == ("A", "illumina_truseq_r1")
    # cut off by the read end
    nextera = BUILTIN_ADAPTERS["illumina_nextera"]
    assert trim_read(P1 + nextera[:8], probes) == (P1, "illumina_nextera")
    assert trim_read(P1 + nextera[:7], probes) == (P1 + nextera[:7], None)
    assert trim_read(P1 + A1[:15], probes) == (P1, "illumina_truseq_r1")
    # too little of it to tell which (TruSeq R1 and R2 share their first 13 bases)
    assert trim_read(P1 + A1[:8], probes) == (P1, "illumina_truseq_r1|illumina_truseq_r2")
    assert trim_read(P1 + A1[:13], probes) == (P1, "illumina_truseq_r1|illumina_truseq_r2")
    # poly-G
    assert trim_read(P1 + "G" * 10, probes) == (P1, "poly-G")
    # nothing to trim
    assert trim_read(P1, probes) == (P1, None)


def test_load_adapters(tmp_path):
    fa = tmp_path / "adapters.fa"
    fa.write_text(">mine some description\nACGTACGTAC\nGGTT\n>other\nTTTTCCCCAAAA\n")
    assert load_adapters(str(fa), use_builtin=False) == {"mine": "ACGTACGTACGGTT", "other": "TTTTCCCCAAAA"}
    both = load_adapters(str(fa))
    assert set(BUILTIN_ADAPTERS) < set(both) and "mine" in both


### extension ###

def test_extend_by_reads_drops_reads_sharing_the_seed_by_chance():
    rng = random.Random(3)
    seed, after = "ACGTTGCAGGA", "TTACGGATCA"
    # 60 reads continue with `after` (then end), 25 more share the seed by chance
    contexts = [("CC" + seed + after, 2) for _ in range(60)]
    contexts += [("CC" + seed + rand_seq(10, rng), 2) for _ in range(25)]
    assert extend_by_reads(contexts, 11, 100) == after


def test_extend_by_reads_stops_where_most_reads_end():
    seed = "ACGTTGCAGGA"
    contexts = [(seed + "TTAC", 0) for _ in range(80)] + [(seed + "TTACGGGG", 0) for _ in range(10)]
    assert extend_by_reads(contexts, 11, 100) == "TTAC"


### variants ###

def test_is_variant():
    # missing a few bases at an end, or with a bit of adapter left on
    assert is_variant(P1[3:], P1, 0.1)
    assert is_variant(P1 + A1[:4], P1, 0.1)
    # either strand
    assert is_variant(revcomp(P1[:-2]), P1, 0.1)
    # a dimer holding a primer isn't a variant of it
    assert not is_variant(DIMER, P1, 0.1)
    assert not is_variant(P2, P1, 0.1)


### counting ###

def test_matcher():
    m = Matcher([P1, DIMER], 0.1)
    # the primer in full, with an error, on the other strand, at an offset
    read = "AC" + P1[:5] + ("A" if P1[5] != "A" else "C") + P1[6:]
    assert m.hits(read) == {0: (2, False, 1, len(P1))}
    hits = m.hits(revcomp(P1))
    assert list(hits) == [0] and hits[0][1] is True
    # a dimer read holds the dimer and the primer in full
    assert set(m.hits(DIMER)) == {0, 1}
    # a primer missing a few bases is only within the shortest it's within (the primer, not
    # the dimer that also holds it)
    assert m.hits(P1[4:]) == {0: (None, False, 0, len(P1) - 4)}
    # too short to be checked for being within anything
    assert m.hits(P1[:12]) == {}


def test_matcher_end_overlaps():
    rng = random.Random(3)
    long = rand_seq(300, rng)
    m = Matcher([long], 0.1)
    # a read running off the sequence's end, and one running into its start (on the other
    # strand), with an error in the overlap
    off = long[-40:] + rand_seq(60, rng)
    assert m.hits(off) == {0: (None, False, 0, 40)}
    into = rand_seq(70, rng) + long[:30]
    into = into[:-5] + ("A" if into[-5] != "A" else "C") + into[-4:]
    assert m.hits(revcomp(into)) == {0: (None, True, 1, 30)}
    # under MIN_END_OVERLAP, or with overlaps off
    assert m.hits(long[-15:] + rand_seq(60, rng)) == {}
    assert Matcher([long], 0.1, min_overlap=0).hits(off) == {}
    # a read within the sequence is placed so, not as an overlap
    assert m.hits(long[100:200]) == {0: (None, False, 0, 100)}


def test_matcher_prefilter_keeps_what_hits_finds():
    rng = random.Random(9)
    seqs = [rand_seq(n, rng) for n in (12, 20, 25, 60)]
    m = Matcher(seqs, 0.1)
    reads = []
    for s in seqs:
        for _ in range(20):
            piece = mutate(s, rng, rate=0.05)
            reads.append(rand_seq(rng.randint(0, 10), rng) + piece[:50] + rand_seq(rng.randint(0, 10), rng))
    reads += [rand_seq(50, rng) for _ in range(50)]
    no_overlaps = Matcher(seqs, 0.1, min_overlap=0)
    hit = hit_no_overlaps = 0
    for read in reads:
        got = m.hits(read)
        assert got == m.hits(read, False)
        hit += bool(got)
        got = no_overlaps.hits(read)
        assert got == no_overlaps.hits(read, False)
        hit_no_overlaps += bool(got)
    # and plenty were placed, so the check above checked something (62 of the 80 pieces at a
    # 5% error rate are within 10% edits, as found with the prefilter off too, and 6 more
    # overlap a read's end by 20+ bases)
    assert (hit_no_overlaps, hit) == (62, 68)


def test_matcher_prefilter_with_repeats_and_long_sequences():
    # what the prefilters and the order of checking (in full, then within, then end overlaps)
    # leave is what trying every sequence every way gives, on tandem repeats, sequences longer
    # than reads, degenerate groups and reads with Ns
    rng = random.Random(21)
    seqs = [(rand_seq(u, rng) * 300)[:n] for u, n in ((2, 40), (3, 150), (7, 300), (31, 220), (171, 300))]
    seqs += [rand_seq(n, rng) for n in (12, 19, 20, 33, 90, 150, 300)]
    variants = expand_degenerate("GTGYCAGCMGCCGCGGTAA")
    groups = list(range(len(seqs))) + [len(seqs)] * len(variants)
    seqs += variants
    reads = []
    for s in seqs:
        for _ in range(12):
            piece = mutate(s, rng, rate=rng.choice([0.0, 0.03, 0.08, 0.15]))
            start = rng.randint(0, max(0, len(piece) - 20))
            piece = piece[start:start + rng.randint(10, 150)]
            read = rand_seq(rng.randint(0, 60), rng) * rng.randint(0, 1) + piece + rand_seq(rng.randint(0, 60), rng) * rng.randint(0, 1)
            if rng.random() < 0.1:
                at = rng.randrange(len(read))
                read = read[:at] + "N" + read[at + 1:]
            reads += [read[:150], revcomp(read[:150])]
    reads += [rand_seq(rng.randint(5, 150), rng) for _ in range(100)]
    kinds = Counter()
    for max_diff in (0.1, 0.0, 0.25):
        for kwargs in ({}, {"min_overlap": 0}):
            m = Matcher(seqs, max_diff, groups=groups, **kwargs)
            for read in reads:
                got = m.hits(read)
                assert got == m.hits(read, False)
                if max_diff == 0.1 and not kwargs:
                    kinds.update("full" if h[0] is not None else "part" for h in got.values())
    assert kinds["full"] > 100 and kinds["part"] > 100


def test_no_discovery(reads, tmp_path):
    seqs = {"515F": "GTGYCAGCMGCCGCGGTAA", "p2": P2, "absent": "ACGTTGCAACGTTGCAACGT"}
    paths = [str(p) for p in reads]
    searched = find_overrep(paths, seqs_to_count=seqs)
    result = find_overrep(paths, seqs_to_count=seqs, discover=False)
    # only the given ones, counted just as when things are searched for too
    assert [result["found"][i]["id"] for i in result["order"]] == list(seqs)
    for lab, t in result["tallies"].items():
        assert [t["reads_with"][i] for i in result["order"]] == \
               [searched["tallies"][lab]["reads_with"][i] for i in searched["order"][:3]]
    lines = summary_lines(result)
    assert lines[0].startswith("Overrepresented sequences found:") and lines[0].endswith("not searched for")
    assert any("holding a given sequence:" in line for line in lines)
    with pytest.raises(ValueError, match="sequences to count need to be given"):
        find_overrep(paths, discover=False)

    fa = tmp_path / "seqs.fa"
    fa.write_text(f">p2\n{P2}\n>absent\nACGTTGCAACGTTGCAACGT\n")
    out = tmp_path / "cli"
    base = ["bit", "find-overrep-seqs", "-i", paths[0], "-I", paths[1], "-o", str(out), "--no-discovery"]
    done = run_cli_here(base + ["-s", str(fa)])
    assert "pass 1 of 4" not in done.stdout and "Counting the 2 given sequence(s)" in done.stdout
    rows = [line.split("\t") for line in open(out / "overrep-seqs.tsv").read().splitlines()[1:]]
    assert [(r[0], r[-2]) for r in rows] == [("p2", "given"), ("absent", "given")]
    refused = run_cli_here(base, check=False)
    assert refused.returncode != 0 and "--seqs-to-count" in refused.stderr


### mate asymmetry ###

def test_find_overrep_paired(paired_result):
    result = paired_result
    assert found_counts(result) == {
        canon(P1): ((6418, 6418), 6418),
        canon(P2): ((3457, 3459), 3477),
        canon(DIMER): ((424, 424), 424),
    }
    r1 = result["tallies"]["R1"]
    assert r1["reads"] == 20_000
    # P1 and P2 sit at read starts
    p1 = next(i for i in result["order"] if canon(result["found"][i]["insert"]) == canon(P1))
    assert r1["starts"][p1].most_common(1)[0][0] == 0


def test_find_overrep_single_end(r1_result):
    result = r1_result
    assert found_counts(result) == {
        canon(P1): ((6418,), None),
        canon(P2): ((3457,), None),
        canon(DIMER): ((424,), None),
    }


def test_write_outputs(paired_result, tmp_path):
    result = paired_result
    paths = write_outputs(result, tmp_path, "s1-")
    rows = [line.split("\t") for line in open(paths["seqs"]).read().splitlines()]
    header, rows = rows[0], rows[1:]
    assert header[:5] == ["id", "sequence", "length", "R1_reads", "R1_pct_of_reads"]
    assert [r[0] for r in rows] == ["overrep_1", "overrep_2", "overrep_3"]
    assert canon(rows[0][1]) == canon(P1) and rows[0][3] == "6418"
    # the dimer is noted as holding both primers
    assert rows[2][header.index("contains")] == "overrep_1,overrep_2"
    fasta = open(paths["fasta"]).read().split()
    assert fasta[:2] == [">overrep_1", rows[0][1]]
    starts = [line.split("\t") for line in open(paths["starts"]).read().splitlines()[1:]]
    assert sum(int(c) for i, lab, _, c in starts if i == "overrep_1" and lab == "R1") == result["tallies"]["R1"]["full"][result["order"][0]]
    adapters = {line.split("\t")[0]: line.split("\t") for line in open(paths["adapters"]).read().splitlines()[1:]}
    assert int(adapters["illumina_truseq_r1"][3]) > 9000
    assert adapters["illumina_truseq_r1"][1] == "builtin"
    assert adapters["illumina_truseq_r1|illumina_truseq_r2"][1] == "builtin"
    assert adapters["poly-G"][1] == "poly-G"
    assert any("Overrepresented sequences found:" in line and line.endswith("3") for line in summary_lines(result))


### cli ###

def test_cli(reads, tmp_path):
    out = tmp_path / "cli"
    base = ["bit", "find-overrep-seqs", "-i", str(reads[0]), "-I", str(reads[1]), "-o", str(out)]
    result = run_cli(base)
    assert "Overrepresented sequences found:" in result.stdout
    assert sorted(p.name for p in out.iterdir()) == ["command-execution-info.txt", "identified-adapters.tsv",
                                                     "overrep-seqs.fasta", "overrep-seqs.tsv",
                                                     "start-positions.tsv", "summary.txt"]
    # an existing output dir stops the run without -F
    assert run_cli_here(base, check=False).returncode != 0
    run_cli_here(base + ["-F", "-O", "s1-"])
    assert (out / "s1-overrep-seqs.tsv").exists()

    # -F replaces this program's earlier outputs and leaves anything else in the directory
    (out / "my-notes.txt").write_text("mine")
    (out / "summary.txt").write_text("old")
    run_cli_here(base + ["-F"])
    assert (out / "my-notes.txt").read_text() == "mine"
    assert (out / "summary.txt").read_text() != "old"
    assert (out / "s1-overrep-seqs.tsv").exists()


@pytest.mark.parametrize("bad, message", [
    (["-k", "13"], "--kmer-size"),
    (["--min-perc", "0"], "--min-perc"),
    (["--min-perc", "101"], "--min-perc"),
    (["--max-diff", "0.6"], "--max-diff"),
    (["--min-fold", "0.5"], "--min-fold"),
])
def test_cli_rejects_bad_values(reads, tmp_path, bad, message):
    result = run_cli_here(["bit", "find-overrep-seqs", "-i", str(reads[0]), "-o", str(tmp_path / "x")] + bad,
                          check=False)
    assert result.returncode != 0
    assert message in result.stderr


def test_find_overrep_min_perc(reads):
    # with --min-perc above the dimer's ~2% of reads, only the primers are found
    result = find_overrep([str(p) for p in reads], min_perc=5)
    assert set(found_counts(result)) == {canon(P1), canon(P2)}
    # and above P2's ~17%, only P1
    result = find_overrep([str(p) for p in reads], min_perc=30)
    assert set(found_counts(result)) == {canon(P1)}


def test_reported_as_most_often_seen(tmp_path):
    # P2 always forward in reads, though its reverse complement sorts first
    assert canon(P2) != P2
    rng = random.Random(3)
    fq = tmp_path / "fwd.fq"
    with open(fq, "w") as out:
        for i in range(3000):
            seq = (P2 + A1)[:50] if i % 3 == 0 else rand_seq(50, rng)
            out.write(f"@r{i}\n{seq}\n+\n{'I' * 50}\n")
    result = find_overrep([str(fq)])
    (i,) = result["order"]
    assert result["found"][i]["insert"] == P2
    assert result["tallies"]["reads"]["rc"][i] == 0
    # and turned around (with its reverse-complement counts) when seen the other way more
    rc_fq = tmp_path / "rc.fq"
    with open(fq) as f, open(rc_fq, "w") as out:
        for n, line in enumerate(f):
            out.write(revcomp(line.strip()) + "\n" if n % 4 == 1 else line)
    result = find_overrep([str(rc_fq)])
    (i,) = result["order"]
    assert result["found"][i]["insert"] == revcomp(P2)
    assert result["tallies"]["reads"]["rc"][i] == 0


def test_find_overrep_fasta_input(reads, tmp_path):
    fa = tmp_path / "r1.fa"
    with open(reads[0]) as f, open(fa, "w") as out:
        for i, line in enumerate(f):
            if i % 4 == 0:
                out.write(">" + line[1:])
            elif i % 4 == 1:
                out.write(line)
    result = find_overrep([str(fa)])
    assert found_counts(result) == {
        canon(P1): ((6418,), None),
        canon(P2): ((3457,), None),
        canon(DIMER): ((424,), None),
    }


### read input ###

def test_gzipped_input(reads, r1_result, tmp_path):
    import gzip
    import shutil
    gz = tmp_path / "r1.fq.gz"
    with open(reads[0], "rb") as f, gzip.open(gz, "wb") as out:
        shutil.copyfileobj(f, out)
    assert found_counts(find_overrep([str(gz)])) == found_counts(r1_result)


def test_bad_inputs(reads, tmp_path):
    not_reads = tmp_path / "not-reads.txt"
    not_reads.write_text("hello\n")
    with pytest.raises(ValueError, match="doesn't look like fasta or fastq"):
        find_overrep([str(not_reads)])
    cut_short = tmp_path / "short.fq"
    cut_short.write_text("@r1\nACGTACGTAC\n+\nIIII\n")
    with pytest.raises(ValueError, match="ends early"):
        find_overrep([str(cut_short)])
    # pairs out of step
    fewer = tmp_path / "fewer.fq"
    with open(reads[1]) as f:
        fewer.write_text("".join(f.readlines()[:400]))
    with pytest.raises(ValueError, match="same number of reads"):
        find_overrep([str(reads[0]), str(fewer)])


def test_adapter_sources():
    from bit.modules.find_overrep import _adapter_source
    result = dict(adapters=dict(BUILTIN_ADAPTERS, mine="ACGTACGTACGGTT", illumina_nextera="ACGTTT"))
    assert _adapter_source("illumina_truseq_r1", result) == "builtin"
    assert _adapter_source("mine", result) == "given"
    # one given under a built-in's name, but with its own sequence
    assert _adapter_source("illumina_nextera", result) == "given"


def test_probe_offsets():
    # the same as the compiled core's (rust/src/trim.rs)
    assert probe_offsets(33) == [0, 10, 20, 23]
    assert probe_offsets(19) == [0, 9]
    assert probe_offsets(20) == [0, 10]
    assert probe_offsets(8) == [0]
    assert probe_offsets(300) == [0, 10, 20, 30]


def test_adapter_cuts_starting_partway_into_an_adapter():
    # a found sequence that's the end of the R1 adapter and what follows it is all adapter
    seq = A1[13:] + "CAAGTCCAAATCTGGTATTCCG"
    assert adapter_cuts(seq, BUILTIN_ADAPTERS)[:2] == (0, 0)
    assert adapter_cuts(revcomp(seq), BUILTIN_ADAPTERS)[:2] == (len(seq), len(seq))
    # and an insert followed by the adapter keeps the insert
    assert adapter_cuts(P1 + A1[:25], BUILTIN_ADAPTERS)[:2] == (0, len(P1))


### given sequences to count ###

def test_load_seqs_to_count(tmp_path):
    fa = tmp_path / "seqs.fa"
    fa.write_text(">515F the forward one\nGTGYCAGCMG\nCCGCGGTAA\n>rna\nacguacgu\n")
    assert load_seqs_to_count(str(fa)) == {"515F": "GTGYCAGCMGCCGCGGTAA", "rna": "ACGTACGT"}
    for text, message in [(">a\nACGT\n>a\nACGT\n", "more than one named 'a'"),
                          (">a\n>b\nACGT\n", "named 'a' is empty"),
                          (">a\nACGT-X\n", "aren't bases or IUPAC codes: -X"),
                          ("\n", "No sequences")]:
        fa.write_text(text)
        with pytest.raises(ValueError, match=message):
            load_seqs_to_count(str(fa))


def test_expand_degenerate():
    assert expand_degenerate("ACGT") == ["ACGT"]
    assert sorted(expand_degenerate("AYN")) == sorted("A" + a + b for a in "CT" for b in "ACGT")
    assert len(expand_degenerate("GGACTACNVGGGTWTCTAAT")) == 4 * 3 * 2
    with pytest.raises(ValueError, match="more than 4,096"):
        expand_degenerate("N" * 7)


def test_matcher_groups():
    # variants given as one group count as one sequence, with the best placement
    m = Matcher([P1, P1[:5] + "T" + P1[6:], P2], 0.1, groups=[0, 0, 1])
    assert m.hits("CC" + P1 + "AA") == {0: (2, False, 0, len(P1))}
    assert m.hits(P2) == {1: (0, False, 0, len(P2))}


def test_seqs_to_count(reads):
    seqs = {"515F": "GTGYCAGCMGCCGCGGTAA", "806R": "GGACTACNVGGGTWTCTAAT", "p2": P2,
            "absent": "ACGTTGCAACGTTGCAACGT"}
    result = find_overrep([str(p) for p in reads], seqs_to_count=seqs)
    found = [result["found"][i] for i in result["order"]]
    # given ones first, in the order given, and as given; found ones that are the same primers
    # are left out for them, leaving the dimer
    assert [f["id"] for f in found] == ["515F", "806R", "p2", "absent", "overrep_1"]
    assert [f["insert"] for f in found[:4]] == list(seqs.values())
    assert canon(found[4]["insert"]) == canon(DIMER)
    pairs = result["pairs"]["pairs_with"]
    assert [pairs[i] for i in result["order"][1:4]] == [3477, 3477, 0]
    # P1 is a few bases longer than 515F, so a few reads with errors in it no longer hold it in
    # full, but every pair still does in one read or the other
    assert pairs[result["order"][0]] == 6418
    # the exact P2 counted just as when it's found
    p2 = result["order"][2]
    assert [t["reads_with"][p2] for t in result["tallies"].values()] == [3457, 3459]
    assert {g["id"] for g in found[4]["contains"]} == {"515F", "806R", "p2"}
    lines = summary_lines(result)
    assert lines[0].startswith("Overrepresented sequences found:") and lines[0].endswith(" 1")
    assert lines[1].startswith("Given sequences counted:") and lines[1].endswith(" 4")
    assert any("holding a found or given sequence:" in line for line in lines)


def test_seqs_to_count_outputs_and_cli(reads, tmp_path):
    fa = tmp_path / "seqs.fa"
    fa.write_text(f">p2\n{P2}\n>absent\nACGTTGCAACGTTGCAACGT\n")
    out = tmp_path / "cli"
    run_cli_here(["bit", "find-overrep-seqs", "-i", str(reads[0]), "-I", str(reads[1]), "-s", str(fa), "-o", str(out)])
    rows = [line.split("\t") for line in open(out / "overrep-seqs.tsv").read().splitlines()]
    header, rows = rows[0], rows[1:]
    assert header[-2:] == ["source", "reverse_complemented_seq"]
    assert all(r[-1] == revcomp(r[header.index("sequence")]) for r in rows)
    assert revcomp_iupac("GTGYCAGCMGCCGCGGTAA") == "TTACCGCGGCKGCTGRCAC"
    assert [(r[0], r[-2]) for r in rows] == [("p2", "given"), ("absent", "given"),
                                             ("overrep_1", "found"), ("overrep_2", "found")]
    assert rows[1][header.index("R1_reads")] == "0"
    assert rows[1][header.index("R1_pct_of_reads")] == "0.000"
    assert rows[1][header.index("R1_top_start")] == "NA"
    fasta = open(out / "overrep-seqs.fasta").read().split()
    assert fasta[:4] == [">p2", P2, ">absent", "ACGTTGCAACGTTGCAACGT"]
    # a bad file stops the run
    fa.write_text(">x\nACGTJ\n")
    result = run_cli_here(["bit", "find-overrep-seqs", "-i", str(reads[0]), "-s", str(fa),
                           "-o", str(tmp_path / "bad")], check=False)
    assert "aren't bases or IUPAC codes" in result.stdout + result.stderr


def test_low_complexity():
    assert low_complexity("A" * 20)
    assert low_complexity("CA" * 15)
    assert low_complexity("ACG" * 8)
    assert not low_complexity(P1)
    assert not low_complexity(P2)


def test_dominant_kmers_are_candidates_whatever_their_fold(reads, paired_result):
    # with a fold no k-mer could reach, only those in at least 1% of reads are picked: the two
    # primers and the dimer (~2% of reads), with the same counts as usual
    result = find_overrep([str(p) for p in reads], min_fold=1e12)
    assert found_counts(result) == found_counts(paired_result)


def test_progress_shown_when_verbose(reads, paired_result, capsys):
    result = find_overrep([str(p) for p in reads], verbose=True)
    out = capsys.readouterr().out
    for n in range(1, 5):
        assert f"pass {n} of 4" in out
    assert "100%" in out
    # and the same results as without
    assert found_counts(result) == found_counts(paired_result)


def test_pair_counts(paired_result):
    result = paired_result
    pairs, r1, r2 = result["pairs"], result["tallies"]["R1"], result["tallies"]["R2"]
    for i in result["order"]:
        # a pair counts for either_read if either read holds it, for both_reads if both do
        assert pairs["pairs_with"][i] == r1["reads_with"][i] + r2["reads_with"][i] - pairs["pairs_both"][i]
        assert pairs["pairs_both"][i] <= min(r1["reads_with"][i], r2["reads_with"][i])
    assert pairs["explained_both"] <= pairs["explained"]


def test_max_reads_for_discovery(reads, paired_result):
    # (the discovery passes' read cap is noted as the run is made)
    import bit.modules.find_overrep as fo
    seen = []
    orig = fo.native.count_kmers
    fo.native.count_kmers = lambda *a, **k: (seen.append(k.get("max_reads")), orig(*a, **k))[1]
    try:
        capped = find_overrep([str(p) for p in reads], max_reads_for_discovery=2_000)
    finally:
        fo.native.count_kmers = orig
    # finding from the first 2,000 reads of each file gives the same sequences, counted
    # across all reads, as finding from all of them
    assert found_counts(capped) == found_counts(paired_result)
    # the cap holds the discovery passes to that many reads per file
    assert seen == [2_000, 2_000]
    assert capped["tallies"]["R1"]["reads"] == 20_000   # counting still used all reads


def test_cli_help_menus():
    basic = run_cli_here(["bit", "find-overrep-seqs", "-h"]).stdout
    detailed = run_cli_here(["bit", "find-overrep-seqs", "-H"], check=False)
    assert detailed.returncode == 0
    detailed = detailed.stderr
    fine = ["--min-perc", "--min-fold", "--max-diff", "--kmer-size", "--max-len", "--adapters",
            "--no-builtin-adapter-trim", "--max-reads-for-discovery"]
    # fine-tuning parameters, and how it works, only in the detailed menu
    assert not any(f in basic for f in fine) and "HOW IT WORKS" not in basic
    assert all(f in detailed for f in fine) and "HOW IT WORKS" in detailed
    assert "Fine-tuning Parameters" in detailed


def test_cli_hidden_parameters_still_parse(reads, tmp_path):
    from bit.cli.find_overrep import build_parser
    args = build_parser().parse_args(["-i", "x", "-m", "5", "-k", "9", "--no-builtin-adapter-trim", "-M", "0"])
    assert (args.min_perc, args.kmer_size, args.no_builtin_adapter_trim, args.max_reads_for_discovery) == (5, 9, True, 0)
    # and logged with the rest of the command
    out = tmp_path / "cli-hidden"
    run_cli_here(["bit", "find-overrep-seqs", "-i", str(reads[0]), "-o", str(out), "-m", "5"])
    assert "--min-perc 5.0" in (out / "command-execution-info.txt").read_text()
