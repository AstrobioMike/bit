import gzip
import random

import pytest # type: ignore

from bit._native import scan_foldbacks
from bit.modules.filter_foldbacks import filter_foldbacks, output_paths
from bit.tests.utils import run_cli, run_cli_here


_COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(_COMP)[::-1]


def rand_seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.fixture
def template():
    return rand_seq(3000, random.Random(7))


def pair_from(fragment, name):
    r1, r2 = fragment[:150], rc(fragment[-150:])
    return (f"{name}/1", r1, "I" * len(r1)), (f"{name}/2", r2, "I" * len(r2))


def write_fastq(path, recs):
    with open(path, "w") as f:
        for name, seq, qual in recs:
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def read_names(path):
    with gzip.open(path, "rt") as f:
        return [l[1:].strip() for i, l in enumerate(f) if i % 4 == 0]


def calls(scan, min_shared=16):
    """ (fold in a read, fold between the mates), as filter-foldbacks decides them """
    return scan[2] > 0 or scan[5] > 0, scan[6] >= min_shared


def read_seqs(path):
    with gzip.open(path, "rt") as f:
        return [l.strip() for i, l in enumerate(f) if i % 4 == 1]


def test_normal_pair_has_no_fold(template):
    r1, r2 = pair_from(template[100:500], "n")
    scan = scan_foldbacks([r1[1]], [r2[1]], 17, 20)[0]
    assert calls(scan) == (False, False)


def test_short_insert_overlap_is_not_a_fold(template):
    # mates overlapping each other (a 200 bp fragment) share sequence only reverse complemented
    r1, r2 = pair_from(template[100:300], "s")
    scan = scan_foldbacks([r1[1]], [r2[1]], 17, 20)[0]
    assert scan[6] == 0 and scan[7] > 20
    assert calls(scan) == (False, False)


def test_fold_between_mates(template):
    # 300 bp of the template, then back over 250 bp of it on the other strand
    frag = template[1000:1300] + rc(template[1050:1300])
    r1, r2 = pair_from(frag, "b")
    scan = scan_foldbacks([r1[1]], [r2[1]], 17, 20)[0]
    in_read, between = calls(scan)
    assert between and not in_read


def test_fold_in_read_cut_to_longer_arm(template):
    # read 1 runs 110 bp into the template then turns back 30 bp short of where it turned
    frag = template[500:610] + rc(template[530:580]) + template[2000:2300]
    r1, r2 = pair_from(frag, "r")
    s1, e1, f1, *_ = scan_foldbacks([r1[1]], [r2[1]], 17, 20)[0]
    assert f1 == 1 and s1 == 0 and 75 <= e1 <= 85     # the first arm, to where its pairing ends


def test_single_end_input(template):
    reads = [template[100:250], template[500:610] + rc(template[530:570])]
    out = scan_foldbacks(reads, None, 17, 20)
    assert out[0][2] == 0 and out[1][2] == 1
    assert all(row[3:] == (0, 0, 0, 0, 0) for row in out)


def test_mismatched_batches_rejected():
    with pytest.raises(ValueError):
        scan_foldbacks(["ACGT" * 40], ["ACGT" * 40, "ACGT" * 40], 17, 20)


def test_filter_foldbacks_writes_pairs_and_singles(tmp_path, template):
    pairs = [pair_from(template[i:i + 400], f"n{i}") for i in range(0, 2400, 300)]
    pairs.append(pair_from(template[1000:1300] + rc(template[1050:1300]), "fold"))
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    write_fastq(r1, [p[0] for p in pairs])
    write_fastq(r2, [p[1] for p in pairs])
    out = tmp_path / "out"
    out.mkdir()
    counts, paths = filter_foldbacks(str(r1), str(r2), str(out), show_progress=False)
    assert counts.reads_or_pairs_in == len(pairs)
    assert counts.foldback_pairs == 1 and counts.pairs_out == len(pairs) - 1
    assert "fold/1" not in read_names(paths["r1"]) and len(read_names(paths["r1"])) == len(pairs) - 1
    assert read_names(paths["singles"]) == ["fold/1", "fold/2"]
    assert open(paths["summary"]).readline() == "measure\tvalue\n"


def test_filter_foldbacks_single_end_cuts_reads(tmp_path, template):
    folded = template[500:610] + rc(template[530:570])
    write_fastq(tmp_path / "r.fq", [("a", template[:150], "I" * 150), ("b", folded, "I" * len(folded))])
    out = tmp_path / "out"
    out.mkdir()
    counts, paths = filter_foldbacks(str(tmp_path / "r.fq"), None, str(out), show_progress=False)
    seqs = read_seqs(paths["reads"])
    assert counts.reads_cut == 1 and seqs[0] == template[:150]
    assert 70 <= len(seqs[1]) <= 85 and folded.startswith(seqs[1])


def test_output_paths_prefix():
    p = output_paths("d", "s1-", paired=True, fastq=False)
    assert p["r1"].endswith("d/s1-filtered_R1.fasta.gz") and p["singles"].endswith("s1-foldback-mates.fasta.gz")


def test_output_prefix_gets_a_dash_unless_it_ends_in_one():
    assert output_paths("d", "s1")["summary"].endswith("d/s1-summary.tsv")
    assert output_paths("d", "s1_")["summary"].endswith("d/s1_summary.tsv")
    assert output_paths("d", "")["summary"].endswith("d/summary.tsv")


def test_cli_prefixes_share_an_output_dir(tmp_path, template):
    pairs = [pair_from(template[i:i + 400], f"n{i}") for i in range(0, 2400, 300)]
    write_fastq(tmp_path / "r1.fq", [p[0] for p in pairs])
    write_fastq(tmp_path / "r2.fq", [p[1] for p in pairs])
    out = tmp_path / "out"
    cmd = ["bit", "filter-foldbacks", "-i", str(tmp_path / "r1.fq"), "-I", str(tmp_path / "r2.fq"),
           "-o", str(out), "-t", "1"]
    run_cli_here(cmd + ["-O", "s1"])
    run_cli_here(cmd + ["-O", "s2"])
    names = sorted(p.name for p in out.iterdir())
    assert "s1-filtered_R1.fastq.gz" in names and "s2-filtered_R1.fastq.gz" in names
    # the same prefix again is refused; with -F only its own files are replaced
    again = run_cli_here(cmd + ["-O", "s1"], check=False)
    assert again.returncode != 0
    assert "already exist" in again.stdout
    (out / "s1-summary.tsv").write_text("old")
    run_cli_here(cmd + ["-O", "s1", "-F"])
    assert (out / "s1-summary.tsv").read_text() != "old"
    assert sorted(p.name for p in out.iterdir()) == names


def test_cli_force_overwrite_keeps_files_it_didnt_write(tmp_path, template):
    pairs = [pair_from(template[i:i + 400], f"n{i}") for i in range(0, 2400, 300)]
    write_fastq(tmp_path / "r1.fq", [p[0] for p in pairs])
    write_fastq(tmp_path / "r2.fq", [p[1] for p in pairs])
    out = tmp_path / "out"
    cmd = ["bit", "filter-foldbacks", "-i", str(tmp_path / "r1.fq"), "-I", str(tmp_path / "r2.fq"),
           "-o", str(out), "-t", "1"]
    run_cli_here(cmd)
    names = sorted(p.name for p in out.iterdir())
    (out / "my-notes.txt").write_text("mine")
    (out / "summary.tsv").write_text("old")
    (out / "filtered.fastq.gz").write_text("from an earlier single-end run")

    # without a prefix an existing output dir needs -F, which replaces this program's files only
    assert run_cli_here(cmd, check=False).returncode != 0
    assert (out / "summary.tsv").read_text() == "old"
    run_cli_here(cmd + ["-F"])
    assert sorted(p.name for p in out.iterdir()) == sorted(names + ["my-notes.txt"])
    assert (out / "my-notes.txt").read_text() == "mine"
    assert (out / "summary.tsv").read_text() != "old"

    # input reads kept beside the outputs stay too
    (out / "r1.fq").write_text((tmp_path / "r1.fq").read_text())
    run_cli_here(["bit", "filter-foldbacks", "-i", str(out / "r1.fq"), "-o", str(out), "-F", "-t", "1"])
    assert (out / "r1.fq").read_text() == (tmp_path / "r1.fq").read_text() and (out / "my-notes.txt").exists()

    # with a prefix, its own files may be replaced in the current directory
    (tmp_path / "work").mkdir()
    write_fastq(tmp_path / "work" / "r.fq", [p[0] for p in pairs])
    prefixed = ["bit", "filter-foldbacks", "-i", "r.fq", "-o", ".", "-O", "s1", "-t", "1"]
    run_cli_here(prefixed, cwd=tmp_path / "work")
    run_cli_here(prefixed + ["-F"], cwd=tmp_path / "work")
    assert (tmp_path / "work" / "r.fq").exists() and (tmp_path / "work" / "s1-summary.tsv").exists()


def test_output_spans_many_chunks_in_input_order(tmp_path, template):
    # more pairs than one chunk of the compiled core: the gzip members join up in input order
    rng = random.Random(3)
    pairs = []
    for i in range(1700):
        start = rng.randrange(0, 2500)
        pairs.append(pair_from(template[start:start + 400], f"p{i}"))
    write_fastq(tmp_path / "r1.fq", [p[0] for p in pairs])
    write_fastq(tmp_path / "r2.fq", [p[1] for p in pairs])
    (tmp_path / "o").mkdir()
    counts, paths = filter_foldbacks(str(tmp_path / "r1.fq"), str(tmp_path / "r2.fq"),
                                     str(tmp_path / "o"), show_progress=False)
    assert counts.pairs_out == 1700
    assert read_names(paths["r1"]) == [p[0][0] for p in pairs]
    assert read_names(paths["r2"]) == [p[1][0] for p in pairs]


def test_mismatched_mates_stop_the_run(tmp_path, template):
    pairs = [pair_from(template[i:i + 400], f"n{i}") for i in range(0, 2400, 300)]
    write_fastq(tmp_path / "r1.fq", [p[0] for p in pairs])
    write_fastq(tmp_path / "r2.fq", [p[1] for p in pairs[::-1]])
    result = run_cli_here(["bit", "filter-foldbacks", "-i", str(tmp_path / "r1.fq"), "-I", str(tmp_path / "r2.fq"),
                           "-o", str(tmp_path / "o"), "-t", "1"], check=False)
    assert result.returncode != 0
    assert "Read names don't match" in result.stdout


def test_cli(tmp_path, template):
    pairs = [pair_from(template[i:i + 400], f"n{i}") for i in range(0, 2400, 300)]
    write_fastq(tmp_path / "r1.fq", [p[0] for p in pairs])
    write_fastq(tmp_path / "r2.fq", [p[1] for p in pairs])
    out = tmp_path / "cli"
    result = run_cli(["bit", "filter-foldbacks", "-i", str(tmp_path / "r1.fq"),
                      "-I", str(tmp_path / "r2.fq"), "-o", str(out), "-t", "1"])
    assert "pairs scanned" in result.stdout
    # no fold-back pairs: no mates file, and no line pointing to one
    assert "Mates of fold-back pairs" not in result.stdout
    assert sorted(p.name for p in out.iterdir()) == ["command-execution-info.txt",
                                                     "filtered_R1.fastq.gz", "filtered_R2.fastq.gz",
                                                     "summary.tsv"]


def test_no_foldback_mates_file_without_foldbacks(tmp_path, template):
    pairs = [pair_from(template[i:i + 400], f"n{i}") for i in range(0, 2400, 300)]
    write_fastq(tmp_path / "r1.fq", [p[0] for p in pairs])
    write_fastq(tmp_path / "r2.fq", [p[1] for p in pairs])
    out = tmp_path / "out"
    out.mkdir()
    counts, paths = filter_foldbacks(str(tmp_path / "r1.fq"), str(tmp_path / "r2.fq"), str(out),
                                     show_progress=False)
    assert counts.foldback_pairs == 0 and paths["singles"] is None
    assert not (out / "foldback-mates.fastq.gz").exists()


# long reads (--hifi)

@pytest.fixture
def long_template():
    return rand_seq(20000, random.Random(11))


def test_trim_long_folds_cuts_to_longer_arm(long_template):
    from bit._native import trim_long_folds
    t = long_template
    # 3 kb out to 3,000, back from 2,800 (200 bp gap between the arms) to 1,500
    folded = t[:3000] + rc(t[1500:2800])
    plain = t[5000:17000]
    (s1, e1, f1, _, m1), (s2, e2, f2, _, m2) = trim_long_folds([folded, plain])
    assert (s1, f1) == (0, 1) and 2750 <= e1 <= 2800 and 150 <= m1 <= 250
    assert (s2, e2, f2, m2) == (0, len(plain), 0, -1)


def test_trim_long_folds_leaves_inverted_repeat_in_long_flanks(long_template):
    from bit._native import trim_long_folds
    t = long_template
    # a genomic inverted repeat: 300 bp arm, 150 bp spacer, the arm reverse complemented, in 3 kb flanks
    read = t[:3450] + rc(t[3000:3300]) + t[6000:9000]
    assert trim_long_folds([read])[0][2] == 0


def test_filter_foldbacks_hifi(tmp_path, long_template):
    t = long_template
    folded = t[:3000] + rc(t[1500:2800])
    short_left = t[10000:10120] + rc(t[9000:10080])   # longer arm on the right, kept
    recs = [("plain", t[4000:9000]), ("fold", folded), ("right", short_left)]
    write_fastq(tmp_path / "hifi.fq", [(n, s, "I" * len(s)) for n, s in recs])
    out = tmp_path / "out"
    out.mkdir()
    counts, paths = filter_foldbacks(str(tmp_path / "hifi.fq"), None, str(out), show_progress=False,
                                     hifi=True)
    seqs = dict(zip(read_names(paths["reads"]), read_seqs(paths["reads"])))
    assert counts.reads_or_pairs_in == 3 and counts.reads_cut == 2
    assert seqs["plain"] == t[4000:9000]
    assert folded.startswith(seqs["fold"]) and 2750 <= len(seqs["fold"]) <= 2800
    assert short_left.endswith(seqs["right"]) and 1000 <= len(seqs["right"]) <= 1080
    summary = dict(l.rstrip("\n").split("\t") for l in open(paths["summary"]))
    assert summary["folds_cut"] == "2" and "gap_between_arms_median" in summary


def test_filter_foldbacks_hifi_leaves_genomic_inverted_repeats_whole(tmp_path):
    # a genome with an inverted repeat (1,500 bp arms, 300 between them): reads crossing it fold there with both
    # flanks past the arms, and are left whole. Fold-backs are cut, even several turning at one place (their shorter
    # arm runs to the read's end), as are one whose longer arm holds the inverted repeat (at its own fold) and reads
    # that turned twice at one place (a stretch, its reverse complement, the stretch again: past both arms too)
    g = rand_seq(40000, random.Random(12))
    arm = g[10000:11500]
    g = g[:11800] + rc(arm) + g[13300:]
    crossing = [g[9000 + 60 * i:15000 + 60 * i] for i in range(6)]
    folded = [g[26000 - 50 * i:30000] + rc(g[27600 - 40 * i:29700]) for i in range(6)]
    held = g[9000:16000] + rc(g[14500:15800])
    twice = [g[19000 - 40 * i:22000] + rc(g[20500:21800]) + g[20700:21700 + 30 * i] for i in range(4)]
    recs = ([(f"c{i}", r) for i, r in enumerate(crossing)] + [(f"f{i}", r) for i, r in enumerate(folded)]
            + [("h", held)] + [(f"t{i}", r) for i, r in enumerate(twice)])
    write_fastq(tmp_path / "hifi.fq", [(n, s, "I" * len(s)) for n, s in recs])
    out = tmp_path / "out"
    out.mkdir()
    counts, paths = filter_foldbacks(str(tmp_path / "hifi.fq"), None, str(out), show_progress=False,
                                     hifi=True)
    seqs = dict(zip(read_names(paths["reads"]), read_seqs(paths["reads"])))
    assert all(seqs[f"c{i}"] == crossing[i] for i in range(6))
    assert all(len(seqs[f"f{i}"]) < len(folded[i]) for i in range(6))
    assert 6400 <= len(seqs["h"]) <= 6900 and held.startswith(seqs["h"])
    assert all(len(seqs[f"t{i}"]) < len(twice[i]) for i in range(4))
    assert counts.reads_cut == 11 and counts.reads_with_genomic_fold_left_whole == 7
    summary = dict(l.rstrip("\n").split("\t") for l in open(paths["summary"]))
    assert summary["reads_with_genomic_fold_left_whole"] == "7"


def test_filter_foldbacks_hifi_drops_short_pieces(tmp_path, long_template):
    t = long_template
    # the kept arm (~950 bp) is under min_length, so the read goes
    folded = t[:1000] + rc(t[700:950])
    write_fastq(tmp_path / "hifi.fq", [("fold", folded, "I" * len(folded))])
    out = tmp_path / "out"
    out.mkdir()
    counts, paths = filter_foldbacks(str(tmp_path / "hifi.fq"), None, str(out), show_progress=False,
                                     hifi=True, min_length=2000)
    assert counts.reads_dropped_short == 1 and counts.reads_out == 0


def test_filter_foldbacks_hifi_refuses_pairs(tmp_path):
    with pytest.raises(ValueError):
        filter_foldbacks("r1.fq", "r2.fq", str(tmp_path), show_progress=False, hifi=True)


def test_cli_hifi(tmp_path, long_template):
    t = long_template
    folded = t[:3000] + rc(t[1500:2800])
    write_fastq(tmp_path / "hifi.fq", [("fold", folded, "I" * len(folded))])
    out = tmp_path / "cli"
    result = run_cli_here(["bit", "filter-foldbacks", "--hifi", "-i", str(tmp_path / "hifi.fq"),
                           "-o", str(out), "-t", "1"])
    assert "reads cut at a fold" in result.stdout and "gap between the arms" in result.stdout
    assert sorted(p.name for p in out.iterdir()) == ["command-execution-info.txt",
                                                     "filtered.fastq.gz", "summary.tsv"]


def test_cli_rejects_bad_kmer_size(tmp_path, template):
    write_fastq(tmp_path / "r.fq", [("a", template[:150], "I" * 150)])
    result = run_cli_here(["bit", "filter-foldbacks", "-i", str(tmp_path / "r.fq"), "-o",
                           str(tmp_path / "o"), "-k", "4"], check=False)
    assert result.returncode != 0 and "kmer-size" in result.stderr


def test_short_read_defaults():
    from bit.modules.filter_foldbacks import KMER_SIZE, MIN_SHARED
    # 16 shared 13-mers: a 28 bp stretch (see the module's notes)
    assert (KMER_SIZE, MIN_SHARED) == (13, 16)


def test_cli_detailed_help_shows_fine_tuning():
    plain = run_cli_here(["bit", "filter-foldbacks", "-h"], check=False)
    detailed = run_cli_here(["bit", "filter-foldbacks", "-H"], check=False)
    out_plain = plain.stdout + plain.stderr
    out_detailed = detailed.stdout + detailed.stderr
    assert "--kmer-size" not in out_plain and "HOW IT WORKS" not in out_plain
    assert "--kmer-size" in out_detailed and "HOW IT WORKS" in out_detailed


def lesser_strand(s):
    return min(s, rc(s))


def folded_reads(n, errors, rng):
    """
    Synthetic folded long reads: a stretch, an unpaired middle (sometimes none), and back along the stretch reverse
    complemented, often with arms of about the same length (where the ties are), each with a few errors
    (substitutions, insertions and deletions) at random places
    """
    reads = []
    for _ in range(n):
        t = rand_seq(8000, rng)
        arm = rng.randint(400, 3000)
        middle = rng.choice([0, 0, rng.randint(1, 400)])
        other = arm if rng.random() < 0.5 else rng.randint(400, 3000)
        read = t[:arm + middle] + rc(t[max(0, arm - other):arm])
        read = list(read)
        for _ in range(rng.randint(*errors)):
            at = rng.randrange(len(read))
            kind = rng.random()
            if kind < 0.5:
                read[at] = rng.choice("ACGT")
            elif kind < 0.75:
                read.insert(at, rng.choice("ACGT"))
            else:
                del read[at]
        reads.append("".join(read))
    return reads


@pytest.mark.parametrize("errors, seed", [((0, 5), 21), ((2, 7), 22)])
def test_trim_long_folds_keeps_the_same_piece_on_either_strand(errors, seed):
    # every tie (windows as full, the median fold, the shorter side, arms as long) is broken the same way on either
    # strand, as in shifia, so a read and its reverse complement keep the same sequence
    from bit._native import trim_long_folds
    reads = folded_reads(3000, errors, random.Random(seed))
    given = trim_long_folds(reads)
    flipped = trim_long_folds([rc(r) for r in reads])
    differ = [i for i, (r, a, b) in enumerate(zip(reads, given, flipped))
              if lesser_strand(r[a[0]:a[1]]) != lesser_strand(rc(r)[b[0]:b[1]])]
    assert sum(a[2] > 0 for a in given) > 2500     # (most were cut)
    assert differ == []


def test_trim_long_folds_equal_arms_keep_the_same_one_on_either_strand(long_template):
    # arms as long: the one whose sequence, on its lesser strand, is the lesser, whichever strand the read is on
    # (the arms are cut back to their paired stretches, so what is kept is within the arm)
    from bit._native import trim_long_folds
    t = long_template
    left, middle = t[:2000], t[2000:2200]
    right = rc(left[:1000] + ("A" if left[1000] != "A" else "C") + left[1001:])    # as long, one base different
    read = left + middle + right
    kept = []
    for r in (read, rc(read)):
        s, e, f, _, _ = trim_long_folds([r])[0]
        assert f == 1
        kept.append(lesser_strand(r[s:e]))
    assert kept[0] == kept[1]
    lesser_arm = left if lesser_strand(left) < lesser_strand(right) else right
    assert kept[0] in lesser_arm or kept[0] in rc(lesser_arm)
