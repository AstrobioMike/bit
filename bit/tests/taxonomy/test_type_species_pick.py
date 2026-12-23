"""
`--derep-rank` on GTDB prefers a genome of the type species of a genus
(gtdb_type_species_of_genus == "t"), behind the same quality gate as the
RefSeq-reference preference, and copes with a table that lacks the column.
"""

import pyarrow as pa  # type: ignore
import pyarrow.parquet as pq  # type: ignore

from bit.modules.gtdb.build_gtdb_data_parquet import OUT_COLUMNS
from bit.modules.taxonomy.tax_ranks import RANKS
from bit.modules.taxonomy.tax_select import SOURCES
from bit.modules.taxonomy.tax_derep import derep, present_type_col, quality_key

GTDB = SOURCES["gtdb"]
NCBI = SOURCES["ncbi"]


def _row(acc, genus="G1", type_species="f", ref="na", comp="95", cont="1"):
    row = {"ncbi_genbank_assembly_accession": acc,
           "gtdb_type_species_of_genus": type_species,
           "ncbi_refseq_category": ref, "gtdb_representative": "t",
           "checkm2_completeness": comp, "checkm2_contamination": cont,
           "genome_size": "4000000", "contig_count": "10"}
    row.update(dict(zip(RANKS, ("Bacteria", "Bphy", "Bcls", "Bord", "Bfam", genus,
                                f"{genus} sp{acc[-3:]}"))))
    return row


def _best(rows):
    return min(rows, key=lambda r: quality_key(r, GTDB))[GTDB.acc_col]


def _write(tmp_path, rows, drop=()):
    keys = [k for k in rows[0] if k not in drop]
    path = tmp_path / "gtdb-data.parquet"
    pq.write_table(pa.table({k: pa.array([r[k] for r in rows], type=pa.string())
                             for k in keys}), str(path))
    return str(path)


def test_the_built_table_keeps_the_column():
    assert "gtdb_type_species_of_genus" in OUT_COLUMNS
    assert OUT_COLUMNS.index("domain") == OUT_COLUMNS.index("gtdb_type_species_of_genus") + 1


def test_only_gtdb_has_a_type_species_column():
    assert GTDB.type_col == "gtdb_type_species_of_genus"
    assert NCBI.type_col is None


def test_the_type_species_beats_a_more_complete_genome():
    rows = [_row("GCA_000000001.1", comp="100", cont="0"),
            _row("GCA_000000002.1", type_species="t", comp="92", cont="2")]
    assert _best(rows) == "GCA_000000002.1"


def test_the_type_species_beats_a_reference_genome():
    rows = [_row("GCA_000000001.1", ref="reference genome", comp="99", cont="0"),
            _row("GCA_000000002.1", type_species="t", comp="92", cont="2")]
    assert _best(rows) == "GCA_000000002.1"


def test_a_poor_quality_type_species_genome_loses_its_privilege():
    rows = [_row("GCA_000000001.1", comp="99"),
            _row("GCA_000000002.1", type_species="t", comp="60")]
    assert _best(rows) == "GCA_000000001.1"


def test_derep_picks_the_type_species_per_genus(tmp_path):
    rows = [_row("GCA_000000001.1", genus="G1", comp="100"),
            _row("GCA_000000002.1", genus="G1", type_species="t", comp="90"),
            _row("GCA_000000003.1", genus="G2", comp="88"),
            _row("GCA_000000004.1", genus="G2", comp="97")]
    path = _write(tmp_path, rows)
    assert present_type_col(path, GTDB) == "gtdb_type_species_of_genus"
    accs = derep(path, "gtdb", "family", "Bfam", "genus")[0]
    assert accs == ["GCA_000000002.1", "GCA_000000004.1"]


def test_derep_works_on_a_table_without_the_column(tmp_path):
    """Tables downloaded before the column was added don't have it"""
    rows = [_row("GCA_000000001.1", genus="G1", comp="100"),
            _row("GCA_000000002.1", genus="G1", type_species="t", comp="90")]
    path = _write(tmp_path, rows, drop=("gtdb_type_species_of_genus",))
    assert present_type_col(path, GTDB) is None
    accs = derep(path, "gtdb", "family", "Bfam", "genus")[0]
    assert accs == ["GCA_000000001.1"]
