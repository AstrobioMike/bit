from bit.modules.workflows import Param, RUN_GROUP
from bit.modules.ref_dbs import REF_DBS_DIR_HELP
from bit.smk.workflows.classify_seqs.params import labelling_params

DESCRIPTION = """
    This workflow recovers metagenome-assembled genomes (MAGs) from input reads (or bams) and assemblies:
    each sample's reads are mapped to its assembly, or every sample's to one co-assembly (or input bams are used if given);
    the assemblies are binned (metabat2); the bins have their quality estimated (checkm2) and taxonomy assigned (GTDB-Tk);
    those passing the cutoffs graduate to MAGs after all their hard work.
    With --derep-and-map-too, the MAGs of all assemblies are also dereplicated (dRep), and each
    sample's reads mapped to them for tables of each MAG's detection, proportion of the reads, and
    coverage per sample. Mappings made already can be given as BAM files in place of the first
    mapping (-b). If reads aren't also given, there are no MAG-by-sample tables. The reference
    databases are set up the first time they are needed.
    """

EXAMPLE = "bit run-wf magrec -r reads-dir/ -a assemblies-dir/"

OUTPUTS_NOTE = "The MAGs and their tables are in the 'MAGs/' subdirectory, the bins in 'bins/'."
DB_SETUP_SETTINGS = ()


def conda_envs_needed():
    """ the conda environments (their files under envs/) a run uses on this system, all set up by bit itself
    (--setup-envs-only): bit-classify-seqs too where GTDB-Tk doesn't run, for the MAGs' taxonomy """
    from bit.modules.ref_dbs import GTDBTK_RUNS_HERE
    return ["magrec.yaml"] + ([] if GTDBTK_RUNS_HERE else ["classify-seqs.yaml"])


def ref_dbs_needed(settings):
    """ the reference databases (bit.modules.ref_dbs) a run uses """
    return binning_ref_dbs()


def binning_ref_dbs():
    """ those of binning and MAG recovery (rules/magrec.smk): checkm2, and GTDB-Tk or (where it doesn't run) bit-tax-db """
    from bit.modules.ref_dbs import GTDBTK_RUNS_HERE
    return ["checkm2-db", "gtdbtk-db" if GTDBTK_RUNS_HERE else "tax-db"]



def runs_gtdbtk(settings):
    """ whether a run with these settings would use GTDB-Tk (where it runs) """
    return True

# files under bit/smk/ that this workflow uses
SHARED_FILES = (
    "rules/common.smk",
    "rules/reads.smk",
    "rules/ref-dbs.smk",
    "rules/mapping.smk",
    "rules/magrec.smk",
    "rules/genome-quality.smk",
    "rules/genome-tax.smk",
    "scripts/drep-clusters.py",
    "envs/classify-seqs.yaml",
    "envs/magrec.yaml",
    "envs/magrec-osx.yaml",
)


def binning_params(group, run_group, tax_group):
    """ the settings of binning and MAG recovery (rules/magrec.smk), also used by the metagenomics workflow """

    return [
        Param("min_completion", 90, type=float, group=group, metavar="<NUM>",
              help="Minimum estimated percent completion (checkm2) for a bin to be considered a MAG"),
        Param("max_redundancy", 10, type=float, group=group, metavar="<NUM>",
              help="Maximum estimated percent redundancy (checkm2) for a bin to be considered a MAG"),
        Param("binning_min_read_pid", None, type=float, group=group, metavar="<NUM>",
              help="Minimum percent identity of a mapped read for it to count in the coverages that binning uses "
                   "(default: 97, or 90 with --long-reads ont)"),
        Param("taxonomy_on_MAGs_only", False, kind="flag", group=group,
              help="Assign taxonomy (GTDB-Tk, or bit-tax-db on macOS) to the MAGs only, rather than to every bin (each bin's is listed next to its "
                   "quality estimates in the bins overview, so a bin that isn't a MAG can still be seen to come through as "
                   "something); GTDB-Tk takes longest on the low-quality bins"),
        Param("derep_ani", 95, type=float, group=group, metavar="<NUM>",
              help="Percent average nucleotide identity at which the MAGs of all samples are dereplicated at (dRep)"),
        Param("gtdbtk_cpus", 8, type=int, group=run_group, metavar="<INT>",
              help="Number of cpus for GTDB-Tk"),
        Param("gtdbtk_scratch_dir", "", group=run_group, metavar="<DIR>",
              help="Directory GTDB-Tk's pplacer step can use for scratch space instead of memory (slower, but needs far less memory; not used by default; if setting, you can lower --gtdbtk-mem to probably like 20000)"),

        Param("mapping_mem", 25000, type=int, group=run_group, metavar="<INT>", help="Read-mapping memory in MB"),
        Param("checkm2_mem", 16000, type=int, group=run_group, metavar="<INT>", help="checkm2 memory in MB"),
        Param("gtdbtk_mem", 175000, type=int, group=run_group, metavar="<INT>", help="GTDB-Tk memory in MB"),
    ] + ([] if tax_group is None else labelling_params(tax_group, run_group, "only used when GTDB-Tk isn't available", genomes_only=True))


REQ = "Required Parameters (-r and/or -b can be provided)"
GEN = "General Parameters"
MAG = "Binning and MAG Parameters"
TAX = "Taxonomic-assignment Parameters"

PARAMS = [
    Param("assemblies", None, required=True, kind="path", group=REQ, main=True, short="-a", metavar="<PATH>",
          help="Either a directory holding one assembly per sample, named <sample ID><extension> (see -x), each to be binned "
               "with its sample's reads, or a single co-assembly fasta to be binned with the reads of all the samples"),
    Param("reads_dir", None, kind="dir", group=REQ, main=True, short="-r",
          help="Directory holding the gzipped fastq files the assemblies were made from, already quality-filtered (not "
               "normalized) (-r and/or -b is required)"),
    Param("bams_dir", None, kind="dir", group=REQ, main=True, short="-b",
          help="Directory holding one BAM file per sample, <sample ID>.bam, of its reads mapped to its assembly (or to "
               "the co-assembly) (-r and/or -b is required)"),

    Param("assembly_extension", ".fasta", group=GEN, main=True, short="-x", metavar="<STR>",
          help="Extension of the per-sample assemblies in the -a directory, including the period (e.g., '.fasta', "
               "'-assembly.fasta', '.fa')"),
    Param("ref_dbs_dir", None, kind="path", group=GEN, main=True, short="-d", metavar="<DIR>", help=REF_DBS_DIR_HELP),
    Param("sample_ids_file", None, kind="file", group=GEN, main=True, short="-s",
          help="Single-column file with the sample IDs to process if not wanting all of those in the reads directory "
               "(or, without reads, all of those with a BAM file) "),
    Param("single_end", False, kind="flag", group=GEN, main=True,
          help="Pass this flag if the reads are single-end rather than paired-end"),
    Param("long_reads", None, group=GEN, main=True, choices=("hifi", "ont"), metavar="{hifi,ont}",
          help="Set this if the reads are long reads (PacBio HiFi or Oxford Nanopore); they are taken as single-end"),

    Param("derep_and_map_too", False, kind="flag", group=GEN, main=True,
          help="Also dereplicate the MAGs of all assemblies (dRep) and map each sample's reads to them "
               "for tables of each MAG's detection, proportion of the reads, and coverage per sample (the mapping needs the "
               "reads to have been provided, -r; without them only the dereplication is done)"),

    Param("threads", 8, type=int, group=GEN, main=True, short="-t", metavar="<INT>",
          help="Number of threads per job for the steps that use multiple (may be multiplied by --jobs)"),
    Param("output_prefix", "", group=GEN, metavar="<STR>",
          help="Prefix added to the names of the output tables"),

    *binning_params(MAG, RUN_GROUP, TAX),
]
