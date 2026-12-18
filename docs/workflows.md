# Workflows
The larger [snakemake](https://snakemake.github.io/) workflows that come with _bit_ are run with `bit run-wf` (metagenomics, magrec, amplicon). Unless noted, what's described here holds for all of them. There is nothing to download or edit first anymore, as the settings are all given on the command line (unless you want to download the full workflow for records/customization, you can do so by adding `--get-workflow`).

* [**Running a workflow**](#running-a-workflow)
  * [Settings and help menus](#settings-and-help-menus)
  * [Config files](#config-files)
  * [Jobs, threads, and extra snakemake options](#jobs-threads-and-extra-snakemake-options)
  * [Memory](#memory)
  * [Saving a copy of a workflow to modify](#saving-a-copy-of-a-workflow-to-modify)
  * [Reference databases](#reference-databases)
* [**metagenomics**](#metagenomics)
* [**magrec**](#magrec)
* [**amplicon**](#amplicon)
* [**Version info**](#version-info)

---

## Running a workflow
_bit_ should be installed via conda as described on the [Installation](installation.md) page.

Examples usage:
```bash
bit run-wf metagenomics -r reads-dir/
bit run-wf magrec -r reads-dir/ -a assemblies-dir/
bit run-wf amplicon -r reads-dir/ --target-region 16S
```

The reference databases these use are kept in one directory, set once with `bit data locations set` (see [Reference databases](#reference-databases)).

Everything a run writes goes in its output directory (`-o`, by default `<workflow>-outputs/`). Along with the results, that holds a `run-info/` subdirectory with:

- `config.yaml` – every setting the run used
- `command-execution-info.txt` – the command as it was entered
- `logs/` – the log files of the steps run
- `benchmarks/` – time and memory used by each step

Running the same command again picks up where a stopped run left off (add `--rerun-incomplete` if it was interrupted mid-step). `--dry-run` shows what would be run without running anything.

The programs each workflow uses are installed as conda environments the first time they are needed (inside the _bit_ environment by default), and re-used afterwards.

### Settings and help menus
- The base help menue shows the settings most runs need (seen with e.g., `bit run-wf metagenomics` or `bit run-wf metagenomics -h`)
- Adding `-H` shows every setting the workflow has available

### Config files
Settings can also be given in a yaml file with `-c`, e.g., the `run-info/config.yaml` written by a previous run. Anything given on the command-line takes precedence over the file, and the file over the defaults, e.g.:

```bash
bit run-wf metagenomics -c previous-run/config.yaml -o new-run/ --skip-binning
```

### Jobs, threads, and extra snakemake options
`-j` sets how many jobs may run at once, and each workflow's `-t` sets the threads per job, so up to `-j` x `-t` cores are used. With `bit run-wf`, anything after a `--` is passed to snakemake as-is, e.g.:

```bash
bit run-wf metagenomics -r reads-dir/ -j 4 -t 8 -- --keep-going
```

To submit jobs to a scheduler such as slurm, install snakemake's [executor plugin](https://snakemake.github.io/snakemake-plugin-catalog/) for it in the _bit_ environment and pass its options the same way you would to snakemake, placed at the end of the command following `--` (e.g., `-- --executor slurm`). The memory requests listed in each workflow's `-H` menu are what get passed along for each job.

### Memory
On one machine, jobs are only started while the memory they need (the settings under "Memory" in the `-H` menu) fits in the machine's memory together, so steps that need a lot, such as GTDB-Tk, wait for room rather than all starting at once. `--memory <GB>` sets the amount you want to be the max instead of the machine's actual max. If a step of the run needs more than that total, the run stops before anything starts and says which step. (Through a cluster executor or profile, none of this applies: each job's memory setting is its request to the scheduler.)

GTDB-Tk (used in the metagenomics and magrec workflows, and in [`bit characterize-genomes`](programs.md#bit-characterize-genomes)) can need over 150 GB of memory and only runs on Linux (due to a pplacer dependency). On a Mac, the bins, MAGs and genomes get their taxonomy from `bit classify-seqs` instead, so the tax db is set up there in place of GTDB-Tk's reference. `bit classify-seqs` can also do eukaryotes (which generally in only at play when running `bit characterize-genomes`), but otherwise GTDB-Tk is much better for bacteria and archaea and is always used when possible.

### Saving a copy of a workflow to modify
`--get-workflow <DIR>` writes a complete, standalone copy of a workflow (its Snakefile, rule files, conda environment files, scripts, and a `config.yaml` holding the settings given) and stops there. The directory has to be new or empty. The copy can be edited freely, and run either way:

```bash
bit run-wf metagenomics -r reads-dir/ --get-workflow my-metagenomics-wf/

bit run-wf metagenomics --workflow-dir my-metagenomics-wf/ -o outputs/
# or, from within my-metagenomics-wf/
snakemake --software-deployment-method conda --conda-prefix ${CONDA_PREFIX}/envs --cores 16 -p
```

### Reference databases
The reference databases are all kept in one directory, each in its own subdirectory (named for its version) with a `DB-INFO.txt` noting where it came from and when. Set the directory once with `bit data locations set` (it's stored in the `BIT_REF_DBS_DIR` variable of the conda environment; the databases can take a few hundred GB together, so pick somewhere with room), or give the database location for a run with `-d/--ref-dbs-dir`.

Before a run starts, any database it needs that isn't there yet is downloaded and set up. They can also be set up on their own with [`bit data get`](programs.md#bit-data-get):

| database | `bit data get ...` | used by | download |
|---|---|---|---|
| bit-tax-db (taxonomy) | `tax-db` | classify-seqs, metagenomics, characterize-genomes `--euk`; on a Mac also the MAG and genome taxonomy | ~97 GB (~160 GB unpacked) |
| CheckM2 | `checkm2-db` | metagenomics (binning), magrec, characterize-genomes | ~1.7 GB |
| GTDB-Tk | `gtdbtk-db` | metagenomics (binning), magrec, characterize-genomes (Linux only) | ~61 GB |
| KOFamScan | `kofamscan-db` | metagenomics | ~1.6 GB |
| EukCC | `eukcc-db` | characterize-genomes `--euk` | ~6.3 GB |
| DECIPHER training sets | `amplicon-refs` | amplicon | ~575 MB |

To set up just what a run would use without running anything else, add `--setup-dbs-only`, e.g.:

```bash
bit run-wf metagenomics --setup-dbs-only
bit characterize-genomes --euk --setup-dbs-only
```

---

## Metagenomics

<p align="center">
<a href="../images/bit-metagenomics-overview.pdf"><img src="../images/bit-metagenomics-overview.png" alt="Overview of the bit metagenomics workflow"></a>
</p>
*I needs to update this figure, the changes are:

- gene and contig classification is no longer done by CAT, it's done by `bit classify-seqs` with a custom GTDB and NCBI database
- there are new steps that drep MAGs and map all samples to them to get their distrubutions across samples

<br>

An assembly-based workflow for short-read metagenomes, through to combined taxonomy and KO coverage tables across samples, and recovery and characterization of bacterial/archaeal MAGs. Each sample is assembled on its own (there is no co-assembly).

  - [fastqc](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)/[multiqc](https://multiqc.info/) for read-quality assessment and summarization
  - [bbduk](https://jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/bbduk-guide/) for read quality-filtering and trimming
  - [megahit](https://github.com/voutcn/megahit) for assembly
  - [pyrodigal](https://github.com/althonos/pyrodigal) for gene prediction (Prodigal's, run within bit)
  - [bowtie2](https://github.com/BenLangmead/bowtie2) for read mapping, and `bit cov-stats` for coverages
  - [KOFamScan](https://github.com/takaram/kofam_scan) for functional annotation
  - taxonomic classification of genes and contigs
  - [metabat2](https://bitbucket.org/berkeleylab/metabat/src) for binning of contigs
  - [checkm2](https://github.com/chklovski/CheckM2#checkm2) for estimating quality of bacterial/archaeal bins
  - [GTDB-tk](https://github.com/Ecogenomics/GTDBTk#gtdb-tk) for assigning taxonomy of the bacterial/archaeal bins, and so the MAGs (`--taxonomy-on-MAGs-only` runs it on the MAGs only)
  - [dRep](https://github.com/MrOlm/drep) for dereplicating the MAGs of all samples, to which every sample's reads are then mapped (bowtie2, `bit cov-stats`) for MAG-by-sample tables
  - [KEGG-decoder](https://github.com/bjtully/BioData/tree/master/KEGGDecoder) for functionally summarizing recovered MAGs

The read files are found in the reads directory the same way [`bit assemble`](programs.md#bit-assemble) finds them: paired files by their R1/R2 designations, the sample ID being what comes before it. All samples found are processed unless a file of sample IDs is given with `-s`. Add `--single-end` for single-end reads, and `--skip-binning` to stop before binning and MAG recovery.

`--binning-only` goes from read QC and assembly straight to binning and MAG recovery: no gene calls, KO annotation, contig and gene taxonomy, combined coverage tables, or KEGG-Decoder (so it needs only the CheckM2 and GTDB-Tk references). The binning and MAG steps are the same as [magrec](#magrec)'s, which starts from assemblies made already.

`--normalize` normalizes each sample's filtered reads with [`bit normalize-reads`](programs.md#bit-normalize-reads) before assembly, as `bit assemble --normalize` does (its settings are under "Normalization Parameters" in the detailed help, `-H`). Only the assembly uses the normalized reads. Read mapping, coverages and binning use all of the filtered reads pre-normalization.

### Outputs

- **`fastqc-outputs/`**
  - multiqc summaries of fastqc reports for input and filtered reads
- **`filtered-reads/`**
  - quality-filtered reads
- **`assemblies/`**
  - assemblies in fasta format
  - a tab-delimited table with assembly summary metrics ("assembly-summaries.tsv")
- **`predicted-genes/`**
  - predicted genes in fasta, faa, and gff format
- **`read-mapping/`**
  - bam files from mapping reads to their respective assemblies, the mapping summary info, and the depth/coverage info used with metabat for binning
- **`annotations-and-taxonomy/`**
  - contig-level coverages and taxonomy files, and gene-level coverages, KO annotations, and taxonomy files
- **`bins/`**
  - bins recovered in fasta format
  - an overview summary table ("bins-overview.tsv"), including summary metrics, checkm2 quality estimates, and GTDB-assigned taxonomy (so a bin that isn't a MAG can still be seen to come through as something; not with `--taxonomy-on-MAGs-only`)
- **`MAGs/`**
  - bins that pass the quality thresholds (by default >= 90% estimated completion and <= 10% estimated redundancy; see `--min-completion` and `--max-redundancy`) in fasta format
  - an overview summary table ("MAGs-overview.tsv"), including GTDB-assigned taxonomy
  - KO annotations per MAG ("MAG-level-KO-annotations.tsv")
  - MAG-level KO summaries via KEGGDecoder ("MAG-KEGG-Decoder-out.html" and "MAG-KEGG-Decoder-out.tsv")
  - the MAGs of all samples dereplicated at 95% average nucleotide identity (about the species level; see `--derep-ani`), each MAG listed with the one standing for it, picked by checkm2's estimates ("dereplicated-MAGs.tsv")
  - MAG-by-sample tables of the dereplicated MAGs, from mapping each sample's reads to all of them together (so a read goes to the MAG it matches best), counting only reads mapped at an identity of at least `--derep-ani` (95% by default):
    - detection: the percent of the MAG's bases covered by at least one read ("MAG-detection-by-sample.tsv")
    - the percent of the sample's reads that mapped to it, mates counted separately ("MAG-percent-of-reads-by-sample.tsv")
    - mean coverage ("MAG-coverage-by-sample.tsv")
- **`combined-outputs/`**
  - combined contig-level taxonomic coverages across samples
  - combined gene-level KO coverages across samples
    - for each of those there is also a version normalized to coverage per million "CPM", where it's like percent except instead of being out of 100, it is out of 1,000,000
      - these CPM tables might be useful for some visualizations, but that type of conversion is typically not suitable for any statistics or hierarchical clustering/ordination
- **`processing-overview.tsv`**
  - per sample: whether each major step produced anything, the number of bins and MAGs, and how much of the sample's reads its assembly, bins and MAGs account for (the percent of its reads that mapped to the assembly's contigs, to the contigs in its bins, and to those in its MAGs; reads counted individually, so each mate of a pair counts once)

---

## MAGrec
MAG recovery from reads and already-generated assemblies.

  - [bowtie2](https://github.com/BenLangmead/bowtie2) for mapping short reads
  - [minimap2](https://github.com/lh3/minimap2) for mapping long reads
  - [metabat2](https://bitbucket.org/berkeleylab/metabat/src) for binning
  - [checkm2](https://github.com/chklovski/CheckM2#checkm2) for estimating quality of the bins
  - [GTDB-tk](https://github.com/Ecogenomics/GTDBTk#gtdb-tk) for assigning taxonomy of the bins, and so the MAGs (bit-tax-db on a Mac; `--taxonomy-on-MAGs-only` for the MAGs only)
  - [dRep](https://github.com/MrOlm/drep) for dereplicating the MAGs of all assemblies, to which every sample's reads are then mapped for the MAG-by-sample tables (only with `--derep-and-map-too`)

By default the run ends at the bins and MAGs, with their quality estimates and taxonomy. `--derep-and-map-too` also dereplicates the MAGs of all assemblies and maps each sample's reads to them for the MAG-by-sample tables (as the metagenomics workflow always does).

The reads (`-r`) are found as for the metagenomics workflow and used as given, so they should be quality-filtered already (as they were for assembling). The assemblies (`-a`) are either:

  - a directory holding one assembly per sample, named `<sample ID><extension>` (`-x`, ".fasta" by default; e.g. `-x -assembly.fasta` for the metagenomics workflow's assemblies), each binned with its own sample's reads; or
  - a single co-assembly fasta file: every sample's reads are mapped to it, and it is binned with the coverage of all of them

In the run's copy of each assembly, every contig name gets the assembly's name in front of it (e.g. "sample-1_k141_77", or the co-assembly's file name without its extension), so contigs of different assemblies can't share a name.

If you're done your own mapping, BAM files (`-b`) can be provided, one per sample, named `<sample ID>.bam`, instead of magrec mapping reads to the assemblies. Their reference names need to be the assemblies' contig names (meaning they need to match what they are in the files given with `-a`). With BAM files the reads are optional. Without reads, `--derep-and-map-too` dereplicates the MAGs but makes no MAG-by-sample tables (which need each sample's reads mapped to the dereplicated MAGs). A BAM file without the unmapped reads in it leaves the sample's total read count unknown ("NA" in the processing overview).

With `--long-reads ont`, the read-identity cutoffs are lowered for the reads' own errors: 90% for the coverage used in binning (`--binning-min-read-pid`, 97% otherwise), and 5 points under `--derep-ani` for the MAG-by-sample tables.

### Outputs
- **`assemblies/`**: the run's copies of the assemblies, and their summary metrics ("assembly-summaries.tsv")
- **`read-mapping/`**: bam files of each sample's reads mapped to its assembly (or the co-assembly), the mapping summary info, and the depth info used with metabat
- **`bins/`** and **`MAGs/`**: as for the [metagenomics](#metagenomics) workflow (without the KO annotations and KEGG-Decoder summaries; the dereplicated-MAGs and MAG-by-sample tables when `--derep-and-map-too` is set)
- **`processing-overview.tsv`**: per sample, the number of bins and MAGs of the assembly its reads were mapped to, and the percent of its reads that mapped to that assembly, its bins and its MAGs

---

## Amplicon
Processes short-read amplicon data (16S/18S/ITS) through to ASVs, a count table, and a taxonomy table.

  - [fastqc](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)/[multiqc](https://multiqc.info/) for read-quality assessment and summarization
  - [cutadapt](https://cutadapt.readthedocs.io/en/stable/) for primer trimming
  - [dada2](https://www.bioconductor.org/packages/release/bioc/html/dada2.html) for quality filtering and ASV inference
  - [decipher](https://decipher.codes/) for taxonomic classification of ASVs with the following [databases](https://decipher.codes/Downloads.html)
    - SILVA SSU r138.2 for 16S
    - PR2 18S v4.13 for 18S
    - UNITE 2025 for ITS

The primers are given with `--f-primer` and `--r-primer` as cutadapt takes them (a leading `^` anchors a primer to the start of the read). By default each read is also checked for the reverse complement of the other primer towards its end, as happens when reads are longer than the amplicon, and reads in which the primers aren't found are discarded; see `--primers-not-linked` and `--keep-untrimmed` in the `-H` menu, and `--skip-primer-trimming` if the primers are already removed.

> If you'd like a small test dataset to run, `bit data get test-data amplicon` grabs 2 small amplicon samples.

### Outputs

- **`fastqc-outputs/`**
  - multiqc summaries of fastqc reports for input and filtered reads
- **`trimmed-reads/`**
  - primer-trimmed reads, the combined cutadapt log, and read counts before and after (if primers were trimmed by the workflow)
- **`filtered-reads/`**
  - quality-filtered reads
- **`final-outputs/`**
  - read-count-tracking.tsv
  - ASVs.fasta
  - counts.tsv
  - taxonomy.tsv
  - taxonomy-and-counts.tsv
  - taxonomy-and-counts.biom

---

## Version info
The workflows are part of the _bit_ package and share its version now (`bit -v`). The versions of the programs they use are in the conda environment files in [bit/smk/envs/](../bit/smk/envs).
