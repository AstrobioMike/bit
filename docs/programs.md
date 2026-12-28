# Programs

This page documents each of the programs in [*bit*](index.md): what it does, an example of running it, what it writes, and every parameter it takes. The larger snakemake workflows run with `bit run-wf` have their own page, [Workflows](workflows.md).

---

## Contents

* [**General usage**](#general-usage)
* [**Index of programs**](#index-of-programs)
* [**NCBI/GTDB-related**](#ncbigtdb-related)
* [**Sequence simulation and manipulation**](#sequence-simulation-and-manipulation)
* [**Coverage/mapping-related**](#coveragemapping-related)
* [**Sequence searching/comparing**](#sequence-searchingcomparing)
* [**Read QC**](#read-qc)
* [**Fasta utilities**](#fasta-utilities)
* [**Assembly-related**](#assembly-related)
* [**GenBank-format utilities**](#genbank-format-utilities)
* [**Taxonomy and lineage helpers**](#taxonomy-and-lineage-helpers)
* [**Table utilities**](#table-utilities)
* [**Functional-annotation helpers**](#functional-annotation-helpers)
* [**iToL helpers**](#itol-helpers)
* [**bit-data management**](#bit-data-management)

---

## General usage

Everything is run through the one `bit` command, as `bit <program>` or, for the programs that group several related tools, `bit <program> <subcommand>`:

```bash
bit summarize-assembly assembly.fasta
bit fasta calc-gc assembly.fasta
```

Running `bit` by itself prints an overview of everything available.

**Help menus**

* Every program and subcommand prints its help menu when run with no arguments, or with `-h`/`--help`.
* Some have a second, detailed help menu, seen with `--detailed-help` (and with `-H` wherever the program doesn't use `-H` for something else). It lists the fine-tuning parameters the concise menu leaves out, and for some programs explains how they work. The programs with one are noted below, and the parameter tables on this page always list every parameter, including those only in the detailed menu.
* `-v`/`--version` reports the version of *bit* from any program.

**Things that hold across programs**

* Programs that take reads accept fastq or fasta, gzipped or not, unless noted otherwise.
* Where a program writes several files, `-o` is generally the output directory (or an output prefix), and `-O/--output-prefix`, where there is one, is put in front of each file name (a `-` is added after it unless it already ends in `-` or `_`).
* A program won't write over its earlier outputs unless told to with `-F/--force-overwrite`, which replaces only that program's own outputs and nothing else in the output directory.
* Programs that write several files generally also write a `command-execution-info.txt` recording the command as it was run.

**Programs that are snakemake workflows under the hood**

`bit assemble`, `bit classify-seqs`, `bit characterize-genomes`, `bit dl-sra-reads`, and `bit ez-screen reads` are run by [snakemake](https://snakemake.github.io/), so they share a few parameters: `-j/--jobs` (how many jobs may run at once), `--rerun-incomplete`, and `--dry-run`. Running the same command again picks up where a stopped run left off. The programs they use are installed as conda environments the first time they are needed and re-used afterwards. More on all of that is on the [Workflows](workflows.md#running-a-workflow) page.

**Reference data**

Some programs need reference data (GTDB and NCBI metadata, GO databases, and the large reference databases of the workflows). It is downloaded the first time it is needed, and is managed with [`bit data`](#bit-data).

---

## Index of programs

**NCBI/GTDB-related**

| Program | Purpose |
| ------- | ------- |
| [`bit dl-ncbi-assemblies`](#bit-dl-ncbi-assemblies) | download NCBI assemblies in different formats, by taxonomy and/or accessions |
| [`bit dl-sra-reads`](#bit-dl-sra-reads) | download reads from NCBI's SRA given run accessions, combining multiple runs of a sample if wanted |
| [`bit get-accs-from-gtdb`](#bit-get-accs-from-gtdb) | search the [GTDB](https://gtdb.ecogenomic.org/) by taxonomy and retrieve NCBI accessions |
| [`bit get-accs-from-ncbi`](#bit-get-accs-from-ncbi) | search NCBI by taxonomy or taxid and retrieve NCBI accessions |

**Sequence simulation and manipulation**

| Program | Purpose |
| ------- | ------- |
| [`bit gen-mg`](#bit-gen-mg) | generate an in silico metagenome with ground-truth tables in GTDB and NCBI taxonomies |
| [`bit gen-reads`](#bit-gen-reads) | generate reads from fasta files, introducing variation if wanted |
| [`bit mutate-seqs`](#bit-mutate-seqs) | introduce point mutations (substitutions/indels) into nucleotide or amino-acid fasta files |
| [`bit add-insertion`](#bit-add-insertion) | add insertions into nucleotide or amino-acid fasta sequences |

**Coverage/mapping-related**

| Program | Purpose |
| ------- | ------- |
| [`bit cov-analyzer`](#bit-cov-analyzer) | analyze coverage patterns from a bam + reference fasta to identify regions of relatively higher or lower coverage |
| [`bit cov-stats`](#bit-cov-stats) | get detection, coverage, and mean percent ID for single or multiple references given fasta(s) and a bam |
| [`bit mapped-read-stats`](#bit-mapped-read-stats) | get percent ID and other information for mapped reads in a bam |

**Sequence searching/comparing**

| Program | Purpose |
| ------- | ------- |
| [`bit aa-diff`](#bit-aa-diff) | compare a query sequence to an amino-acid reference and report differences |
| [`bit find-overrep-seqs`](#bit-find-overrep-seqs) | find and count overrepresented sequences in short reads (e.g., primers) without knowing them ahead of time, allowing for errors |
| [`bit match-reads`](#bit-match-reads) | assign reads to reference sequences they match exactly (or nearly exactly within a set edit distance) |
| [`bit ez-screen assembly`](#bit-ez-screen-assembly) | blast-based screening of assemblies for targets |
| [`bit ez-screen reads`](#bit-ez-screen-reads) | mapping-based screening of reads for targets |

**Read QC**

| Program | Purpose |
| ------- | ------- |
| [`bit filter-foldbacks`](#bit-filter-foldbacks) | remove fold-back artifacts of PTA/MDA from short or long reads |

**Fasta utilities**

| Program | Purpose |
| ------- | ------- |
| [`bit fasta calc-gc`](#bit-fasta-calc-gc) | calculate GC content per sequence or per sliding window |
| [`bit fasta calc-var-in-msa`](#bit-fasta-calc-var-in-msa) | calculate variation in each column of a multiple-sequence alignment |
| [`bit fasta count`](#bit-fasta-count) | count and summarize bases or sequences |
| [`bit fasta extract-by-coords`](#bit-fasta-extract-by-coords) | extract sequences by genomic coordinates |
| [`bit fasta extract-by-headers`](#bit-fasta-extract-by-headers) | extract sequences by header names |
| [`bit fasta extract-by-primers`](#bit-fasta-extract-by-primers) | extract the sequences a primer pair would amplify |
| [`bit fasta filter-by-length`](#bit-fasta-filter-by-length) | filter sequences by minimum/maximum length |
| [`bit fasta modify-headers`](#bit-fasta-modify-headers) | rename or reformat sequence headers |
| [`bit fasta remove-wraps`](#bit-fasta-remove-wraps) | remove soft line wraps |
| [`bit fasta to-bed`](#bit-fasta-to-bed) | convert fasta to BED format |
| [`bit fasta to-genbank`](#bit-fasta-to-genbank) | convert fasta to GenBank format |

**Assembly-related**

| Program | Purpose |
| ------- | ------- |
| [`bit assemble`](#bit-assemble) | simple wrapper for short-read assembly with optional quality trimming and normalization |
| [`bit normalize-reads`](#bit-normalize-reads) | normalize read depth with efforts to keep rare members and minority variants |
| [`bit summarize-assembly`](#bit-summarize-assembly) | quickly summarize nucleotide assemblies |
| [`bit characterize-genomes`](#bit-characterize-genomes) | get summary stats, quality estimates, and taxonomy of genomes |
| [`bit classify-seqs`](#bit-classify-seqs) | assign taxonomy to contigs or high-quality long reads (e.g., HiFi) |

**GenBank-format utilities**

| Program | Purpose |
| ------- | ------- |
| [`bit genbank to-AA-seqs`](#bit-genbank-to-aa-seqs) | extract amino-acid sequences |
| [`bit genbank to-cds-tsv`](#bit-genbank-to-cds-tsv) | extract CDS info to a TSV |
| [`bit genbank to-cds-seqs`](#bit-genbank-to-cds-seqs) | extract CDS nucleotide sequences |
| [`bit genbank to-fasta`](#bit-genbank-to-fasta) | extract nucleotide sequences |

**Taxonomy and lineage helpers**

| Program | Purpose |
| ------- | ------- |
| [`bit kraken2 tax-summary`](#bit-kraken2-tax-summary) | generate summary tables from kraken2/bracken outputs |
| [`bit kraken2 tax-plots`](#bit-kraken2-tax-plots) | generate standard taxonomy barplots from kraken2/bracken outputs |
| [`bit lineage from-taxids`](#bit-lineage-from-taxids) | get full lineage info from a list of NCBI taxon IDs |
| [`bit lineage to-tsv`](#bit-lineage-to-tsv) | reformat lineage info to a TSV |

**Table utilities**

| Program | Purpose |
| ------- | ------- |
| [`bit table colnames`](#bit-table-colnames) | print column names with numbers (handy for `cut`/`awk`) |
| [`bit table filter`](#bit-table-filter) | filter a table based on wanted strings |
| [`bit table normalize`](#bit-table-normalize) | normalize to CPM or with the DESeq2 median-ratio method |
| [`bit table summarize-column`](#bit-table-summarize-column) | summarize a numeric column |

**Functional-annotation helpers**

| Program | Purpose |
| ------- | ------- |
| [`bit filter-ko-results`](#bit-filter-ko-results) | filter [KOFamScan](https://github.com/takaram/kofam_scan) results |
| [`bit go get-term-info`](#bit-go-get-term-info) | look up GO term info |
| [`bit go summarize-annotations`](#bit-go-summarize-annotations) | summarize GO annotations |
| [`bit go combine-summaries`](#bit-go-combine-summaries) | combine GO summary outputs |
| [`bit go slim-terms`](#bit-go-slim-terms) | slim GO terms to a specified ontology |

**iToL helpers**

| Program | Purpose |
| ------- | ------- |
| [`bit itol style`](#bit-itol-style) | generate a branch/label style dataset file |
| [`bit itol binary-dataset`](#bit-itol-binary-dataset) | generate a binary dataset annotation file |
| [`bit itol colorstrip`](#bit-itol-colorstrip) | generate a color strip annotation file |
| [`bit itol text-dataset`](#bit-itol-text-dataset) | generate a text label dataset file |

**bit-data management**

| Program | Purpose |
| ------- | ------- |
| [`bit data get`](#bit-data-get) | download or update bit-utilized reference databases, or grab test data |
| [`bit data locations`](#bit-data-locations) | check or set data-location environment variables |

---

## NCBI/GTDB-related

### bit dl-ncbi-assemblies

Downloads assembly files for NCBI genomes. The genomes can be picked by taxonomy (`-t`), from either the GTDB or NCBI, and/or listed explicitly as assembly accessions in a file (`-w`). Has a detailed help menu (`-H`).

```bash
# one genome per order (see --derep-rank below) of the GTDB's Nitrospirota
bit dl-ncbi-assemblies -t Nitrospirota

# seeing how many genomes a selection would download, without downloading them
bit dl-ncbi-assemblies -t Alteromonas --derep-rank species --dry-run

# specific accessions, as GenBank files
bit dl-ncbi-assemblies -w wanted-accessions.txt -f genbank -o genbank-files/
```

When picking by taxonomy, the genomes under the target taxon are dereplicated by default (`--derep-rank auto`): one genome is kept per unique taxon two ranks finer than the target (one rank finer for eukaryotes), so `-t Nitrospirota`, a phylum, gives one genome per order. `--derep-rank` takes a specific rank instead, or `off` to get every genome under the target, which can be a lot of them, so `--dry-run` first is a good idea. `-t` can be given more than once, and combined with `-w`.

**Outputs** (in `-o`, the current directory by default): the downloaded files, and `downloaded-assemblies-info.tsv` describing them (with NCBI and/or GTDB taxonomy if `--add-ncbi-tax`/`--add-gtdb-tax` are given). Accessions that couldn't be found or downloaded are listed in `ncbi-accessions-not-found.txt` and `ncbi-accessions-not-downloaded.tsv`.

<!-- params: bit dl-ncbi-assemblies -->
**Required Parameters (one or both)**

| Parameter | Description |
| --- | --- |
| `-t, --target-tax <STR>` | Target tax to pull genomes for (a name, or 'all'). Can be given multiple times, and can be combined with `-w`. |
| `-w, --wanted-accessions <FILE>` | Single-column file of wanted NCBI assembly accessions |

**Taxon-selection Parameters (used with `-t`)**

| Parameter | Description |
| --- | --- |
| `--source {gtdb,ncbi}` | Which taxonomy to pull `-t` targets from (default: gtdb) |
| `--ncbi-section {refseq,genbank,both}` | Which part of NCBI to draw from (default: both). You probably only need to worry about changing this from 'both' if you are setting `--derep-rank off` and/or targeting a single species. Ignored with `--source gtdb`. |
| `--derep-rank {auto,off,domain,phylum,class,order,family,genus,species}` | Dereplicate down to one genome per unique value of this rank (default: auto). 'auto' is two ranks finer than the target (one rank finer for eukaryotes). 'off' downloads every genome under the target taxon, so use with care :) |
| `--target-rank {domain,phylum,class,order,family,genus,species}` | Target rank (if needed to disambiguate a taxon name that exists at multiple ranks) |
| `--target-domain <STR>` | Target domain (if needed to disambiguate a taxon name that exists in multiple domains) |
| `--exclusion-list <FILE>` | Single-column file of assembly accessions to exclude from what `-t` pulls |
| `--representatives-only` | With `--source gtdb`, only pull GTDB representative genomes; with `--source ncbi`, only pull NCBI reference genomes. If the goal is removing redundancy, the `--derep-rank` parameter can handle that while ensuring the breadth of available diversity is maintained. |
| `--assembly-level {complete,chromosome,scaffold,contig}` | Only include genomes (from `-t`) at these assembly levels. Can be provided multiple times. |
| `--min-completeness <FLOAT>` | Don't include any genomes (from `-t`) below this checkm completeness (default: None). If set, genomes with no recorded value are also excluded. |
| `--max-contamination <FLOAT>` | Don't include any genomes (from `-t`) above this checkm contamination (default: None). If set, genomes with no recorded value are also excluded. |
| `--dry-run` | Run the selection (based on `-t`), but just report how many genomes would be downloaded |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-f, --format {fasta,protein,genbank,gff,nt_cds,feature_tab,report,stats}` | Format to download (default: "fasta") |
| `-j, --jobs <INT>` | Number of concurrent downloads (default: 10; capped at 20 to keep NCBI happy) |
| `-o, --output-dir <DIR>` | Directory for output files (default: current directory) |
| `--add-ncbi-tax` | Add NCBI taxonomy info to the output table of downloaded assemblies |
| `--add-gtdb-tax` | Add GTDB taxonomy info to the output table of downloaded assemblies |
<!-- /params -->

---

### bit dl-sra-reads

Downloads reads from [NCBI's SRA](https://www.ncbi.nlm.nih.gov/sra) as gzipped fastq files given run accessions (those starting with SRR, ERR, or DRR), using prefetch and fasterq-dump. Has a detailed help menu (`-H`), and is [run by snakemake](#general-usage).

```bash
bit dl-sra-reads -a target-sra-accs.txt
```

The accessions are given in a single-column file with `-a`, and the fastq files are written to `fastq-files/` in the output directory (`dl-sra-reads-outputs/` by default).

**Combining runs that belong to the same sample**

Sometimes multiple runs belong to the same sample but still need to be downloaded independently. To have them combined, give the accessions file two columns, the wanted sample name and then the run accession, e.g.:

```
Sample-1    SRR123456
Sample-1    SRR123457
Sample-2    SRR123458
```

Here the SRR123456 and SRR123457 files are combined into "Sample-1_R1.fastq.gz" and "Sample-1_R2.fastq.gz" (or "Sample-1.fastq.gz" if single-end), and Sample-2's are just renamed. The runs' own files are removed once combined. Sample names can't start with SRR, ERR, or DRR, as their files would be confused with those of the runs.

<!-- params: bit dl-sra-reads -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-a, --accessions-file <FILE>` | File with the target SRA run accessions, one per line (these should start with SRR, ERR, or DRR). To have runs that belong to the same sample combined, make it two columns: the sample name, then the run accession (sample names can't start with SRR, ERR, or DRR) |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-dir <DIR>` | Directory for the outputs (default: 'dl-sra-reads-outputs/') |
| `-t, --threads <INT>` | Number of threads per job for the steps that use multiple (may be multiplied by --jobs; default: 8) |

**Run Parameters**

| Parameter | Description |
| --- | --- |
| `-c, --config-file <FILE>` | Config file with settings for the workflow (as written by a previous run); settings given as flags take priority over it |
| `--memory <GB>` | Max memory any jobs running simultaneously may use, in GB (default: all of this machine's memory); jobs are only started while they fit, and a run with a step needing more than this stops before anything runs (not used when the jobs go to a cluster through a snakemake executor or profile) |
| `--conda-prefix <DIR>` | Where the workflow's conda environments are created and re-used (default: ${CONDA_PREFIX}/envs) |
| `--prefetch-max-size <SIZE>` | Largest SRA object prefetch will download (its --max-size setting; default: 500G) |
| `--keep-sra-files` | Keep the downloaded SRA objects (in an 'sra-files/' subdirectory) rather than removing them once converted to fastq |

**Snakemake Parameters**

| Parameter | Description |
| --- | --- |
| `-j, --jobs <NUM>` | Max number of jobs to run in parallel (default: 10) |
| `--rerun-incomplete` | Re-run jobs whose outputs are marked as incomplete (e.g., from a crashed run) |
| `--dry-run` | Do not execute anything, only show what would be done |
<!-- /params -->

---

### bit get-accs-from-gtdb

Searches the [Genome Taxonomy Database](https://gtdb.ecogenomic.org/) by taxonomy and returns the NCBI accessions of the matching genomes, along with the subset of the GTDB metadata for them, with optional filtering and dereplication.

```bash
bit get-accs-from-gtdb -t Archaea

# just counting what matches
bit get-accs-from-gtdb -t Alteromonas --derep-rank off --get-taxon-counts

# how many unique taxa there are at each rank (of the whole GTDB, or within a taxon)
bit get-accs-from-gtdb --get-rank-counts
bit get-accs-from-gtdb --get-rank-counts -t Cyanobacteriota
```

As with [`bit dl-ncbi-assemblies`](#bit-dl-ncbi-assemblies), the genomes are dereplicated by default to one per unique taxon two ranks finer than the target (`--derep-rank auto`); `--derep-rank off` returns every genome under the target. The GTDB metadata is downloaded the first time it's needed (see [`bit data get gtdb-data`](#bit-data-get)).

<!-- params: bit get-accs-from-gtdb -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-t, --target-tax <STR>` | Target tax to get accessions for (a name, or 'all'). Not needed with `--get-rank-counts`. |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-r, --target-rank {domain,phylum,class,order,family,genus,species}` | Target rank (if needed to disambiguate a taxon name that exists at multiple ranks) |
| `--target-domain <STR>` | Target domain (if needed to disambiguate a taxon name that exists in multiple domains) |
| `--derep-rank {auto,off,domain,phylum,class,order,family,genus,species}` | Dereplicate the pulled genomes down to a single best genome per unique value of this rank (default: auto). 'auto' is two ranks finer than the target (one rank finer for eukaryotes). E.g., '--derep-rank family' keeps one genome per family within the target taxon. 'off' returns every genome under the target taxon, so use with care :) |
| `--exclusion-list <FILE>` | Single-column file of assembly accessions to exclude from what `-t` pulls |
| `--get-taxon-counts` | Provide this flag along with a specified taxon to `-t` to see how many genomes match the set parameters. |
| `--get-rank-counts` | Provide this flag to see counts of how many unique taxa there are for each rank. By itself, that'd be the whole database, but it can also be combined with `-t` and `--derep-rank`. |
| `--get-table` | Provide just this flag alone to write out a tsv of bit's GTDB metadata table. |
| `-R, --refseq-ref-genomes-only` | Pull only genomes designated as RefSeq reference genomes. |
| `-G, --gtdb-representatives-only` | Pull only genomes designated as GTDB species representatives. |
<!-- /params -->

---

### bit get-accs-from-ncbi

The same as [`bit get-accs-from-gtdb`](#bit-get-accs-from-gtdb), but searching NCBI's taxonomy and assembly-summary tables: it returns NCBI assembly accessions and the subset of NCBI's metadata for the genomes under a taxon, which can be given as a name or a taxid.

```bash
bit get-accs-from-ncbi -t Alteromonas

# by taxid, complete genomes only, from RefSeq only
bit get-accs-from-ncbi -t 226 --assembly-level complete --ncbi-section refseq
```

<!-- params: bit get-accs-from-ncbi -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-t, --target-tax <STR>` | Target tax to get accessions for (a name, taxid, or 'all'). Not needed with `--get-rank-counts`. |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-r, --target-rank {domain,phylum,class,order,family,genus,species}` | Target rank (if needed to disambiguate a taxon name that exists at multiple ranks) |
| `--target-domain <STR>` | Target domain (if needed to disambiguate a taxon name that exists in multiple domains) |
| `--derep-rank {auto,off,domain,phylum,class,order,family,genus,species}` | Dereplicate the pulled genomes down to a single best genome per unique value of this rank (default: auto). 'auto' is two ranks finer than the target (one rank finer for eukaryotes). E.g., '--derep-rank family' keeps one genome per family within the target taxon. 'off' returns every genome under the target taxon, so use with care :) |
| `--exclusion-list <FILE>` | Single-column file of assembly accessions to exclude from what `-t` pulls |
| `--get-taxon-counts` | Provide this flag along with a specified taxon to `-t` to see how many genomes match the set parameters. |
| `--get-rank-counts` | Provide this flag to see counts of how many unique taxa there are for each rank. By itself, that'd be the whole database, but it can also be combined with `-t` and `--derep-rank`. |
| `--get-table` | Provide just this flag alone to write out a tsv of bit's NCBI assembly-summary metadata table. |
| `-R, --refseq-ref-genomes-only` | Pull only genomes designated as RefSeq reference genomes. |
| `--ncbi-section {refseq,genbank,both}` | Which part of NCBI to draw from (default: both). You probably only need to worry about changing this from 'both' if you are setting `--derep-rank off` and/or targeting a single species. |
| `--assembly-level {complete,chromosome,scaffold,contig}` | Only include genomes (from `-t`) at this assembly level. Can be provided multiple times. |
<!-- /params -->

---

## Sequence simulation and manipulation

### bit gen-mg

Builds a mock metagenome with ground-truth tables. Genomes are selected from the GTDB (`-n`) and/or given directly as NCBI accessions (`-a`), downloaded, optionally mutated, and then reads are generated from them at the wanted abundance or coverage distribution. Has a detailed help menu (`-H`).

```bash
# 20 randomly selected genomes (one per species at most), 1 million paired-end reads
bit gen-mg -n 20

# 50 genomes at a lognormal spread of coverages around 20x, each mutated by 0.1-5%, reproducibly
bit gen-mg -n 50 --abundance-mode coverage -c 20 --mutation-mode varied -s 7

# specific genomes, as long reads
bit gen-mg -a accessions.txt -t long
```

The file given to `-a` is either one accession per line, or a tsv with an `accession` column and any of the optional `rel_abundance`, `coverage`, and `mutation_rate` columns to set those per genome. Eukaryotes can be included this way (the random selection draws from bacteria and archaea).

**Outputs** (in `gen-mg-outputs/` by default):

* the reads, `mg_R1.fastq.gz` and `mg_R2.fastq.gz` (or `mg.fastq.gz` for single-end or long reads; "mg" is `--output-prefix`)
* a ground-truth assembly fasta of what the reads were generated from
* `truth-per-genome.tsv`, and a `truth-<rank>-abundance.tsv` for each rank, with GTDB and NCBI taxonomy
* with `--per-read-tsv`, `truth-per-read.tsv.gz`, mapping every read to its source genome, coordinates, and taxonomy
* the downloaded genomes and the info on them, and what's needed to reproduce the run

<!-- params: bit gen-mg -->
**Required Parameters (one or both)**

| Parameter | Description |
| --- | --- |
| `-n, --num-genomes <INT>` | Number of genomes to select from GTDB (can be combined with --accessions to add specific genomes) |
| `-a, --accessions <FILE>` | File of NCBI accessions to include (one per line), or a tsv with an 'accession' column and optional 'rel_abundance', 'coverage', and/or 'mutation_rate' columns to specify per-genome values |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-dir <DIR>` | Output directory (default: gen-mg-outputs) |
| `--output-prefix <STR>` | Prefix for the output read files (default: mg) |
| `--per-read-tsv` | Add this flag to write out a read-level truth table mapping every read to its source genome, coordinates, and taxonomy (takes a lot more spacetime) |
| `-F, --force-overwrite` | Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed) |
| `-j, --jobs <INT>` | Number of jobs to run in parallel where possible (capped at 20 for the download step; default: 10) |
| `-s, --seed <INT>` | Set the random seed if wanting control over the random number generator (default: None) |

**Selection Parameters**

| Parameter | Description |
| --- | --- |
| `-d, --domain {bacteria,archaea,both}` | Domain(s) to randomly draw genomes from (default: both), eukaryotes can be specified via --accessions |
| `--derep-rank {domain,phylum,class,order,family,genus,species,off}` | Keep at most one genome per unique taxon at this rank (default: species); 'off' selects randomly with no taxonomic dereplication |

**Abundance Parameters**

| Parameter | Description |
| --- | --- |
| `--abundance-mode {relative,coverage}` | Specifies if genome abundance is governed by relative abundance (which uses --total-reads) or coverage (which uses --median-coverage) (default: relative) |
| `--abundance-dist {lognormal,even}` | Specifies the type of abundance/coverage distribution (default: lognormal) |
| `-R, --total-reads <INT>` | Number of total reads (NOT read-pairs) to generate in 'relative' abundance mode (default: 1,000,000) |
| `-c, --median-coverage <FLOAT>` | Median per-genome coverage in 'coverage' abundance mode; 'even' gives this coverage to every genome and 'lognormal' centers around it (default: 30) |
| `--spread <FLOAT>` | Spread (sigma) for the lognormal distribution; higher means a longer abundance tail (default: 1.0) |

**Mutation Parameters**

| Parameter | Description |
| --- | --- |
| `--mutation-mode {off,uniform,varied}` | Mutate genomes before read generation: 'uniform' means all are done at the set --mutation-rate; 'varied' means each is drawn between the set --mutation-rate-min and --mutation-rate-max; (default: off) |
| `--mutation-rate <FLOAT>` | Mutation rate for 'uniform' mode (default: 0.01) |
| `--mutation-rate-min <FLOAT>` | Lower bound for 'varied' mutation mode (default: 0.001) |
| `--mutation-rate-max <FLOAT>` | Upper bound for 'varied' mutation mode (default: 0.05) |
| `--ti-tv-ratio <FLOAT>` | Transition/transversion ratio for substitutions (default: 1.0) |
| `--indel-rate <FLOAT>` | Fraction of mutations that are indels (default: 0.0) |

**Read Parameters**

| Parameter | Description |
| --- | --- |
| `-t, --type {paired-end,single-end,long}` | Type of reads to generate (default: paired-end) |
| `-r, --read-length <INT>` | Read length (default: 150 for short reads, 5000 for long) |
| `--fragment-size <INT>` | Paired-end fragment size (default: 500) |
| `--fragment-size-range <INT>` | Percent +/- around --fragment-size (default: 10) |
| `--long-read-length-range <INT>` | Percent +/- around --read-length for long reads (default: 50) |
| `--include-Ns` | Allow reads that include Ns (default: skip N-containing regions) |
<!-- /params -->

---

### bit gen-reads

Generates reads in fastq format from one or more fasta files, without simulating sequencing errors. The genomes can first be mutated to introduce some variation (see `--mutation-rate`).

```bash
bit gen-reads -i genome.fasta

# 30x of each of two genomes, as long reads
bit gen-reads -i genome-1.fasta genome-2.fasta -t long -c 30

# a circular genome, with reads spanning the end-to-start boundary too
bit gen-reads -i plasmid.fasta -C -n 10000
```

How much is generated from each input is set one of three ways: a total number of reads (`-n`, split evenly between the inputs); the same split by wanted proportions (`-p`, a 2-column tab-delimited file of fasta path and proportion, summing to 1); or by coverage (`-c`, either one value for all inputs, or a 2-column tab-delimited file of fasta path and coverage).

Each read's source is in its header, or, with `--per-read-tsv`, in a separate provenance table with the headers kept minimal.

<!-- params: bit gen-reads -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-fastas <FILES> [<FILES> ...]` | List of input FASTA files |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-prefix <STR>` | Prefix for output FASTQ files (default: generated-reads) |
| `-j, --jobs <INT>` | Number of parallel processes to use for read generation when multiple input fastas are provided (default: 10) |
| `-t, --type {paired-end,single-end,long}` | Type of reads to generate (default: 'paired-end') |
| `-n, --num-reads <INT>` | Number of total reads to generate ([bold]NOT[/bold] read-pairs; default: 1000000) |
| `-r, --read-length <INT>` | Length of each read (default: 150 for paired-end and single-end; 5000 for long reads) |
| `-c, --coverage <INT or FILE>` | Wanted coverage(s). This can be just an integer if wanting the same coverage for all input fasta files, or a coverages file (tab-delimited) specifying wanted coverages per input fasta (1st column should be path to input fasta; 2nd column should be wanted coverage for each input). This overrides the --num-reads option. Cannot be combined with the --proportions-file option. |
| `-p, --proportions-file <FILE>` | Proportions file (tab-delimited) specifying read-proportions per input fasta (1st column should be path to input fasta; 2nd column should be wanted proportion for each input with the total summing to one). If not provided, equal proportions are assumed. Cannot be combined with the --coverage option. |
| `-C, --circularize` | Treat input contigs as circular and allow fragments that span the end-to-start boundary to be generated. (You probably don't want this if your inputs include linear genomes or if they're split across multiple contigs.) |
| `--include-Ns` | By default, regions with Ns are skipped. Provide this flag to generate reads that might include Ns. |
| `--per-read-tsv` | Add this flag to write a per-read provenance tsv; when set, read headers are kept minimal, otherwise the same info is in each read's header |
| `--ground-truth-assembly` | Add this flag to write out a ground-truth assembly fasta (genomes may be fragmented if reads are generated with low coverage) |
| `-s, --seed <INT>` | Set the random seed if wanting control over the random number generator (default: None) |

**Paired-end Parameters**

| Parameter | Description |
| --- | --- |
| `-f, --fragment-size <INT>` | Size of the fragment from which paired-end reads are generated (default: 500; these may be shorter than the specified size when shorter contigs are present) |
| `-F, --fragment-size-range <INT>` | Percent range (+/-) around --fragment-size when using paired-end mode (default: 10). E.g., 10 with --fragment-size 500 generates fragments from 450 to 550 |

**Long-read Parameters**

| Parameter | Description |
| --- | --- |
| `-L, --long-read-length-range <INT>` | Percent range (+/-) around --read-length when using long-read mode (default: 50). E.g., 50 with --read-length 5000 generates reads from 2500 to 7500 |

**Mutation Parameters**

| Parameter | Description |
| --- | --- |
| `--mutation-rate <FLOAT>` | Mutate each input genome at this rate (0-1, e.g. 0.01 for about 99% identity) before generating reads from it; the mutated genomes are written to '&lt;output prefix&gt;-mutated-genomes/', and the per-read sources and ground-truth assembly refer to them (default: 0, no mutation) |
| `--ti-tv-ratio <FLOAT>` | Transition/transversion ratio of the substitutions (default: 1.0) |
| `--indel-rate <FLOAT>` | Share of the mutations that are indels (0-1; e.g. 0.2 is 1 in 5; insertions and deletions equally likely), which shift positions relative to the input genome (default: 0.0) |
<!-- /params -->

---

### bit mutate-seqs

Mutates all sequences of a nucleotide or amino-acid multifasta at the given mutation rate. By default it only makes substitutions, and it can introduce indels too.

```bash
bit mutate-seqs -i input.fasta

# 5% mutated, 1 in 5 of the mutations an indel, transitions twice as likely as transversions
bit mutate-seqs -i input.fasta -m 0.05 -I 0.2 -T 2 -o mutated-5-perc
```

<!-- params: bit mutate-seqs -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-fasta <FILE>` | Starting fasta file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-t, --molecule-type {NT,AA}` | 'NT' for nucleotides or 'AA' for amino acids (default = 'NT') |
| `-m, --mutation-rate <FLOAT>` | Wanted mutation rate, must be a float between 0 and 1 (default: "0.01") |
| `-T, --ti-tv-ratio <FLOAT>` | Transition/transversion ratio for nucleotide sequences (default = 1.0). |
| `-I, --indel-rate <FLOAT>` | The frequency of indels wanted, must be a float between 0 and 1 (default = 0.0). This is a subset of the overall mutation rate provided via the '-m' argument. E.g., providing '-I 0.2' means 1 out of every 5 generated mutations will be an indel. The likelihood of adding an insertion/deletion is 50/50, with all characters equally likely to be inserted. |
| `-o, --output-prefix <STR>` | Output prefix (default: "mutated"). |
| `-s, --seed <INT>` | Optionally set the randomization seed |
<!-- /params -->

---

### bit add-insertion

Adds an insertion sequence to the sequences of a fasta file, at a given position or at random ones.

```bash
bit add-insertion -i input.fasta -I insertion-sequence.fasta -o output.fasta

# at a specific position, recording what was done
bit add-insertion -i input.fasta -I insertion-sequence.fasta -p contig_1:1000 -l insertions-log.tsv

# 5 copies at random positions
bit add-insertion -i input.fasta -I insertion-sequence.fasta -n 5
```

<!-- params: bit add-insertion -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-fasta <FILE>` | Input fasta file |
| `-I, --insertion-fasta <FILE>` | Fasta file containing sequence to be inserted (currently only one sequence is supported) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-fasta <FILE>` | Name of output fasta file (default: 'output.fasta') |
| `-p, --position <CONTIG:POSITION>` | Position to insert the sequence, e.g., 'contig_1:1000'. Otherwise, or after the first if more than one is requested, it will be random. |
| `-n, --num-insertions <INT>` | Number of insertions to add (default: 1). |
| `--back-to-back` | If adding multiple, stack them back-to-back instead of randomly distributing them (default: False) |
| `-l, --log <FILE>` | Path to a tsv log file if wanting to record what was done (default: None) |
| `-s, --seed <INT>` | Set the random seed if wanting control over the random number generator (default: None) |
<!-- /params -->

---

## Coverage/mapping-related

### bit cov-analyzer

Analyzes coverage patterns given a reference fasta and a bam file, to find regions of relatively high or low coverage. It lays sliding windows across the reference, gets the coverage of each with [mosdepth](https://github.com/brentp/mosdepth), and pulls out the windows with zero coverage and those above and below the set thresholds, merging adjacent ones into "regions".

```bash
bit cov-analyzer -r reference.fasta -b mapping.bam

# judging each contig against its own mean coverage, and leaving out organelle contigs
bit cov-analyzer -r reference.fasta -b mapping.bam --per-contig -e NC_000932.1 NC_037304.1
```

By default, coverage is compared to the mean coverage of the whole reference; `--per-contig` uses each contig's own mean instead. It is recommended to exclude contigs holding mitochondrial genomes or chloroplasts (`-e`) because of their relatively high coverage (or, to investigate them too, to use `--per-contig`).

<a href="../images/bit-cov-analyzer.pdf"><img class="bit-figure" src="../images/bit-cov-analyzer.png" alt="Overview of bit cov-analyzer"></a>

**Outputs** (in `cov-analyzer/` by default):

* `high-coverage-regions-of-interest.tsv` and `.fasta`, and the same for low- and zero-coverage regions (the fastas include `--buffer` bases on each side of a region)
* `window-coverage-overview.tsv`
* with `--write-window-stats`, the stats of every window (`window-coverage-stats.tsv.gz`) and a histogram of their coverages (`window-coverage-histogram.png`)

> **Note:** in this program `-H` is `--high-threshold`, not a detailed help menu.

<!-- params: bit cov-analyzer -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-r, --reference-fasta <FILE>` | Reference fasta file |
| `-b, --bam-file <FILE>` | Bam file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-dir <STR>` | Directory for the output files (default: "cov-analyzer/") |
| `-L, --low-threshold <FLOAT>` | Low threshold for regions-of-interest (default: 5; e.g., 5 would identify regions with 5-fold+ lower coverage than the mean of the ref) |
| `-m, --min-region-length <INT>` | Minimum region length (in bp) to be reported (default: 500; set to 0 to report all regions, even single windows) |
| `-e, --exclude-contigs <STR> [<STR> ...]` | Space-delimited list of contigs to exclude from analysis (e.g., "-e NC_000932.1 NC_037304.1"; default: None) |
| `--per-contig` | Run the analysis using per-contig mean-coverages for each contig to find high/low regions, instead of using the mean coverage of the whole reference (default: False) |
| `-w, --window-size <INT>` | Window size (default: 100) |
| `-s, --step-size <INT>` | Step size for sliding window (default: 20) |
| `-g, --allowed-gap <INT>` | Number of bases allowed between qualifying windows to still merge them into one contiguous region (default: 1000) |
| `-B, --buffer <INT>` | Add this length to each side of a region of interest when pulled out as fasta (default: 100) |
| `--write-window-stats` | Add this flag to also write out individual window stats and a histogram of coverages (saves spacetime by not doing so) |
| `-F, --force-overwrite` | Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed) |
<!-- /params -->

---

### bit cov-stats

Generates whole-reference and contig-level detection and coverage info given one or more reference fastas and a bam file of reads mapped to them. It also reports the mean and median percent identity (gap-compressed) of the reads mapped to each reference and contig. Coverage is counted the way `mosdepth -x` counts it (overlapping mates count as 2x).

```bash
bit cov-stats -r reference.fasta -b mapping.bam

# many references the reads were mapped to together, only counting reads at 95% identity or more
bit cov-stats -R reference-fasta-paths.txt -b mapping.bam --min-read-pid 95 -o my-samples
```

"Detection" is the proportion of a reference's bases covered by at least one read. `--min-read-pid` is useful when mapping to a set of genomes that doesn't hold everything in the sample, where reads of organisms not in it otherwise land on their closest relative.

**Outputs:** `<prefix>-per-ref.tsv` and, unless `--skip-per-contig` is given, `<prefix>-per-contig.tsv` (the prefix is "cov-stats" by default).

<!-- params: bit cov-stats -->
**Required Parameters (choose one of `--reference-fastas` or `--reference-list`, and `--bam`)**

| Parameter | Description |
| --- | --- |
| `-r, --reference-fastas <STR> [<STR> ...]` | Path to reference fasta file(s) (this takes precedence over -R/[cyan]--reference-list[/] if both provided) OR |
| `-R, --reference-list <FILE>` | Path to a file containing reference fasta paths, one per line. This is an alternative to -r/[cyan]--reference-fastas[/]. |
| `-b, --bam <PATH>` | Path to bam file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-prefix <STR>` | Name of the output prefix (default: "cov-stats") |
| `--skip-per-contig` | Specify this to skip reporting stats on a per-contig basis (which might save a lot of spacetime depending on the inputs) |
| `--include-non-primary` | Include secondary and supplementary alignments in the percent ID calculations (if being done), and count secondary alignments in the coverage too (supplementary ones always are; this is the same as mosdepth's '--flag 1540') |
| `--min-read-pid <FLOAT>` | Leave out alignments under this percent identity (gap-compressed, e.g. 95) from everything reported, coverage included. Useful when mapping to a set of genomes that doesn't hold everything in the sample, where reads of organisms not in it otherwise land on their closest relative (default: 0, none left out) |
| `--skip-read-pids` | Skip calculating mean and median percent ID values of mapped reads to each input reference and contig (can save spacetime) |
| `-F, --force-overwrite` | Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed) |
<!-- /params -->

---

### bit mapped-read-stats

Reports stats on the mapped reads of a bam file, such as length, aligned and clipped bases, and percent identity. By default it prints summary stats; give an output file (`-o`) to also have the per-read info written out. For the coverage and detection of specific references, use [`bit cov-stats`](#bit-cov-stats).

```bash
bit mapped-read-stats input.bam

bit mapped-read-stats input.bam -o per-read-info.tsv
```

<!-- params: bit mapped-read-stats -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE>` | Input bam file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-tsv <FILE>` | Name of output tsv if wanting per-read info written out |
| `--include-non-primary` | Also include secondary and supplementary (non-primary) alignments in the percent-identity stats. Read-length and clipping stats stay primary-only. With this set, the percent-identity stats describe alignments rather than reads (compare 'Num alignments' against 'Num mapped reads' in the summary). |
<!-- /params -->

---

## Sequence searching/comparing

### bit aa-diff

Compares a query sequence (amino acid or nucleotide) to an amino-acid reference sequence and reports the differences relative to the reference. Both need to be single-sequence fasta files (multifastas aren't accepted).

```bash
bit aa-diff -i query.fa -r ref.faa
```

**Outputs** (in `aa-diff/` by default): a `summary.txt`, the alignment (`alignment.txt`), the differences found (`mutations.txt`), a table of every position (`all-positions.tsv`), and, for a nucleotide query, the protein inferred from it (`inferred-protein.faa`).

<!-- params: bit aa-diff -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-query-fa <FILE>` | Input query fasta (AA or nt) to compare to reference |
| `-r, --ref-faa <FILE>` | Reference AA fasta |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-dir <DIR>` | Directory for output files (default: 'aa-diff/') |
| `-O, --output-prefix <STR>` | String to be prepended to output files (a '-' is automatically added unless it ends in '-' or '_'; default: '') |
| `-t, --type {auto-detect,aa,nt}` | Type of input query sequence (default: 'auto-detect') |
| `--min-perc-id <NUM>` | Minimum percent identity over the aligned region to proceed (default: 30) |
| `--min-perc-ref-cov <NUM>` | Minimum percent of reference covered by aligned query residues to proceed (default: 25) |
<!-- /params -->

---

### bit find-overrep-seqs

Finds and counts overrepresented sequences in reads (e.g., primers or adapters) without needing to know them ahead of time, allowing for variation or errors. It's designed for short reads (up to a few hundred bases) and currently isn't suitable for longer ones. Has a detailed help menu (`-H`).

```bash
bit find-overrep-seqs -i R1.fastq.gz -I R2.fastq.gz

# also counting some known sequences (e.g., the primers that should be there)
bit find-overrep-seqs -i R1.fastq.gz -I R2.fastq.gz -s primers.fasta

# only counting the known sequences
bit find-overrep-seqs -i R1.fastq.gz -I R2.fastq.gz -s primers.fasta --no-discovery
```

**How it works**

The reads are gone through four times:

1. All k-mers (k=11 by default) are counted.
2. K-mers are counted again with adapters trimmed off, and those in at least `--min-perc` percent of reads and at least `--min-fold` times what the reads' composition predicts, as well as any in at least 1% of reads, become seed k-mers.
3. The seed k-mers are extended into full sequences, first from the k-mer counts, and then using the reads that hold them.
4. The full sequences (allowing up to `--max-diff` edits per base) are counted across all reads, along with where they start in the reads, how often they're reverse-complemented, and which searched sequences may hold other sequences (e.g., primer dimers).

Each sequence is reported in the orientation it's most often in, in the read file it's most common in (its reverse complement is in the last column of the output table). Any sequences given with `--seqs-to-count` are counted in pass 4 too, and always reported (in the orientation given), with found sequences that are just variants of them left out to avoid the redundancy. Passes 1-3 use up to `--max-reads-for-discovery` reads per file, while pass 4 always uses all reads. With `--no-discovery`, passes 1-3 are skipped.

**Outputs** (in `overrep-seqs/` by default): `overrep-seqs.tsv` and `overrep-seqs.fasta`, where the sequences start in the reads (`start-positions.tsv`), the adapters identified (`identified-adapters.tsv`), and a `summary.txt`.

<!-- params: bit find-overrep-seqs -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-reads <FILE>` | Input reads (read 1 if paired), fastq or fasta, gzipped or not |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-I, --input-reads-2 <FILE>` | Input read 2 file if paired, fastq or fasta, gzipped or not |
| `-s, --seqs-to-count <FILE>` | Fasta file containing known sequences you want to count in the reads (IUPAC degenerate bases allowed); these are always reported, along with any overrepresented sequences found |
| `--no-discovery` | Add this flag to only count the sequences given with --seqs-to-count, without searching for overrepresented sequences in a de novo fashion |
| `-o, --output-dir <DIR>` | Directory for output files (default: "overrep-seqs") |
| `-O, --output-prefix <STR>` | String to be prepended to output files (a '-' is automatically added unless it ends in '-' or '_'; default: '') |
| `-t, --threads <INT>` | Number of threads to use (default: 10) |
| `-F, --force-overwrite` | Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed) |

**Fine-tuning Parameters**

| Parameter | Description |
| --- | --- |
| `-m, --min-perc <FLOAT>` | Minimum percent of reads a sequence must be in to be reported (default: 0.1) |
| `-f, --min-fold <FLOAT>` | Minimum fold over the count expected from the reads' composition for a k-mer to seed a sequence (default: 10) |
| `-d, --max-diff <FLOAT>` | Maximum edits (substitutions + indels) allowed when counting sequences in reads, as a fraction of the sequence's length (default: 0.1) |
| `-k, --kmer-size <INT>` | K-mer size for finding overrepresented sequences, 7-12 (default: 11; smaller finds shorter sequences but with more chance matches) |
| `-l, --max-len <INT>` | Maximum length a found sequence is extended to (default: 300) |
| `-a, --adapters <FILE>` | Fasta of adapter sequences to trim off before searching for overrepresented sequences, in addition to the built-in Illumina ones |
| `--no-end-overlaps` | Add this flag to only count reads that are holding a sequence in full or are fully lying within the searched sequence. Without adding this flag, a read whose end overlaps an end of a searched sequence by at least 20 bases counts too (e.g, a read holding just the start or end of a long sequence) |
| `-n, --no-builtin-adapter-trim` | Don't trim standard Illumina adapters before searching for overrepresented sequences (any given with --adapters are still used) |
| `-M, --max-reads-for-discovery <INT>` | Number of reads (per file) used for finding the overrepresented sequences; counting them is always done across all reads (default: 10,000,000; set 0 to use all) |
<!-- /params -->

---

### bit match-reads

Assigns reads to the reference sequences they match exactly (or nearly exactly, within `--max-edits`). It can be useful for finding which of several highly similar, known references reads came from, where mapping-based approaches struggle with multi-mapping and low MAPQs. Reads matched to exactly one reference are reported as "unique", and reads tied between more than one as "ambiguous".

```bash
bit match-reads -r ref-1.fasta ref-2.fasta -i reads.fastq.gz --circular

# each sequence of a multifasta as its own reference, allowing up to 2 edits, keeping the matched reads
bit match-reads -r variants.fasta --per-seq -i R1.fastq.gz -I R2.fastq.gz -e 2 --write-reads
```

By default each reference file is one reference made up of all of its sequences, named by its file name; with `--per-seq`, each sequence is its own reference. `--circular` treats the references as circular, so reads spanning the origin are matched.

**Outputs** (in `match-reads/` by default): a `summary.txt`, per-reference and per-sequence summary tables (`ref-summary.tsv`, `seq-summary.tsv`), the per-read hits (`read-hits.tsv`), and, with `--write-reads`, the reads uniquely matched to each reference.

<!-- params: bit match-reads -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-r, --refs <FILE(s)> [<FILE(s)> ...]` | Reference fasta file(s). By default, each file is one reference made up of all of its sequences, named by its file name (see --per-seq) |
| `-i, --input-reads <FILE>` | Input reads (read 1 if paired), fastq or fasta, gzipped or not |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-I, --input-reads-2 <FILE>` | Input read 2 file if paired, fastq or fasta, gzipped or not |
| `-o, --output-dir <DIR>` | Directory for output files (default: "match-reads") |
| `-O, --output-prefix <STR>` | String to be prepended to output files (a '-' is automatically added unless it ends in '-' or '_'; default: '') |
| `--per-seq` | Treat each sequence in the input reference fasta(s) as its own reference, named by its sequence name, rather than each file being one reference |
| `-c, --circular` | Treat reference sequences as circular, so reads spanning the origin are matched |
| `-e, --max-edits <INT>` | Maximum edit distance (substitutions + indels) allowed between a read and a reference (default: 0, exact matches only, higher values will slow things down) |
| `--min-frac-of-seq <FLOAT>` | Only count a match if the read is at least this fraction of the length of the sequence it matches (applies to single-end input only; default: 0) |
| `--write-reads` | Write reads uniquely matched to each reference to &lt;prefix&gt;-reads/ |
| `-j, --jobs <INT>` | Number of parallel processes for matching reads (default: 5) |
| `-F, --force-overwrite` | Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed) |
<!-- /params -->

---

### bit ez-screen

Helps detect target genes/regions in assemblies or reads, through its two subcommands.

#### bit ez-screen assembly

Searches assemblies for target sequences, with BLAST for nucleotide targets and DIAMOND for protein targets. Has a detailed help menu (`-H`).

```bash
bit ez-screen assembly -a assembly.fasta -t targets.fasta

# several assemblies, with an already-made BLAST database and a DIAMOND database as the targets
bit ez-screen assembly -a assemblies/*.fasta -t nt-targets-blastdb-prefix prot-targets.dmnd
```

The targets (`-t`) can be any mix of nucleotide targets (a fasta or a BLAST database) and protein targets (a fasta or a DIAMOND database). A target counts as found when a hit covers at least `--min-perc-cov` of it at the minimum percent identity (`--min-nt-perc-id`, `--min-aa-perc-id`), with a relaxed coverage for hits near a contig edge, where the target was likely cut off by the end of the contig (`--min-edge-perc-cov`).

Beyond the summary tables of which targets were found overall and per contig, there are two further steps, both on by default:

* **Region resolution:** hits of different targets at the same place on a contig (e.g., from a target set with several similar versions of a gene) are collapsed into one "region".
* **Island extraction:** a dense cluster of regions on a contig (an "island") is cut out into its own fasta, with some flanking sequence.

**Outputs:** `<prefix>-summary.tsv` (targets by assemblies), and for each assembly the filtered search results, a per-contig hit summary, the region calls, and the extracted islands (the prefix is "ez-screen" by default). The search databases built from fasta targets are kept in a `built-dbs/` subdirectory of the outputs directory.

<!-- params: bit ez-screen assembly -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-a, --assemblies <FILE> [<FILE> ...]` | Assembly files in fasta format |
| `-t, --targets <FILE/PREFIX> [<FILE/PREFIX> ...]` | Nucleotide targets (fasta or BLAST db) and/or protein targets (fasta or DIAMOND db) to search for |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-prefix <STR>` | Output prefix (default: "ez-screen") |
| `-M, --min-perc-cov <INT>` | Minimum percent coverage required of a target (also see --min-edge-perc-cov; default: 75) |
| `--min-nt-perc-id <INT>` | Minimum percent ID for a nucleotide target (default: 75) |
| `--min-aa-perc-id <INT>` | Minimum percent ID for a protein target (default: 65) |
| `-j, --num-jobs <INT>` | Number of parallel nucleotide search jobs to run at once (see --num-threads, these two parameters will be multiplied together). More jobs really only help here when the input fasta is very large, e.g., treating long-reads as contigs. Typically, the default of 5 is good for normal assemblies. (default: 5) |
| `-n, --num-threads <INT>` | Number of threads given to each individual search job (see --num-jobs, these two parameters will be multiplied together). More threads tend to help here only if the target database is very large (default: 2) |
| `--use-megablast` | Use megablast for nucleotide searches instead of blastn (this will help with speed, but at the cost of a lot of sensitivity; not really recommended) |
| `-F, --force-overwrite` | Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed) |

**Fine-tuning Parameters**

| Parameter | Description |
| --- | --- |
| `--hit-merge-gap <INT>` | When counting hits per contig, multiple alignments (HSPs) of the same target separated by up to this many bp are counted as one hit (default: 200) |
| `--min-edge-perc-cov <INT>` | Relaxed minimum percent coverage for a target whose hit is near a contig edge (within --edge-tolerance bp of a contig end), to rescue targets likely truncated by a contig boundary (default: 35) |
| `--edge-tolerance <INT>` | A hit reaching within this many bp of a contig end is treated as 'near' the edge, making it eligible for the relaxed --min-edge-perc-cov threshold (default: 250) |
| `--no-region-resolution` | By default, hits from different targets at the same contig locus are collapsed into a single 'region'. Add this flag to disable this |
| `--region-overlap-frac <FLOAT>` | Two hits at the same contig locus are treated as the same region when they overlap by at least this fraction of the shorter hit's span (default: 0.5) |
| `--no-island-extraction` | By default, a dense cluster of target regions (an 'island') will be extracted into its own fasta based on below parameters. Add this flag to disable this |
| `--island-gap <INT>` | Resolved regions within this many bp of each other on a contig are chained into one island (default: 5000) |
| `--island-contig-floor <INT>` | Islands are only extracted from contigs at least this many bps long (default: 20000) |
| `--island-contig-ratio <FLOAT>` | An island is only extracted if its contig is at least this many times longer than said island (default: 3) |
| `--island-min-span <INT>` | Minimum bps of an island for it to be extracted (default: 2000) |
| `--island-min-regions <INT>` | Minimum number of resolved regions in an island for it to be extracted (default: 3) |
| `--island-buffer <INT>` | When cutting out an island, include this many bp of flanking contig on each side (default: 500) |
| `--assemblies-as-rows` | Add this flag to have the summary table have assemblies as rows and targets as columns |
| `--report-all-targets` | Add this flag to report all targets in the output summary table (even those with 0 hits detected) |
<!-- /params -->

#### bit ez-screen reads

Maps reads (currently paired-end only, with bwa mem) against a set of target genes or regions given as a nucleotide fasta. It reports for each target how many reads mapped to it, their average identity, and the proportion of the target they covered. Only targets passing the minimum coverage and percent-identity thresholds are returned. [Run by snakemake](#general-usage).

```bash
bit ez-screen reads -t targets.fasta -r reads-dir/
```

**Outputs:** `<prefix>-summary.tsv`, and the bam files and logs in `<prefix>-outputs/` (the prefix is "ez-screen" by default). A run that was interrupted picks up where it stopped when run again; a finished one is only replaced with `-F` added. As `bit ez-screen assembly` writes the same output names, neither will run where the other already has outputs with the same prefix, you'd need to give one of them a different `-o`.

<!-- params: bit ez-screen reads -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-t, --targets <FILE>` | Targets you want to search for, e.g. genes/regions (as nucleotide fasta) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-r, --reads-dir <DIR>` | Directory holding the input gzipped reads (default: current directory) |
| `-o, --output-prefix <STR>` | Output prefix (default: "ez-screen") |
| `-M, --min-perc-cov <INT>` | Minimum percent coverage required of a target (default: 80) |
| `-m, --min-perc-id <INT>` | Minimum percent ID for a hit to be counted (default: 80) |
| `-F, --force-overwrite` | Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed) |

**Snakemake Parameters**

| Parameter | Description |
| --- | --- |
| `-j, --jobs <NUM>` | Max number of jobs to run in parallel (default: 10) |
| `--rerun-incomplete` | Re-run jobs whose outputs are marked as incomplete (e.g., from a crashed run) |
| `--dry-run` | Do not execute anything, only show what would be done |
<!-- /params -->

---

## Read QC

### bit filter-foldbacks

Removes fold-back artifacts of PTA/MDA from short Illumina reads (the default) or PacBio HiFi reads (`--hifi`). Has a detailed help menu (`-H`).

```bash
bit filter-foldbacks -i R1.fastq.gz -I R2.fastq.gz -o filtered

bit filter-foldbacks --hifi -i hifi-reads.fastq.gz -o filtered
```

The most common artifact of PTA (and frequent in MDA) is a fold-back, where partway through being copied, the molecule folds back on itself and the polymerase carries on copying the strand it just made. The read then holds a stretch of sequence followed by its own reverse complement. This program cuts reads with such a fold down to their longer arm. With paired reads, pairs whose fragment folded back between the mates have both mates written as single reads (because they don't form a proper pair orientation-wise).

**How it works (short reads)**

Each read, or each pair, is checked two ways with k-mers (13-mers by default):

1. *A fold within a read:* there are at least `--min-shared` k-mers (16 by default) whose reverse complement is also in the same read. The read is cut to its longer arm, ending where that arm's paired stretch ends, so the join and anything unpaired beside it go. It's then checked again, as a read can fold more than once.
2. *A fold between the mates of a pair:* read 2 holds at least `--min-shared` of read 1's k-mers in the same orientation. The unpaired sequence is trimmed from both, and the remaining pieces are written as individual reads.

**How it works (`--hifi`)**

For each read, about 1 in 4 21-mers are used as anchors. A read is taken to have a fold if 5 or more anchors that appear both forward and reverse-complemented agree on where the read "turns", and those pairs make up at least a quarter of the anchors on the read's shorter side of the turn (which helps tell amplification artifacts from real inverted repeats). A folded read is cut to its longer arm and checked again. The reads are gone through once before any are cut, to find folds that are at inverted repeats in the genome itself: where most of the reads folding at a place (and at least 3) continue past both arms, with the arms ending at about the same length. Those folds are left whole. `--kmer-size` and `--min-shared` aren't used in this mode.

**Outputs** (in `filter-foldbacks/` by default): pairs with neither signature go as they are to the filtered R1/R2 files; both mates of a pair with either go to a foldback-mates file as single reads; cut pieces under `--min-length` are dropped. A `summary.tsv` reports what was found.

<!-- params: bit filter-foldbacks -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-reads <FILE>` | Input reads (read 1 if paired), fastq or fasta, gzipped or not |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-I, --input-reads-2 <FILE>` | Input read 2 file if paired, fastq or fasta, gzipped or not |
| `--hifi` | Add this flag if the input are pacbio hifi reads (run with -H for detailed help) |
| `-o, --output-dir <DIR>` | Directory for output files (default: "filter-foldbacks") |
| `-O, --output-prefix <STR>` | Prefix for the output file names (a '-' is automatically added unless it ends in '-' or '_'). With a prefix specified here, the output directory may already exist, e.g., holding other samples' output (default: none) |
| `-t, --threads <INT>` | Number of threads to use (default: 10) |
| `-F, --force-overwrite` | Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed) |

**Fine-tuning Parameters**

| Parameter | Description |
| --- | --- |
| `-m, --min-length <INT>` | Minimum length of a read cut at a fold for it to be kept (default: 50; 100 with --hifi) |
| `-k, --kmer-size <INT>` | K-mer size for finding folds in short reads, 5-31 (default: 13). Not used with --hifi |
| `-s, --min-shared <INT>` | Shared k-mers needed to call a fold in short reads, within a read or between mates (default: 16). Lower catches more fold-backs but also potentially more, legit short inverted repeats real genomes carry. Not used with --hifi |
<!-- /params -->

---

## Fasta utilities

### bit fasta

A set of subcommands for common operations on fasta files. Several of them read from stdin when no input file is given, so they can sit in a pipe.

#### bit fasta calc-gc

Returns the GC content of a nucleotide fasta, per sequence or per sliding window.

```bash
bit fasta calc-gc input.fasta

# in 1,000-bp windows stepping 100 bp
bit fasta calc-gc input.fasta -w 1000 -s 100 -o gc-windows.tsv
```

<!-- params: bit fasta calc-gc -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE>` | Input fasta file or stdin if none provided |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-tsv <FILE>` | Name of output tsv file (default: "gc-out.tsv"; when there is only one input sequence and no window size set, this is only written if specified) |
| `-w, --window-size <INT>` | Sliding window size; if set, GC is calculated per window across each sequence |
| `-s, --step-size <INT>` | Step size between windows; only used when -w is set (default: 10) |
<!-- /params -->

#### bit fasta calc-var-in-msa

Takes an alignment in fasta format and returns the Shannon uncertainty of each column (using [scikit-bio](https://scikit.bio/docs/dev/generated/skbio.alignment.TabularMSA.conservation.html)). In the output, a "variation" of 0 means the same character in all sequences at that position (highest conservation), and 1 means equal probability of any character (greatest variability); the "conservation" column is the inverse. Any ambiguous bases or residues are converted to gap characters.

```bash
bit fasta calc-var-in-msa alignment.fasta -o variation.tsv
```

<!-- params: bit fasta calc-var-in-msa -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE>` | Input fasta file or stdin if none provided |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-tsv <FILE>` | Name of output tab-separated file (default: "variation.tsv") |
| `-t, --type {Protein,DNA,3Di}` | Molecule type (default: "Protein") |
| `-g, --gap-treatment {include,nan,ignore,error}` | How to treat gaps (default: "include") |
| `-j, --jobs <INT>` | Number of parallel processes to use (default: 5) |
<!-- /params -->

#### bit fasta count

Returns the total number of characters if the input holds a single sequence, or summary stats of the sequence lengths if it is a multifasta. With an output file given, it also writes a 2-column table of each header and its sequence length.

```bash
bit fasta count input.fasta

bit fasta count input.fasta -o seq-lengths.tsv
```

<!-- params: bit fasta count -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE>` | Input fasta file or stdin if none provided |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-tsv <FILE>` | Name of output tab-delimited file if you want all sequence lengths written out |
<!-- /params -->

#### bit fasta extract-by-coords

Cuts out the wanted stretches of the sequences in a fasta file, given either a bed file of them or a single region inline.

```bash
bit fasta extract-by-coords -i input.fasta -b targets.bed

bit fasta extract-by-coords -i input.fasta -b contig-3 500 1200
```

The coordinates are 0-based and half-open, as in bed files, so `contig-3 500 1200` is the 700 bases from the 501st through the 1,200th.

<!-- params: bit fasta extract-by-coords -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-fasta <FILE>` | Input fasta file |
| `-b, --bed BED [BED ...]` | Either a tab-delimited bed file (3 columns - contig, start, end - no header, 0-based half-open counting), or three space-delimited values specifying a single region inline: contig start end (same 0-based half-open counting) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-fasta <FILE>` | Output fasta file (default: "extracted-seqs.fasta") |
<!-- /params -->

#### bit fasta extract-by-headers

Extracts the sequences with the given headers, or, with `--inverse`, all the others.

```bash
bit fasta extract-by-headers -i input.fasta -H contig-1 contig-2

bit fasta extract-by-headers -i input.fasta -f wanted-headers.txt -o wanted.fasta

# dropping some sequences rather than keeping them
bit fasta extract-by-headers -i input.fasta -f unwanted-headers.txt --inverse
```

> **Note:** in this subcommand `-H` is `--headers`, not a detailed help menu.

<!-- params: bit fasta extract-by-headers -->
**Required Parameters (choose one of `--headers` or `--file-with-headers`)**

| Parameter | Description |
| --- | --- |
| `-i, --input-fasta <FILE>` | Input fasta file |
| `-f, --file-with-headers <FILE>` | File with headers of sequences (one header per line) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-fasta <FILE>` | Output fasta file (default: "extracted-seqs.fasta") |
| `--inverse` | If specified, we will extract all sequences [bold]other[/bold] than the provided headers (default: False) |
<!-- /params -->

#### bit fasta extract-by-primers

Returns a multifasta of the sequences a forward and reverse primer would amplify (the primers included). Primers should be given 5'->3' as they would be ordered, and IUPAC degenerate bases are supported.

```bash
bit fasta extract-by-primers -i input.fasta -f GTGCCAGCMGCCGCGGTAA -r GGACTACHVGGGTWTCTAA

# allowing up to 2 differences with each primer
bit fasta extract-by-primers -i input.fasta -f GTGCCAGCMGCCGCGGTAA -r GGACTACHVGGGTWTCTAA -m 2
```

Each primer site is paired only with its nearest correctly oriented partner, so multi-copy targets (e.g., rRNA operons) give one product per copy. The primers may overlap each other on the target.

<!-- params: bit fasta extract-by-primers -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-fasta <FILE>` | Input fasta file |
| `-f, --forward-primer <STR>` | Forward primer sequence |
| `-r, --reverse-primer <STR>` | Reverse primer sequence |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-fasta <FILE>` | Output fasta file (default: "extracted-seqs.fasta") |
| `-m, --max-mismatches {0,1,2}` | Maximum number of differences (mismatches or indels) allowed between the primer and the target sequence (default: 0) |
| `-L, --max-amplicon-length <INT>` | Maximum length of an amplicon to report, including primers; 0 for no limit (default: 10000) |
<!-- /params -->

#### bit fasta filter-by-length

Filters the sequences of a fasta file by minimum and/or maximum length.

```bash
bit fasta filter-by-length -i input.fasta -m 1000 -o filtered.fasta
```

<!-- params: bit fasta filter-by-length -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-fasta <FILE>` | Input fasta file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Name of output fasta file (default: "filtered.fasta") |
| `-m, --min-length <INT>` | Minimum length retained |
| `-M, --max-length <INT>` | Maximum length retained |
<!-- /params -->

#### bit fasta modify-headers

Renames the headers of a fasta file, either all to the same text with a number added to keep them unique (`-w`), or by adding a prefix (`-p`) or suffix (`-s`) to the existing ones.

```bash
# headers become contig_1, contig_2, ...
bit fasta modify-headers -i input.fasta -w contig

# sample-1_ put in front of each existing header
bit fasta modify-headers -i input.fasta -p sample-1_
```

<!-- params: bit fasta modify-headers -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-fasta <FILE>` | Input fasta file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-fasta <FILE>` | Output fasta file (default: "modified-headers.fasta") |
| `-w, --wanted-text <STR>` | Base name to give seqs when renaming to "&lt;wanted-text&gt;_&lt;n&gt;" (default: "s") |
| `-p, --prefix <STR>` | Prepend this text to the original header (include separator if you want one; cannot be combined with --wanted-text) |
| `-s, --suffix <STR>` | Append this text to the original header (include separator if you want one; cannot be combined with --wanted-text; enter as -s='-suffix' if wanting a dash at the front) |
<!-- /params -->

#### bit fasta remove-wraps

Removes line wraps from a fasta file, so that each sequence is on a single line. Writes to stdout unless an output file is given.

```bash
bit fasta remove-wraps input.fasta > unwrapped.fasta
```

<!-- params: bit fasta remove-wraps -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE>` | Input fasta file or stdin if none provided |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-fasta <FILE>` | Output fasta file (default: stdout) |
<!-- /params -->

#### bit fasta to-bed

Makes a bed file from a fasta file, with one line per sequence spanning its full length.

```bash
bit fasta to-bed input.fasta -o output.bed
```

<!-- params: bit fasta to-bed -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE>` | Input fasta file or stdin if none provided |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Name of output bed file (default: "output.bed") |
<!-- /params -->

#### bit fasta to-genbank

Makes a file in minimal GenBank format from a nucleotide fasta file.

```bash
bit fasta to-genbank input.fasta -o output.gb
```

<!-- params: bit fasta to-genbank -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE>` | Input fasta file or stdin if none provided |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Output genbank file (default: "output.gb") |
<!-- /params -->

---

## Assembly-related

### bit assemble

Runs a short-read assembly workflow (paired-end only currently), with optional quality trimming/filtering ([fastp](https://github.com/OpenGene/fastp)) and read-depth normalization ([`bit normalize-reads`](#bit-normalize-reads)) ahead of assembly with [megahit](https://github.com/voutcn/megahit) (the default) or [SPAdes](https://github.com/ablab/spades). Has a detailed help menu (`-H`), and is [run by snakemake](#general-usage).

```bash
# one sample
bit assemble -1 R1.fastq.gz -2 R2.fastq.gz

# every sample in a directory, quality-trimmed and normalized first
bit assemble -r reads-dir/ --run-fastp --normalize -t 8 -j 4

# an isolate, with spades
bit assemble -1 R1.fastq.gz -2 R2.fastq.gz -a spades --isolate
```

With a reads directory (`-r`), the gzipped fastq files in it are paired by their R1/R2 designations, the sample ID being what comes before it (e.g., "sample-1" for `sample-1_R1.fastq.gz` and `sample-1_R2.fastq.gz`). The assemblies are written to the output directory (`assembly/` by default).

<!-- params: bit assemble -->
**Required Parameters (choose one input method)**

| Parameter | Description |
| --- | --- |
| `-1, --read-1 <FILE>` | Input read 1 file (gzipped fastq format; good for when you have one sample; incompatible with --reads-dir) |
| `-2, --read-2 <FILE>` | Input read 2 file (gzipped fastq format; good for when you have one sample; incompatible with --reads-dir) |
| `-r, --reads-dir <DIR>` | Directory containing gzipped read files (helpful when you have multiple samples; incompatible with -1 and -2) |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-dir <DIR>` | Directory for the output files (default: 'assembly/') |
| `-t, --threads <INT>` | Number of threads/cpus to pass to QC and assembly commands (default: 1; may be multiplied by number of snakemake jobs) |
| `--run-fastp` | Run fastp quality trimming/filtering |
| `--normalize` | Normalize read depth (uses `bit normalize-reads`) |
| `-a, --assembler {megahit,spades}` | Assembler to use (default: megahit) |
| `--isolate` | Run assembly in '--isolate' mode rather than '-- meta' (spades assembler only) |
| `--setup-envs-only` | Only set up the conda environment this uses (bit- assemble), e.g. ahead of a run on a machine without internet access |

**Normalization Parameters**

| Parameter | Description |
| --- | --- |
| `--normalize-target-depth <INT>` | Read depth to normalize to (default: 100) |
| `--normalize-memory <FLOAT>` | With --normalize: memory (in GB) for normalizing each sample, passed to `bit normalize-reads --memory` (default: sized from the input; cannot be combined with --normalize-max-memory) |
| `--normalize-max-memory <FLOAT>` | With --normalize: the maximum memory (in GB) for normalizing each sample, passed to `bit normalize- reads --max-memory` (default: 90% of the machine's free memory, split between the samples being run at the same time) |

**Assembly Parameters**

| Parameter | Description |
| --- | --- |
| `--min-contig-len <INT>` | Minimum contig length to report (default: 500) |
| `-m, --memory <MEM>` | Memory setting (may be multiplied by number of snakemake jobs) For megahit: max memory to use (default: '20e9'); may be a fraction (e.g., '0.5') or bytes (e.g., '20e9' would be 20 GB) For spades: max memory in Gb (terminates if exceeded; default: '250') |

**Snakemake Parameters**

| Parameter | Description |
| --- | --- |
| `-j, --jobs <NUM>` | Max number of jobs to run in parallel (default: 10) |
| `--rerun-incomplete` | Re-run jobs whose outputs are marked as incomplete (e.g., from a crashed run) |
| `--dry-run` | Do not execute anything, only show what would be done |
<!-- /params -->

---

### bit normalize-reads

Normalizes read depth (e.g., prior to assembly). With its default settings it is geared towards retaining low-abundance sequence while also handling recurrent errors when thinning out high-abundance sequence. Has a detailed help menu (`-H`).

```bash
bit normalize-reads -i R1.fastq.gz -I R2.fastq.gz -o normalized

# every sample in a directory
bit normalize-reads -r reads-dir/

# to a depth of 50 rather than 100
bit normalize-reads -i R1.fastq.gz -I R2.fastq.gz -d 50
```

**Purpose**

One of my favorites, bbnorm, keeps or drops a read roughly based on its median k-mer depth. This means, by design, a read that holds some sequence from a rare genome or minority variant, and also holds a larger stretch of sequence shared with a more abundant genome, will likely be dropped (losing that rare sequence). `bbnorm mindepth=1` can help with that, but run that way it also keeps many more of the error-carrying reads from high-abundance genomes than its default mode does, which can lead to more errors in the assemblies and possible fragmentation of the high-abundance buggers. This program tries to cover both of those scenarios in one default mode, while being 6-10x faster.

**How it works**

The reads are read twice, with standard Illumina adapters, adapter read-through (if paired-end), and poly-G tails trimmed off in both passes (`--no-adapter-trimming` turns this off).

The first pass counts how many reads hold each k-mer (counting exact duplicates only once, so the errors they share don't pass for sequence seen in two reads).

The second pass judges and writes. K-mers in fewer than `--min-reads` reads, k-mers far less abundant than the k-mers around them, and k-mers that are well-covered but seen almost entirely on one strand and well under the depth around them (which are likely systematic errors, like Illumina GGC) are considered error k-mers, and don't contribute to the read's k-mer-based depth.

A k-mer seen in too few reads but with every base at Q20 or above is taken for rare sequence rather than an error, so the read is kept for it (it still counts as an error for holding back reads with errors, mentioned below). This is only done when the quality scores actually tell errors from the rest: if suspected error k-mers are above Q20 nearly as often as the other k-mers, quality scores aren't used at all.

A read's depth is the read count of the k-mer at the 25th percentile (`--novel-fraction`) of its k-mers' counts. A read with its depth at or under `--target-depth` is kept. Reads over it are thinned to about the target: each is kept with a probability of about target / its depth, and reads holding a k-mer judged to be a likely error are kept at a tenth of the rate of those without one.

> **Note:** `--target-depth` is read depth, the normal coverage of the sequence, not k-mer depth. The k-mer depth used under the hood comes from `--kmer-size` and the reads' length.

**Outputs** (in `normalized-reads/` by default), each named starting with the sample ID (the part of the input file names before R1/R2), or with `-O` if given:

* `normalized_R1.fastq.gz` and `normalized_R2.fastq.gz` (or just `normalized.fastq.gz` if single-end)
* `summary.txt`
* with `--depth-table`, `depths.tsv.gz`, listing each kept read's typical k-mer depth in the whole input
* with `--detailed-summary-table`, `detailed-summary.tsv`, with more of the run's measures

<!-- params: bit normalize-reads -->
**Required Parameters (choose one input method)**

| Parameter | Description |
| --- | --- |
| `-i, --input-reads <FILE>` | Input reads (read 1 if paired), fastq or fasta, gzipped or not (-i or -r is required) |
| `-r, --reads-dir <DIR>` | Directory of gzipped fastq files (.fastq.gz or .fq.gz) to normalize, mates are paired by their R1/R2 designations (e.g., sample-1_R1.fastq.gz and sample-1_R2.fastq.gz); each sample's outputs are named starting with its unique file prefix (-i or -r is required) |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-I, --input-reads-2 <FILE>` | Input read 2 file if paired, fastq or fasta, gzipped or not |
| `--single-end` | Set this flag if the reads are single-end (when passing inputs through --reads-dir) |
| `-d, --target-depth <INT>` | Read depth to normalize to (default: 100) |
| `-o, --output-dir <DIR>` | Directory for output files (default: "normalized-reads") |
| `-O, --output-prefix <STR>` | Name to prepend to output files (default: the input's sample ID, e.g., 'sample-1' from sample-1_R1.fastq.gz; with -r, each sample's outputs always start with its own sample ID,and this is added in front of it if set) |
| `-t, --threads <INT>` | Number of threads to use (default: 10) |
| `-F, --force-overwrite` | Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed) |

**Fine-tuning Parameters**

| Parameter | Description |
| --- | --- |
| `-m, --memory <FLOAT>` | Memory (in GB) to be used for the run (default: sized from the input during counting, up to 90% of the machine's free memory, or whatever --max-memory is set to) |
| `-M, --max-memory <FLOAT>` | The maximum amount of memory (in GB) that will be used for the run (still sized from the input during counting, but won't go higher than this; cannot be combined with --memory) |
| `--depth-table` | Also write each kept read's k-mer depth (depths.tsv.gz) |
| `--detailed-summary-table` | Also write a table of the run's measures (detailed-summary.tsv), more than summary.txt holds |
| `-k, --kmer-size <INT>` | K-mer size, odd, 15-31 (default: 25) |
| `--density <INT>` | About 1 in this many k-mers are used (default: 2; 1 uses every k-mer) |
| `--novel-fraction <FLOAT>` | Share of a read's (or pair's) least-covered k-mers its depth is judged by (default: 0.25, or 0.1 with --retain-more-rare-variants) |
| `--min-reads <INT>` | Reads a k-mer needs to be in to be potentially trusted rather than assumed to be an error (default: 2; 'potentially' because --error-share is at play also) |
| `--error-share <FLOAT>` | A k-mer seen under this proportion as often as its neighboring k-mers is judged an error (0-1; default: 0.01). Raising it can help drop recurrent errors at very high depth, at the cost of potentially losing low-abundance variants |
| `--retain-more-rare-variants` | Keep more reads carrying minority variants: reads are judged by their 10% least-covered k-mers (unless --novel-fraction is given). Closely related strains may assemble as blended contigs |
| `--no-adapter-trimming` | Add this flag to skip trimming adapters (built-in Illumina adapters, any other the read pairs show where mates overlap past a short insert) and poly-G tails. Trimming is fast and probably best just left on: untrimmed adapters can wreak havoc on the assembly |
<!-- /params -->

---

### bit summarize-assembly

Prints general summary stats for one or more assemblies in fasta format (number of contigs, total length, GC content, N50 and L50, and so on). With an output file given, the stats are written there as a tsv instead of printed. "Ambiguous characters" is the total count of any letter that isn't A, T, C, or G.

```bash
bit summarize-assembly assembly.fasta

# many at once, one row per assembly
bit summarize-assembly assemblies/*.fasta -o assembly-summaries.tsv -t
```

<!-- params: bit summarize-assembly -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE(s)> [<FILE(s)> ...` | Input assembly file(s) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-tsv <FILE>` | Name of output tsv file (if none provided, prints to screen) |
| `-t, --transpose-output-tsv` | Set this flag if we want to have the output table have genomes as rows rather than columns. |
| `-j, --jobs <INT>` | Number of assemblies to summarize in parallel when multiple are provided (default: 10) |
<!-- /params -->

---

### bit characterize-genomes

Summarizes genome assemblies in one table: assembly summary stats, estimated completeness and redundancy, and taxonomy. Has a detailed help menu (`-H`), and is [run by snakemake](#general-usage).

  - [`bit summarize-assembly`](#bit-summarize-assembly) for assembly summary stats
  - [checkm2](https://github.com/chklovski/CheckM2#checkm2) for estimating quality of bacteria/archaea
  - [GTDB-tk](https://github.com/Ecogenomics/GTDBTk#gtdb-tk) for assigning taxonomy of bacteria/archaea
  - [eukcc](https://github.com/Finn-Lab/EukCC#eukcc) for estimating quality of eukarya (with `--euk`)
  - the same taxonomy as [`bit classify-seqs`](#bit-classify-seqs) (bit-tax-db) for eukarya (with `--euk`), each genome classified as a whole: from the k-mers of all its contigs together when it shares enough of them with a reference genome, otherwise from all its proteins (as called by eukcc)

```bash
bit characterize-genomes -g genomes-dir/

# eukaryotic genomes, with a different file extension
bit characterize-genomes -g genomes-dir/ -x .fa --euk
```

The genomes directory should hold uncompressed fasta files, whose extension is given with `-x` (".fasta" by default). The reference databases are set up the first time they are needed (see [Reference databases](workflows.md#reference-databases); `--setup-dbs-only` sets up just what a run would use). GTDB-Tk can need over 150 GB of memory and only runs on Linux; on a Mac the taxonomy comes from `bit classify-seqs` instead (see [Memory](workflows.md#memory)).

**Outputs**

The output directory (`characterize-genomes-outputs/` by default) holds `genome-summaries.tsv`, one row per genome, in the same format as the metagenomics workflow's MAG overview table: assembly summary stats, estimated completeness and redundancy, and the taxonomy by rank ("NA" where there is none), ordered by taxonomy, e.g.:

```
Assembly         Total contigs  Total length  GC content  Maximum contig length  N50     L50  Num. contigs >= 10000  Num. contigs >= 50000  Num. contigs >= 100000  est. completeness  est. redundancy  domain    phylum          class          order             family           genus          species
GCF_000336935.1  109            4199784       63.45       402253                 105665  10   52                     26                     11                      98.88              2.24             Archaea   Halobacteriota  Halobacteria   Halobacteriales   Halococcaceae    Halococcus     Halococcus salifodinae
GCF_022743825.1  46             2095693       41.87       134644                 83489   10   39                     16                     7                       96.06              0.06             Bacteria  Bacillota       Negativicutes  Veillonellales    Veillonellaceae  Veillonella_A  Veillonella_A seminalis
```

The full outputs of the programs run are removed once the table is made unless `--keep-all-files` is given.

<!-- params: bit characterize-genomes -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-g, --genomes-dir <DIR>` | Directory holding the genome fasta files (not gzipped) |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-dir <DIR>` | Directory for the outputs (default: 'characterize-genomes-outputs/') |
| `-d, --ref-dbs-dir <DIR>` | Directory holding the reference databases (default: the one in the BIT_REF_DBS_DIR variable, set with `bit data locations set`) |
| `-x, --assembly-extension <STR>` | Extension of the genome fasta files (default: .fasta) |
| `--euk` | Specify this flag if the input genomes are eukaryotic |
| `-t, --threads <INT>` | Number of threads per job for the steps that use multiple (may be multiplied by --jobs; default: 8) |
| `--output-prefix <STR>` | Prefix added to the name of the output table (a '-' is automatically added unless it ends in '-' or '_') |
| `--keep-all-files` | Keep the full outputs of the programs run rather than only the summary table |
| `--setup-dbs-only` | Only download and set up the reference databases this run would use |

**Taxonomic-assignment Parameters**

| Parameter | Description |
| --- | --- |
| `--genome-min-containment <FLOAT>` | Minimum fraction of a genome's sampled k-mers a reference genome must hold for the genome to be assigned to that reference's species from k-mers (used with --euk, and when GTDB-Tk isn't available; default: 0.4) |
| `--identity-cutoffs <STR>` | Minimum percent identity of a gene's best protein hit for it to support a species, genus, or family taxonomic assignment (comma-separated; default: 95,80,60) |

**Run Parameters**

| Parameter | Description |
| --- | --- |
| `-c, --config-file <FILE>` | Config file with settings for the workflow (as written by a previous run); settings given as flags take priority over it |
| `--memory <GB>` | Max memory any jobs running simultaneously may use, in GB (default: all of this machine's memory); jobs are only started while they fit, and a run with a step needing more than this stops before anything runs (not used when the jobs go to a cluster through a snakemake executor or profile) |
| `--conda-prefix <DIR>` | Where the workflow's conda environments are created and re-used (default: ${CONDA_PREFIX}/envs) |
| `--gtdbtk-scratch-dir <DIR>` | Directory GTDB-Tk's pplacer step can use for scratch space instead of memory (slower, but needs far less memory; not used by default; lower --gtdbtk-mem to match) |
| `--checkm2-mem <INT>` | checkm2 memory in MB (default: 16000) |
| `--gtdbtk-mem <INT>` | GTDB-Tk memory in MB (default: 175000) |
| `--eukcc-mem <INT>` | EukCC memory in MB (default: 50000) |
| `--search-mem <INT>` | DIAMOND protein search memory in MB (default: 32000) |
| `--classify-seqs-mem <INT>` | k-mer lookup and taxonomic-assignment memory in MB (default: 40000) |

**Snakemake Parameters**

| Parameter | Description |
| --- | --- |
| `-j, --jobs <NUM>` | Max number of jobs to run in parallel (default: 10) |
| `--rerun-incomplete` | Re-run jobs whose outputs are marked as incomplete (e.g., from a crashed run) |
| `--dry-run` | Do not execute anything, only show what would be done |
<!-- /params -->

---

### bit classify-seqs

Assigns taxonomy to each sequence in one or more fasta files, e.g. assembled contigs, or high-quality long reads such as PacBio HiFi. The reference ([bit-tax-db](https://github.com/AstrobioMike/bit-tax-db), `bit data get tax-db`) holds GTDB bacteria and archaea and NCBI eukaryotes and viruses. Has a detailed help menu (`-H`), and is [run by snakemake](#general-usage).

  - [pyrodigal](https://github.com/althonos/pyrodigal) for gene prediction (Prodigal's, run within bit): in metagenomic mode for sequences, and with `--genomes` trained on each genome (in metagenomic mode for one with less than 100 kb to train on, as Prodigal recommends)
  - [DIAMOND](https://github.com/bbuchfink/diamond) for searching the genes against the reference proteins (one search for all inputs)
  - [sourmash](https://sourmash.readthedocs.io/) for sampling each sequence's k-mers (k=31), compared against those of the reference genomes

```bash
bit classify-seqs -f assembly-1.fasta assembly-2.fasta

# each fasta file classified as a whole (genomes, MAGs or bins)
bit classify-seqs -f MAGs-dir/ --genomes
```

`-f` takes one fasta file, several (space-delimited), or a directory holding them (uncompressed; extensions .fasta, .fa, .fna, .fas or .fsa). Each sequence is assigned a species when a reference genome holds enough of its sampled k-mers (`--min-containment`, 0.65 by default, which is roughly 98.6% nucleotide identity); otherwise its taxonomic assignment comes from its genes: each gene is assigned the lowest common ancestor of its best protein hits, limited by how similar they are (species, genus and family need at least 95%, 80% and 60% identity by default; see `--identity-cutoffs`), and the sequence takes the deepest assignment its genes agree on. Genes are only searched for the sequences their k-mers didn't assign, so when every sequence gets a species from its k-mers there is no protein search at all.

`--genomes` classifies each fasta file as a whole instead (a genome, MAG or bin): the sampled k-mers of all its contigs are pooled, and all its genes vote together. A whole genome has thousands of sampled k-mers, so a lower share is a solid signal: a species is assigned from k-mers when a reference genome holds at least 40% of them (`--genome-min-containment`). That value made no wrong species call for 46 benchmark genomes whose own species was hidden from the reference (sister species reached 37%), while calling 45 of the 46 right with it present; 20% (about 95% identity) mixed up close species. The same whole-genome classification gives the taxonomy of eukaryotic genomes in [`bit characterize-genomes --euk`](#bit-characterize-genomes), and of MAGs and genomes on macOS, where GTDB-Tk doesn't run.

The reference database is large (~97 GB to download, ~160 GB unpacked); it is set up the first time it is needed, in the reference-database directory (see [Reference databases](workflows.md#reference-databases)).

**Outputs**

With `--genomes`, one table, `genome-taxonomies.tsv`, with a row per input fasta (its name, the taxonomy by rank, and what made the call). Otherwise one table per input fasta, with one row per sequence: its ID, the taxonomy by rank ("NA" below the deepest rank assigned), and what made the call (`called_by`: "k-mers", "proteins" or "none"), e.g.:

```
seq_id     domain    phylum           class                order              family              genus          species                 called_by
contig_1   Bacteria  Pseudomonadota   Gammaproteobacteria  Enterobacterales   Enterobacteriaceae  Escherichia    Escherichia coli        k-mers
contig_2   Bacteria  Bacillota        Bacilli              Lactobacillales    Streptococcaceae    Streptococcus  NA                      proteins
```

The called genes, search results and sketches are removed once the tables are made unless `--keep-all-files` is given.

<!-- params: bit classify-seqs -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-f, --fasta-files <PATH> [<PATH> ...]` | The fasta file(s) of the sequences to classify: one, several (space-delimited), or a directory holding them (files ending with .fasta, .fa, .fna, .fas, or .fsa are taken from a directory) |

**General Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-dir <DIR>` | Directory for the outputs (default: 'classify-seqs-outputs/') |
| `--genomes` | Classify each fasta file as a whole (a genome, MAG or bin): the k-mers of all its contigs pooled, and all its genes voting together (its k-mer threshold is in the -H menu). Writes one table, 'genome-taxonomies.tsv', with a row per file |
| `-d, --ref-dbs-dir <DIR>` | Directory holding the reference databases (default: the one in the BIT_REF_DBS_DIR variable, set with `bit data locations set`) |
| `-t, --threads <INT>` | Number of threads per job for the steps that use multiple (may be multiplied by --jobs; default: 8) |
| `--keep-all-files` | Keep the intermediate files (called genes, search results, sketches) rather than only the output tables |
| `--setup-dbs-only` | Only download and set up the reference databases this run would use |
| `--setup-envs-only` | Only set up the conda environments this run would use (e.g. ahead of a run on a machine without internet access) |

**Taxonomic-assignment Parameters**

| Parameter | Description |
| --- | --- |
| `--min-containment <FLOAT>` | Minimum fraction of a sequence's sampled k-mers a reference genome must hold for the sequence to be assigned to that reference's species from k-mers (default: 0.65) |
| `--genome-min-containment <FLOAT>` | The same as --min-containment, except here for a genome to be taxonomically classified at the species level by k-mers (used with --genomes; default: 0.4) |
| `--identity-cutoffs <STR>` | Minimum percent identity of a gene's best protein hit for it to support a species, genus, or family taxonomic assignment (comma-separated; default: 95,80,60) |

**Run Parameters**

| Parameter | Description |
| --- | --- |
| `-c, --config-file <FILE>` | Config file with settings for the workflow (as written by a previous run); settings given as flags take priority over it |
| `--memory <GB>` | Max memory any jobs running simultaneously may use, in GB (default: all of this machine's memory); jobs are only started while they fit, and a run with a step needing more than this stops before anything runs (not used when the jobs go to a cluster through a snakemake executor or profile) |
| `--conda-prefix <DIR>` | Where the workflow's conda environments are created and re-used (default: ${CONDA_PREFIX}/envs) |
| `--search-mem <INT>` | DIAMOND protein search memory in MB (default: 32000) |
| `--classify-seqs-mem <INT>` | k-mer lookup and taxonomic-assignment memory in MB (default: 40000) |

**Snakemake Parameters**

| Parameter | Description |
| --- | --- |
| `-j, --jobs <NUM>` | Max number of jobs to run in parallel (default: 10) |
| `--rerun-incomplete` | Re-run jobs whose outputs are marked as incomplete (e.g., from a crashed run) |
| `--dry-run` | Do not execute anything, only show what would be done |
<!-- /params -->

---

## GenBank-format utilities

### bit genbank

A set of subcommands for pulling different information and sequences out of GenBank files. Each takes the GenBank file with `-i` and an output prefix with `-o` ("extracted" by default).

#### bit genbank to-AA-seqs

Extracts the amino-acid sequences of complete coding sequences. It leaves out gene calls that: are noted as "frameshifted", "internal stop", "incomplete", or "pseudo"; have a location containing "join" (spanning multiple contigs) or "<" or ">" (running off a contig); or have an overlapping translation frame ("transl_except").

```bash
bit genbank to-AA-seqs -i input.gbff
```

<!-- params: bit genbank to-AA-seqs -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-genbank <FILE>` | Input GenBank file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-prefix <STR>` | Output prefix (default: "extracted") |
<!-- /params -->

#### bit genbank to-cds-tsv

Writes a tab-delimited table of basic info for every CDS feature: its gene, protein_id, locus_tag, and product.

```bash
bit genbank to-cds-tsv -i input.gbff
```

<!-- params: bit genbank to-cds-tsv -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-genbank <FILE>` | Input GenBank file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-prefix <STR>` | Output prefix (default: "extracted") |
<!-- /params -->

#### bit genbank to-cds-seqs

Extracts the nucleotide sequences of complete CDS features, leaving out the same gene calls as [`bit genbank to-AA-seqs`](#bit-genbank-to-aa-seqs).

```bash
bit genbank to-cds-seqs -i input.gbff
```

<!-- params: bit genbank to-cds-seqs -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-genbank <FILE>` | Input GenBank file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-prefix <STR>` | Output prefix (default: "extracted") |
<!-- /params -->

#### bit genbank to-fasta

Extracts the full nucleotide sequences as a fasta file.

```bash
bit genbank to-fasta -i input.gbff
```

<!-- params: bit genbank to-fasta -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-genbank <FILE>` | Input GenBank file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-prefix <STR>` | Output prefix (default: "extracted") |
<!-- /params -->

---

## Taxonomy and lineage helpers

### bit kraken2

Subcommands for working with [kraken2](https://github.com/DerrickWood/kraken2) (or bracken) reports.

#### bit kraken2 tax-summary

Takes one or more kraken2 (or bracken) reports and makes a combined table with full-lineage information, counts, and percentages. The lineages are built directly from the report files.

```bash
bit kraken2 tax-summary -i kraken2.report

# several samples in one table, with the names wanted for them
bit kraken2 tax-summary -i sample-1.report sample-2.report -s sample-1 sample-2 -o tax-summary.tsv
```

Completely unclassified reads are reported as "Unclassified" at each rank. A row with NA for all ranks is likely from something like "cellular organisms" or "root"; check the taxid in the original report to find out.

<!-- params: bit kraken2 tax-summary -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-reports <FILE(s)> [<FILE(s)> ...]` | Input kraken2 or bracken report file(s) (space-delimited if multiple) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-s, --sample-names <NAME(s)> [<NAME(s)> ...]` | Wanted sample name(s) (space-delimited if multiple); must match the order of the input files (by default uses the basename of each input file up to the last period) |
| `-o, --output-tsv <FILE>` | Output TSV file (default: tax-summary.tsv) |
<!-- /params -->

#### bit kraken2 tax-plots

Takes a kraken2 report and makes a bar plot at each rank of the most abundant taxa, or of those above a set percent of reads.

```bash
bit kraken2 tax-plots -i kraken2.report

# every taxon with at least 1% of the reads, rather than the top 10
bit kraken2 tax-plots -i kraken2.report -p 1 -o sample-1
```

<!-- params: bit kraken2 tax-plots -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-kraken2-report <FILE>` | Input kraken2 report |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-prefix <STR>` | Prefix for output plots (default: "") |
| `-m, --maximum-taxa-per-plot <INT>` | Maximum number of unique taxa in a plot; the rest are grouped into "Other" (default: 10) |
| `-p, --minimum-percent-threshold <FLOAT>` | Minimum percent of reads a taxon must have to be shown; overrides --maximum-taxa-per-plot when &gt; 0 (default: 0.0) |
| `--no-annots ` | Don't add annotations (total reads, % unclassified, % stuck at root) as overlain text on plots |
<!-- /params -->

---

### bit lineage

Helpers for getting lineages from taxids and reformatting them.

#### bit lineage from-taxids

Gets NCBI lineage info for taxids, using [taxonkit](https://bioinf.shenwei.me/taxonkit/) (be sure to cite it if using this). It expects a single-column file of taxids with no header, and returns a table in the same order. The NCBI taxonomy data it uses is downloaded the first time it's needed (see [`bit data get ncbi-tax-data`](#bit-data-get)).

```bash
bit lineage from-taxids -i taxids.txt -o lineages.tsv
```

<!-- params: bit lineage from-taxids -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-file <FILE>` | Single-column input file of NCBI taxids, no header |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Output table filename (default: "lineages.tsv") |
| `-s, --include-strain` | Add strain info as an additional column if available |
<!-- /params -->

#### bit lineage to-tsv

Converts condensed lineages, e.g. `d__Bacteria;p__Campylobacterota;c__Campylobacteria` (up to the standard 7 ranks d, p, c, o, f, g, s), into a table with a column per rank (that one becoming "Bacteria", "Campylobacterota", "Campylobacteria", and then "NA" for the four ranks it doesn't have). It expects a 2-column tab-delimited file, an identifier and then the lineage.

```bash
bit lineage to-tsv -i input-lineages.tsv -o formatted-tax.tsv
```

<!-- params: bit lineage to-tsv -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-lineage <FILE>` | Input lineage file |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-tsv <FILE>` | Name of output standard taxonomy tsv file (default: formatted-tax.tsv) |
| `--make-taxid` | Provide this flag to make a unique taxid (string of all rank fields) for each lineage (will be added as second column of output). |
<!-- /params -->

---

## Table utilities

### bit table

Utilities for working with tabular data.

#### bit table colnames

Prints the column names of a delimited file, numbered, which is handy for knowing what to give to `cut` or `awk`. The delimiter is auto-detected (tab, comma, pipe, semicolon, or space), and it reads from stdin when no file is given.

```bash
bit table colnames input.tsv

head -n 1 input.csv | bit table colnames
```

<!-- params: bit table colnames -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE>` | Input delimited file or stdin if none provided |
<!-- /params -->

#### bit table filter

Keeps the rows of a table that have one of the wanted values (strings) in a given column.

```bash
bit table filter -i input.tsv -w wanted-values.txt

# filtering on the third column of a gzipped csv
bit table filter -i input.csv.gz --gz -d "," -c 3 -w wanted-values.txt -o filtered.csv
```

<!-- params: bit table filter -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-table <FILE>` | Input table |
| `-w, --wanted-values <FILE>` | Single-column file of wanted values (strings) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Output table filename (default: "filtered.tsv") |
| `-d, --delimiter <STR>` | Delimiter (default: "\t") |
| `-c, --column <INT>` | Index of column to filter on, 1-based (default: 1) |
| `--no-header` | Add if there is no header |
| `--gz` | Add if the input is gzipped (output will not be) |
<!-- /params -->

#### bit table normalize

Normalizes a tab-delimited table of samples (columns) by units such as genes, KOs or OTUs (rows), either to counts- or coverage-per-million (CPM), or with the median-ratio method as performed in DESeq2.

```bash
bit table normalize -i input-table.tsv -n CPM

bit table normalize -i input-table.tsv -n MR -o MR-normalized.tsv
```

<!-- params: bit table normalize -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-table <FILE>` | Input tab-delimited table |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-n, --normalization {CPM,MR}` | Normalization method: "CPM" (counts/coverage-per-million) or "MR" (median-ratio) (default: "CPM") |
| `-o, --output-table <FILE>` | Output filename (default: "normalized.tsv") |
<!-- /params -->

#### bit table summarize-column

Prints general summary stats for a numeric column, the first by default. Reads from stdin when no file is given.

```bash
bit table summarize-column data.tsv -c 2

cut -f 3 data.tsv | bit table summarize-column
```

<!-- params: bit table summarize-column -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<FILE>` | Input file or stdin if none provided |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-c, --column <STR>` | Target column: 1-based index or column name (default: 1) |
| `-d, --delimiter <STR>` | Delimiter (default: '\t') |
<!-- /params -->

---

## Functional-annotation helpers

### bit filter-ko-results

Filters the "detail-tsv"-formatted output of [KOFamScan](https://github.com/takaram/kofam_scan) to keep only the hits above their KO-specific score threshold, and only the hit with the lowest e-value for each gene if there is more than one (giving one KO annotation per gene). It writes a 3-column tab-delimited file: gene_ID, KO_ID, and KO_annotation.

```bash
bit filter-ko-results -i initial-KOFamScan-results.txt -o KO-annotations.tsv
```

<!-- params: bit filter-ko-results -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-file <FILE>` | Input KOFamScan detail-tsv annotation table |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Output table filename (default: "output.tsv") |
<!-- /params -->

---

### bit go

Helpers for working with Gene Ontology (GO) annotations, built on [goatools](https://github.com/tanghaibao/goatools) (be sure to [cite it](https://www.nature.com/articles/s41598-018-28948-z) if using these). The GO databases they use are downloaded the first time they're needed (see [`bit data get go-dbs`](#bit-data-get)).

The subcommands that take GO annotations expect a 2-column tab-delimited file with no header: gene IDs in the first column, and each gene's GO terms in the second, delimited with semi-colons.

Wherever a GO obo file can be given, "go-basic.obo" is the default, "goslim_metagenomics.obo" also comes with *bit* (give it as `-g goslim_metagenomics`), and any other obo-formatted file can be given by its path (e.g., from [geneontology.org](https://geneontology.org/docs/download-ontology/)).

#### bit go get-term-info

Prints the information on an individual GO term, with its parents and children.

```bash
bit go get-term-info GO:0004386
```

<!-- params: bit go get-term-info -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `<GO-TERM>` | GO term to get information on (e.g., GO:0004386) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-g, --GO-obo-file <FILE>` | GO obo file to use (e.g. from: geneontology.org/docs/download-ontology/). By default will use "go-basic.obo". "goslim_metagenomics.obo" is also a pre-packaged option (enter `-g goslim_metagenomics` to specify it). Or a different obo-formatted file can be specified here. |
| `--parents-only` | Add this flag to report parents only, and no children. |
<!-- /params -->

#### bit go summarize-annotations

Summarizes a GO-annotations file into a table of counts and percentages for each GO term, with separate summaries for each GO namespace too if `--by-namespace` is added.

```bash
bit go summarize-annotations -i GO-annotations.tsv -o sample-1-GO-summary
```

<!-- params: bit go summarize-annotations -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-GO-annotations <FILE>` | Input GO annotations file (2-column, tab-delimited, where the first column holds gene IDs, and the second column holds GO terms delimited with a semi-colon; no header). |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-g, --GO-obo-file <FILE>` | GO obo file to use (e.g. from: geneontology.org/docs/download-ontology/). By default will use "go-basic.obo". "goslim_metagenomics.obo" is also a pre-packaged option (enter `-g goslim_metagenomics` to specify it). Or a different obo-formatted file can be specified here. |
| `-o, --output-prefix <STR>` | Prefix for output summary file(s) (default: "GO-summary") |
| `--keep-zeros` | By default the program will remove any rows for GO terms with 0 counts. Add this flag to keep them. |
| `--by-namespace` | Add this flag to return separate summaries for each GO namespace. |
<!-- /params -->

#### bit go combine-summaries

Combines the summary tables of several samples, as made by [`bit go summarize-annotations`](#bit-go-summarize-annotations), into one table.

```bash
bit go combine-summaries -i sample-1-GO-summary.tsv sample-2-GO-summary.tsv
```

<!-- params: bit go combine-summaries -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-files <FILE(s)> [<FILE(s)> ...]` | Space-delimited list of `bit go summarize-annotations` output files |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-n, --sample-names <NAME(s)> [<NAME(s)> ...]` | Sample names provided as a space-delimited list, be sure it matches the order of the input files (by default will use basename of input files up to last period) |
| `-o, --output-file <FILE>` | Output combined summaries (default: "combined-GO-summaries.tsv") |
<!-- /params -->

#### bit go slim-terms

Slims the GO terms of an annotations file down to those of a slimmed ontology ("goslim_metagenomics.obo" by default). This wraps goatools' [`map_to_slim.py`](https://github.com/tanghaibao/Goatools#map-go-terms-to-goslim-terms); see there for more details. It is included here to work smoothly with the GO databases stored with *bit*, and with programs like `bit go summarize-annotations`.

```bash
bit go slim-terms -i GO-annotations.tsv -o GO-slimmed.tsv
```

<!-- params: bit go slim-terms -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-i, --input-GO-annotations <FILE>` | Input GO annotations file (2-column, tab-delimited, where the first column holds gene IDs, and the second column holds GO terms delimited with a semi-colon; no header). |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Name for output slimmed annotation file. (default: "GO-slimmed.tsv"). |
| `-g, --initial-GO-obo-file <FILE>` | Initial GO obo file holding relationships of all terms used to perform the annotation (e.g. from: geneontology.org/docs/download-ontology/). By default this program will use "go-basic.obo" that is stored with `bit`. Or a different obo-formatted file can be specified here. |
| `-s, --slimmed-GO-obo-file <FILE>` | Slimmed GO obo file holding relationships to collapse GO terms (e.g. from: geneontology.org/docs/download-ontology/#subsets;). By default will use "goslim_metagenomics.obo" that is stored with `bit`. Or a different obo-formatted file can be specified here. |
| `-m, --mode {direct,all}` | Set if the slimmer should return only direct ancestors, or all ancestors. Default setting is to return all. |
<!-- /params -->

---

## iToL helpers

### bit itol

Makes annotation files for the [Interactive Tree of Life (iToL)](https://itol.embl.de/) that can be dropped onto a tree on the website. See [iToL's help pages](https://itol.embl.de/help.cgi) for information on the different types of dataset.

Each subcommand takes a single-column file of the genomes to decorate (`-g`), whose entries must match the IDs in the tree; a color (`-c`), either a name (blue, green, red, purple, black, orange) or a hex code like "#0000ff"; and a label for the dataset (`-d`).

#### bit itol style

Makes a style-dataset file, for coloring the labels and/or branches of the wanted genomes.

```bash
bit itol style -g genomes.txt -d my-gene

bit itol style -g genomes.txt -c "#d9730d" --what-to-color both -o my-gene-style.txt
```

<!-- params: bit itol style -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-g, --wanted-genomes <FILE>` | single-column file with genomes to decorate (must match the IDs in the tree file) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Name of output file for iToL (default: "itol.txt") |
| `-c, --color <STR>` | Color to use -- either a name (blue, green, red, purple, black, orange) or a hex code like "#0000ff" (default: "blue") |
| `-d, --dataset-label <STR>` | Label of the dataset (default: "data") |
| `--what-to-color {branches,labels,both}` | What to color (default: "branches") |
| `-l, --line-weight <NUM>` | Line weight if coloring branches (default: "3") |
<!-- /params -->

#### bit itol binary-dataset

Makes a binary-dataset file, which puts a symbol next to each of the wanted genomes.

```bash
bit itol binary-dataset -g genomes.txt

bit itol binary-dataset -g genomes.txt -s star -c red -d has-my-gene
```

> **Note:** in this subcommand `-H` is `--height-factor`, not a detailed help menu.

<!-- params: bit itol binary-dataset -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-g, --wanted-genomes <FILE>` | single-column file with genomes to decorate (must match the IDs in the tree file) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Name of output file for iToL (default: "itol.txt") |
| `-c, --color <STR>` | Color to use -- either a name (blue, green, red, purple, black, orange) or a hex code like "#0000ff" (default: "blue") |
| `-d, --dataset-label <STR>` | Label of the dataset (default: "data") |
| `-s, --shape {square,circle,star,rtriangle,ltriangle,check}` | Shape to add (default: "square") |
<!-- /params -->

#### bit itol colorstrip

Makes a colorstrip file, which puts a strip of color next to each of the wanted genomes.

```bash
bit itol colorstrip -g genomes.txt
```

<!-- params: bit itol colorstrip -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-g, --wanted-genomes <FILE>` | single-column file with genomes to decorate (must match the IDs in the tree file) |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Name of output file for iToL (default: "itol.txt") |
| `-c, --color <STR>` | Color to use -- either a name (blue, green, red, purple, black, orange) or a hex code like "#0000ff" (default: "blue") |
| `-d, --dataset-label <STR>` | Label of the dataset (default: "data") |
| `-W, --strip-width <NUM>` | Width of the colorstrip (default: "25") |
| `--color-branches-too` | Add this flag if wanting to color branches also |
<!-- /params -->

#### bit itol text-dataset

Makes a text-dataset file, which puts a text label next to each of the wanted genomes.

```bash
bit itol text-dataset -g genomes.txt -t 'my note'
```

<!-- params: bit itol text-dataset -->
**Required Parameters**

| Parameter | Description |
| --- | --- |
| `-g, --wanted-genomes <FILE>` | single-column file with genomes to decorate (must match the IDs in the tree file) |
| `-t, --text-to-add <STR>` | Text to add to the target genomes |

**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-o, --output-file <FILE>` | Name of output file for iToL (default: "itol.txt") |
| `-c, --color <STR>` | Color to use -- either a name (blue, green, red, purple, black, orange) or a hex code like "#0000ff" (default: "blue") |
| `-d, --dataset-label <STR>` | Label of the dataset (default: "data") |
<!-- /params -->

---

## bit-data management

### bit data

Manages the reference data *bit* uses and where it is kept.

#### bit data get

Downloads or updates the databases *bit* uses, or gets test data. Everything here other than the test data is also downloaded automatically the first time something needs it, so these are for setting things up ahead of time, or for updating.

```bash
bit data get ncbi-assembly-data

# re-downloading something already present, to have the latest
bit data get gtdb-data -f

# one of the large reference databases, into a given directory
bit data get checkm2-db -d /path/to/ref-dbs/
```

| `bit data get ...` | What it gets | Used by |
| --- | --- | --- |
| `go-dbs` | Gene Ontology (GO) databases | [`bit go`](#bit-go) |
| `gtdb-data` | GTDB metadata | [`bit get-accs-from-gtdb`](#bit-get-accs-from-gtdb), [`bit dl-ncbi-assemblies`](#bit-dl-ncbi-assemblies), [`bit gen-mg`](#bit-gen-mg) |
| `ncbi-assembly-data` | NCBI's assembly-summary tables | [`bit get-accs-from-ncbi`](#bit-get-accs-from-ncbi), [`bit dl-ncbi-assemblies`](#bit-dl-ncbi-assemblies) |
| `ncbi-tax-data` | NCBI taxonomy data (as taxonkit uses) | [`bit lineage from-taxids`](#bit-lineage-from-taxids) |
| `tax-db` | the taxonomy reference database, bit-tax-db (~97 GB to download, ~160 GB unpacked) | [`bit classify-seqs`](#bit-classify-seqs), the metagenomics workflow, `bit characterize-genomes --euk`; on a Mac also the MAG and genome taxonomy |
| `checkm2-db` | the CheckM2 reference database (~1.7 GB) | the metagenomics and magrec workflows, [`bit characterize-genomes`](#bit-characterize-genomes) |
| `gtdbtk-db` | the GTDB-Tk reference database (~61 GB) | the metagenomics and magrec workflows, `bit characterize-genomes` (Linux only) |
| `kofamscan-db` | the KOFamScan reference database (~1.6 GB) | the metagenomics workflow |
| `eukcc-db` | the EukCC reference database (~6.3 GB) | `bit characterize-genomes --euk` |
| `amplicon-refs` | DECIPHER training sets for 16S, 18S and ITS (~575 MB) | the amplicon workflow |
| `test-data amplicon` | two tiny paired-end Illumina amplicon samples (4 files, ~1 MB) | |
| `test-data genome` | an *E. coli* genome (GCF_000005845.2) | |
| `test-data metagenome` | a tiny paired-end Illumina metagenomics sample (2 files, ~15 MB) | |
| `test-data hifi` | a subset of PacBio HiFi reads from a bacterial isolate (SRR30906685; 1 file, ~66 MB) | |

All of them other than the test data take `-q/--quiet` (exit silently if the data is already present) and `-f/--force-update` (re-download it even if it is).

The large reference databases (`tax-db` through `amplicon-refs`) each go in their own subdirectory of the reference-database directory: the one given with `-d/--ref-dbs-dir`, otherwise the one set in the `BIT_REF_DBS_DIR` variable (see [`bit data locations`](#bit-data-locations)). An interrupted download carries on from where it stopped when run again. There is more on these on the [Workflows](workflows.md#reference-databases) page.

<!-- params: bit data get tax-db -->
**Optional Parameters**

| Parameter | Description |
| --- | --- |
| `-d, --ref-dbs-dir <DIR>` | Reference-database directory to set it up in (default: the BIT_REF_DBS_DIR variable's) |
| `-q, --quiet` | Exit silently if data already present |
| `-f, --force-update` | Re-download/update the data even if already present |
<!-- /params -->

(`checkm2-db`, `gtdbtk-db`, `kofamscan-db`, `eukcc-db` and `amplicon-refs` take the same parameters; `go-dbs`, `gtdb-data`, `ncbi-assembly-data` and `ncbi-tax-data` take just `-q` and `-f`.)

#### bit data locations

Checks or sets the environment variables holding where *bit* keeps its data.

```bash
# reporting where each is set to, and whether those places can be written to
bit data locations check

# setting them, interactively
bit data locations set
```

| Variable | What is kept there |
| --- | --- |
| `GTDB_DIR` | GTDB metadata |
| `NCBI_assembly_data_dir` | NCBI's assembly-summary tables |
| `TAXONKIT_DB` | NCBI taxonomy data |
| `GO_DB_DIR` | GO databases |
| `BIT_REF_DBS_DIR` | the large reference databases of the workflows and of `bit classify-seqs` and `bit characterize-genomes` (they can take a few hundred GB together, so somewhere with room) |

The variables are stored with the conda environment, so after setting them, deactivate and reactivate the environment for the change to take effect.
