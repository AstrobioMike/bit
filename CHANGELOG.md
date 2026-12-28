# Change Log

<!-- 

## v2.X.X (NOT YET RELEASED)

### Added

### Changed

### Fixed

---

-->
## v2.16.4 (28-Dec-2026)

### Added
- `hifi` option added to `bit data get test-data`

### Changed
- `bit ez-screen assembly`
  - the search databases it builds from input fasta targets now go in a `built-dbs/` subdirectory of the outputs directory, rather than clogging up the results
- `bit ez-screen reads`
  - outputs are now named like `bit ez-screen assembly`'s: `<prefix>-summary.tsv` (was `<prefix>-reads-summary.tsv`) and `<prefix>-outputs/` (was `<prefix>-mapping/`), so the given prefix is used as is rather than me adding things to it
  - `-F/--force-overwrite` added when wanting to overwrite a prior output
- `bit ez-screen`
  - since the two subcommands write the same names now, neither will run where the other already has outputs with that prefix (`-F` or not, you'll need to point elsewhere or remove things yourself to be safe)

---

## v2.16.3 (23-Dec-2026)

### Added
- `bit find-overrep-seqs`
  - the output table now ends with a `reverse_complemented_seq` column, holding the reverse complement of each reported sequence
- the hosted GTDB table (`gtdb-data.parquet`) now carries GTDB's `gtdb_type_species_of_genus` column

### Changed
- `bit get-accs-from-gtdb --derep-rank`
  - now picks a genome that is labeled as a type species of a genus first when a target group has one (it still has to be at least 85% complete and at most 10% contaminated), then falling to the preference of RefSeq and quality estimates

---

## v2.16.2 (18-Dec-2026)

### Added
- `bit run-wf metagenomics --normalize` normalizes read depth with `bit normalize-reads` before assembly (see `-H` detailed help for tunable parameters)
- a docs site at [astrobiomike.org/bit](https://astrobiomike.org/bit/), with a page documenting each program (examples, outputs, and all parameters) and the workflows page (which moved there from `workflows/README.md`)

### Changed
- `bit filter-foldbacks --hifi`
  - folds at suspected inverted repeats in the genome itself are now left whole instead of being treated as an artifactual foldback and cut

---

## v2.16.1 (15-Dec-2026)

### Changed
- `bit normalize-reads`, `bit filter-foldbacks`, and `bit find-overrep-seqs`
  - what was `-j/--jobs` is now (more appropriately) `-t/--threads`
- `bit run-wf magrec` and `bit run-wf metagenomics`
  - taxonomy (GTDB-Tk, or bit-tax-db on macOS) is now assigned to every bin and listed in the bins overview, so bins that aren't MAGs still get a tax-assignment attempted (though not as solid on those with poor quality estimates) `--taxonomy-on-MAGs-only` will run taxonomic assignment on MAGs only
- `bit classify-seqs`
  - input fasta files that share a file name are named with their directories too when needed to avoid name collisions on outputs instead of stopping the run


---

## v2.16.0 (14-Dec-2026)

### Added
- `bit normalize-reads`
  - normalizes read depth (single-end or paired) primarily based on the 25th percentile of sampled k-mers within a read with efforts to keep rare members and minority variants while still purging error reads from high depth members (basically designed to match bbnorm (one of my favorites) at its best in its default mode and its best with mindepth=1 for sensitivity all in one mode; while running 6-10X faster). See the detailed help menu for more info 

- `bit assemble`
  - `--normalize` normalizes reads with `bit normalize-reads` before assembly


- `bit run-wf magrec`
  - `-b` / `--bams-dir` takes BAM files of each sample's reads mapped to its assembly in place of mapping them in the workflow
  - `--long-reads {hifi,ont}` maps long reads with minimap2 (`map-hifi` or `map-ont`) in place of bowtie2
  - `--derep-and-map-too` dereplicates the MAGs and maps each sample's reads to them for the MAG-by-sample tables; with no reads given (e.g., if providing bams only), this will only derep the MAGs


### Changed
- `bit assemble`
  - `--run-bbnorm` is removed, `--normalize` takes its place
  - the final assembly is now named `<sample>.fasta` (instead of `<sample>-assembly.fasta`)
- some handling of under-the-hood conda environments

---

## v2.15.2 (10-Dec-2026)

### Added
- `bit find-overrep-seqs`
  - `--no-discovery` to only count the sequences given with `--seqs-to-count`, without searching for overrepresented sequences

### Changed
- `bit find-overrep-seqs`
  - efficiency improvements, much faster on reads with many repeats now

---

## v2.15.1 (3-Dec-2026)

### Changed
- DIAMOND pinned to 2.2 in the classify-seqs conda environment (since osx-64 support stopped at 2.2.6)
- all places that used prodigal now use pyrodigal

---

## v2.15.0 (27-Nov-2026)

### Added
- `bit run-wf`
  - the workflows are now run directly, e.g., `bit run-wf metagenomics -r reads-dir/`, with their settings given on the command line rather than by retrieving a workflow and editing its config.yaml
    - subcommands: `metagenomics`, `magrec` (new), `amplicon`
    - `-h` shows the settings most runs need, `-H` shows all of them in a detailed help menu
    - `--get-workflow` writes a complete, standalone copy of a workflow that can be modified and run with `--workflow-dir` or with snakemake directly
    - anything after `--` is passed to snakemake
  - see the new [workflows page](workflows) for details
- the workflows' reference databases are kept in one directory, set once with `bit data locations set` (the new `BIT_REF_DBS_DIR` variable) 
  - this has no default set during install, since I don't want to be putting hundreds of GB of ref dbs into users' conda areas, so it needs to be set as noted just above, or given for a run with `-d/--ref-dbs-dir`
  - `bit data get tax-db`, `checkm2-db`, `gtdbtk-db`, `kofamscan-db`, `eukcc-db` and `amplicon-refs` set each up
  - the workflows set up any they need that are missing before starting
    - `--setup-dbs-only` (for `bit run-wf metagenomics`, `magrec` and `amplicon`, `bit characterize-genomes` and `bit classify-seqs`) will just pull the dbs (an alterative way to getting them with `bit data get`
- on macOS, where newer GTDB-Tk versions can't be installed (due to a pplacer dependency), MAGs (metagenomics, magrec) and genomes (characterize-genomes) get their taxonomy from `bit classify-seqs` run in --genome mode
- metagenomics: the MAGs of all samples are dereplicated (dRep, at 95% ANI by default with checkm2 estimates passed), every sample's reads are mapped to the dereplicated MAGs together, and tables of each MAG's detection, percent of reads recruited, and mean coverage per sample are written (reads under 95% identity left out, `--MAG-min-read-pid`)
- `bit cov-stats`
  - new `--min-read-pid` that leaves out alignments under the specified percent identity (gap-compressed) from everything reported, coverage included (off by default)
- workflows run on one machine are told its memory: jobs only start while their memory settings fit together, `--memory <GB>` sets a smaller total
- `bit classify-seqs`
  - assigns taxonomy to contigs, high-quality long reads (e.g., HiFi), or genomes (based on GTDB + NCBI protists, fungi, and viruses)
  - species are assigned from k-mers shared with reference genomes when enough are shared, otherwise taxonomy is assigned based on the lowest taxon most of the genes' protein hits agree on (see https://github.com/AstrobioMike/bit-tax-db#how-classify-seqs-uses-it for the database building and how it works)
- `bit characterize-genomes` and `bit dl-sra-reads`
  - the genome-summarize and sra-download workflows are now commands of their own (renamed to characterize-genomes and dl-sra-reads)
- `bit gen-reads`
  - can now mutate genomes itself rather than making the user going through `bit mutate-seqs` first
  - default output is now 'generated-reads' instead of 'perfect-reads'

### Changed
- more guardrails to `-F/--force-overwrite` where it's an option
- metagenomics workflow
  - `processing-overview.tsv` gives the percent of each sample's reads that mapped to its assembly, and with binning to its bins and to its MAGs
  - genes and contigs are classified with `bit classify-seqs` now (see https://github.com/AstrobioMike/bit-tax-db#how-classify-seqs-uses-it for the database building and how it works)
- the workflows are now part of the package and share its version, they are no longer versioned on their own
- `bit get-workflow` is removed (use `--get-workflow` to get a copy of the large workflows if wanted)
- dl-sra-reads: runs that belong to the same sample are combined by the workflow when the input accessions file has two columns (sample name, run accession), replacing the separate `combine-sra-accessions.sh` helper script that used to be manually run

---

## v2.14.2 (24-Nov-2026)

### Changed
- efficiency improvements to `bit filter-foldbacks`, `bit match-reads`, and `bit gen-reads`

---

## v2.14.1 (17-Nov-2026)

### Changed
- `bit cov-stats`
  - coverage is now counted from the bam directly, in the same pass that gets the percent IDs, rather than by running mosdepth (~4x faster)
    - the `<prefix>-mosdepth-files/` directory is no longer written
    - the `--bed` option (for starting from a mosdepth per-base.bed.gz) is removed, let me know if that was actually helpful to anyone and i'll add it back

---

## v2.14.0 (16-Nov-2026)

### Changed
- `bit cov-stats`
  - both primary output tables (per-ref and per-contig) have a new `num_bases_detected` column (how many bases of the ref or contig are covered at all)
  - detection is now reported as a percent to 2 decimals rather than a fraction of 1, and the columns are renamed to say so: `detection (%)` and `detection_at_10x (%)` (e.g., 87.14 where it was 0.87)
  - speed improvements (should be 2-5x faster now)
- `bit find-overrep-seqs`
  - now counts matches running off the ends of the reads (can be shut off with `--no-end-overlaps`)

---

## v2.13.1 (30-Oct-2026)

- efficiency improvements in several programs

### Added
- `bit fasta extract-by-primers` 
  - now supports IUPAC degenerate bases in primers
  - has a new `-L | --max-amplicon-length` parameter (default: 10000; set to 0 for no limit)
- `bit fasta calc-var-in-msa` has a new `-j | --jobs` parameter

### Fixed
- `bit fasta extract-by-primers` with `-m 1` or `-m 2` was missing primer sites with differences whenever a better-matching site existed elsewhere in the same sequence, that's fixed now

---

## v2.13.0 (27-Oct-2026)

### Added
- `bit filter-foldbacks`
  - removes fold-back artifacts from PTA/MDA from illumina or pacbio hifi reads
    - single-end (or long) reads with a fold in them are cut to their longer arm (dropping the join and any unpaired bases beside it)
    - paired reads whose fragment folded back between the mates (read 2 holding read 1's sequence in the same orientation) have both mates written as single reads to a new file, with unaffected pairs being written out to filtered R1/R2 files
    - `-H` / `--detailed-help` shows how it works, what it catches, and the fine-tuning parameters (`--min-length`, `--kmer-size`, `--min-shared`)

---

## v2.12.1 (18-Oct-2026)

### Changed
- `bit find-overrep-seqs`
  - dropped the second look by position (k-mers down to a tenth of `--min-perc` that mostly start at one place in reads), as it was picking up a lot of noise; sequences now need to be in at least `--min-perc` percent of reads
  - each sequence is now reported in the orientation it's most often in, in the read file it's most common in
  - now trims reads that start partway into an adapter, which were previously coming through as overrepresented sequences
  - now accepts known seqs to count (`-s`)

---

## v2.12.0 (17-Oct-2026)

### Added
- `bit find-overrep-seqs` for finding and counting overrepresented sequences in reads, while allowing for error/variation
  - run `bit find-overrep-seqs -H` to see the detailed help menu, including how it works and the fine-tuning parameters
- bit now has a compiled part (`rust/`, built with maturin as `bit._native`)

### Changed
- the build backend is now maturin, due to some Rust integration
- conda packages are now built and uploaded by a GitHub Actions workflow when a release is published (`.github/workflows/conda-release.yaml`)

---

## v2.11.2 (15-Oct-2026)

### Fixed
- pinned bbmap in env used by `bit assemble` to 39.52, as 40.02 was failing when run


---

## v2.11.1 (9-Oct-2026)

### Fixed
- pinned setuptools to <= 80 for now to work with older snakemakes i need to update

---

## v2.11.0 (6-Oct-2026)

### Added
- `bit match-reads` for assigning reads to reference sequences they match exactly, or nearly exactly within a set edit distance (`--max-edits`)
  - takes reads in fastq or fasta format, gzipped or not
    - primarily designed for single- or paired-end input; pairs are assigned to the references both mates exactly match or within the set edit distance per read
  - handles linear or circular (`--circular`) references
  - reports unique vs ambiguous assignments, with optional per-reference read outputs (`--write-reads`)

### Changed
- with `-F/--force-overwrite`, programs that replace their output directory (e.g., `match-reads`, `cov-analyzer`, `gen-mg`) now refuse to delete it if it's the current directory, a directory containing it, or the user's home directory
- `bit summarize-assembly` now has a `-j | --jobs` parameter to run jobs in parallel if there are multiple input assemblies

---

## v2.10.3 (23-Sep-2026)

### Changed
- small help menu tweaks
- conda env update
  - new builds were failing due to missing natsort, which must have previously been handled by another dependency that was listed in the env yaml
  - set ci test to run every 3 days since this kind of dependecy drift was otherwise only caught when i pushed changes

---

## v2.10.2 (17-Sep-2026)

### Changed
- `bit ez-screen assembly` defaults changed to be generally more sensitive, particularly on contig boundaries
  - `--min-perc-cov` default changed from 80 to 75
  - `--min-nt-perc-id` default changed from 80 to 75
  - `--min-aa-perc-id` default changed from 70 to 65
  - `--min-edge-perc-cov` default changed from 50 to 35
  - `--edge-tolerance` default changed from 100 to 250
- internal only, consolidated code for downloading my github assets

### Fixed
- `bit aa-diff` now calculates percent identity based on the aligned region only, rather than of the full reference

---

## v2.10.1 (10-Sep-2026)

### Changed
- `bit dl-ncbi-assemblies`
  - `--add-gtdb-tax` and `--add-ncbi-tax`, off by default, can be used independently or together to add taxonomy info to the output tsv
  - output tsv name is changed from "wanted-ncbi-accessions-info.tsv" to "downloaded-assemblies-info.tsv"


## v2.10.0 (4-Sep-2026)

### Added
- `bit dl-ncbi-assemblies` can now be passed `-t | --target-taxon` instead of, or in addition to, accessions to the `-w` parameter
  - run `bit dl-ncbi-assemblies -H` to see the detailed help menu which includes a slew of new parameters
    - like controlling which source db, reps only, which section of ncbi, min/max completeness filters, assembly-level filters
  - this finally replaces needing to run `get-accs-from-gtdb/ncbi` and then passing them to the dl program

### Changed
- `bit get-accs-from-ncbi` 
  - the previous `--source` parameter has been changed to `--ncbi-section` to leave source to be consistent with other things in bit
- **`--derep-rank` on `bit get-accs-from-gtdb` and `bit get-accs-from-ncbi` now defaults to `auto` instead of `off`**, matching `bit dl-ncbi-assemblies`
  - this changes default output — a plain `bit get-accs-from-* -t <taxon>` now returns a dereplicated set. Pass `--derep-rank off` for the old behavior
  - `--derep-rank auto` (the default) is two ranks finer than the target (one rank finer for eukaryotes), one step finer if target is a genus, and becomes off when the target is a species (explictly set `--derep-rank species` if you really want just one member of a species)
- `--ncbi-section` on `bit get-accs-from-ncbi` now defaults to `both` rather than `refseq`, also matching `bit dl-ncbi-assemblies`
  - the refseq default had been standing in for redundancy removal, which `--derep-rank auto` now handles directly, while also ensuring maximum breadth of diversity is maintained

### Fixed
- output metadata table from `bit get-accs-from-gtdb` could sometimes be mangled at the top, fixed now

---

## v2.9.2 (20-Aug-2026)

### Changed
- efficiency improvements to `bit ez-screen assembly`
  - including new flags `--num-jobs` and `--use-megablast` (see help menu for details)
- added `-t all` as acceptable option to `bit get-accs-from-*`

---

## v2.9.1 (18-Aug-2026)

### Fixed
- some of the subcommands of `bit itol` had fallen out of date with the latest iToL, so they were updated
  - `bit itol map` has become `bit itol style` to match iToL's terminology of the type
  - function is the same otherwise of all, but some parameter values maybe have changed to be consistent across all of them
  - peek at the help menus if something isn't working how it used to for you

---

## v2.9.0 (24-Jul-2026)

### Added
- more flags to `bit get-accs-from-ncbi` to make it better mirror its gtdb counterpart
  - `--target-rank` added for disambiguation of wanted taxon if needed
  - `--get-taxon-counts` added
  - `--get-rank-counts` added
  - `--get-table` added to turn the parquet-stored data into a tsv for the user

### Changed
- `bit get-accs-from-ncbi` and `bit get-accs-from-gtdb` now share primarly all the same code for finding accessions based on tax (due to change noted below about ncbi's tables being prebuilt with full lineages baked in)
- internal changes, not really user-facing
  - `bit gen-mg` uses less memory when resolving taxonomy
    - the suppression screen now streams the ncbi accession column in batches instead of materializing and caching all of it
    - gtdb lineage/taxid lookups are now restricted to the selected genomes rather than being built for every row of the gtdb table
    - ncbi taxid lookups stream the parquet and stop once all wanted accessions are found
    - the `selected-genomes-gtdb-info.tsv` lookup is now built only for the selected genomes rather than for every row of the gtdb table
  - the github action that builds the slimmed down ncbi assembly summary data object now builds in full lineages also (so that info is more easily available and always syncd with the cached assembly summary data)
  - gtdb and ncbi data tables are stored as parquets now (smaller/faster downloads, less user storage needed, and are much faster when accessed and searched)
  - more robustness improvements to dl-ncbi-assemblies

---

## v2.8.1 (10-Jul-2026)

### Added
- robustness improvements to all downloads

### Changed 
- `bit gen-mg`
  - if generating for only one genome AND specifying a `--median-coverage|-c` value, `--abundance-dist even` is now automatically set so the individual genome gets the specified coverage

---

## v2.8.0 (3-Jul-2026)

### Added 
- `bit gen-reads`
  - now has option to create a ground-truth assembly (which may be fragmented input genomes if generated with low coverage)

### Changed
- `bit gen-metagenome` -> `bit gen-mg`
  - per-genome-truth.tsv tables have mutation rate rounded to 4 decimals now

---

## v2.7.0 (26-Jun-2026)

### Added
- to `bit gen-metagenome`
  - taxid and detection columns in the per-genome truth tsvs
- to `bit gen-reads`
  - per-genome output tsv with info like number of reads generated, coverage, and detection

---

## v2.6.0 (25-Jun-2026)

### Added
- `bit gen-metagenome`
  - leverages `bit get-accs-from-gtdb`, `bit dl-ncbi-assemblies`, `bit mutate-seqs`, `bit gen-reads`, and `bit lineage from-taxids` to produce mock metagenomes with ground-truth tables per-genome, per-taxonomic-rank, and per-read with associated GTDB and NCBI taxonomy
- `bit get-accs-from-ncbi` for searching ncbi for assembly accessions based on taxonomy (corollary to `bit get-accs-from-gtdb`)
- `bit gen-reads` 
  - has an optional `--source-tsv` option which will write out each read's source info (and when set, the headers no long hold all that info and are smaller)
  - can now take gzipped input fastas
- added a github action to weekly rebuild the slimmed down ncbi assembly summary table

### Changed
- `bit dl-ncbi-assemblies`
  - many robustification improvements
  - output fasta files have extension ".fasta.gz" now instead of ".fa.gz" for consistency with the rest of bit-produced nt fasta files (sorry for the change!)
- `bit gen-reads`
  - read headers have been improved with regard to provenance tracking
  - initial fragments/reads now have a 50/50 chance to be drawn from +/- strand (relative to the ref)
- `bit data get gtdb-data` and `bit data get ncbi-assembly-data` now both pull a prepared, slimmed version from github first if possible (saves on download and reading time)

---

## v2.5.0 (18-Jun-2026)

**Base python updated from 3.10 to 3.12**

### Added
- additions to `bit ez-screen assembly`
  - region-calls.tsv now includes a contig_length column
- additions to `bit fasta extract-seqs-by-coords`
  - can now take an inline entry for a single region to extract instead of requiring a bed file, e.g., `-b contig-1 20 100` 

### Changed
- `bit fasta extract-seqs-by-headers` 
  - now ignores ">" characters if they are at the front of the specified headers
  - space-delimited list or file with one header per line can be provided to the `-H` parameter now

---

## v2.4.1 (15-Jun-2026)

### Added
- additions to `bit ez-screen assembly`
  - `--min-edge-perc-cov` and `--edge-tolerance` which enable lower-coverage targets to be captured and reported that are likely to be clipped by the contig edge

---

## v2.4.0 (15-Jun-2026)

### Added
- additions to `bit ez-screen assembly`
  - can now take multiple nucleotide (as fasta or blast db) and/or amino-acid (as fasta or diamond db) inputs for targets
  - now by default extracts "islands" of densely clustered regions into their own fastas (disable with `--no-island-extraction`)
  - detailed help menu accessible with `-H|--show-detailed-help`

---

## v2.3.0 (11-Jun-2026)

### Added
- more outputs to `bit ez-screen assembly`
  - *-filtered-blast-results.tsv holding just the hits that resulted in targets being counted
  - *-hit-contig-summary.tsv holding summary info for each contig that had a hit to a target
  - *-region-calls.tsv holding best-hit selections for contig-regions with overlapping hits

### Changed
- `bit ez-screen assembly` 
  - can now take a blast db as `--targets` input parameter (and therefore can use `--num-threads` for the blast when that's the case)
  - tweaks to handling of HSPs to the same target with gaps between them (will be combined now if within `--hit-merge-gap` bases)
    - this applies to all targets now (no longer a 10-kb cutoff for "long" targets)
    - as a consequence of this, long targets are not reported just as DETECTED/NOT-DETECTED anymore, but are reported as counts
  - now defaults to the orientation of targets are rows and assemblies are columns for the main output summary.tsv
    - the `--assemblies-as-rows` flag will give the former output, and the `--transpose-output-tsv` flag is gone
  - now defaults to only reporting hit targets
    - the `--report-all-targets` flag will give the former output, and the `--filter-if-not-detected` flag is gone


---

## v2.2.0 (09-Jun-2026)

### Changed
- `bit mapped-reads-pid` -> `bit mapped-read-stats` 
  - now also outputs read length, alignment, and clipping information in the summary and per-read tsv
- `bit cov-stats` now reports gap-compressed percent ID values (instead of gap-aware)

---

## v2.1.0 (02-Jun-2026)

### Added
- `bit aa-diff` for comparing an input nucleotide or protein sequence against a reference protein and identifying amino-acid mutations

---

## v2.0.2 (27-May-2026)

### Added
- my amplicon workflow to `bit get-workflow`
- tiny amplicon test data available through bit data get test-data

---


## v2.0.1 (27-May-2026)

### Fixed
- when we index a bam for a user, we now first check if it's sorted (e.g. in `bit cov-stats` and `bit cov-analyzer`; thanks to @kdbrumfield for catching this!)
- cov-analyzer will now symlink the ref fasta for purposes of making the fasta index when the ref fasta is in an unwritable location

---

## v2.0.0 (27-May-2026)

A lot of changes have been made recently to group and reorganize bit commands (alongside a hefty python revamp). I've followed suit with the rest of the world and everything is a subcommand available under `bit`. Running `bit` by itself will print out an overview of all programs/subcommands grouped by general utility. If you're having trouble finding something you used to use, please reach out and let me know! You can post an issue on this repo or reach out to me however :)

### Added
- `bit` by itself will print out an overview of available programs, and it is the sole entry point into everything now
- `bit data`
  - this replaces `bit-data-locations` and all the database download programs with the following subcommands:
    - `locations`
      - `check`
      - `set`
    - `get`
      - `ncbi-assembly-data`
      - `ncbi-tax-data`
      - `go-dbs`
      - `gtdb-data`
      - `test-data`
- `bit fasta` which holds subcommands as listed below
- `bit lineage` which holds subcommands as listed below
- `bit kraken2` which holds subcommands as listed below
- `bit table` which holds subcommands as listed below
- `bit go` which holds subcommands as listed below


### Changed
- several fasta-related programs have been placed as subcommands under `bit fasta`
  - `bit-calc-gc-per-seq` and `bit-calc-gc-sliding-window` -> `bit fasta calc-gc`
  - `bit-calc-variation-in-msa` -> `bit fasta calc-var-in-msa`
  - `bit-count-bases` -> `bit fasta count`
  - `bit-extract-seqs by-coords` -> `bit fasta extract-by-coords`
  - `bit-extract-seqs by-headers` -> `bit fasta extract-by-headers`
  - `bit-extract-seqs by-primers` -> `bit fasta extract-by-primers`
  - `bit-fasta-to-bed` -> `bit fasta to-bed`
  - `bit-fasta-to-genbank` -> `bit fasta to-genbank`
  - `bit-filter-fasta-by-length` -> `bit fasta filter-by-length`
  - `bit-rename-fasta-headers` -> `bit fasta modify-headers`
  - `bit-remove-wraps` -> `bit fasta remove-wraps`
    - this is moderately slower now since i took it out of shell and put in into python
    - if wanted, you can add the shell way as a function as found in this gist: https://gist.github.com/AstrobioMike/4054ce9ed84162f31c830bac03beda68
- kraken2/bracken-related programs have been placed as subcommands under `bit kraken2`
  - `bit-kraken2-tax-summary` -> `bit kraken2 tax-summary`
  - `bit-kraken2-tax-plots` -> `bit kraken2 tax-plots`
- several table-related commands have been combined as subcommands under `bit table`
  - `bit-colnames` -> `bit table colnames`
  - `bit-filter-table` -> `bit table filter`
  - `bit-normalize-table` -> `bit table normalize`
  - `bit-summarize-column` -> `bit table summarize-column`
- GO-related commands have been placed as subcommands under `bit go`
  - `bit-get-go-term-info` -> `bit go get-term-info`
  - `bit-go-summarize-annotations` -> `bit go summarize-annotations`
  - `bit-combine-go-summaries` -> `bit go combine-summaries`
  - `bit-slim-down-go-terms` -> `bit go slim-terms`
- database helpers for setting/checking locations has been reorganized
  - `bit-data-locations` -> `bit data locations`
- database helpers for downloading/updating them have been reorganized
  - `get-ncbi-assembly-data` -> `bit data get ncbi-assembly-data`
  - `get-ncbi-tax-data` -> `bit data get ncbi-tax-data`
  - `get-go-dbs` -> `bit data get go-dbs`
  - `get-gtdb-data` -> `bit data get gtdb-data`
  - `bit-update-GO-dbs` -> `bit data get-go-dbs`
  - `bit-get-test-data` -> `bit data get test-data`
- lineage-related helpers have been reorganized
  - `bit-get-lineage-from-taxids` -> `bit lineage from-taxids`
  - `bit-lineage-to-tsv` -> `bit lineage to-tsv`
- `bit-filter-kofamscan-results` -> `bit filter-ko-results`
- `bit-get-accessions-from-gtdb` -> `bit get-accs-from-gtdb`
- there are more programs that used to be `bit-` something, but now are in subcommands under `bit`. Run `bit` by itself to find them


### Removed
- `bit-version` has been removed, each program has its own `-v|--version` flag now
- `bit-dedupe-fasta-headers` has been removed entirely, as it's purpose can be achieved with `bit fasta modify-headers`
- `bit-check-fastq-for-dup-headers` removed due to only super-niche utility
- `bit-parse-fastq-by-headers` removed due to only niche utility, gist is here: https://gist.github.com/AstrobioMike/785265b43847e7cb10089d102573b575


---

## v1.17.0 (13-May-2026)

### Added
- `bit-itol` with subcommands for
  - `binary-dataset`
  - `colorstrip`
  - `map`
  - `text-dataset`

### Changed
- `bit-gen-reads` fragment size and long-read read lengths are now pulled from a normal distribution rather than uniform
- `bit-get-mapped-reads-pid` has been renamed to just `bit-mapped-reads-pid`
- `bit-colnames` can also just accept stdin now
- `bit-gen-kraken2-tax-plots` changed to `bit-kraken2-tax-plots`
- `bit-kraken2-to-taxon-summaries` changed to `bit-kraken2-tax-summary`
- `bit-combine-kraken2-taxon-summaries`
  - changed to `bit-kraken2-combine-tax-summaries`
  - `-n`, `--sample-names` now taken as a space-delimited list instead of a comma-delimited list (to match how input files are taken)
- `bit-kraken2-to-taxon-summaries` has been replaced with `bit-kraken2-tax-summary`
- `bit-kraken2-combine-tax-summaries` removed, `bit-kraken2-tax-summary` automatically does this now, and can take multiple input reports
- `bit-combine-bracken-and-add-lineage` removed, bracken reports are also done by `bit-kraken2-tax-summary` now
  - as a result of this, like the lineage-building from kraken2 reports, this builds them based on what's in the report rather than based on taxids and new lookups. This ensures the output lineages will match the state of the taxonomy when kraken2/bracken was run (as it's only pulling from the report itself)
- `bit-gen-iToL-binary-dataset` replaced with `bit-itol binary-dataset`
- `bit-gen-iToL-colorstrip` replaced with `bit-itol colorstrip`
- `bit-gen-iToL-map` replaced with `bit-itol map`
- `bit-gen-iToL-text-dataset` replaced with `bit-itol text-dataset`
- removed `bit-reorder-fasta`, that is now stored as a gist here: https://gist.github.com/AstrobioMike/6b91769ad13305ebd4779873afa9aa1f
- removed `bit-prot-acc-to-taxid`, that is now stored as a gist here: https://gist.github.com/AstrobioMike/2cc5fd147aa28c2b793c7c664502734d
- `bit-get-accessions-from-GTDB` has had the `--RefSeq-representatives-only` flag changed to `--RefSeq-reference-genomes-only` to match the NCBI change (https://www.ncbi.nlm.nih.gov/refseq/about/prokaryotes/#reference_genomes)

## Fixed
- `bit-summarize-assembly` 
  - would previously fail if the genome(s) trying to be summarized were in a read-only location, that shouldn't happen anymore

---

## v1.16.0 (22-Apr-2026)
### Added
- setup for argcomplete during conda install for commands with subcommands
- added flag `--skip-read-pids` to `bit-cov-stats` so user can save time if they don't want that info
- added coverage options to `bit-gen-reads` for easier generation of desired coverages than the read-proportions method allowed

### Changed
- removed `bit-gff-to-anvio`, that is now just stored as a gist here: https://gist.github.com/AstrobioMike/45e10adb3eaceb338a7eb10f49038355
- removed `bit-split-multifasta`, that is now just stored as a gist here: https://gist.github.com/AstrobioMike/28cae086241bc0d68e05c215acd91a69
- `bit-get-cov-stats`
  - now just `bit-cov-stats` (due to popular demand)
  - output *-per-ref.tsv now includes "length" and "num_contigs" columns
- `bit-cov-analyzer`
  - added "contig_length" column to output tsvs
- `bit-gen-reads`
  - `-c` now corresponds to `--coverage` and `-C` is for `--circularize`

### Fixed
- `bit-gen-reads`
  - if generating paired-end reads with a fragment size shorter than the read size, the appropriate length quality scores are now output


---


## v1.15.0 (14-Apr-2026)

### Added
- `bit-mutate-seqs` now has a tunable parameter for transitions/transversions
- `bit-extract-seqs`
  - added `by-headers` subcommand (**this replaces `bit-parse-fasta-by-headers`**)
  - `by-coords` subcommand **replaces `bit-extract-seqs-by-coords`**
- `bit-genbank` which has subcommmands for all genbank helpers
  - `to-fasta` replaces `bit-genbank-to-fasta`
  - `to-AA-seqs` replaces `bit-genbank-to-AA-seqs`
  - `to-cds-seqs` 
  - `to-cds-tsv` replaces `bit-genbank-to-cds-table`


### Changed
- removed `bit-figshare-upload`, that is now just stored as a gist here: https://gist.github.com/AstrobioMike/9f86931747357ae8949f715145c5eec4
- removed `bit-locus-clean-slate`, that is now just stored as a gist here: https://gist.github.com/AstrobioMike/17324583568b051cd3b190cf4767b524
- moved many imports from top of cli modules until they are needed to increase snappiness when just doing things like trying to view the help menu
- `bit-summarize-column` no longer has an `-i` flag, it expects the input table/file to be given as a positional argument
- `bit-count-bases` can now take STDIN
- `bit-normalize-table` modularized and tests added
- `bit-parse-fasta-by-headers` has been removed and replaced with `bit-extract-seqs by-headers`
- `bit-extract-seqs-by-coords` has been removed and replaced with `bit-extract-seqs by-coords`
- `bit-filter-seqs-by-length` has been renamed to `bit-filter-fasta-by-length`
- `bit-genbank-to-fasta` has been removed and replaced with `bit-genbank to-fasta`
- `bit-genbank-to-AA-seqs` has been removed and replaced with `bit-genbank to-AA-seqs`
- `bit-genbank-to-cds-table` has been removed and replaced with `bit-genbank to-cds-tsv`
- `bit-genbank-to-clean-slate` has been removed and replaced with `bit-genbank clean-slate`
- moved `bit-GL-combine-contig-tax-tables` and `bit-GL-combine-KO-and-tax-tables` from the primary bit package into the metagenomics-wf scripts
- `bit-get-test-data metagenome` pulls a smaller, super simple, single-sample dataset I'm hosting on [github](https://github.com/AstrobioMike/test-data/releases/tag/test-metagenomics-reads-v1) now rather than figshare

---

## v1.14.0 (07-Apr-2026)

### Added
- to `bit-cov-analyzer`
  - progress updates while running
  - zero-coverage region outputs now also generated
  - output region tsvs now have a "low_complexity" column that holds True or False
    - this is based on:
      -  low_complexity = True if: unique 3-mers / all-possible-3mers <= 0.4
- `bit-extract-seqs`
  - enables pulling out target seqs from a fasta by bed file or specified primers via subcommands
- to `bit-gen-reads`
  - `--fragment-size-range` option added, defaults to 10% of fragment size

### Changed
- `bit-cov-analyzer`
  - `-s | --sliding-window-size` changed to `-w | --window-size`, and `-S | --step-size` changed to `-s | --step-size` (lower-case)
  - default window size change from 50 to 100, and default step size changed from 10 to 20
  - drastic improvements to efficiency when working with large genomes (e.g., 3GB)
  - histogram of coverages no longer plotted by default, only done now when adding the `--write-window-stats` flag
  - no longer produces window-coverage-overview.txt as all of that info is captured within window-coverage-overview.tsv
- `bit-get-mapped-reads-pid`
  - minor improvements to efficiency
- `bit-get-cov-stats`
  - improvements to efficiency
  - now also reports median percent id of mapped reads per ref and per contig (when provided an input bam file)
- `bit-summarize-assembly`
  - adds commas when printing stats to terminal for readability
- `bit-extract-seqs-by-coords` is now combined into `bit-extract-seqs`
- `bit-gen-reads`
  - now has a `--fragment-size-range` that defaults to 10% of fragment size
  - by default will not include regions with Ns in generated reads, add `--include-Ns` to allow that

---

## v1.13.15 (13-Mar-2026)

### Changed
- `bit-assemble`
  - the threads parameter is now passed to bbnorm and fastp (if run) in addition to the assemblers
- `bit-gen-reads`
  - `--type long` will no longer preferentially start reads at position 0 if the requested read size is larger than the contig; now it will start randomly and just produce a read that ends where the contig ends (unless `--circularize` is added)
- `bit-cov-analyzer`
  - no longer writes out individual window stats by default (to save spacetime), it needs to be turned on with the `--write-window-stats` now if wanted

---

## v1.13.14 (13-Mar-2026)

### Fixed
- `bit-gen-reads` previously may have by chance created reads with identical headers (since only coordinates were being added), now there is also a counter to prevent this

---

## v1.13.13 (12-Mar-2026)

### Added
- to `bit-gen-reads`
  - added single-end and long-read capabilities (through `--type` argument now, see *Changed* below)
  - single can be used up to any size, but if specifying `--long`, it will also generate reads with lengths spanning a range around the specified read size (50% by default)
- to `bit-calc-variation-in-msa`
  - 3Di as an option for `--type`

### Changed
- `bit-gen-reads`
  - now has `--type` flag for paired-end, single-end, or long (paired-end still by default)
  - did more work than it's worth to ensure the *exact* number of requested reads are always returned
- `bit-calc-variation-in-msa`
  - `--gaps-treatment` changed to "include" by default

---

## v1.13.12 (06-Mar-2026)

### Added
- `bit-add-insertion`

---


## v1.13.11 (03-Mar-2026)

### Changed
- `bit-update-ncbi-taxonomy` replaced with `get-ncbi-tax-data` (prior still retained for now)
- dropped `bit-calc`
  - if you are the one other person that ever used this and you want it back, you can add this to your ~/.bashrc: `bit-calc () { awk "BEGIN { print $1 }"; }` :)
- modified `bit-colnames` to try to autodetect delimeter

### Fixed
- added back in setup.py glob portion needed for scripts not fully integrated into python-packaging yet

---

## v1.13.10 (27-Feb-2026)

### Changed
- `bit-get-cov-stats`
  - the `--include-non-primary` flag now in addition to calculating percent ID including supplemental and secondary alignments also runs mosdepth with `--flag 1540`
- `bit-dl-ncbi-assemblies` 
  - in python now instead of bash (i hope this doesn't hinder performance too much...)
  - default concurrent downloads is 10 now instead of 1
  - default format is fasta now instead of gbk
  - downloads only happen in http now, no more ftp, so the -P flag to specify http has been removed
  - added optional output dir
- no longer keeping stubs in scripts/, instead keeping a ton of entry points in pyproject.toml
- `bit-filter-seqs-by-length` renamed to `bit-filter-fasta-by-length` to be more specific (prior retained for now)


---

## v1.13.9 (25-Feb-2026)

### Added
- `bit-get-cov-stats` by default now produces per-contig level info also (can be shut off with `--skip-per-contig`)

### Changed
- `bit-get-cov-stats`
  - the original ref-based output file is now called \<output-prefix\>-per-ref.tsv (changed from \<output-prefix\>.tsv)
  - outputs include median coverage in addition to mean
  - for speed (and consistency with expectations of known most-frequent users), when `bit-get-cov-stats` runs mosdepth, it uses the `-x | --fast-mode` flag now
  - added progress bar when parsing coverage info
- `bit-assemble`
  - re-arranging of help menu
  - memory setting now passable to spades too
- `report_message` function from modules.general slightly altered
  - this is more a note to myself for if/when i see weird things in terminal-printing format show up later
- general help-menu formatting

---

## v1.13.8 (05-Feb-2026)

### Added
- `--circularize` option added to `bit-gen-reads`

---

## v1.13.7 (20-Jan-2026)

### Changed
- `bit-get-cov-stats` now also reports mean percent ID of mapped reads for each input reference when the input includes a bam file (leveraging `bit-get-mapped-reads-pid`)

---

## v1.13.6 (16-Jan-2026)

### Added
- `bit-get-mapped-reads-pid` to pull out percent-identity information of mapped reads from an input bam
  - for each mapped read:
    - calculated percent ID = (full_aligned_length - NM) / full_aligned_length * 100
      - where full_aligned_length = Matches + Mismatches + Insertions + Deletions
- added a 'genome' option to `bit-get-test-data` that pulls an E. coli genome

### Changed
- modularized and added tests for `bit-get-workflow`, `bit-get-test-data`, `bit-dedupe-fasta-headers`, `bit-fasta-to-genbank`, and `bit-fasta-to-bed`
- added more tests to `bit-gen-reads`
- improved coverage on some other modules with more unit tests
- moved more setup info into pyproject.toml, but retained minimal setup.py to be able to glob because bit has a lot of separate scripts/entry points

---


## v1.13.5 (31-Dec-2025)

### Added

### Changed
- `bit-count-bases-per-seq` has been removed with its function combined into `bit-count-bases`
  - if input fasta has one sequence, it prints the length to the terminal; if it has 2 or more, it will print out summary stats; in either of the two prior cases, if an output file is specified, the program will additionally write lengths of all sequences to that specified file
  - modularized, test added
- modularized and added unit tests for `bit-lineage-to-tsv`
- `bit-mutate-seqs`
  - `--seed-for-randomization` long-parameter shortened to just `--seed`
  - modularized and test added

### Fixed
- `bit-assemble` now properly filters spades-assembled contigs based on user-specific min-contig length

---



## v1.13.4 (20-Nov-2025)

### Changed
- updates to `bit-get-cov-stats`
  - can start from bam file now in addition to mosdepth per-base.bed.gz (will generate the mosdepth output if starting from bam)
  - modularized, integration test added
- updates to `bit-check-for-fastq-dup-headers`
  - autodetect gzipped or not
  - modularized, test added

---

## v1.13.3 (29-Sep-2025)

### Added
- more test coverage of `bit-ez-screen`
- unit tests for `bit-gen-kraken2-tax-plots`, `bit-kraken2-to-taxon-summaries`, and `bit-calc-variation-in-msa`
- integration test for `bit-cov-analyzer`

### Changed
- modularized `bit-calc-variation-in-msa`
- updates to `bit-gen-kraken2-tax-plots`
  - modularized
  - appropriately adds domain letter to plots from GTDB tax kraken2 reports now

---

## v1.13.2 (22-Aug-2025)

### Changed
- updates to `bit-kraken2-to-taxon-summaries`
  - modularized
  - no longer takes the larger kraken.out file, it now works off of the kraken.report
  - no longer works based on taxid lookup, it now works based on the taxonomy in the kraken report
    - this means it will exactly match the taxonomy used in the kraken2 db, and not swap anything if taxids or rank names changed
    - this also means it now works with GTDB-kraken2-db produced reports (which previously would not work with the standard taxid lookup method)

---

## v1.13.1 (06-Aug-2025)

### Changed
- modularized `bit-filter-seqs-by-length` and added a test for it
  - also changed the name to `bit-filter-fasta-by-length`, though i'm retaining a stub for the old name so it still works when called that way too
- modularized `bit-summarize-column` and added tests
- added a temp fix for the latest megahit osx-64 build not working (see smk/envs/assemble-osx-64.yaml; if that's gone it was no longer needed and removed in the future)

### Fixed 
- fix to `bit-summarize-column` when standard input is only one column (was erroring out before)

---

## v1.13.0 (22-Jul-2025)

### Added
- added `bit-assemble`
  - command-line wrapper for an assembly workflow with optional qc and digital normalization
- added more integration tests

### Changed
- modularized `bit-gen-reads`

---

## v1.12.3 (26-Jun-2025)

### Changed
- modifications to `bit-cov-analyzer`
  - default --min-region-length set to 500 to help reduce overwhelming output and focus on larger regions
  - added a column for "zero_cov_bases" to output low- and high-coverage region tsvs

---

## v1.12.2 (25-Jun-2025)

### Changed
- modifications to `bit-cov-analyzer`
  - added N filtering
    - if an an identified low-coverage region is more than 50% Ns, it won't be reported in the output low-coverage table
  - added `--min-region-length` parameter, though the default is 0 (so smallest window size)
  - modularized this script

---

## v1.12.1 (25-Jun-2025)

### Changed
- adding seed option to `bit-gen-reads`

---

## v1.12.0 (24-Jun-2025)

### Added
- added a reads mode to `bit-ez-screen` 

### Changed
- `bit-ez-screen` now has subcommands for assembly vs reads modes

---

## v1.11.1 (20-Jun-2025)

### Fixed 
- fixed read-header formatting for paired read from `bit-gen-reads`
- fixed conda recipe meta.yaml and update-conda-package.sh

---

## v1.11.0 (18-Jun-2025)

### Changed
- started making bit a python package (to facilitate sharing functions, formatting, etc. overtime and moving forward)
- added conda recipe here instead of being maintained elsewhere

---

## v1.10.9 (04-Jun-2025)

### Fixed 
- fixed `bit-get-workflow` to be able to pull from all prior released workflows instead of just recent ones

---

> Previous version changes are only tracked on the [releases page](https://github.com/AstrobioMike/bit/releases).

---
