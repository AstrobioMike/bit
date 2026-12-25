# Installation

[*bit*](index.md) runs in a Unix-like command-line environment. This means it will work on Mac and Linux computers in the standard terminal programs available with them. And to use *bit* on a Windows computer, I would recommend installing the [Windows Subsystem for Linux (WSL)](https://docs.microsoft.com/en-us/windows/wsl/install), then when in the WSL terminal, install a Linux version of [miniconda](https://astrobiomike.github.io/unix/conda-intro#getting-and-installing-conda). Then installing with `conda` as shown below will work in the WSL environment 👍

## Conda install

> If you are new to the wonderful world of [conda](https://conda.io/docs/) and want to learn more, one place you can start learning about it is [here](https://astrobiomike.github.io/unix/conda-intro) 🙂

It's best to install *bit* in its own environment as shown below:

```bash
conda create -n bit -c astrobiomike -c conda-forge -c bioconda -c defaults bit
conda activate bit

# IF you are on a mac, and aren't sure if you installed an x86_64 miniconda, then do this
CONDA_SUBDIR=osx-64 conda create -n bit -c astrobiomike -c conda-forge -c bioconda -c defaults bit
```

Once installed, running `bit` by itself prints an overview of all the available programs, and each program and subcommand has a help menu, seen by running it with no arguments or with `-h`:

```bash
bit

bit summarize-assembly -h
```

`bit -v` (or `-v` added to any program) reports the version installed.

---

## Reference data

Some programs use reference data (GTDB and NCBI metadata, NCBI taxonomy, GO databases). These are **downloaded automatically the first time they're needed**, so for most uses there is nothing to do here. They can be checked on, moved, and fetched or updated at any time with [`bit data`](programs.md#bit-data).

To see where *bit* is keeping them:

```bash
bit data locations check
```

To set where they should be kept:

```bash
bit data locations set
```

To download or update any ahead of time (adding `-f`/`--force-update` re-downloads something already present, to be sure of having the latest available):

```bash
bit data get gtdb-data
bit data get ncbi-assembly-data
bit data get ncbi-tax-data
bit data get go-dbs
```

### The large reference databases

The [workflows](workflows.md), [`bit classify-seqs`](programs.md#bit-classify-seqs), and [`bit characterize-genomes`](programs.md#bit-characterize-genomes) use much larger reference databases (CheckM2's, GTDB-Tk's, bit's taxonomy database, and so on), which can take a few hundred GB together. These are all kept in one directory, which is worth setting once to somewhere with room (it's the `BIT_REF_DBS_DIR` variable that `bit data locations set` asks about). Each is downloaded the first time a run needs it. What they are, how large, and how to set them up ahead of time are covered under [Reference databases](workflows.md#reference-databases) on the Workflows page.

---

## Test data

Some small test data can be grabbed with `bit data get test-data`:

```bash
bit data get test-data genome       # an E. coli genome (GCF_000005845.2)
bit data get test-data metagenome   # a tiny paired-end Illumina metagenomics sample (2 files, ~15 MB)
bit data get test-data amplicon     # two tiny paired-end Illumina amplicon samples (4 files, ~1 MB)
bit data get test-data hifi         # a subset of PacBio HiFi reads from a bacterial isolate (SRR30906685; 1 file, ~66 MB)
```

And then, for example:

```bash
bit summarize-assembly GCF_000005845.2.fasta
```
