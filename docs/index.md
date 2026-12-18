<p align="center">
<a href="https://doi.org/10.12688/f1000research.79530.1"><img alt="Citation info" src="https://img.shields.io/badge/Paper-10.12688/f1000research.79530.1-0e7c97" height="22"></a>
<a href="https://doi.org/10.5281/zenodo.3383647"><img alt="DOI" src="https://img.shields.io/badge/DOI-10.5281/zenodo.3383647-0e7c97" height="22"></a>
<a href="installation/#conda-install"><img alt="Conda installs" src="https://img.shields.io/badge/Conda%20installs-3,000+-0e7c97" height="22"></a>
<a href="https://github.com/AstrobioMike/bit"><img alt="Source code" src="https://img.shields.io/badge/Code-github.com%2FAstrobioMike%2Fbit-d9730d" height="22"></a>
</p>

---

# bit: a multipurpose collection of bioinformatics tools

There are of course several great and widely used packages of bioinformatics helper programs out there. Some of these include the likes of [seqkit](https://github.com/shenwei356/seqkit), [seqtk](https://github.com/lh3/seqtk), [fastX-toolkit](http://hannonlab.cshl.edu/fastx_toolkit/), and [bbtools](https://jgi.doe.gov/data-and-tools/bbtools/) – all of which I use regularly and have helped me do things I was trying to get done. But there are always more tasks that crop up that may not yet have a helper program or script already written that we can find.

[*bit*](https://doi.org/10.12688/f1000research.79530.1) is a collection of [programs](programs.md) and [workflows](workflows.md) that I have been adding to over the years. If I need to write something to perform a task that has more than a one-off, ad hoc use, I consider adding it here.

*bit* runs in a Unix-like environment and is recommended to be installed with [conda](https://conda.io/docs/).

---

**A quick [conda installation](installation.md#conda-install) can be run like so:**

```bash
conda create -n bit -c astrobiomike -c conda-forge -c bioconda -c defaults bit
conda activate bit
```

**Running `bit` by itself then gives an overview of everything available, and each program is run as `bit <program>`, e.g.:**

```bash
bit summarize-assembly assembly.fasta
```

---

## Documentation

* [**Installation**](installation.md)
* [**Programs**](programs.md) – what each program does, examples, and all of its parameters
* [**Workflows**](workflows.md) – the larger snakemake workflows run with `bit run-wf` (metagenomics, magrec, amplicon)
* [**Changelog**](../CHANGELOG.md)

Every program and subcommand also has a help menu, seen by running it with no arguments or with `-h`, and some have a more detailed one with `-H`.

---

## What's in it

| Programs for... | e.g. |
| --- | --- |
| [getting data from NCBI and GTDB](programs.md#ncbigtdb-related) | [`bit dl-ncbi-assemblies`](programs.md#bit-dl-ncbi-assemblies), [`bit dl-sra-reads`](programs.md#bit-dl-sra-reads), [`bit get-accs-from-gtdb`](programs.md#bit-get-accs-from-gtdb) |
| [simulating and manipulating sequences](programs.md#sequence-simulation-and-manipulation) | [`bit gen-mg`](programs.md#bit-gen-mg), [`bit gen-reads`](programs.md#bit-gen-reads), [`bit mutate-seqs`](programs.md#bit-mutate-seqs) |
| [coverage and mapping](programs.md#coveragemapping-related) | [`bit cov-analyzer`](programs.md#bit-cov-analyzer), [`bit cov-stats`](programs.md#bit-cov-stats), [`bit mapped-read-stats`](programs.md#bit-mapped-read-stats) |
| [searching and comparing sequences](programs.md#sequence-searchingcomparing) | [`bit ez-screen`](programs.md#bit-ez-screen), [`bit find-overrep-seqs`](programs.md#bit-find-overrep-seqs), [`bit match-reads`](programs.md#bit-match-reads), [`bit aa-diff`](programs.md#bit-aa-diff) |
| [read QC](programs.md#read-qc) | [`bit filter-foldbacks`](programs.md#bit-filter-foldbacks) |
| [working with fasta files](programs.md#fasta-utilities) | [`bit fasta`](programs.md#bit-fasta) and its 11 subcommands |
| [assembly, and characterizing what comes out of it](programs.md#assembly-related) | [`bit assemble`](programs.md#bit-assemble), [`bit normalize-reads`](programs.md#bit-normalize-reads), [`bit summarize-assembly`](programs.md#bit-summarize-assembly), [`bit characterize-genomes`](programs.md#bit-characterize-genomes), [`bit classify-seqs`](programs.md#bit-classify-seqs) |
| [working with GenBank files](programs.md#genbank-format-utilities) | [`bit genbank`](programs.md#bit-genbank) |
| [taxonomy and lineages](programs.md#taxonomy-and-lineage-helpers) | [`bit kraken2`](programs.md#bit-kraken2), [`bit lineage`](programs.md#bit-lineage) |
| [working with tables](programs.md#table-utilities) | [`bit table`](programs.md#bit-table) |
| [functional annotations](programs.md#functional-annotation-helpers) | [`bit filter-ko-results`](programs.md#bit-filter-ko-results), [`bit go`](programs.md#bit-go) |
| [decorating trees in iToL](programs.md#itol-helpers) | [`bit itol`](programs.md#bit-itol) |

| Workflow | Run with | Purpose |
| ------- | ------- | ------- |
| [metagenomics](workflows.md#metagenomics) | `bit run-wf metagenomics` | processes short-read metagenomics data via assembly through to merged taxonomy and KO coverage tables, and recovers and characterizes MAGs |
| [magrec](workflows.md#magrec) | `bit run-wf magrec` | recovers and characterizes MAGs from reads and already-generated assemblies (per-sample assemblies or a co-assembly) |
| [amplicon](workflows.md#amplicon) | `bit run-wf amplicon` | processes short-read amplicon data through to ASVs, a count table, and a taxonomy table largely with dada2 |

---

## Citation info
If you happen to find *bit* useful in your work, please be sure to cite it 🙂

> Lee M. bit: a multipurpose collection of bioinformatics tools. F1000Research 2022, 11:122. [https://doi.org/10.12688/f1000research.79530.1](https://doi.org/10.12688/f1000research.79530.1)

You can get the version you are using by adding the `-v` or `--version` flag to any of the programs.

If you are using a program in *bit* that also leverages another program, please be sure to cite them too. For instance, the `bit go` subcommands use [goatools](https://github.com/tanghaibao/goatools). For cases where *bit* relies on other programs like those, it will be indicated in the help menu of that *bit* program, and on its entry on the [Programs](programs.md) page.

---

## Shameless plug
For [phylogenomics](https://astrobiomike.github.io/genomics/phylogenomics), check out [GToTree](https://astrobiomike.org/gtotree/) 🙂
