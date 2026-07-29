# Pathogenic G>A variants and splicing

Takes every pathogenic and likely-pathogenic **G>A** variant in ClinVar, assigns each one to a
**splice class**, and measures its distance to the nearest canonical splice junction.
Build: **GRCh38 / hg38**. Other substitution types are retained in the output table - G>A is a
filter applied at analysis time, not at build time.

> **Scope note.** An earlier design also measured distance to the nearest *SpliceAI
> affect-splicing position* (DB#3). No reported result uses it, so it is **off by default**
> (`BUILD_DB3=0`) and the `dist_spliceai_*` columns come out `NA`. The logic is intact - set
> `BUILD_DB3=1` to restore it. The SpliceAI numbers in the paper come from each variant's own
> delta, read straight from the VCF, which that flag does not affect.

Everything is reproducible from a clean checkout: inputs are version-pinned and checksum-verified,
the toolchain is pinned, every analysis decision is a config variable, and the whole pipeline runs
as **one command** (`make reproduce`).

- [Get the code](#get-the-code)
- [Quick start - one command](#quick-start--one-command)
- [What the build produces](#what-the-build-produces)
- [Requirements](#requirements)
- [Configuration - open decisions are parameters](#configuration--open-decisions-are-parameters)
- [Make targets](#make-targets)
- [Pipeline](#pipeline)
- [Datasets](#datasets)
- [Repository layout](#repository-layout)
- [Documentation](#documentation)
- [Licensing](#licensing)

## Get the code

```bash
git clone git@github.com:znavezz/clinvar-ga-splicing.git        # SSH (needs a GitHub key)
git clone https://github.com/znavezz/clinvar-ga-splicing.git    # HTTPS
cd clinvar-ga-splicing
```

The pipeline is fully determined by the checkout plus [`data/manifest.tsv`](data/manifest.tsv),
which pins every input.

**Without git.** Download
<https://github.com/znavezz/clinvar-ga-splicing/archive/refs/heads/main.zip> and unzip it; the repo carries
no git-dependent build steps.

The repository holds code, configuration and the paper's deliverables only - the raw data (~28 GB)
is fetched by `make download`, not stored in git.

## Quick start - one command

```bash
conda env create -f environment.yml    # once: the pinned toolchain (creates the env 'splicing')
make reproduce                         # everything else
```

`make reproduce` is the single command the Methods refers to. It runs, in order:
`check-tools` → `download` (pinned raw data) → `all` (DB1/DB2/DB3 → distance table → figures →
summary) → `test` (self-tests). It is safe to re-run: the expensive, strand-independent steps are
reused rather than rebuilt.

**Toolchain - pick one.** `make` puts the pinned conda environment first on `PATH`, so a build
cannot silently pick up whatever bedtools/HTSlib the machine happens to have. `make check-tools`
prints which toolchain resolved and from where.

| Option | Use when | Setup |
|---|---|---|
| **Pinned conda env** (default) | Linux/macOS with conda available | `conda env create -f environment.yml` |
| **Docker** | macOS/Windows, or no conda - `bedtools`/`tabix`/`samtools` are awkward to install natively | `docker build -t splicing .` |
| **Host tools** | you already have `python3`+`pandas`+`matplotlib` and `bedtools`/`tabix`/`bgzip`/`samtools`/`make`/`curl`, and deliberately want them | `make reproduce USE_CONDA=0` |

The pinned env was verified to reproduce `ga_distances.tsv` and `results_summary.csv`
byte-for-byte against the toolchain the analysis was developed on (bedtools 2.28.0 → 2.31.1,
HTSlib 1.10.2 → 1.19.1, Python 3.9.25 → 3.12.3).

**Docker equivalent.** Data and results are mounted from the host so they survive the container and
the image stays small:

```bash
docker build -t splicing .
docker run --rm -v "$PWD/data:/work/data" -v "$PWD/results:/work/results" splicing make reproduce
```

(Windows PowerShell: use `${PWD}`; cmd.exe: `%cd%`.)

**Step by step**, if you would rather not run it all at once:

```bash
make check-tools   # fail loudly now if a tool or python lib is missing
make download      # fetch the pinned, checksum-verified raw data
make all           # build the distance table + figures + summary
make test          # script self-tests (no data needed)
```

## What the build produces

| Path | What it is |
|---|---|
| `data/processed/ga_distances.tsv` | the analysis table - one row per ClinVar SNV, with distance to the nearest splice site (per transcript set) and the variant's own SpliceAI scores (`spliceai_ds_*`, `spliceai_own_maxdelta`). Filter to `is_ga==1` at analysis. The `dist_spliceai_*` columns are `NA` unless `BUILD_DB3=1`. Columns: [docs/columns.md](docs/columns.md) |
| `results/figures/ga_splice_breakdown.pdf` | Figure 1B - splice-class breakdown |
| `results/figures/dist_ga_canonical.pdf` | Figure 1C/D - distance distribution |
| `results/results_summary.csv` | every number quoted in the Results, with its definition in [docs/results_summary_dictionary.md](docs/results_summary_dictionary.md) |
| `results/methods_counts.tsv` | internal provenance for the Methods funnel counts, so a changed count shows up as a diff |
| `data/processed/make_all.log` | timestamped log of the whole build |

The deliverables under `results/` are tracked in git; everything under `data/` is regenerable and
ignored.

## Requirements

- **Disk: ~30 GB.** Almost all of it the SpliceAI VCF (~27 GB); GENCODE 119 MB, ClinVar VCF 183 MB,
  ClinVar `variant_summary` 420 MB. The build's own outputs are ~60 MB with the default
  `BUILD_DB3=0`, or ~0.5 GB with it on.
- **Time.** `make all` takes ~4 min once the data is present. The download dominates a cold run.
  `BUILD_DB3=1` adds roughly 40 min - that tabix scan over the 27 GB VCF is the long part.
- **OS.** Linux/macOS natively; Windows via Docker.

Raw inputs are too large for git, so they are fetched, version-pinned and checksum-verified by
[`scripts/download_data.sh`](scripts/download_data.sh), with provenance recorded in
[`data/manifest.tsv`](data/manifest.tsv). Run `bash scripts/download_data.sh --list` to see the
individual dataset flags.

## Configuration - open decisions are parameters

No decision is hard-coded. [`config.env`](config.env) is the single source of truth, read by both
the Makefile and the figure scripts, so a value cannot drift between the pipeline and the plots.
Override any default on the command line:

```bash
make all ANCHOR=intron_first TRANSCRIPT_SETS=comprehensive
```

**Analysis parameters**

| Variable | Default | Meaning |
|---|---|---|
| `ANCHOR` | `exon_terminal` | splice-site base: exon terminal (`c.5714+5`→5) vs first intronic (→4) |
| `TRANSCRIPT_SETS` | `mane_select` | DB#2 version(s); add `comprehensive` for the sensitivity build |
| `STRAND_METHOD` | `mane_membership` | sense strand → `is_ga`: MANE transcript membership with a ClinVar tiebreak, or `gene_name` (the older method) |
| `GA_STRAND` | `transcript` | sense-strand G>A (+gene: genomic G>A, -gene: genomic C>T); or `genomic` |
| `CLINVAR_SIG` | `Pathogenic,Likely_pathogenic` | CLNSIG tokens to keep (exact-token; excludes Conflicting/VUS) |
| `SPLICEAI_DELTA_STRONG` | `0.8` | the strong SpliceAI delta cutoff used by the figures and classes |
| `SPLICEAI_CUTOFFS` | `0.2 ... 0.9` | delta thresholds precomputed as `dist_spliceai_<c>` columns |
| `SPLICEAI_WINDOW` | `10000` | bp around each variant to tabix-query the SpliceAI VCF |
| `WITHIN_NT` | `30` | headline "within N nt of a junction" threshold |
| `BUILD_DB3` | `0` | build DB#3 at all. Off by default: it feeds only the `dist_spliceai_*` columns, which no reported result reads, and it is the most expensive step |
| `FIG_FORMAT` | `pdf` | figure format (`pdf` \| `png` \| `svg`) |

**Build control** (Makefile-level, not analysis decisions)

| Variable | Default | Meaning |
|---|---|---|
| `REBUILD` | unset | force-regenerate the expensive DB2/DB3 even if already present |
| `FRESH` | unset | `FRESH=1 make all` deletes DB3 + the final table first |
| `REGIONS` | `exonic_intronic` | figure scope; e.g. `make figures REGIONS='exonic_intronic all'` |
| `USE_CONDA` / `CONDA_ENV` | `1` / auto-detected | use the pinned env, or point at another one |
| `PROC` / `RESULTS` | `data/processed` / `results` | output directories, for side-by-side comparison builds |

## Make targets

| Target | Does |
|---|---|
| `make reproduce` | check-tools → download → all → test (the one command) |
| `make all` | build DB1/DB2/DB3, the distance table, the figures and the summary |
| `make figures` | re-render only the figures from an existing table |
| `make download` | fetch the pinned raw data |
| `make check-tools` | report the resolved toolchain; fail if anything is missing |
| `make test` | run every script's self-tests (no data needed) |
| `make clean` | remove `data/processed` |

## Pipeline

```mermaid
flowchart LR
    DL["download_data.sh<br/>pinned + checksummed"]

    DL --> GTF["GENCODE GTF"]
    DL --> CVCF["ClinVar VCF"]
    DL --> SVCF["SpliceAI VCF"]

    GTF --> ESS["extract_splice_sites.py"]
    ESS --> DB2[("DB2<br/>splice junctions<br/>where splicing occurs")]

    CVCF --> CVP["clinvar_variants.py"]
    CVP --> DB1[("DB1<br/>variants<br/>sense-strand G&gt;A flagged")]

    SVCF --> SAS["spliceai_sites.py"]
    SAS --> DB3[("DB3<br/>affect-splicing positions<br/>off by default")]
    SVCF --> DELTA["per-variant delta lookup"]

    DB1 --> CD["compute_distances.py<br/>bedtools closest -D ref"]
    DB2 --> CD
    DB3 -.-> CD
    DELTA --> CD
    CD --> OUT["data/processed/ga_distances.tsv"]
```

**DB3 = the SpliceAI sites past the delta cutoff**, and "distance to the nearest DB3 site" is what
the `dist_spliceai_*` columns would hold. It is off by default (see the scope note above); the
SpliceAI values the analysis actually reads come from the per-variant delta lookup, which runs
regardless. (An earlier ESE-motif approach - RESCUE-ESE / ESEfinder - was considered but dropped;
SpliceAI is used instead.)

The expensive, strand-independent DB2/DB3 are reused when already present, so re-running after
changing a parameter does not regenerate the 27 GB DB3; pass `REBUILD=1` to force it.

## Datasets

All public, pinned, and gate-free.

| # | Concept | Source | Pinned |
|---|---|---|---|
| **DB#1** | ClinVar variants | NCBI ClinVar | `clinvar_20260715` (dated, not rolling) |
| **DB#2** | splice sites - where splicing **occurs** | GENCODE (our extractor) | `release_50`; MANE (comprehensive optional) |
| **DB#3** | positions that **affect** splicing - *off by default* | Ensembl MANE SpliceAI (delta ≥ cutoff) | `spliceai...ensembl_mane_v1.4` |

The SpliceAI VCF is downloaded either way: with `BUILD_DB3=0` it is still read for each variant's
own delta, which is what the reported results use.

**No BaseSpace, no gated data:** SpliceAI comes from the public Ensembl FTP (MANE Select SNVs -
fine, since G>A is a SNV). Full provenance, URLs, checksum sources and known limitations are in
[`data/manifest.tsv`](data/manifest.tsv).

## Repository layout

```
Makefile                          the pipeline (make reproduce / make all)
config.env                        single source of truth for every analysis parameter
environment.yml                   pinned conda toolchain
LICENSE                           MIT (the code only; dataset terms are separate)
Dockerfile                        same toolchain, any OS
scripts/download_data.sh          pinned, checksum-verified downloader
scripts/extract_splice_sites.py   DB#2  (MANE/comprehensive; anchor param)
scripts/clinvar_variants.py       DB#1  (G>A flagged, all substitutions kept)
scripts/spliceai_sites.py         DB#3  (affect-splicing positions; Ensembl SpliceAI delta)
scripts/compute_distances.py      final distance table (bedtools closest)
scripts/_config.py                config.env reader + the splice-class definitions
scripts/genome_utils.py           shared chromosome-name normalisation
scripts/fig_breakdown.py          Figure 1B
scripts/fig_distance_percent.py   Figure 1C/D
scripts/results_summary.py        results/results_summary.csv
scripts/methods_counts.py         results/methods_counts.tsv (funnel-count provenance)
data/manifest.tsv                 provenance lockfile (tracked)
data/raw/  data/processed/        data blobs (gitignored, regenerable)
results/                          deliverables: figures + summary (tracked)
docs/                             decisions, methods, results, column dictionary
```

## Documentation

| Document | What it holds |
|---|---|
| [docs/columns.md](docs/columns.md) | column-by-column dictionary for `ga_distances.tsv` |
| [docs/results_summary_dictionary.md](docs/results_summary_dictionary.md) | row-by-row definitions for `results_summary.csv` |

The rationale behind each analysis choice is given in the Methods of the accompanying paper; the
short version is below.

Key decisions, in short (each one a config flip):
**anchor** = `exon_terminal` (`ABCA4 c.5714+5` → 5); **transcript set** = `mane_select`;
**ClinVar significance** = `Pathogenic,Likely_pathogenic`; **G>A strand** = `transcript`;
**DB3** = SpliceAI sites past the delta cutoff, built only on request. The extractor's validation target is
`ABCA4 c.5714+5` = 5 nt to the splice site, asserted in `make test`.

## Licensing

The code in this repository is released under the MIT licence ([`LICENSE`](LICENSE)).

The input datasets are separate and carry their own terms, recorded per-dataset in
[`data/manifest.tsv`](data/manifest.tsv): GENCODE - open (EMBL-EBI); ClinVar - public domain (NCBI);
SpliceAI scores - academic / not-for-profit use (Illumina). Check them before redistributing any
derived data.
