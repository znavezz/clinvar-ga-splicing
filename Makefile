# Splicing G>A pipeline - one command:  make all
#
# Reproducible: inputs are pinned + checksum-verified by scripts/download_data.sh and
# recorded in data/manifest.tsv; the TOOLCHAIN is pinned by environment.yml, which this
# Makefile puts on PATH so a build cannot silently pick up whatever the machine happens
# to have. Verified 2026-07-29: the pinned env reproduces ga_distances.tsv and
# results_summary.csv byte-for-byte against the system toolchain it was developed on
# (bedtools 2.28.0 -> 2.31.1, HTSlib 1.10.2 -> 1.19.1, Python 3.9.25 -> 3.12.3).
#
#   conda env create -f environment.yml     # once; creates the env named in that file
#
#   make download   # fetch pinned raw data (GENCODE, ClinVar, SpliceAI)
#   make all        # build EVERYTHING: DB1/DB2/DB3, the distance table, AND the figures
#   make figures    # (re)render just the figures from an existing table
#   make test       # run all script self-tests (no data needed)
#   make clean      # remove data/processed
#
# Open decisions are variables - override on the command line, e.g.:
#   make all ANCHOR=intron_first TRANSCRIPT_SETS=mane_select
#   make all REBUILD=1            # force-regenerate the expensive DB2/DB3 even if already present

SHELL := /bin/bash
.DELETE_ON_ERROR:
.SECONDARY:

# ---- pinned toolchain -------------------------------------------------------------------
# Put the conda env's bin FIRST on PATH so bedtools/tabix/bgzip/samtools/python3 come from
# environment.yml rather than from whatever the host provides. General unix tools (awk, sort,
# md5sum) are not in the env and still resolve from the system PATH behind it.
# CONDA_ENV overrides the location; USE_CONDA=0 opts out entirely and uses the host toolchain.
CONDA_ENV ?= $(firstword $(wildcard $(HOME)/.conda/envs/splicing $(HOME)/.conda/envs/splicing-verify))
USE_CONDA ?= 1
ifeq ($(USE_CONDA),1)
  ifneq ($(wildcard $(CONDA_ENV)/bin/bedtools),)
    export PATH := $(CONDA_ENV)/bin:$(PATH)
  endif
endif

# ---- pinned inputs (produced by scripts/download_data.sh) ----
GENCODE_GTF      ?= data/raw/gencode/gencode.v50.annotation.gtf.gz
CLINVAR_VCF      ?= data/raw/clinvar/clinvar_20260715.vcf.gz
VARIANT_SUMMARY  ?= data/raw/clinvar/variant_summary_2026-07.txt.gz
SPLICEAI_VCF     ?= data/raw/spliceai/spliceai_scores.raw.snv.ensembl_mane_v1.4.grch38.vcf.gz

# ---- tunable parameters: SINGLE SOURCE OF TRUTH in config.env ----
# Edit config.env (not here). The same file also feeds the figure scripts via
# scripts/_config.py, so a value can't drift between the pipeline and the figures.
# One-off override still works, e.g.:  make figures SPLICEAI_DELTA_STRONG=0.8
include config.env

# Fail loud if config.env is missing/empty for any required parameter - no silent default drift
# (mirrors CFG.require() on the Python side).
REQUIRED_CFG := ANCHOR TRANSCRIPT_SETS CLINVAR_SIG GA_STRAND STRAND_METHOD BUILD_DB3 SPLICEAI_MIN \
                SPLICEAI_CUTOFFS SPLICEAI_DELTA_STRONG SPLICEAI_JUNCTION_EXCLUDE_NT SPLICEAI_WINDOW \
                SPLICEAI_JOBS OWNDELTA_SUBSET WITHIN_NT SPLICE_SITE_NT SPLICE_REGION_NT FIG_FORMAT
$(foreach v,$(REQUIRED_CFG),$(if $(strip $($(v))),,$(error config.env is missing required parameter '$(v)')))

# Output paths (overridable):
#   PROC    = DB1/DB2/DB3 + the final table
#   RESULTS = figures + summaries
# The expensive, strand-independent DB2/DB3 are reused if already present (see the REBUILD guard on their
# rules), so re-running after a strand change does NOT regenerate the 27 GB DB3. REBUILD=1 forces it.
PROC    ?= data/processed
RESULTS ?= results
PY   := python3
SS   := $(foreach s,$(TRANSCRIPT_SETS),$(PROC)/splice_sites.$(s).bed)

.PHONY: all figures download test clean reproduce check-tools

# ---- timestamped logging built into make ---------------------------------------------------
# `make all` / `make figures` re-exec THEMSELVES through a wall-clock timestamper + tee, so
# every line (make recipes, script output, the DB3 tabix heartbeat) lands timestamped in
# data/processed/make_<target>.log - no wrapper script needed:
#   make all            # full build: table + figures     -> data/processed/make_all.log
#   FRESH=1 make all    # first delete DB3 + final table  (force the 27 GB tabix to rerun)
#   make figures        # ONLY re-render the figures       -> data/processed/make_figures.log
# TS_LOG guards the re-exec against infinite recursion; `TS_LOG=1 make all` runs raw (no wrapper).
# Figure scope: the paper's plots are exonic+intronic (inside a MANE transcript) - so
# that is the only scope built. Other scopes remain available on demand without touching the code, e.g.
# `make figures REGIONS=intronic` or `make figures REGIONS='exonic_intronic all'` for a sensitivity check.
REGIONS ?= exonic_intronic

ifndef TS_LOG
all figures:
	@mkdir -p $(PROC)
	@if [ "$(FRESH)" = "1" ] && [ "$@" = "all" ]; then \
	  echo "[fresh] removing DB3 + final table so the tabix reruns" ; \
	  rm -f $(PROC)/spliceai_sites.bed $(PROC)/ga_distances.tsv ; fi
	@set -o pipefail ; TS_LOG=1 PYTHONUNBUFFERED=1 $(MAKE) --no-print-directory $@ 2>&1 \
	  | while IFS= read -r l ; do printf '%(%F %T)T  %s\n' -1 "$$l" ; done \
	  | tee $(PROC)/make_$@.log
else

# `all` builds EVERYTHING: the distance table AND the figures (figures depends on the table).
all: $(PROC)/ga_distances.tsv figures

# ---- the paper's figures: Figure 1B (splice-class breakdown) and Figure 1C/D (distance) ----
# One scope (the default) -> straight into results/figures/. Several scopes -> one subdirectory each, since
# then the names would collide. Changing the scope is a pure --region filter; the table is never rebuilt.
# results/figures is wiped first, so it always holds exactly what the current run produced.
figures: $(PROC)/ga_distances.tsv
	@rm -rf $(RESULTS)/figures ; nreg=`echo $(REGIONS) | wc -w` ; \
	for r in $(REGIONS); do \
	  if [ "$$nreg" -eq 1 ]; then out=$(RESULTS)/figures ; else out=$(RESULTS)/figures/$$r ; fi ; \
	  mkdir -p $$out ; echo "== figures: region=$$r -> $$out ==" ; \
	  $(PY) scripts/fig_breakdown.py --table $(PROC)/ga_distances.tsv --region $$r \
	      --spliceAI_cutoff $(SPLICEAI_DELTA_STRONG) --format $(FIG_FORMAT) --outdir $$out ; \
	  $(PY) scripts/fig_distance_percent.py --table $(PROC)/ga_distances.tsv --region $$r \
	      --within $(WITHIN_NT) --strong $(SPLICEAI_DELTA_STRONG) --format $(FIG_FORMAT) --outdir $$out ; \
	done
	$(PY) scripts/results_summary.py --table $(PROC)/ga_distances.tsv \
	    --out $(RESULTS)/results_summary.csv
	@$(PY) scripts/methods_counts.py --table $(PROC)/ga_distances.tsv \
	    --variants $(PROC)/clinvar_variants.bed --sites $(firstword $(SS)) \
	    --log $(PROC)/make_all.log --out $(RESULTS)/methods_counts.tsv || \
	  echo "[methods-counts] skipped (internal provenance only; not a deliverable)" 

endif

# `download` fetches the light inputs + the DB3 source (the ~27 GB Ensembl SpliceAI delta VCF),
# passed as explicit flags to scripts/download_data.sh.
download:
	bash scripts/download_data.sh --gencode --clinvar --variant-summary --spliceai

# ---- one-command reproduction from a clean checkout (see README.md "Run it") ----
# check tools -> download the pinned raw data -> build DB1/DB2/DB3 + table -> both figure versions
# -> self-tests. `download` fetches the DB3 source (the ~27 GB Ensembl SpliceAI delta VCF).
# Measured: ~30 GB free disk, and `make all` takes ~4 min once the data is present (BUILD_DB3=0,
# the default). BUILD_DB3=1 adds ~0.5 GB and roughly 40 min - that tabix scan is the long part.
reproduce: check-tools
	$(MAKE) download
	$(MAKE) all
	$(MAKE) test
	@echo "[reproduce] DONE -> $(PROC)/ga_distances.tsv + $(RESULTS)/figures/"

# fail loudly up front if a required external tool (or python lib) is missing
check-tools:
	@if [ "$(USE_CONDA)" = "1" ] && [ -x "$(CONDA_ENV)/bin/bedtools" ]; then \
	   echo "[check-tools] toolchain: pinned conda env $(CONDA_ENV)" ; \
	 else \
	   echo "[check-tools] toolchain: HOST (no pinned env in use). Create it with" ; \
	   echo "[check-tools]   conda env create -f environment.yml" ; \
	   echo "[check-tools] or set CONDA_ENV=/path/to/env. USE_CONDA=0 silences this deliberately." ; \
	 fi
	@miss= ; for t in $(PY) bedtools tabix bgzip samtools awk sort curl md5sum; do \
	  command -v $$t >/dev/null 2>&1 || miss="$$miss $$t" ; done ; \
	  if [ -n "$$miss" ]; then echo "[check-tools] MISSING:$$miss" >&2 ; exit 1 ; fi
	@echo "[check-tools] bedtools $$(bedtools --version | awk '{print $$2}') @ $$(command -v bedtools)"
	@echo "[check-tools] tabix    $$(tabix --version | head -1 | awk '{print $$3}') @ $$(command -v tabix)"
	@echo "[check-tools] python   $$($(PY) -V | awk '{print $$2}') @ $$(command -v $(PY))"
	@$(PY) -c "import pandas, matplotlib; print('[check-tools] python libs: pandas', pandas.__version__, '/ matplotlib', matplotlib.__version__)"

# ---- DB#2: splice sites (occurs-at) - one BED per transcript set (variant-independent) ----
# Expensive + independent of strand/is_ga: reuse an existing file instead of regenerating. REBUILD=1 forces it.
$(PROC)/splice_sites.%.bed: scripts/extract_splice_sites.py $(GENCODE_GTF)
	@mkdir -p $(PROC)
	@if [ -s "$@" ] && [ -z "$(REBUILD)" ]; then echo "[db2] reuse existing $@ (REBUILD=1 forces rebuild)"; else \
	  set -o pipefail; $(PY) $< --gtf $(GENCODE_GTF) --transcript-set $* --anchor $(ANCHOR) --out - \
	    | tail -n +2 | sort -k1,1 -k2,2n > $@ ; fi

# ---- DB#1: ClinVar variants (G>A flagged, all subs kept) ----
$(PROC)/clinvar_variants.bed: scripts/clinvar_variants.py $(CLINVAR_VCF) $(GENCODE_GTF)
	@mkdir -p $(PROC)
	set -o pipefail; $(PY) $< --vcf $(CLINVAR_VCF) --significance '$(CLINVAR_SIG)' \
	    --ga-strand $(GA_STRAND) --strand-method $(STRAND_METHOD) \
	    --gene-strand-gtf $(GENCODE_GTF) --variant-summary $(VARIANT_SUMMARY) --out - \
	  | sort -k1,1 -k2,2n > $@

# ---- DB#3: SpliceAI affect-splicing positions (tabix in windows around variants) ----
# Expensive (27 GB tabix) + independent of strand/is_ga (keyed on variant POSITIONS, which don't change with
# the strand method): reuse an existing file instead of regenerating. REBUILD=1 forces it.
$(PROC)/spliceai_sites.bed: scripts/spliceai_sites.py $(PROC)/clinvar_variants.bed
	@mkdir -p $(PROC)
	@if [ "$(BUILD_DB3)" != "1" ]; then \
	  echo "[db3] OFF (BUILD_DB3=0): dist_spliceai_* stay empty; no result uses them. Set BUILD_DB3=1 to build."; : > $@ ; \
	elif [ -s "$@" ] && [ -z "$(REBUILD)" ]; then echo "[db3] reuse existing $@ (REBUILD=1 forces rebuild)"; \
	elif [[ -s "$(SPLICEAI_VCF)" ]]; then \
	  set -o pipefail; $(PY) scripts/spliceai_sites.py --variants $(PROC)/clinvar_variants.bed --vcf $(SPLICEAI_VCF) \
	      --window $(SPLICEAI_WINDOW) --min-delta $(SPLICEAI_MIN) --jobs $(SPLICEAI_JOBS) --out - \
	    | sort -k1,1 -k2,2n > $@ ; \
	else echo "[spliceai] SKIP: no SpliceAI VCF ($(SPLICEAI_VCF))"; : > $@ ; fi

# ---- final: distances + per-variant SpliceAI ----
$(PROC)/ga_distances.tsv: scripts/compute_distances.py \
    $(PROC)/clinvar_variants.bed $(SS) $(PROC)/spliceai_sites.bed
	$(PY) $< --variants $(PROC)/clinvar_variants.bed --splice-sites "$(SS)" \
	    --spliceai $(PROC)/spliceai_sites.bed \
	    --spliceai-vcf $(SPLICEAI_VCF) --cutoffs "$(SPLICEAI_CUTOFFS)" --own-subset $(OWNDELTA_SUBSET) \
	    --junction-exclude $(SPLICEAI_JUNCTION_EXCLUDE_NT) --jobs $(SPLICEAI_JOBS) --gtf $(GENCODE_GTF) --procdir $(PROC) --out $@

test:
	$(PY) scripts/extract_splice_sites.py --self-test
	$(PY) scripts/clinvar_variants.py --self-test
	$(PY) scripts/spliceai_sites.py --self-test
	$(PY) scripts/compute_distances.py --self-test
	$(PY) scripts/_config.py --self-test
	$(PY) scripts/results_summary.py --self-test
	$(PY) scripts/methods_counts.py --self-test

clean:
	rm -rf $(PROC)
