# `ga_distances.tsv` - column data dictionary

One row per ClinVar SNV (all substitutions; filter `is_ga==1` for the G>A analysis).
Built by [`scripts/compute_distances.py`](../scripts/compute_distances.py) from DB1 (variants),
DB2 (splice sites), DB3 (SpliceAI affect-splicing positions), and the SpliceAI VCF (per-variant own effect).

Distances use `bedtools closest -D ref`: **signed** genomic distance in nt (negative = feature
upstream / lower coord, positive = downstream). Figures use the absolute value.

| # | column | source | meaning |
|---|---|---|---|
| 1 | `chrom` | DB1 | chromosome (`chr`-prefixed) |
| 2 | `start` | DB1 | 0-based start (BED) |
| 3 | `end` | DB1 | end (BED half-open; SNV → `start+1`) |
| 4 | `id` | DB1 | ClinVar Variation ID |
| 5 | `score` | DB1 | BED score placeholder (`0`) |
| 6 | `strand` | DB1 | sense (gene) strand `+`/`-`; **`.` = ambiguous/unresolved** (under `STRAND_METHOD=mane_membership`: MANE gave 0 or 2 strands AND ClinVar `variant_summary` couldn't resolve it - flagged in a loud build banner) |
| 7 | `ref` | DB1 | reference base |
| 8 | `alt` | DB1 | alternate base |
| 9 | `sub` | DB1 | substitution string, e.g. `G>A` |
| 10 | `is_ga` | DB1 | `1` if **sense-strand** G>A, `0` if not, `NA` if undetermined - the analysis filter. `NA` = strand-ambiguous (`strand='.'`) **and** a genomic G>A/C>T, whose sense-G>A status flips with strand and so can't be classified; these are **omitted from all totals** (`_config.load_ga_table`). Other ambiguous-strand rows (sub can't be a sense G>A under either strand) are a determinate `0`. |
| 11 | `gene` | DB1 | gene symbol from ClinVar `GENEINFO` (**first symbol at the locus**). Carried for provenance only - **nothing analytical reads it**, because that field misnames the gene exactly where genes overlap. Use `mane_gene`. |
| 12 | `clnsig` | DB1 | ClinVar clinical significance (`CLNSIG`) - all rows are Pathogenic / Likely_pathogenic |
| 13 | `mane_gene` | DB1 | the MANE Select gene the variant belongs to, taken from the **same** coordinates and resolved strand that produced `strand` and `is_ga` (`clinvar_variants.mane_gene_at`). Empty when undetermined: outside MANE, ambiguous strand, or two same-strand genes covering the position. This is the gene the SpliceAI lookup matches on, so a variant's prediction and its `is_ga` can never come from different genes; an empty value makes the lookup decline to score rather than guess. |
| 14 | `dist_ss_mane_select` | DB2 | signed distance to nearest **canonical splice junction** (MANE Select) |
| 15 | `type_ss_mane_select` | DB2 | type of that nearest junction: `donor` or `acceptor` |
| 16-23 | `dist_spliceai_<c>`, c ∈ {0.2,0.3,...,0.9} | DB3 | signed distance to nearest **DB3 site**: a SpliceAI position with **delta ≥ c** (DB3) **AND more than ±5 nt from a canonical MANE splice junction** (the junction-exclusion refinement, `SPLICEAI_JUNCTION_EXCLUDE_NT`) - a non-junction splice-affecting position, not the splice signal itself. Precomputed across the grid, so the cutoff (**0.8** → `dist_spliceai_0.8`) is a **free filter** - change it without rebuilding. Empty unless `BUILD_DB3=1`. |
| 24 | `region` | `--gtf` | **`exonic` / `intronic` / `intergenic`** (vs MANE exons + gene spans). The literal value `intergenic` means **outside any MANE Select transcript**, not outside all genes: of 475 such variants only 39 fall outside every annotated gene, while 381 sit in protein-coding and 72 in lncRNA genes that simply have no MANE Select transcript. Reported as *intergenic / outside MANE*. Drives the exonic-only vs all-variants versions as a pure filter. |
| 25 | `spliceai_ds_ag` | SpliceAI VCF | this variant's **acceptor-gain** delta score (0..1) |
| 26 | `spliceai_ds_al` | SpliceAI VCF | **acceptor-loss** delta score |
| 27 | `spliceai_ds_dg` | SpliceAI VCF | **donor-gain** delta score |
| 28 | `spliceai_ds_dl` | SpliceAI VCF | **donor-loss** delta score |
| 29 | `spliceai_dp_ag` | SpliceAI VCF | acceptor-gain **position**: offset in nt from the variant (-50..+50; genomic pos = `start`+1 + this) |
| 30 | `spliceai_dp_al` | SpliceAI VCF | acceptor-loss position (offset nt) |
| 31 | `spliceai_dp_dg` | SpliceAI VCF | donor-gain position (offset nt) |
| 32 | `spliceai_dp_dl` | SpliceAI VCF | donor-loss position (offset nt) |
| 33 | `spliceai_own_maxdelta` | SpliceAI VCF | this variant's **max** delta = `max(ds_ag,ds_al,ds_dg,ds_dl)`; `NA` if not in the MANE SpliceAI VCF, **or** if the variant's gene could not be matched at a multi-gene position (never imputed from another gene) |

_(Exact order is authoritative in the file header; `dist_spliceai_<c>` expands to one column per `SPLICEAI_CUTOFFS` value.)_

## DB3 = the SpliceAI DELTA (affect-splicing positions)
A **DB3 site** = a position where a mutation is predicted to
alter splicing (**delta ≥ c**) **AND that sits more than ±`SPLICEAI_JUNCTION_EXCLUDE_NT` (=5) nt from a
canonical MANE splice junction** - the junction-exclusion refinement, so a DB3 site is a non-junction splice-affecting
position, not the splice site itself. `dist_spliceai_<c>` = distance to the nearest such DB3 site; the headline
uses **c = 0.8** (`SPLICEAI_DELTA_STRONG`). The build floor is `SPLICEAI_MIN=0.2` (a superset kept
once); the ±5 exclusion and the 0.8 cutoff are applied downstream (in `compute_distances`), so both
can change without re-touching the 27 GB tabix.

## Classification (fig_breakdown)
`+1..+5` / `-1..-5` are HGVS intronic positions: `|dist_ss|` is converted to the HGVS offset
(anchor-aware) so those counts don't move with the DB2 anchor. **Pseudoexon = intronic + a SpliceAI
gain** (`max(ds_dg,ds_ag) ≥ 0.8`), beyond ±5 - a pure gain flag (the Level-2 partner search is not used).
