#!/usr/bin/env bash
#
# download_data.sh — reproducibly fetch the pinned reference datasets for the G>A / splicing analysis.
#
# Usage:
#   bash scripts/download_data.sh                                # default: the LIGHT datasets (gencode, clinvar, variant-summary)
#   bash scripts/download_data.sh --all                          # everything, incl. the heavy SpliceAI VCF
#   bash scripts/download_data.sh --clinvar --variant-summary    # only the named datasets (name as many as you like)
#   bash scripts/download_data.sh --list                         # show the datasets + sizes and exit
#
#   --gencode          GENCODE v50 annotation GTF                 (DB#2 source)        ~50 MB
#   --clinvar          ClinVar dated VCF (+tbi)                   (DB#1 source)        ~250 MB
#   --variant-summary  ClinVar variant_summary (HGNC + transcript)(strand/gene join)  ~420 MB
#   --spliceai         Ensembl SpliceAI MANE delta VCF (+tbi)     (DB#3 source)        ~27 GB   [heavy]
#
# Reproducible: versions are pinned below (dated filenames; no "latest"). Integrity:
#   * where the PROVIDER publishes a checksum (GENCODE, ClinVar VCF) we VERIFY against it and abort on mismatch;
#   * where it does NOT (the dated variant_summary archive, Ensembl SpliceAI) we pin by the
#     IMMUTABLE dated filename and log the byte size -- we do not fabricate a provider-style md5.
# Raw data -> data/raw/ (gitignored). Provenance -> data/manifest.tsv (tracked).
set -euo pipefail

# ------------------------------------------------------------------ pinned versions
GENOME_BUILD="GRCh38/hg38"
GENCODE_RELEASE="50"              # https://www.gencodegenes.org/human/releases.html
CLINVAR_DATE="20260715"          # dated weekly VCF (NOT the rolling clinvar.vcf.gz)
CLINVAR_SUMMARY_MONTH="2026-07"  # monthly variant_summary archive (nearest snapshot to the VCF date)

# ------------------------------------------------------------------ paths + helpers
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RAW="${REPO_ROOT}/data/raw"
mkdir -p "${RAW}/gencode" "${RAW}/clinvar" "${RAW}/spliceai"

log(){ printf '[download] %s\n' "$*" >&2; }
die(){ printf '[download] ERROR: %s\n' "$*" >&2; exit 1; }

fetch(){ # url dest  — resumable, atomic, skips if already present
  local url="$1" dest="$2"
  mkdir -p "$(dirname "$dest")"
  if [[ -s "$dest" ]]; then log "present, skip: ${dest##*/}"; return 0; fi
  log "GET ${url}"
  curl -fSL --retry 3 --retry-delay 5 -C - -o "${dest}.part" "$url"
  mv "${dest}.part" "$dest"
}
md5_of(){ md5sum "$1" | awk '{print $1}'; }
verify_md5(){ # file expected  — ONLY used where the provider supplies a checksum
  local file="$1" exp="$2" got
  [[ -n "$exp" ]] || die "no expected md5 for ${file##*/}"
  got="$(md5_of "$file")"
  [[ "$got" == "$exp" ]] || die "md5 MISMATCH ${file##*/}: expected ${exp}, got ${got}"
  log "md5 OK (provider-verified): ${file##*/}"
}
pin_size(){ # file  — for inputs with NO provider checksum: pin by dated filename + log the byte size
  local file="$1" b; b=$(stat -c%s "$file" 2>/dev/null || wc -c <"$file")
  log "pinned by dated filename; ${b} bytes: ${file##*/}  (no provider checksum -> record size in data/manifest.tsv)"
}

# ------------------------------------------------------------------ dataset fetchers
dl_gencode(){          # DB#2 source — provider MD5SUMS available -> verify
  local base="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${GENCODE_RELEASE}"
  local gtf="gencode.v${GENCODE_RELEASE}.annotation.gtf.gz" exp
  fetch "${base}/${gtf}"  "${RAW}/gencode/${gtf}"
  fetch "${base}/MD5SUMS" "${RAW}/gencode/MD5SUMS"
  exp="$(awk -v f="${gtf}" '{n=$NF; sub(/^[.]\//,"",n); sub(/^[*]/,"",n); if(n==f) print $1}' "${RAW}/gencode/MD5SUMS" | head -1)"
  verify_md5 "${RAW}/gencode/${gtf}" "${exp}"
}
dl_clinvar(){          # DB#1 source — provider .md5 available -> verify
  # NCBI's vcf_GRCh38/ root only ever hosts the CURRENT week's file; weekly/ is the durable archive
  # (every dated release back to 2018), so a pinned past date must be fetched from there, not the root.
  local base="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly"
  local vcf="clinvar_${CLINVAR_DATE}.vcf.gz" exp
  fetch "${base}/${vcf}"     "${RAW}/clinvar/${vcf}"
  fetch "${base}/${vcf}.tbi" "${RAW}/clinvar/${vcf}.tbi"
  fetch "${base}/${vcf}.md5" "${RAW}/clinvar/${vcf}.md5"
  exp="$(grep -oE '[0-9a-f]{32}' "${RAW}/clinvar/${vcf}.md5" | head -1)"
  verify_md5 "${RAW}/clinvar/${vcf}" "${exp}"
}
dl_variant_summary(){  # ClinVar tab-delimited summary (HGNC_ID + NM_ transcript per VariationID) — no provider md5
  local base="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive"
  local f="variant_summary_${CLINVAR_SUMMARY_MONTH}.txt.gz"
  fetch "${base}/${f}" "${RAW}/clinvar/${f}"
  pin_size "${RAW}/clinvar/${f}"
}
dl_spliceai(){         # DB#3 source — Ensembl publishes no per-file checksum
  local base="https://ftp.ensembl.org/pub/data_files/homo_sapiens/GRCh38/variation_plugins"
  local vcf="spliceai_scores.raw.snv.ensembl_mane_v1.4.grch38.vcf.gz"
  log "SpliceAI is ~27 GB — this will take a while."
  fetch "${base}/${vcf}"     "${RAW}/spliceai/${vcf}"
  fetch "${base}/${vcf}.tbi" "${RAW}/spliceai/${vcf}.tbi"
  pin_size "${RAW}/spliceai/${vcf}"
}

# ------------------------------------------------------------------ dataset registry + CLI
LIGHT=(gencode clinvar variant_summary)   # default set (no big downloads)
HEAVY=(spliceai)                          # only via --all or by explicit name

usage(){
  cat >&2 <<EOF
usage: bash scripts/download_data.sh [--all | <dataset flags...>]
  (no args)          fetch the LIGHT datasets: ${LIGHT[*]}
  --all              fetch everything, incl. HEAVY: ${HEAVY[*]}
  --gencode          GENCODE v${GENCODE_RELEASE} annotation GTF          (~50 MB)
  --clinvar          ClinVar ${CLINVAR_DATE} VCF (+tbi)                 (~250 MB)
  --variant-summary  ClinVar variant_summary ${CLINVAR_SUMMARY_MONTH}    (~420 MB)
  --spliceai         Ensembl SpliceAI MANE delta VCF                    (~27 GB, heavy)
  --list             show this list and exit
Name several to fetch a subset, e.g.:  --clinvar --variant-summary
EOF
}

declare -A WANT
if [[ $# -eq 0 ]]; then
  for d in "${LIGHT[@]}"; do WANT[$d]=1; done
else
  for arg in "$@"; do
    case "$arg" in
      --all)             for d in "${LIGHT[@]}" "${HEAVY[@]}"; do WANT[$d]=1; done ;;
      --gencode)         WANT[gencode]=1 ;;
      --clinvar)         WANT[clinvar]=1 ;;
      --variant-summary) WANT[variant_summary]=1 ;;
      --spliceai)        WANT[spliceai]=1 ;;
      --list|-h|--help)  usage; exit 0 ;;
      *)                 usage; die "unknown flag: $arg" ;;
    esac
  done
fi

log "fetching: ${!WANT[*]}"
[[ ${WANT[gencode]:-}         ]] && dl_gencode
[[ ${WANT[clinvar]:-}         ]] && dl_clinvar
[[ ${WANT[variant_summary]:-} ]] && dl_variant_summary
[[ ${WANT[spliceai]:-}        ]] && dl_spliceai
log "done. Pinned: GENCODE v${GENCODE_RELEASE}, ClinVar ${CLINVAR_DATE} (+summary ${CLINVAR_SUMMARY_MONTH}), build ${GENOME_BUILD}."
