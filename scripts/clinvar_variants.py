#!/usr/bin/env python3
"""
clinvar_variants.py — DB#1: ClinVar VCF -> variants BED (all substitutions kept, G>A flagged).

Keeps ALL SNV substitution types (the G>A filter is a downstream column, not a hard filter,
so other substitutions remain in the table). Filters by clinical significance.
Harmonizes chrom naming to GENCODE style (1 -> chr1); mitochondrial (chrM) records are then EXCLUDED
(no spliceosomal splicing -> out of scope for nuclear splicing).

Output: BED6+  chrom start end name score strand | ref alt sub is_ga gene clnsig
(0-based half-open; one base per SNV).

Usage:
  python3 clinvar_variants.py --vcf clinvar_20260715.vcf.gz --significance Pathogenic --out db1.bed
  python3 clinvar_variants.py --self-test
"""
import argparse, collections, gzip, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from genome_utils import to_chr   # shared chrom normalization (single source across DB1/DB2/DB3)


# Canonical nuclear human chromosomes (GENCODE 'chr' naming). chrM is handled separately (mito, dropped);
# ANY other contig (alt/unplaced/patch scaffolds — chrNT_*, chrNW_*, *_random, *_alt, HLA-*) is out of the
# nuclear/MANE scope and is dropped with a loud report (see the canonical-chromosome guard in the parsers).
CANONICAL = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def report_dropped(dropped):
    """Emit the canonical-chromosome guard summary; LOUD banner if any NON-canonical contig was dropped."""
    if dropped is None:
        return
    chrm = dropped.get("chrM", 0)
    noncanon = {k: v for k, v in dropped.items() if k != "chrM"}
    if noncanon:
        bar = "!" * 90
        sys.stderr.write(
            f"\n{bar}\n"
            f"!!  NON-CANONICAL CHROMOSOMES: dropped {sum(noncanon.values())} P/LP SNV(s) on alt/unplaced\n"
            f"!!  contig(s) {dict(noncanon)} - not in chr1-22,X,Y. Out of nuclear/MANE scope; review if\n"
            f"!!  a new dataset unexpectedly places in-scope variants on these.\n"
            f"{bar}\n")
    sys.stderr.write(
        f"[clinvar] canonical-chromosome guard: kept chr1-22,X,Y only; "
        f"dropped {chrm} chrM SNV(s) (mito) + {sum(noncanon.values())} non-canonical SNV(s)\n")


def parse_info(info):
    """VCF INFO column -> dict of the KEY=VALUE entries. Flag entries (no '=') are dropped.

    Values are left exactly as written: CLNSIG in particular is a compound field whose separators
    matter, and splitting it here would hide that from the significance filter."""
    d = {}
    for kv in info.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def gene_of(info_d):
    """First gene symbol from the INFO GENEINFO field (`SYMBOL:ID|SYMBOL2:ID2`), or ''.

    Note that "first" is positional, not meaningful: at an antisense-overlapping locus GENEINFO can
    lead with either gene, which is exactly why this is NOT used to resolve strand. Strand comes
    from MANE membership with a ClinVar variant_summary tiebreak."""
    gi = info_d.get("GENEINFO", "")
    return gi.split(":")[0] if gi else ""


def is_snv(ref, alt):
    """Is this a single-nucleotide substitution over ACGT?

    Excludes indels, and also anything with N or an IUPAC ambiguity code -- a variant whose ref or
    alt base is not a definite A/C/G/T cannot be classified as G>A either way."""
    return len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT"


def significance_ok(clnsig, wanted):
    """Keep if any accepted classification TOKEN is present. `wanted` is a comma-separated list
    of exact CLNSIG tokens (e.g. 'Pathogenic,Likely_pathogenic'). Token-based (split on / , |)
    so 'Pathogenic' does NOT accidentally match 'Conflicting_classifications_of_pathogenicity'."""
    want = {w.strip().lower() for w in wanted.split(",") if w.strip()}
    return any(tok.strip().lower() in want for tok in re.split(r"[/,|]", clnsig))


def _iter_gtf(gtf_path):
    """Yield split GENCODE GTF feature records (>=9 fields; comment/short lines skipped). One reader
    shared by build_gene_strand and build_mane_refs so the GTF parse can't drift between strand methods."""
    opener = gzip.open if gtf_path.endswith(".gz") else open
    with opener(gtf_path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 9:
                yield f


def build_gene_strand(gtf_path):
    """gene_name -> strand ('+'/'-') from GENCODE 'gene' feature lines (first seen wins)."""
    name_re = re.compile(r'gene_name "([^"]+)"')
    m = {}
    for f in _iter_gtf(gtf_path):
        if f[2] != "gene":
            continue
        mm = name_re.search(f[8])
        if mm:
            m.setdefault(mm.group(1), f[6])
    return m


def sense_ga(ref, alt, gstrand):
    """sense-strand G>A: '+' gene -> genomic G>A; '-' gene -> genomic C>T; unknown -> -1."""
    if gstrand == "+":
        return int(ref == "G" and alt == "A")
    if gstrand == "-":
        return int(ref == "C" and alt == "T")
    return -1


# ---------------------------------------------------------------------------
# Strand method 2: MANE-transcript membership — the method used for the published analysis.
# Strict cascade  MANE -> ClinVar -> ambiguous:
#   1. MANE     — the variant sits in exactly one MANE Select transcript -> that transcript's strand
#                 (coordinate-based, unambiguous; fixes the overlapping-gene is_ga bug at the root).
#   2. ClinVar  — otherwise (antisense overlap of two MANE transcripts, OR outside MANE): ClinVar's
#                 curated gene from variant_summary (HGNC -> GeneSymbol) -> its GENCODE strand. At an
#                 antisense overlap the pick must be one of the two candidate strands. (GENEINFO is
#                 deliberately NOT used — see clinvar_strand.)
#   3. ambiguous— neither concludes -> strand '.', is_ga=0 (we do NOT claim a G>A we can't verify, to
#                 minimize false positives), and a LOUD alert so unresolved strands are never silent.
# ---------------------------------------------------------------------------
def _merge(intervals):
    """Merge (start, end) pairs into sorted non-overlapping intervals -> (starts, ends) for bisect."""
    if not intervals:
        return [], []
    intervals.sort()
    starts, ends = [], []
    cs, ce = intervals[0]
    for s, e in intervals[1:]:
        if s <= ce:                 # overlapping/touching (half-open) -> extend
            ce = max(ce, e)
        else:
            starts.append(cs); ends.append(ce); cs, ce = s, e
    starts.append(cs); ends.append(ce)
    return starts, ends


def build_mane_refs(gtf_path):
    """From GENCODE: (a) per-(chrom,strand) MERGED MANE_Select transcript spans for coordinate strand
    lookup; (b) gene_name->strand and hgnc_id->strand maps (the ClinVar tiebreaker / non-MANE fallback);
    (c) the same MANE_Select spans UNMERGED, keeping each gene's name, so a variant's gene can be read
    off the very coordinates that decide its strand (see mane_gene_at)."""
    name_re = re.compile(r'gene_name "([^"]+)"')
    hgnc_re = re.compile(r'hgnc_id "([^"]+)"')
    raw = {}                        # (chrom, strand) -> [(start0, end), ...]
    named = {}                      # (chrom, strand) -> [(start0, end, gene_name), ...]
    name_strand, hgnc_strand = {}, {}
    for f in _iter_gtf(gtf_path):
        if f[2] == "gene":
            nm = name_re.search(f[8]); hg = hgnc_re.search(f[8])
            if nm: name_strand.setdefault(nm.group(1), f[6])
            if hg: hgnc_strand.setdefault(hg.group(1), f[6])
        elif f[2] == "transcript" and 'tag "MANE_Select"' in f[8]:
            raw.setdefault((f[0], f[6]), []).append((int(f[3]) - 1, int(f[4])))
            nm = name_re.search(f[8])
            if nm:
                named.setdefault((f[0], f[6]), []).append((int(f[3]) - 1, int(f[4]), nm.group(1)))
    mane = {}                       # chrom -> {'+': (starts, ends), '-': (starts, ends)}
    for (chrom, strand), ivs in raw.items():
        mane.setdefault(chrom, {})[strand] = _merge(ivs)
    # chrom -> strand -> (starts, ends, names, maxend). `maxend` is the running max of `ends`, which lets
    # mane_gene_at stop walking back the moment no earlier span can still reach the query position.
    genes = {}
    for (chrom, strand), ivs in named.items():
        ivs.sort()
        starts = [s for s, _e, _n in ivs]
        ends = [e for _s, e, _n in ivs]
        names = [n for _s, _e, n in ivs]
        maxend, run = [], 0
        for e in ends:
            run = max(run, e); maxend.append(run)
        genes.setdefault(chrom, {})[strand] = (starts, ends, names, maxend)
    return mane, name_strand, hgnc_strand, genes


def mane_gene_at(genes, chrom, pos0, strand):
    """Names of the MANE Select gene(s) on `strand` whose span covers 0-based `pos0`.

    Deliberately the SAME coordinates `mane_strand_at` reads for strand: a variant's gene and its
    sense strand then come from one decision instead of two independent guesses. In particular, at an
    antisense overlap the strand the cascade resolved also names the gene, so the gene can never
    disagree with `is_ga`. Returns every covering gene; a caller seeing more than one must leave the
    gene unresolved rather than pick, per the project rule that an undetermined value is omitted."""
    import bisect
    d = (genes.get(chrom) or {}).get(strand)
    if not d:
        return set()
    starts, ends, names, maxend = d
    out = set()
    i = bisect.bisect_right(starts, pos0) - 1
    while i >= 0 and maxend[i] > pos0:     # once maxend <= pos0, no earlier span can reach pos0 either
        if ends[i] > pos0:                 # half-open: end is exclusive
            out.add(names[i])
        i -= 1
    return out


def mane_strand_at(mane, chrom, pos0):
    """Set of strands whose merged MANE_Select spans cover 0-based pos0 on chrom (subset of {'+','-'})."""
    import bisect
    d = mane.get(chrom)
    if not d:
        return set()
    out = set()
    for st in ("+", "-"):
        se = d.get(st)
        if not se:
            continue
        starts, ends = se
        i = bisect.bisect_right(starts, pos0) - 1
        if i >= 0 and pos0 < ends[i]:
            out.add(st)
    return out


def load_varsum_genes(path, wanted_ids):
    """VariationID -> [(GeneSymbol, HGNC_ID), ...] from ClinVar variant_summary, GRCh38 rows only,
    restricted to `wanted_ids` (every variant needing the ClinVar step: antisense overlaps + variants
    outside MANE). ALL gene rows per VariationID are kept so clinvar_strand can require unanimity (a
    variant listed under genes on conflicting strands stays ambiguous, never a first-row guess).
    Empty dict if no work is needed; HARD-FAILS if a variant_summary path is configured but missing."""
    if path and wanted_ids and not os.path.exists(path):
        # A path was configured but the file is missing -> misconfiguration (e.g. not downloaded), NOT a
        # deliberate "no strand source". Fail loudly instead of silently making every ClinVar-step variant
        # ambiguous with exit 0.
        raise SystemExit(
            f"[clinvar] FATAL: --variant-summary '{path}' not found, but {len(wanted_ids)} "
            f"antisense/non-MANE variant(s) need it to resolve strand. Download it, or pass "
            f"--variant-summary '' to deliberately run without a strand source (all -> ambiguous).")
    if not path or not wanted_ids:
        return {}
    opener = gzip.open if path.endswith(".gz") else open
    out = {}
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 31 or f[16] != "GRCh38":     # 16 = Assembly, 30 = VariationID
                continue
            vid = f[30]
            if vid in wanted_ids:
                out.setdefault(vid, []).append((f[4], f[5]))   # 4 = GeneSymbol, 5 = HGNC_ID (ALL rows)
    return out


def clinvar_strand(vid, cand, varsum, name_strand, hgnc_strand):
    """ClinVar's curated-gene strand for a variant, from variant_summary ONLY (HGNC_ID, then GeneSymbol),
    mapped to the gene's GENCODE strand. The 'ClinVar' step of MANE -> ClinVar -> ambiguous.
    Resolves ONLY when the evidence is unanimous: map every variant_summary gene for this VariationID to
    its strand (HGNC preferred over GeneSymbol per gene), constrain to `cand` (the MANE candidate strands,
    {'+','-'} at an antisense overlap; None = outside MANE, no constraint), and return the strand only if
    exactly ONE survives. Conflicting genes (both strands) or none -> '.' (ambiguous), never a first-row
    guess. (GENEINFO from the VCF is intentionally NOT used — the unreliable first-symbol-at-a-locus field.)"""
    strands = set()
    for sym, hgnc in varsum.get(vid, []):
        for key, m in ((hgnc, hgnc_strand), (sym, name_strand)):
            st = m.get(key) if key else None
            if st in ("+", "-"):
                strands.add(st)
                break                       # per gene: HGNC wins over GeneSymbol
    if cand is not None:
        strands &= cand                     # antisense overlap: must be one of the two MANE strands
    return next(iter(strands)) if len(strands) == 1 else "."


def clinvar_gene(vid, cand, varsum):
    """ClinVar's curated GENE for a variant, from variant_summary ONLY — the 'ClinVar' step of the gene
    cascade MANE -> ClinVar -> unresolved, mirroring clinvar_strand exactly.

    `cand` = the MANE gene names in play at the position. ClinVar may only pick from among them, so a
    curated symbol can never override a gene MANE has already named on its own (the MUTYH/TOE1 case:
    MANE says TOE1, and TOE1 stands). Empty `cand` means the variant is outside MANE, where there is
    nothing to constrain and ClinVar's symbol is taken as-is. Resolves ONLY when exactly one symbol
    survives; conflicting or absent curation leaves the gene unresolved rather than guessing a first
    row. GENEINFO is not consulted, for the reason given in clinvar_strand."""
    names = {sym for sym, _hgnc in varsum.get(vid, []) if sym}
    if cand:
        names &= cand
    return next(iter(names)) if len(names) == 1 else ""


def iter_variants(lines, significance, ga_strand, gene_strand=None, dropped=None):
    """The gene_name path. Yields BED records (list of str), one per kept SNV.
    is_ga (col 10) = sense-strand G>A when ga_strand='transcript' (gene strand from the gene_strand map),
    else genomic G>A. In transcript mode col 6 carries the gene strand. The VCF parse + canonical guard
    (+ `dropped` tally) and the BED formatting are shared with the mane path via parse_snv_records/bed_row
    (both defined below), so the two strand methods parse and emit the exact same variant set + layout."""
    gs = gene_strand or {}
    for r in parse_snv_records(lines, significance, dropped):
        if ga_strand == "genomic":
            strand_field, isga = ".", int(r["ref"] == "G" and r["alt"] == "A")
        else:  # transcript = sense strand
            gstrand = gs.get(r["gene"])
            strand_field = gstrand or "."
            s = sense_ga(r["ref"], r["alt"], gstrand)
            isga = int(r["ref"] == "G" and r["alt"] == "A") if s < 0 else s  # genomic fallback if strand unknown
        yield bed_row(r, strand_field, isga)


def parse_snv_records(lines, significance, dropped=None):
    """Yield kept P/LP SNV records as dicts — the shared parse for the mane path. Non-canonical
    chromosomes (chrM + alt/unplaced contigs) are dropped by the canonical-chromosome guard; if
    `dropped` (a Counter) is given, dropped in-scope SNVs are tallied per contig for reporting.
    dict keys: chrom, pos (1-based int), vid, ref, alt, gene, clnsig."""
    for line in lines:
        if not line or line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            continue
        chrom = to_chr(f[0])
        info_d = parse_info(f[7])
        clnsig = info_d.get("CLNSIG", "")
        if not significance_ok(clnsig, significance):
            continue
        if chrom == "chrM" or chrom not in CANONICAL:   # canonical-chromosome guard (mito + alt contigs)
            if dropped is not None:
                dropped[chrom] += sum(1 for a in f[4].split(",") if is_snv(f[3], a))
            continue
        gene, vid = gene_of(info_d), (f[2] or ".")
        for alt in f[4].split(","):
            if not is_snv(f[3], alt):
                continue
            yield {"chrom": chrom, "pos": int(f[1]), "vid": vid,
                   "ref": f[3], "alt": alt, "gene": gene, "clnsig": clnsig}


def bed_row(r, strand, isga, mane_gene=""):
    """Col 11 `gene` is ClinVar GENEINFO, kept for provenance only. Col 13 `mane_gene` is the gene the
    strand cascade actually resolved (empty when it could not) — that is the one downstream code may
    trust, because GENEINFO's first-symbol-at-a-locus is the field this cascade exists to avoid."""
    return [r["chrom"], str(r["pos"] - 1), str(r["pos"]), r["vid"], "0", strand,
            r["ref"], r["alt"], f'{r["ref"]}>{r["alt"]}', str(isga), r["gene"], r["clnsig"], mane_gene]


def run(args):
    """Dispatch to the configured strand method and build DB#1.

    `mane_membership` (the published choice) resolves strand from the MANE Select transcript the
    variant sits in, with a ClinVar variant_summary tiebreak for antisense overlaps. `gene_name` is
    the older method, kept switchable so the two can be compared without editing code."""
    if args.strand_method == "mane_membership":
        return run_mane(args)
    gene_strand = None
    if args.ga_strand == "transcript":
        if not args.gene_strand_gtf:
            raise SystemExit("--ga-strand transcript requires --gene-strand-gtf")
        gene_strand = build_gene_strand(args.gene_strand_gtf)
        sys.stderr.write(f"[clinvar] gene->strand map from GENCODE: {len(gene_strand)} genes\n")
    opener = gzip.open if args.vcf.endswith(".gz") else open
    n = 0
    dropped = collections.Counter()
    seen, dups = set(), 0                        # (chrom,start,ref,alt) is the SNV variation identity
    with opener(args.vcf, "rt") as fh, \
         (sys.stdout if args.out == "-" else open(args.out, "w")) as out:
        for rec in iter_variants(fh, args.significance, args.ga_strand, gene_strand, dropped):
            key = (rec[0], rec[1], rec[6], rec[7])
            if key in seen:                      # exact-duplicate variation -> emit once
                dups += 1
                continue
            seen.add(key)
            out.write("\t".join(rec) + "\n")
            n += 1
    if dups:
        sys.stderr.write(f"[clinvar] deduped {dups} exact-duplicate variant row(s) by (chrom,start,ref,alt)\n")
    report_dropped(dropped)
    sys.stderr.write(f"[clinvar] wrote {n} SNV records "
                     f"(significance~='{args.significance}', ga-strand={args.ga_strand})\n")


def run_mane(args):
    """Strand resolution is a strict cascade: MANE -> ClinVar -> ambiguous.
      1. MANE: the variant sits in exactly one MANE Select transcript -> that transcript's strand.
      2. ClinVar: otherwise (antisense overlap of two MANE transcripts, OR outside MANE) use ClinVar's
         curated gene from variant_summary (HGNC -> GeneSymbol) mapped to its GENCODE strand. At an
         antisense overlap the pick must be one of the two candidate strands.
      3. Ambiguous: neither concludes -> strand '.' (is_ga via genomic fallback) + a LOUD alert."""
    if args.ga_strand != "transcript":
        raise SystemExit("--strand-method mane_membership implies sense-strand G>A (use --ga-strand transcript)")
    if not args.gene_strand_gtf:
        raise SystemExit("--strand-method mane_membership requires --gene-strand-gtf (MANE spans + strand)")
    mane, name_strand, hgnc_strand, gene_spans = build_mane_refs(args.gene_strand_gtf)
    sys.stderr.write(f"[clinvar] MANE spans on {len(mane)} chroms; "
                     f"{len(name_strand)} gene->strand, {len(hgnc_strand)} hgnc->strand\n")
    opener = gzip.open if args.vcf.endswith(".gz") else open
    dropped = collections.Counter()
    with opener(args.vcf, "rt") as fh:
        records = list(parse_snv_records(fh, args.significance, dropped))
    report_dropped(dropped)
    # pass 1: MANE membership per record; every non-single case (antisense overlap OR outside MANE)
    # needs the ClinVar step, so gather those VariationIDs for the variant_summary lookup.
    need_clinvar = set()
    for r in records:
        r["cand"] = mane_strand_at(mane, r["chrom"], r["pos"] - 1)
        if len(r["cand"]) != 1:
            need_clinvar.add(r["vid"])              # strand needs the ClinVar step (and so may the gene)
        elif len(mane_gene_at(gene_spans, r["chrom"], r["pos"] - 1, next(iter(r["cand"])))) != 1:
            need_clinvar.add(r["vid"])              # strand is settled but the GENE is not (nested genes)
    varsum = load_varsum_genes(args.variant_summary, need_clinvar)
    # pass 2: resolve (MANE -> ClinVar -> ambiguous) + write
    st = {"mane": 0, "clinvar_antisense": 0, "clinvar_nonmane": 0, "ambig_antisense": 0, "ambig_nonmane": 0,
          "gene_mane": 0, "gene_clinvar": 0, "gene_none": 0}
    ambiguous = []    # strand truly unresolved -> alerted below
    n = 0
    seen, dups = set(), 0                        # (chrom,pos,ref,alt) is the SNV variation identity
    with (sys.stdout if args.out == "-" else open(args.out, "w")) as out:
        for r in records:
            key = (r["chrom"], r["pos"], r["ref"], r["alt"])
            if key in seen:                      # exact-duplicate variation -> emit once (same variant by def)
                dups += 1
                continue
            seen.add(key)
            cand = r["cand"]
            if len(cand) == 1:                                   # (1) MANE
                strand = next(iter(cand)); st["mane"] += 1
            else:                                                # (2) ClinVar (antisense overlap or non-MANE)
                antisense = len(cand) == 2
                strand = clinvar_strand(r["vid"], cand if antisense else None,
                                        varsum, name_strand, hgnc_strand)
                if strand in ("+", "-"):
                    st["clinvar_antisense" if antisense else "clinvar_nonmane"] += 1
                else:                                            # (3) ambiguous
                    st["ambig_antisense" if antisense else "ambig_nonmane"] += 1
                    ambiguous.append(f'{r["vid"]}({r["chrom"]}:{r["pos"]},{"antisense" if antisense else "non-MANE"})')
            # is_ga is THREE-valued for the ambiguous case (strand='.'): only genomic G>A/C>T flip their
            # sense-G>A status with strand, so those are UNDETERMINED (is_ga='NA', omitted from all totals
            # downstream); every other substitution is non-G>A under either strand -> a determinate 0.
            s = sense_ga(r["ref"], r["alt"], strand)
            if s >= 0:
                isga = s
            elif (r["ref"], r["alt"]) in (("G", "A"), ("C", "T")):
                isga = "NA"
            else:
                isga = 0
            # The variant's GENE, by the SAME cascade as its strand: MANE -> ClinVar -> unresolved.
            #   1. MANE     — exactly one MANE Select gene covers the position on the resolved strand.
            #                 It wins outright, so a ClinVar symbol naming an overlapping neighbour can
            #                 never override it (MANE says TOE1 at chr1:45340218; TOE1 stands).
            #   2. ClinVar  — MANE has no answer (outside MANE) or more than one (nested same-strand
            #                 genes): curated variant_summary gene, constrained to the MANE candidates
            #                 when there are any. Exactly how ClinVar breaks the antisense strand tie.
            #   3. unresolved — neither concludes -> empty, and the SpliceAI lookup declines to score
            #                 rather than borrowing another gene's value (cf. is_ga='NA').
            # An unresolved strand leaves both strands' genes in play, since neither is ruled out.
            if strand in ("+", "-"):
                gcand = mane_gene_at(gene_spans, r["chrom"], r["pos"] - 1, strand)
            else:
                gcand = (mane_gene_at(gene_spans, r["chrom"], r["pos"] - 1, "+") |
                         mane_gene_at(gene_spans, r["chrom"], r["pos"] - 1, "-"))
            if len(gcand) == 1:
                mane_gene = next(iter(gcand)); st["gene_mane"] += 1
            else:
                mane_gene = clinvar_gene(r["vid"], gcand, varsum)
                st["gene_clinvar" if mane_gene else "gene_none"] += 1
            out.write("\t".join(bed_row(r, strand, isga, mane_gene)) + "\n")
            n += 1
    if dups:
        sys.stderr.write(f"[clinvar] deduped {dups} exact-duplicate variant row(s) by (chrom,pos,ref,alt)\n")
    n_ambig = st["ambig_antisense"] + st["ambig_nonmane"]
    sys.stderr.write(
        f"[clinvar] wrote {n} SNV records (strand-method=mane_membership; cascade MANE->ClinVar->ambiguous): "
        f"MANE={st['mane']:,}, ClinVar={st['clinvar_antisense'] + st['clinvar_nonmane']:,} "
        f"(antisense {st['clinvar_antisense']:,} + non-MANE {st['clinvar_nonmane']:,}), "
        f"AMBIGUOUS={n_ambig:,} (antisense {st['ambig_antisense']:,} + non-MANE {st['ambig_nonmane']:,})\n")
    sys.stderr.write(
        f"[clinvar] gene cascade MANE->ClinVar->unresolved: MANE={st['gene_mane']:,}, "
        f"ClinVar={st['gene_clinvar']:,}, UNRESOLVED={st['gene_none']:,} "
        f"-> the unresolved decline a gene-matched SpliceAI score rather than borrow one\n")
    # LOUD, unmissable banner for the ambiguous case: strand='.', is_ga=0 (we do NOT claim a G>A we can't
    # verify -> minimizes false positives). Fires only when MANE gives 0 or 2 strands AND ClinVar/
    # variant_summary can't say which gene -> CURATE on new data if you need these variants in scope.
    if n_ambig:
        bar = "!" * 90
        shown = ", ".join(ambiguous[:50]) + (" …" if len(ambiguous) > 50 else "")
        sys.stderr.write(
            f"\n{bar}\n"
            f"!!  STRAND AMBIGUOUS for {n_ambig} variant(s): MANE could not give one strand AND ClinVar\n"
            f"!!  (variant_summary) could not resolve it. Left strand='.', is_ga=0 (not counted as G>A).\n"
            f"!!  CURATE these before trusting their is_ga:\n"
            f"!!  {shown}\n"
            f"{bar}\n")


def self_test():
    vcf = [
        "##fileformat=VCFv4.1",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "1\t100\t111\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=ABCA4:24",          # keep, G>A
        "1\t200\t222\tC\tT\t.\t.\tCLNSIG=Likely_pathogenic;GENEINFO=X:1",         # keep, not G>A
        "2\t300\t333\tG\tA\t.\t.\tCLNSIG=Benign;GENEINFO=Y:2",                    # drop (benign)
        "2\t310\t334\tG\tA\t.\t.\tCLNSIG=Conflicting_classifications_of_pathogenicity;GENEINFO=Y:2",  # drop (not P/LP)
        "MT\t50\t444\tA\tG\t.\t.\tCLNSIG=Pathogenic;GENEINFO=Z:3",                # drop, chrM (mito, out of scope)
        "3\t400\t555\tAC\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=W:4",               # drop (indel)
    ]
    recs = list(iter_variants(vcf, "Pathogenic,Likely_pathogenic", "genomic"))
    ok = True
    def ck(c, m):
        nonlocal ok; ok = ok and c; print(("  PASS " if c else "  FAIL ") + m)
    ck(len(recs) == 2, f"2 records kept (P/LP SNVs; Benign+Conflicting+indel+chrM dropped) (got {len(recs)})")
    ck(not any("Conflicting" in r[11] for r in recs), "Conflicting_..._of_pathogenicity NOT counted as pathogenic")
    ck(recs[0][:3] == ["chr1", "99", "100"], "0-based BED coords + chr prefix")
    ck(recs[0][9] == "1" and recs[0][8] == "G>A", "G>A flagged on the G>A row")
    ck(recs[1][9] == "0" and recs[1][8] == "C>T", "C>T kept but not flagged G>A (control retained)")
    ck(not any(r[0] == "chrM" for r in recs), "chrM (mitochondrial) dropped -- out of scope for nuclear splicing")
    ck(all(r[8] != "-" for r in recs) and not any("AC" in r[6] for r in recs), "indels dropped")
    # sense-strand (transcript) mode: '+' gene -> genomic G>A; '-' gene -> genomic C>T
    gmap = {"PLUSG": "+", "MINUSG": "-"}
    vcf2 = [
        "1\t10\ta\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=PLUSG:1",    # +, genomic G>A -> sense G>A =1
        "1\t20\tb\tC\tT\t.\t.\tCLNSIG=Pathogenic;GENEINFO=MINUSG:2",   # -, genomic C>T -> sense G>A =1
        "1\t30\tc\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=MINUSG:2",   # -, genomic G>A -> sense C>T =0
        "1\t40\td\tC\tT\t.\t.\tCLNSIG=Pathogenic;GENEINFO=PLUSG:1",    # +, genomic C>T -> sense C>T =0
    ]
    r2 = list(iter_variants(vcf2, "Pathogenic", "transcript", gmap))
    ck(r2[0][9] == "1", "sense: + gene genomic G>A -> G>A flagged")
    ck(r2[1][9] == "1", "sense: - gene genomic C>T -> G>A flagged (the strand fix)")
    ck(r2[2][9] == "0", "sense: - gene genomic G>A -> NOT G>A")
    ck(r2[3][9] == "0", "sense: + gene genomic C>T -> NOT G>A")
    ck(r2[1][5] == "-", "gene strand recorded in BED col 6")

    # ---- strand-method 2: MANE membership (§9) ----
    ck(_merge([(0, 10), (10, 20), (30, 40)]) == ([0, 30], [20, 40]), "_merge: touching intervals merge, gaps kept")
    mane = {"chr1": {"+": _merge([(100, 200), (500, 600)]),   # 500-600 = a coding-coding antisense overlap
                     "-": _merge([(300, 400), (500, 600)])}}
    ck(mane_strand_at(mane, "chr1", 150) == {"+"}, "mane: + span -> {'+'}")
    ck(mane_strand_at(mane, "chr1", 350) == {"-"}, "mane: - span -> {'-'}")
    ck(mane_strand_at(mane, "chr1", 550) == {"+", "-"}, "mane: antisense overlap -> {'+','-'}")
    ck(mane_strand_at(mane, "chr1", 50) == set(), "mane: outside any span -> set() (non-MANE)")
    ck(mane_strand_at(mane, "chrX", 150) == set(), "mane: unknown chrom -> set()")
    ck(mane_strand_at(mane, "chr1", 200) == set(), "mane: half-open end is exclusive")
    # GTF readers (build_gene_strand + build_mane_refs share _iter_gtf) — parse a tiny GENCODE-shaped GTF
    import tempfile
    gtf_txt = "".join([
        "#comment header\n",
        'chr1\tHAVANA\tgene\t100\t200\t.\t+\t.\tgene_name "GENEP"; hgnc_id "HGNC:100";\n',
        'chr1\tHAVANA\ttranscript\t100\t200\t.\t+\t.\tgene_name "GENEP"; tag "MANE_Select";\n',
        'chr1\tHAVANA\tgene\t300\t400\t.\t-\t.\tgene_name "GENEM"; hgnc_id "HGNC:200";\n',
        'chr1\tHAVANA\ttranscript\t300\t400\t.\t-\t.\tgene_name "GENEM"; tag "MANE_Select";\n',
        'chr2\tHAVANA\ttranscript\t50\t60\t.\t+\t.\tgene_name "GENEX"; tag "basic";\n',   # not MANE -> ignored
        # antisense overlap: the two genes share coordinates, so ONLY the strand tells them apart
        'chr3\tHAVANA\tgene\t1000\t2000\t.\t+\t.\tgene_name "OVLP_P"; hgnc_id "HGNC:300";\n',
        'chr3\tHAVANA\ttranscript\t1000\t2000\t.\t+\t.\tgene_name "OVLP_P"; tag "MANE_Select";\n',
        'chr3\tHAVANA\tgene\t1500\t2500\t.\t-\t.\tgene_name "OVLP_M"; hgnc_id "HGNC:400";\n',
        'chr3\tHAVANA\ttranscript\t1500\t2500\t.\t-\t.\tgene_name "OVLP_M"; tag "MANE_Select";\n',
        # nested SAME-strand genes: a position inside both has no single gene -> must stay unresolved
        'chr4\tHAVANA\ttranscript\t100\t900\t.\t+\t.\tgene_name "OUTER"; tag "MANE_Select";\n',
        'chr4\tHAVANA\ttranscript\t200\t300\t.\t+\t.\tgene_name "INNER"; tag "MANE_Select";\n',
    ])
    with tempfile.NamedTemporaryFile("w", suffix=".gtf", delete=False) as tf:
        tf.write(gtf_txt); gtf_p = tf.name
    # OUTER/INNER carry no 'gene' line, so they are absent from the gene_name/hgnc maps by construction
    all_named = {"GENEP": "+", "GENEM": "-", "OVLP_P": "+", "OVLP_M": "-"}
    ck(build_gene_strand(gtf_p) == all_named, "build_gene_strand: gene_name -> strand")
    mane_r, nstrand, hstrand, gspans = build_mane_refs(gtf_p)
    ck(nstrand == all_named, "build_mane_refs: name_strand map")
    ck(hstrand == {"HGNC:100": "+", "HGNC:200": "-", "HGNC:300": "+", "HGNC:400": "-"},
       "build_mane_refs: hgnc_strand map")
    ck(mane_strand_at(mane_r, "chr1", 150) == {"+"} and mane_strand_at(mane_r, "chr1", 350) == {"-"},
       "build_mane_refs: MANE spans resolve strand by coordinate")
    ck("chr2" not in mane_r, "build_mane_refs: non-MANE transcript ignored")
    # ---- the variant's GENE comes off the SAME coordinates + strand as its is_ga (never GENEINFO) ----
    ck(mane_gene_at(gspans, "chr1", 150, "+") == {"GENEP"}, "mane_gene_at: gene from the covering MANE span")
    ck(mane_gene_at(gspans, "chr1", 150, "-") == set(), "mane_gene_at: wrong strand -> no gene")
    ck(mane_gene_at(gspans, "chr1", 250, "+") == set(), "mane_gene_at: outside every span -> no gene")
    # antisense overlap: strand is the discriminator, so gene and is_ga cannot disagree
    ck(mane_strand_at(mane_r, "chr3", 1700) == {"+", "-"}, "antisense overlap really is two-stranded")
    ck(mane_gene_at(gspans, "chr3", 1700, "+") == {"OVLP_P"}, "antisense: '+' resolution -> the '+' gene")
    ck(mane_gene_at(gspans, "chr3", 1700, "-") == {"OVLP_M"}, "antisense: '-' resolution -> the '-' gene")
    # nested same-strand genes: two candidates -> caller must leave the gene unresolved, not guess
    ck(mane_gene_at(gspans, "chr4", 250, "+") == {"OUTER", "INNER"}, "nested same-strand: both reported")
    ck(mane_gene_at(gspans, "chr4", 500, "+") == {"OUTER"},
       "nested same-strand: an earlier-starting span that still covers pos is found")
    os.unlink(gtf_p)
    # ClinVar step (variant_summary only; NO GENEINFO). HGNC preferred over GeneSymbol; at an antisense
    # overlap the pick must be a candidate; outside MANE (cand=None) any curated +/- is accepted.
    vs = {"V1": [("GENEA", "HGNC:1")], "V2": [("GENEB", "")]}   # V2 has no HGNC -> falls to GeneSymbol
    nstr = {"GENEA": "-", "GENEB": "+"}
    hstr = {"HGNC:1": "-"}
    ck(clinvar_strand("V1", {"+", "-"}, vs, nstr, hstr) == "-", "clinvar: HGNC ('-') resolves antisense overlap")
    ck(clinvar_strand("V2", {"+", "-"}, vs, nstr, hstr) == "+", "clinvar: GeneSymbol fallback when no HGNC ('+')")
    ck(clinvar_strand("V1", None, vs, nstr, hstr) == "-", "clinvar: non-MANE (cand=None) accepts curated strand")
    ck(clinvar_strand("V9", {"+", "-"}, {}, nstr, hstr) == ".", "clinvar: no variant_summary -> ambiguous (GENEINFO NOT used)")
    # unanimity: a variant listed under genes on CONFLICTING strands stays ambiguous (no first-row guess)
    vsc = {"VC": [("GENEA", "HGNC:1"), ("GENEB", "")]}   # HGNC:1/GENEA = '-', GENEB = '+' -> conflict
    ck(clinvar_strand("VC", {"+", "-"}, vsc, nstr, hstr) == ".", "clinvar: conflicting genes (both strands) -> ambiguous")
    # ---- the GENE cascade's ClinVar step mirrors the strand one: same source, same unanimity rule ----
    ck(clinvar_gene("V1", {"GENEA", "GENEB"}, vs) == "GENEA", "clinvar_gene: curated symbol picks among MANE candidates")
    ck(clinvar_gene("V1", set(), vs) == "GENEA", "clinvar_gene: no MANE candidates (non-MANE) -> unconstrained")
    ck(clinvar_gene("V1", {"GENEB", "GENEC"}, vs) == "", "clinvar_gene: curated symbol not a candidate -> unresolved")
    ck(clinvar_gene("VC", {"GENEA", "GENEB"}, vsc) == "", "clinvar_gene: two curated symbols, both candidates -> unresolved")
    ck(clinvar_gene("V9", {"GENEA"}, vs) == "", "clinvar_gene: no variant_summary row -> unresolved (GENEINFO NOT used)")
    # the cascade's PRECEDENCE end to end, mirroring run_mane: MANE decides where it can; ClinVar only
    # fills MANE's gaps and can never overrule a gene MANE named on its own.
    def resolve_gene(chrom, pos0, strand, vid, varsum):
        gc = (mane_gene_at(gspans, chrom, pos0, strand) if strand in ("+", "-")
              else mane_gene_at(gspans, chrom, pos0, "+") | mane_gene_at(gspans, chrom, pos0, "-"))
        return next(iter(gc)) if len(gc) == 1 else clinvar_gene(vid, gc, varsum)
    vsg = {"G1": [("SOMETHING_ELSE", "")], "G2": [("INNER", "")], "G3": [("OFFMANE", "")]}
    ck(resolve_gene("chr1", 150, "+", "G1", vsg) == "GENEP",
       "gene cascade: MANE is unique -> WINS over a conflicting ClinVar symbol")
    ck(resolve_gene("chr4", 250, "+", "G2", vsg) == "INNER",
       "gene cascade: MANE gives two (nested) -> ClinVar breaks the tie among them")
    ck(resolve_gene("chr9", 10, "+", "G3", vsg) == "OFFMANE",
       "gene cascade: no MANE at all -> ClinVar's curated gene")
    ck(resolve_gene("chr4", 250, "+", "G3", vsg) == "",
       "gene cascade: ClinVar names a non-candidate at a nested locus -> unresolved, never a guess")
    # end-to-end cascade MANE -> ClinVar -> ambiguous over a tiny VCF
    vs3 = {"A2": [("MG", "HGNC:MG")], "A3": [("PG", "HGNC:PG")]}   # A4 deliberately absent -> ambiguous
    nstr3, hstr3 = {"PG": "+", "MG": "-"}, {"HGNC:PG": "+", "HGNC:MG": "-"}
    vcf3 = [
        "1\t150\tA1\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=PG:1",   # + span -> MANE single -> sense G>A =1
        "1\t550\tA2\tC\tT\t.\t.\tCLNSIG=Pathogenic;GENEINFO=Z:9",    # antisense -> ClinVar MG '-' -> C>T sense G>A =1
        "1\t50\tA3\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=Z:9",     # non-MANE -> ClinVar PG '+' -> G>A =1
        "1\t60\tA4\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=Z:9",     # non-MANE, no variant_summary -> ambiguous
    ]
    recs3 = list(parse_snv_records(vcf3, "Pathogenic"))
    for r in recs3:
        r["cand"] = mane_strand_at(mane, r["chrom"], r["pos"] - 1)
    def resolve(r):                                  # mirrors run_mane's cascade + three-valued is_ga
        c = r["cand"]
        if len(c) == 1:
            strand = next(iter(c))
        else:
            strand = clinvar_strand(r["vid"], c if len(c) == 2 else None, vs3, nstr3, hstr3)
        s = sense_ga(r["ref"], r["alt"], strand)
        if s >= 0:
            isga = s
        elif (r["ref"], r["alt"]) in (("G", "A"), ("C", "T")):
            isga = "NA"                              # ambiguous strand AND G>A/C>T -> undetermined
        else:
            isga = 0                                 # ambiguous strand but non-G>A under either strand
        return strand, isga
    res3 = {r["vid"]: resolve(r) for r in recs3}
    ck(res3["A1"] == ("+", 1), "cascade: MANE single (+ span) -> sense G>A")
    ck(res3["A2"] == ("-", 1), "cascade: antisense -> ClinVar '-' -> C>T = sense G>A")
    ck(res3["A3"] == ("+", 1), "cascade: non-MANE -> ClinVar '+' -> G>A")
    ck(res3["A4"] == (".", "NA"), "cascade: non-MANE + no ClinVar, G>A sub -> ambiguous ('.'), is_ga=NA (undetermined)")

    # ---- canonical-chromosome guard (chrM + alt/unplaced contigs dropped, tallied) ----
    vcfc = [
        "1\t100\t.\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=A:1",             # canonical -> keep
        "NT_113889.1\t5\t.\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=B:2",     # alt contig -> drop
        "MT\t7\t.\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=C:3",              # chrM -> drop
    ]
    dr = collections.Counter()
    rc = list(iter_variants(vcfc, "Pathogenic", "genomic", None, dr))
    ck(len(rc) == 1 and rc[0][0] == "chr1", "canonical guard: only chr1-22,X,Y kept")
    ck(dr["chrM"] == 1 and dr["chrNT_113889.1"] == 1, "canonical guard: chrM + non-canonical tallied as dropped")
    drp = collections.Counter()
    rp = list(parse_snv_records(vcfc, "Pathogenic", drp))
    ck(len(rp) == 1 and rp[0]["chrom"] == "chr1" and drp["chrNT_113889.1"] == 1,
       "canonical guard: parse_snv_records drops + tallies non-canonical too")

    print("\nSELF-TEST:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    p = argparse.ArgumentParser(description="ClinVar VCF -> variants BED (G>A flagged).")
    p.add_argument("--vcf")
    p.add_argument("--significance", default="Pathogenic,Likely_pathogenic",
                   help="comma-separated CLNSIG tokens to keep (exact token match, excludes Conflicting)")
    p.add_argument("--ga-strand", default="transcript", choices=["genomic", "transcript"],
                   help="transcript = sense-strand G>A (default); genomic = + strand only")
    p.add_argument("--strand-method", default="gene_name", choices=["gene_name", "mane_membership"],
                   help="how the sense strand is assigned (transcript mode): gene_name = ClinVar GENEINFO "
                        "symbol -> GENCODE gene_name -> strand (V0/V1); mane_membership = the containing "
                        "MANE Select transcript, ClinVar tiebreak for antisense overlaps")
    p.add_argument("--gene-strand-gtf", help="GENCODE GTF for gene->strand / MANE spans (transcript mode)")
    p.add_argument("--variant-summary", default="",
                   help="ClinVar variant_summary(.txt.gz) — the antisense-overlap tiebreaker for mane_membership")
    p.add_argument("--out", default="-")
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args()
    if a.self_test:
        sys.exit(self_test())
    if not a.vcf:
        p.error("--vcf required (or --self-test)")
    run(a)


if __name__ == "__main__":
    main()
