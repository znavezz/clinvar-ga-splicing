#!/usr/bin/env python3
"""
compute_distances.py - final table: per G>A variant, distance to nearest splice site (DB#2),
nearest non-junction SpliceAI position (DB#3, per cutoff); plus each variant's OWN SpliceAI
profile: 4 delta scores (spliceai_ds_ag/al/dg/dl), 4 delta positions (spliceai_dp_ag/al/dg/dl,
offset in nt from the variant), and spliceai_own_maxdelta. See docs/columns.md.

Junction-exclusion refinement: a DB#3 site is a SpliceAI position with delta >= cutoff AND farther
than +/- --junction-exclude nt from a canonical (MANE) splice junction - a non-junction splice-affecting
position, not the splice signal itself. The near-junction positions are removed once (cutoff-independent)
before the grid.

Distances via `bedtools closest -D ref` (signed genomic distance; +/- = downstream/upstream on
the genome). All inputs must be coordinate-sorted BED (the Makefile sorts them).

Note: reports for ALL variants; filter to G>A (is_ga==1) at analysis time; other
substitutions stay in the table and back the all-substitution figures.

Usage (normally invoked by the Makefile):
  python3 compute_distances.py --variants db1.bed --splice-sites "ss.mane.bed ss.comprehensive.bed" \
      --spliceai db3.bed --spliceai-vcf spliceai.vcf.gz --cutoffs "0.2 0.5 0.8" --out out.tsv
"""
import argparse, os, subprocess, sys, tempfile


def sh(cmd):
    """Run a shell pipeline and return its stdout. Raises CalledProcessError on non-zero exit.

    check=True is deliberate: these are bedtools/sort pipelines whose partial output would look like
    a valid (but short) result, so a silent failure would produce a wrong table rather than no table."""
    return subprocess.run(cmd, shell=True, check=True, text=True,
                          stdout=subprocess.PIPE).stdout


def bed_width(path):
    """Column count of a BED, read from its own first line.

    `bedtools closest` writes the B-feature's columns straight after the query's, so every index into
    the B-side is offset by the variants BED's width. Deriving that width here rather than hard-coding
    it means adding a column upstream cannot silently shift the parse: when `mane_gene` became column
    13, a stale constant made the SiteType lookup return the site's STRAND instead, which emptied the
    donor and acceptor classes without raising anything. Distances survived it (they read the last
    field), so only a type-aware check catches this -- hence the self-test running both widths."""
    with open(path) as fh:
        line = fh.readline()
    return len(line.rstrip("\n").split("\t")) if line.strip() else 0


def closest(variants, ref_bed, feat_col=None):
    """Run bedtools closest; return dict variant_key -> (distance, feature_field).
    variant_key = (chrom, start, ref, alt) from the variants BED (cols 0,1,6,7).
    feat_col = column index WITHIN the -b feature to report (e.g. SiteType); None = skip."""
    res = {}
    if not os.path.getsize(ref_bed):
        return res
    nvar = bed_width(variants)
    # -t first: one nearest; -D ref: signed distance in last column
    out = sh(f"bedtools closest -D ref -t first -a {variants} -b {ref_bed}")
    for line in out.splitlines():
        f = line.split("\t")
        key = (f[0], f[1], f[6], f[7])
        # bedtools writes "." for the B-chrom (and dist -1) when the query's chromosome has NO feature at
        # all (a no-hit) -- that -1 is a sentinel, not a real 1 nt distance. Record NA so |dist| can't
        # masquerade as "1 nt from a splice site". (A genuine -1 = 1 nt upstream keeps a real B-chrom.)
        no_hit = (len(f) <= nvar or f[nvar] == ".")
        dist = "NA" if no_hit else f[-1]
        feat = f[nvar + feat_col] if (feat_col is not None and len(f) > nvar + feat_col) else "."
        res[key] = (dist, feat)
    return res


def load_variants(path):
    """Read the variant BED and return (keys, rows), preserving file order.

    The key is (chrom, start, ref, alt) -- the SNV identity, and the join key for every distance
    column added later. It must be unique per row: closest() indexes distances by it, so a duplicate
    would silently give both rows the last one's distance. clinvar_variants.py already dedupes at the
    source; the check here is a tripwire against that guarantee ever being lost, and it exits rather
    than warns because the resulting table would be wrong in a way nothing downstream could detect."""
    # (chrom, start, ref, alt) is the SNV variation identity and the join key for every distance column.
    # It MUST be unique per row: closest() keys distances on it, so a duplicate would silently give both
    # rows the last one's distance. clinvar_variants.py dedupes at the source; assert here as a tripwire.
    keys, rows = [], []
    seen = set()
    with open(path) as fh:
        for i, line in enumerate(fh, 1):
            f = line.rstrip("\n").split("\t")
            key = (f[0], f[1], f[6], f[7])
            if key in seen:
                sys.exit(f"[distances] FATAL: duplicate variant key {key} at line {i} of {path}; "
                         f"(chrom,start,ref,alt) must be unique per row (dedupe upstream in clinvar_variants.py).")
            seen.add(key)
            keys.append(key)
            rows.append(f)
    return keys, rows


# per-variant SpliceAI profile fields, in output order: 4 delta SCORES then 4 delta POSITIONS.
# (SpliceAI INFO entry layout: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL)
SAI_FIELDS = ["ds_ag", "ds_al", "ds_dg", "ds_dl", "dp_ag", "dp_al", "dp_dg", "dp_dl"]


def _tabix_chunks(regions_bed, vcf, td, jobs):
    """Run `tabix -R regions vcf` split across `jobs` parallel processes (round-robin region chunks),
    each writing to a temp file; return the output file paths. The own-delta tabix does one seek per
    variant position, so splitting those seeks across workers is the speedup. jobs<=1 -> single tabix."""
    nreg = sum(1 for _ in open(regions_bed))
    if jobs <= 1 or nreg <= jobs:
        outp = os.path.join(td, "own.tabix.out")
        subprocess.run(f"tabix -R {regions_bed} {vcf} > {outp} 2>/dev/null || true", shell=True, check=True)
        return [outp]
    chunks = [os.path.join(td, f"own.chunk{k}.bed") for k in range(jobs)]
    fhs = [open(c, "w") for c in chunks]
    with open(regions_bed) as fh:
        for i, ln in enumerate(fh):
            fhs[i % jobs].write(ln)
    for fh in fhs:
        fh.close()
    procs, outs = [], []
    for k, c in enumerate(chunks):
        if not os.path.getsize(c):
            continue
        o = os.path.join(td, f"own.chunk{k}.out")
        outs.append(o)
        procs.append(subprocess.Popen(f"tabix -R {c} {vcf} > {o} 2>/dev/null || true", shell=True))
    for p in procs:
        p.wait()
    sys.stderr.write(f"[distances] own-delta: tabix {nreg:,} variant positions over {len(outs)} parallel workers\n")
    sys.stderr.flush()
    return outs


def spliceai_own_full(variants, vcf, keys, td, ga_only=False, jobs=4, gene_by_key=None):
    """Per-variant OWN SpliceAI profile via `tabix -R` (parallel) over the variant regions.

    ga_only=True restricts the tabix to sense-strand G>A rows (is_ga column == 1) - the analysis
    only uses those, and it's ~4.6x less work; other variants then get an all-'NA' profile.

    For each variant, find the SpliceAI record at its exact position whose ALT matches the
    variant's alt, and return that record's FULL annotation:
        ds_ag ds_al ds_dg ds_dl   delta SCORES  (0..1: how much each event changes splicing)
        dp_ag dp_al dp_dg dp_dl   delta POSITIONS (offset in nt from the variant, -50..+50;
                                  genomic pos of the affected site = variant_pos + DP)
    plus own_maxdelta = max(ds_ag,ds_al,ds_dg,ds_dl)  (kept, same as the old column).

    GENE-MATCHED SELECTION at overlapping loci.  The VCF carries one entry per gene, so a variant
    inside two overlapping genes matches several entries (e.g. FANCA / ZNF276).  We take the entry
    annotated with the variant's OWN gene (`gene_by_key` = the `mane_gene` column, i.e. the gene the
    strand cascade resolved from MANE coordinates -- the same decision that gives is_ga, and NOT
    ClinVar GENEINFO, which is rejected for strand for this exact reason), because the question is
    whether the variant disrupts splicing of the gene it is pathogenic in - not of an antisense
    neighbour that happens to share the coordinate.  Selecting the largest delta instead can import
    an effect from the wrong transcript (verified: chr17:28402322 is SARM1, but SLC46A1 scores 0.98
    there while SARM1 scores 0.00).

    When a multi-gene position names none of the entries after the variant's gene, the variant is
    left UNSCORED ('NA') rather than borrowing another gene's value - the project rule that an
    undetermined value is omitted, never imputed (cf. `drop_unclassifiable`).  A position carrying a
    SINGLE entry has no ambiguity to resolve and is used as-is, so gene-symbol synonyms between
    ClinVar and SpliceAI cannot silently unscore variants.

    Returns dict: key(chrom,start0,ref,alt) -> {field -> str}; all fields 'NA' when the
    variant is absent from the (MANE-only, SNV-only) B VCF.
    This ONLY fills the own-effect columns - distances (DB2/DB3) are untouched."""
    from genome_utils import to_chr
    prof = {}
    if not vcf or not os.path.exists(vcf):
        return prof
    # tabix needs the VCF's chrom naming (Ensembl SpliceAI uses no 'chr'); .bed => 0-based parser
    reg = os.path.join(td, "own_regions.bed")
    with open(variants) as fh, open(reg, "w") as w:
        for line in fh:
            f = line.split("\t")
            if ga_only and (len(f) < 10 or f[9] != "1"):   # is_ga column (10th) -> keep only G>A
                continue
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]
            chrom = "MT" if chrom == "M" else chrom
            w.write(f"{chrom}\t{f[1]}\t{f[2]}\n")
    # collect EVERY entry per (chrom,pos,alt) as (gene, maxdelta, fields) - the gene is needed to
    # resolve overlapping loci below, so we can no longer collapse to the strongest on the way in.
    idx = {}
    for op in _tabix_chunks(reg, vcf, td, jobs):
        with open(op) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")   # keep last DP field clean (no trailing newline)
                if len(f) < 8:
                    continue
                for kv in f[7].split(";"):
                    if not kv.startswith("SpliceAI="):
                        continue
                    for entry in kv[len("SpliceAI="):].split(","):
                        p = entry.split("|")
                        if len(p) < 10:
                            continue
                        try:
                            m = max(float(x) for x in p[2:6])
                        except ValueError:
                            continue
                        key = (to_chr(f[0]), f[1], p[0])   # p[0] = ALLELE (== VCF alt)
                        # dict keyed by SYMBOL: collapses the repeats tabix emits when two variants
                        # share a region (and keeps the strongest if one gene is listed twice), so
                        # only genuinely DIFFERENT genes make a position "multi-gene" below.
                        g = idx.setdefault(key, {})
                        if p[1] not in g or m > g[p[1]][0]:
                            g[p[1]] = (m, p[2:10])
    gene_by_key = gene_by_key or {}
    n_multi = n_matched = n_unscored = 0
    na = {fld: "NA" for fld in SAI_FIELDS + ["own_maxdelta"]}
    for k in keys:  # k = (chrom, start0, ref, alt); pos1 = start0 + 1
        hits = idx.get((k[0], str(int(k[1]) + 1), k[3]))
        if not hits:
            prof[k] = dict(na)
            continue
        if len(hits) == 1:
            m, vals = next(iter(hits.values()))   # no ambiguity to resolve
        else:
            n_multi += 1
            own = hits.get(gene_by_key.get(k))
            if own is None:                       # none is the variant's gene -> undetermined
                n_unscored += 1
                prof[k] = dict(na)
                continue
            n_matched += 1
            m, vals = own
        rec = dict(zip(SAI_FIELDS, vals))
        rec["own_maxdelta"] = f"{m:.4f}"
        prof[k] = rec
    if n_multi:
        sys.stderr.write(f"[distances] own-delta: {n_multi:,} variants at multi-gene positions -> "
                         f"{n_matched:,} resolved to the variant's own gene, "
                         f"{n_unscored:,} left unscored (gene not annotated there)\n")
    return prof


def ensure_mane_beds(gtf, exon_bed, gene_bed):
    """Build merged MANE-Select exon intervals + gene spans (once; reused by the figure scripts too)."""
    if not os.path.exists(exon_bed):
        sh(f"zcat {gtf} | awk -F'\\t' '$3==\"exon\" && $9 ~ /tag \"MANE_Select\"/"
           f"{{print $1\"\\t\"($4-1)\"\\t\"$5}}' | sort -k1,1 -k2,2n | bedtools merge > {exon_bed}")
    if not os.path.exists(gene_bed):
        sh(f"zcat {gtf} | awk -F'\\t' '$3==\"transcript\" && $9 ~ /tag \"MANE_Select\"/"
           f"{{print $1\"\\t\"($4-1)\"\\t\"$5}}' | sort -k1,1 -k2,2n | bedtools merge > {gene_bed}")


def spliceai_nonjunction(spliceai_bed, ss_bed, exclude_nt, td):
    """Junction-exclusion refinement: keep only SpliceAI positions FARTHER than +/- exclude_nt from a
    canonical splice junction, so a DB3 site is a non-junction splice-affecting position, not the splice
    signal itself. Implemented as: pad each splice site by +/- exclude_nt (awk; clamp start at 0, no
    genome-sizes file needed), then drop DB3 positions overlapping those zones with `bedtools intersect -v`.
    (We avoid `bedtools window -v`, which aborts with a stoll std::invalid_argument in bedtools v2.28.0.)
    Output keeps the DB3 format (score in col 4), so the per-cutoff score filter downstream is unchanged.
    Returns the path to use for the DB3 distances (the original bed when exclusion is disabled or an input
    is empty)."""
    if not exclude_nt or not os.path.getsize(spliceai_bed) or not os.path.getsize(ss_bed):
        return spliceai_bed
    zones = os.path.join(td, "ss_pad.bed")
    sh(f"awk -F'\\t' 'BEGIN{{OFS=\"\\t\"}} {{s=$2-{exclude_nt}; if(s<0)s=0; print $1,s,$3+{exclude_nt}}}' "
       f"{ss_bed} | sort -k1,1 -k2,2n > {zones}")
    elig = os.path.join(td, "spliceai.spliceai_nonjunction.bed")
    sh(f"bedtools intersect -v -a {spliceai_bed} -b {zones} > {elig}")
    return elig


def region_col(variants, gtf, exon_bed, gene_bed):
    """Per-variant region: exonic / intronic / intergenic (vs MANE exons + gene spans).
    Added once so the exonic-only vs all-variants split is a pure downstream filter (no rebuild)."""
    ensure_mane_beds(gtf, exon_bed, gene_bed)

    def overlaps(feat):
        out = sh(f"bedtools intersect -a {variants} -b {feat} -c")
        d = {}
        for line in out.splitlines():
            f = line.split("\t")
            d[(f[0], f[1], f[6], f[7])] = int(f[-1]) > 0
        return d

    is_exon, in_gene = overlaps(exon_bed), overlaps(gene_bed)
    return {k: ("exonic" if is_exon[k] else "intronic" if in_gene.get(k) else "intergenic")
            for k in is_exon}


def run(a):
    """Build the table in a temporary directory that is removed on success or on exception."""
    with tempfile.TemporaryDirectory() as td:   # auto-removed on success OR exception
        _run(a, td)


def _run(a, td):
    """Build the joined table inside the temporary directory `td`.

    Order: load the variants -> for each transcript set, run `bedtools closest -D ref` against the
    splice sites -> optionally the DB#3 SpliceAI-site distances -> the per-variant own-delta lookup
    -> write one row per variant. Split out from run() only so the TemporaryDirectory lifetime is
    visible in one place."""
    keys, rows = load_variants(a.variants)
    header = ["chrom", "start", "end", "id", "score", "strand",
              "ref", "alt", "sub", "is_ga", "gene", "clnsig", "mane_gene"]

    cols = {}  # colname -> dict key->value
    # DB#2: one distance per transcript set
    for ss in a.splice_sites.split():
        name = os.path.basename(ss).replace("splice_sites.", "").replace(".bed", "")
        d = closest(a.variants, ss, feat_col=4)   # SiteType (donor/acceptor) is site col 4
        cols[f"dist_ss_{name}"] = {k: v[0] for k, v in d.items()}
        cols[f"type_ss_{name}"] = {k: v[1] for k, v in d.items()}

    # DB#3 distances. Junction-exclusion refinement: a DB3 site = a SpliceAI position with delta >=
    # cutoff AND more than +/- junction_exclude nt from a canonical (MANE) splice junction. The +/-N
    # exclusion is cutoff-independent, so apply it ONCE, then filter the eligible set by score per cutoff.
    ss_sets = a.splice_sites.split()
    mane_ss = next((s for s in ss_sets if "mane_select" in s), ss_sets[0])
    db3_src = spliceai_nonjunction(a.spliceai, mane_ss, a.junction_exclude, td)
    for cut in a.cutoffs.split():
        filtered = os.path.join(td, f"spliceai.ge{cut}.bed")
        with open(db3_src) as fh, open(filtered, "w") as w:
            for line in fh:
                f = line.split("\t")
                if len(f) > 4 and f[4] not in (".", "") and float(f[4]) >= float(cut):
                    w.write(line)
        d = closest(a.variants, filtered)
        cols[f"dist_spliceai_{cut}"] = {k: v[0] for k, v in d.items()}

    # region (exonic/intronic/intergenic) - one-time; makes exonic-only vs all-variants a pure filter
    if a.gtf:
        cols["region"] = region_col(a.variants, a.gtf,
                                    f"{a.procdir}/mane_exons.bed", f"{a.procdir}/mane_genes.bed")

    # per-variant OWN SpliceAI profile: 4 delta scores (DS_*) + 4 delta positions (DP_*) + max.
    # (only fills own-effect columns; the DB2/DB3 distances above are unaffected)
    # Gene per variant = BED col 13 `mane_gene`, the gene the STRAND CASCADE resolved (clinvar_variants
    # .run_mane) -- NOT col 11 `gene`, which is ClinVar GENEINFO. GENEINFO's first-symbol-at-a-locus is
    # explicitly rejected for strand (clinvar_strand) precisely because it misnames genes
    # at overlaps, which is the only situation this lookup is used in. One decision now fixes both the
    # gene and the strand, so a variant's SpliceAI entry can never disagree with its is_ga.
    # Empty (outside MANE / ambiguous strand / nested same-strand genes) -> declines to score.
    gene_by_key = {k: (row[12] if len(row) > 12 else "") for k, row in zip(keys, rows)}
    prof = spliceai_own_full(a.variants, a.spliceai_vcf, keys, td,
                             ga_only=(a.own_subset == "ga"), jobs=a.jobs,
                             gene_by_key=gene_by_key)
    for fld in SAI_FIELDS:
        cols[f"spliceai_{fld}"] = {k: prof.get(k, {}).get(fld, "NA") for k in keys}
    cols["spliceai_own_maxdelta"] = {k: prof.get(k, {}).get("own_maxdelta", "NA") for k in keys}

    extra = list(cols.keys())
    with (sys.stdout if a.out == "-" else open(a.out, "w")) as out:
        out.write("\t".join(header + extra) + "\n")
        for k, row in zip(keys, rows):
            vals = [cols[c].get(k, "NA") for c in extra]
            out.write("\t".join(row + vals) + "\n")
    sys.stderr.write(f"[distances] wrote {len(keys)} variants x {len(extra)} distance/annotation columns\n")


def self_test():
    """End-to-end check of spliceai_own_full: build a tiny bgzipped+tabixed SpliceAI VCF and a
    variants BED, run the REAL function (tabix + parse), and assert the DS_*/DP_* it extracts
    match the records - covering alt-matching, gene-matched selection at multi-gene positions (from the
    `mane_gene` column, never GENEINFO), unscored-when-unresolved, DP positions, and NA-if-absent."""
    ok = True
    def ck(c, m):
        nonlocal ok; ok = ok and c; print(("  PASS " if c else "  FAIL ") + m)
    with tempfile.TemporaryDirectory() as td:
        # real-shaped SpliceAI SNV records (chrom without 'chr', like the Ensembl B VCF):
        # ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL
        vcf = os.path.join(td, "sai.vcf")
        with open(vcf, "w") as w:
            w.write("##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            w.write("1\t65423\t.\tG\tA\t.\t.\tSpliceAI=A|OR4F5|0.00|0.00|0.00|0.12|11|1|11|10\n")
            w.write("1\t65423\t.\tG\tC\t.\t.\tSpliceAI=C|OR4F5|0.00|0.00|0.02|0.00|11|1|10|1\n")
            w.write("2\t500\t.\tA\tG\t.\t.\tSpliceAI=G|GENE1|0.00|0.00|0.93|0.00|0|0|27|0\n")
            w.write("2\t500\t.\tA\tG\t.\t.\tSpliceAI=G|GENE2|0.10|0.00|0.00|0.00|5|0|0|0\n")
        sh(f"bgzip -f {vcf} && tabix -p vcf {vcf}.gz")
        # variants BED (the 13 cols clinvar_variants.py emits; keys use cols 0,1,6,7). Col 11 is ClinVar
        # GENEINFO, col 13 `mane_gene` is the strand-cascade gene -- the lookup must key on col 13, so
        # every row here deliberately puts a WRONG symbol in col 11 to catch a regression to GENEINFO.
        variants = os.path.join(td, "vars.bed")
        with open(variants, "w") as w:
            w.write("chr1\t65422\t65423\t.\t0\t+\tG\tA\tG>A\t1\tWRONG\tPathogenic\tOR4F5\n")   # -> G>A row
            w.write("chr1\t65422\t65423\t.\t0\t+\tG\tC\tG>C\t0\tWRONG\tPathogenic\tOR4F5\n")   # -> G>C row
            w.write("chr2\t499\t500\t.\t0\t+\tA\tG\tA>G\t0\tGENE1\tPathogenic\tGENE2\n")       # overlap
            w.write("chr9\t100\t101\t.\t0\t+\tG\tA\tG>A\t0\tWRONG\tPathogenic\tZ\n")           # absent
        keys, rows = load_variants(variants)
        gbk = {k: r[12] for k, r in zip(keys, rows)}
        prof = spliceai_own_full(variants, f"{vcf}.gz", keys, td, gene_by_key=gbk)

        ga = prof[("chr1", "65422", "G", "A")]
        ck(ga["ds_dl"] == "0.12" and ga["dp_dl"] == "10", "G>A: donor-loss 0.12 at DP +10 parsed (DS & DP)")
        ck(ga["own_maxdelta"] == "0.1200", "G>A: own_maxdelta = max(scores) = 0.1200")
        gc = prof[("chr1", "65422", "G", "C")]
        ck(gc["ds_dg"] == "0.02", "alt-matching: G>C picks the C row (ds_dg=0.02), not the A row")

        # gene-matched selection: GENE2 scores 0.10 while GENE1 scores 0.93 at the same pos/alt.
        # The variant's gene is GENE2, so we must take 0.10 -- NOT the strongest entry.
        dg = prof[("chr2", "499", "A", "G")]
        ck(dg["own_maxdelta"] == "0.1000" and dg["ds_ag"] == "0.10",
           "overlapping locus: picks the variant's OWN gene (GENE2 0.10), not the strongest (GENE1 0.93)")
        # ...and the gene came from `mane_gene` (col 13), not GENEINFO (col 11). Col 11 names GENE1 here,
        # so a regression to the GENEINFO column would return 0.93 and fail this.
        ck(rows[2][10] == "GENE1" and rows[2][12] == "GENE2" and dg["own_maxdelta"] != "0.9300",
           "the gene is read from the strand-cascade column, NOT from ClinVar GENEINFO")
        ck(prof[("chr9", "100", "G", "A")]["own_maxdelta"] == "NA", "absent variant -> all-NA profile")

        # an UNRESOLVED gene (empty col 13: outside MANE / ambiguous strand / nested same-strand genes)
        # must decline to score at a multi-gene position rather than fall back to a guess
        p0 = spliceai_own_full(variants, f"{vcf}.gz", keys, td, gene_by_key={k: "" for k in keys})
        ck(p0[("chr2", "499", "A", "G")]["own_maxdelta"] == "NA",
           "unresolved gene at a multi-gene locus -> unscored, never the strongest entry")

        # multi-gene position naming neither entry -> UNSCORED, never borrow another gene's score
        v2 = os.path.join(td, "vars2.bed")
        with open(v2, "w") as w:
            w.write("chr2\t499\t500\t.\t0\t+\tA\tG\tA>G\t0\tGENE1\tPathogenic\tOTHER\n")
        k2, r2 = load_variants(v2)
        p2 = spliceai_own_full(v2, f"{vcf}.gz", k2, td, gene_by_key={k2[0]: "OTHER"})
        ck(p2[k2[0]]["own_maxdelta"] == "NA",
           "overlapping locus, variant's gene absent -> unscored (not imputed from another gene)")

        # single-entry position keeps working even if the symbol differs (synonyms must not unscore)
        p3 = spliceai_own_full(variants, f"{vcf}.gz", keys, td,
                               gene_by_key={k: "SYNONYM" for k in keys})
        ck(p3[("chr1", "65422", "G", "A")]["own_maxdelta"] == "0.1200",
           "single-entry position: gene-symbol mismatch does NOT unscore (no ambiguity to resolve)")

        # closest() indexes into bedtools' output, where the B-feature's columns follow the query's, so
        # the offset IS the variants BED width. Assert it is derived from the file, not assumed: the same
        # variant is run through a 12- and a 13-column BED and must report the same junction type both
        # times. A hard-coded width silently read the wrong field and emptied donor/acceptor entirely.
        sites = os.path.join(td, "sites.bed")          # same layout as splice_sites.*.bed; SiteType = col 4
        with open(sites, "w") as w:
            w.write("chr1\t1000\t1001\t+\tdonor\tNA\t1\tGENE\n")
        widths = {}
        for ncol in (12, 13):
            vb = os.path.join(td, f"v{ncol}.bed")
            with open(vb, "w") as w:
                cols = ["chr1", "1004", "1005", ".", "0", "+", "G", "A", "G>A", "1", "GENE", "Pathogenic"]
                w.write("\t".join(cols + (["MANEGENE"] if ncol == 13 else [])) + "\n")
            widths[ncol] = closest(vb, sites, feat_col=4).get(("chr1", "1004", "G", "A"))
        ck(widths[12] == widths[13],
           f"closest: offset derived from the BED, so 12- and 13-column variants agree {widths[12]} vs {widths[13]}")
        ck(widths[13] is not None and widths[13][1] == "donor",
           f"closest: 13-column variants BED still reports the junction type (got {widths[13]})")

        # junction-exclusion: +/-5 drops SpliceAI positions within 5 nt of a splice junction, keeps the rest
        db3 = os.path.join(td, "db3.bed")
        with open(db3, "w") as w:
            w.write("chr1\t1000\t1001\t.\t0.90\t.\n")   # 3 nt from the SS@1003 -> DROP
            w.write("chr1\t2000\t2001\t.\t0.95\t.\n")   # far from any SS       -> KEEP
        ssb = os.path.join(td, "ss.bed")
        with open(ssb, "w") as w:
            w.write("chr1\t1003\t1004\tdonor\t0\t+\n")
        kept = [l.split("\t")[1] for l in open(spliceai_nonjunction(db3, ssb, 5, td))]
        ck(kept == ["2000"], "junction-exclude +/-5 drops the near-junction site, keeps the far one")
        ck([l.split("\t")[1] for l in open(spliceai_nonjunction(db3, ssb, 0, td))] == ["1000", "2000"],
           "junction-exclude 0 disables the exclusion (keeps both)")

        # closest() no-hit guard: a variant whose chromosome has NO feature in -b must get dist "NA"
        # (the chrM bug), while a real nearest feature keeps a numeric distance.
        vnh = os.path.join(td, "v_nohit.bed")
        with open(vnh, "w") as w:
            w.write("chr1\t1000\t1001\t.\t0\t+\tG\tA\tG>A\t1\tG\tPathogenic\n")   # chr1 has a site
            w.write("chrM\t50\t51\t.\t0\t+\tG\tA\tG>A\t1\tMT\tPathogenic\n")      # chrM has none
        snh = os.path.join(td, "s_nohit.bed")
        with open(snh, "w") as w:
            w.write("chr1\t1010\t1011\t+\tdonor\tNA\t1\tG\n")                     # site only on chr1
        cl = closest(vnh, snh, feat_col=4)
        ck(cl[("chrM", "50", "G", "A")][0] == "NA", "closest: no feature on chromosome -> NA (not the -1 sentinel)")
        d1 = cl[("chr1", "1000", "G", "A")][0]
        ck(d1 not in ("NA", ".") and int(d1) != 0, "closest: real nearest site -> a genuine numeric distance")
    print("\nSELF-TEST:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--variants")
    p.add_argument("--splice-sites", help="space-separated sorted BEDs")
    p.add_argument("--spliceai")
    p.add_argument("--spliceai-vcf", default="")
    p.add_argument("--cutoffs", default="0.2 0.5 0.8")
    p.add_argument("--junction-exclude", type=int, default=5,
                   help="junction-exclusion: drop SpliceAI positions within +/- this many nt of a "
                        "canonical (MANE) splice junction before the DB3 distance (0 = disable the exclusion)")
    p.add_argument("--own-subset", choices=["ga", "all"], default="ga",
                   help="which variants get the per-variant SpliceAI profile: ga (G>A only, fast) | all")
    p.add_argument("--jobs", type=int, default=4,
                   help="parallel tabix workers for the per-variant own-delta lookup (default 4)")
    p.add_argument("--gtf", help="GENCODE GTF for the region (exonic/intronic) column; omit to skip region")
    p.add_argument("--procdir", default="data/processed", help="where to cache the MANE exon/gene beds")
    p.add_argument("--out", default="-")
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args()
    if a.self_test:
        sys.exit(self_test())
    for req in ("variants", "splice_sites", "spliceai"):
        if not getattr(a, req):
            p.error(f"--{req.replace('_', '-')} is required (or use --self-test)")
    run(a)


if __name__ == "__main__":
    main()
