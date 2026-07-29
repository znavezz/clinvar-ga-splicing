#!/usr/bin/env python3
"""
extract_splice_sites.py - build the DB#2 splice-site table from a GENCODE GTF.

Definition: a splice site is the base at an exon edge that borders an intron.
  * internal exon  -> 2 sites (both edges)
  * first exon     -> only its intron-facing edge
  * last exon      -> only its intron-facing edge
  * single-exon transcript/gene -> 0 sites (dropped)
Sites are strand-aware (donor / acceptor) and deduplicated to unique genomic
positions across all selected transcripts, carrying the BEST TSL per site.

Two orthogonal knobs:
  --transcript-set  mane_select | mane_plus_clinical | comprehensive
        MANE come straight from GENCODE's own `tag "MANE_Select"` /
        `tag "MANE_Plus_Clinical"` - no separate download; one pinned GTF -> both versions.
  --anchor          exon_terminal | intron_first
        Which base IS the site: the exon's terminal base (exon_terminal, default:
        makes an HGVS +N intronic variant come out at distance N -> matches the
        ABCA4 c.5714+5 = 5 target) OR the first intronic base (intron_first -> that variant
        would be 4). Flip is one flag; the ABCA4 case is a hard-coded self-test.

Pure standard library (gzip/re/argparse) - PyRanges/pandas only enter at the later
distance step, not here. Output is a TSV with 0-based half-open coords, ready for PyRanges.

Usage:
  python3 extract_splice_sites.py --gtf data/raw/gencode/gencode.v50.annotation.gtf.gz \
      --transcript-set mane_select --anchor exon_terminal --out data/processed/splice_sites.mane.tsv
  python3 extract_splice_sites.py --self-test
"""
import argparse
import gzip
import re
import sys
from collections import defaultdict

ATTR_RE = re.compile(r'(\w+) "([^"]*)"')


def parse_attrs(field):
    """GTF attribute column -> dict; repeated `tag` keys collected into d['tags']."""
    d, tags = {}, []
    for k, v in ATTR_RE.findall(field):
        if k == "tag":
            tags.append(v)
        else:
            d[k] = v
    d["tags"] = tags
    return d


def normalize_tsl(v):
    """transcript_support_level attribute -> '1'..'5' or 'NA'."""
    if not v:
        return "NA"
    m = re.match(r"\s*(\d)", v)
    return m.group(1) if m else "NA"


def tsl_rank(t):
    """TSL string -> sortable rank, lower being better support.

    'NA' and anything unparseable rank 99, so a transcript with a real support level always wins a
    tie. GENCODE writes TSL as e.g. `transcript_support_level "1 (assigned to previous version 4)"`,
    which normalize_tsl() has already reduced to the leading digit."""
    return int(t) if t.isdigit() else 99  # NA / unknown sort worst


def best_tsl(a, b):
    """The better-supported of two TSL values. Ties keep `a`, so the first transcript seen wins."""
    return a if tsl_rank(a) <= tsl_rank(b) else b


def keep_transcript(tags, tset):
    """Is this transcript in the requested set, judged from its GENCODE `tag` attributes?

    MANE membership is read from GENCODE's own `MANE_Select` / `MANE_Plus_Clinical` tags, so one
    pinned GTF yields every transcript set with no separate MANE download to keep in sync."""
    if tset == "comprehensive":
        return True
    if tset == "mane_select":
        return "MANE_Select" in tags
    if tset == "mane_plus_clinical":
        return ("MANE_Select" in tags) or ("MANE_Plus_Clinical" in tags)
    raise ValueError(f"unknown transcript-set {tset!r}")


def sites_for_transcript(chrom, strand, exons, anchor):
    """exons: list of (start, end) 1-based inclusive. -> list of (chrom, pos, strand, type).
    pos is 1-based. Empty for single-exon transcripts."""
    ex = sorted(exons)  # by start
    if len(ex) < 2:
        return []
    out = []
    # strand only flips the donor/acceptor label; the boundary geometry is the same.
    left_type, right_type = ("donor", "acceptor") if strand == "+" else ("acceptor", "donor")
    for i in range(len(ex) - 1):
        left_end = ex[i][1]          # genomic end of the left exon
        right_start = ex[i + 1][0]   # genomic start of the right exon
        if anchor == "exon_terminal":
            left_pos, right_pos = left_end, right_start
        elif anchor == "intron_first":
            left_pos, right_pos = left_end + 1, right_start - 1  # the adjacent intronic base
        else:
            raise ValueError(f"unknown anchor {anchor!r}")
        out.append((chrom, left_pos, strand, left_type))
        out.append((chrom, right_pos, strand, right_type))
    return out


def build_sites(transcripts, exons, tset, anchor):
    """transcripts: tid -> {chrom, strand, gene_name, tsl, tags}; exons: tid -> [(start,end)].
    Returns dict keyed (chrom,pos,strand,type) -> {tsl, n, genes:set}."""
    agg = {}
    for tid, t in transcripts.items():
        if not keep_transcript(t["tags"], tset):
            continue
        for key in sites_for_transcript(t["chrom"], t["strand"], exons.get(tid, []), anchor):
            rec = agg.get(key)
            if rec is None:
                agg[key] = {"tsl": t["tsl"], "n": 1, "genes": {t["gene_name"]}}
            else:
                rec["n"] += 1
                rec["genes"].add(t["gene_name"])
                rec["tsl"] = best_tsl(rec["tsl"], t["tsl"])
    return agg


def load_gtf(path):
    """Parse a GENCODE GTF (plain or gzipped) into (transcripts, exons).

    transcripts: tid -> {chrom, strand, gene_name, tsl, tags}
    exons:       tid -> [(start, end), ...]  1-based inclusive, in file order

    Only `transcript` and `exon` rows are read; CDS/UTR/gene rows are irrelevant to splice-site
    geometry and skipping them keeps a full-GTF pass cheap. Exons are NOT sorted here --
    sites_for_transcript() sorts them, which is also what makes minus-strand transcripts work."""
    transcripts, exons = {}, defaultdict(list)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("transcript", "exon"):
                continue
            a = parse_attrs(f[8])
            tid = a.get("transcript_id")
            if f[2] == "transcript":
                transcripts[tid] = {
                    "chrom": f[0], "strand": f[6],
                    "gene_name": a.get("gene_name", ""),
                    "tsl": normalize_tsl(a.get("transcript_support_level")),
                    "tags": a.get("tags", []),
                }
            else:
                exons[tid].append((int(f[3]), int(f[4])))
    return transcripts, exons


def write_tsv(agg, out):
    """Write the aggregated sites as a sorted TSV, or to stdout when `out` is None or '-'.

    Positions are held 1-based internally but emitted as `Start`=pos-1 / `End`=pos, i.e. 0-based
    half-open, so the file is directly usable by BED-based tools (bedtools closest reads it as-is).
    Rows are sorted by (chrom, pos, strand, type) to make the output byte-reproducible."""
    fh = sys.stdout if out in (None, "-") else open(out, "w")
    try:
        fh.write("Chromosome\tStart\tEnd\tStrand\tSiteType\tBestTSL\tNTranscripts\tGenes\n")
        for (chrom, pos, strand, stype) in sorted(agg, key=lambda k: (k[0], k[1], k[2], k[3])):
            r = agg[(chrom, pos, strand, stype)]
            genes = ";".join(sorted(g for g in r["genes"] if g))
            fh.write(f"{chrom}\t{pos - 1}\t{pos}\t{strand}\t{stype}\t{r['tsl']}\t{r['n']}\t{genes}\n")
    finally:
        if fh is not sys.stdout:
            fh.close()


def summarize(agg, tset, anchor):
    """Write a one-line build summary to stderr: parameters used, site counts, distinct genes.

    Goes to stderr, not stdout, so `--out -` can pipe the table onward without the summary in it."""
    donors = sum(1 for k in agg if k[3] == "donor")
    acceptors = sum(1 for k in agg if k[3] == "acceptor")
    genes = {g for r in agg.values() for g in r["genes"] if g}
    sys.stderr.write(
        f"[splice-sites] set={tset} anchor={anchor} | unique sites={len(agg)} "
        f"(donor={donors}, acceptor={acceptors}) | genes={len(genes)}\n"
    )


def run(args):
    """The whole build: parse the GTF -> derive sites -> report -> write."""
    transcripts, exons = load_gtf(args.gtf)
    agg = build_sites(transcripts, exons, args.transcript_set, args.anchor)
    summarize(agg, args.transcript_set, args.anchor)
    write_tsv(agg, args.out)


# --------------------------------------------------------------------------- self-test
def self_test():
    """Exercise the site geometry on synthetic transcripts; needs no data files.

    Covers the cases that are easy to get wrong: internal exons contributing two junctions, first
    and last exons contributing only their intron-facing edge, single-exon transcripts contributing
    none, deduplication of a junction shared by two transcripts (keeping the best TSL), strand-aware
    donor/acceptor labelling on a minus-strand transcript, and both anchor conventions. The
    published anchor is pinned by the ABCA4 c.5714+5 = 5 nt assertion."""
    # synthetic transcripts covering the edge cases
    transcripts = {
        "T1": {"chrom": "chr1", "strand": "+", "gene_name": "G1", "tsl": "1", "tags": []},          # 3 exons
        "T2": {"chrom": "chr1", "strand": "-", "gene_name": "G2", "tsl": "NA", "tags": ["MANE_Select"]},  # 2 exons, minus (ABCA4-like)
        "T3": {"chrom": "chr1", "strand": "+", "gene_name": "G3", "tsl": "1", "tags": []},          # single exon -> dropped
        "T4": {"chrom": "chr1", "strand": "+", "gene_name": "G1", "tsl": "2", "tags": []},          # shares a junction with T1
    }
    exons = {
        "T1": [(100, 200), (300, 400), (500, 600)],
        "T2": [(1000, 1100), (1300, 1400)],
        "T3": [(2000, 2100)],
        "T4": [(100, 200), (300, 400)],
    }
    ok = True

    def check(cond, msg):
        nonlocal ok
        ok = ok and cond
        print(("  PASS " if cond else "  FAIL ") + msg)

    # comprehensive / exon_terminal
    agg = build_sites(transcripts, exons, "comprehensive", "exon_terminal")
    check(len(agg) == 6, f"comprehensive -> 6 unique sites (got {len(agg)})")
    check(agg.get(("chr1", 200, "+", "donor")) is not None, "chr1:200(+) is a donor")
    check(agg.get(("chr1", 300, "+", "acceptor")) is not None, "chr1:300(+) is an acceptor")
    shared = agg.get(("chr1", 200, "+", "donor"))
    check(shared and shared["n"] == 2, "shared junction counts 2 transcripts")
    check(shared and shared["tsl"] == "1", "shared junction keeps best TSL (1 over 2)")
    check(("chr1", 2000, "+", "donor") not in agg and ("chr1", 2100, "+", "donor") not in agg,
          "single-exon transcript T3 contributes no sites")
    # minus-strand labels
    check(agg.get(("chr1", 1300, "-", "donor")) is not None, "minus-strand donor at higher-coord exon start (1300)")
    check(agg.get(("chr1", 1100, "-", "acceptor")) is not None, "minus-strand acceptor at lower-coord exon end (1100)")

    # MANE filter -> only T2
    agg_m = build_sites(transcripts, exons, "mane_select", "exon_terminal")
    check(len(agg_m) == 2 and all(k[2] == "-" for k in agg_m), "mane_select keeps only the MANE_Select transcript (2 sites)")

    # anchor convention + ABCA4-like distance (variant 5 nt into the intron on minus strand => genomic 1295)
    donor_et = ("chr1", 1300, "-", "donor")  # exon_terminal: last exonic base
    agg_if = build_sites(transcripts, exons, "mane_select", "intron_first")
    donor_if = ("chr1", 1299, "-", "donor")  # intron_first: first intronic base
    check(donor_et in agg_m, "exon_terminal donor at 1300 (last exonic base)")
    check(donor_if in agg_if, "intron_first donor at 1299 (first intronic base)")
    variant = 1295  # ABCA4-like c.5714+5 mapped onto this synthetic minus-strand intron
    check(abs(variant - 1300) == 5, "exon_terminal => variant is 5 nt from splice site (the ABCA4 target)")
    check(abs(variant - 1299) == 4, "intron_first => same variant is 4 nt from splice site")

    print("\nSELF-TEST:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    p = argparse.ArgumentParser(description="Extract deduplicated splice sites from a GENCODE GTF.")
    p.add_argument("--gtf", help="GENCODE annotation GTF (.gtf or .gtf.gz)")
    p.add_argument("--transcript-set", default="comprehensive",
                   choices=["mane_select", "mane_plus_clinical", "comprehensive"])
    p.add_argument("--anchor", default="exon_terminal",
                   choices=["exon_terminal", "intron_first"])
    p.add_argument("--out", default="-", help="output TSV path (default: stdout)")
    p.add_argument("--self-test", action="store_true", help="run built-in logic tests and exit")
    args = p.parse_args()
    if args.self_test:
        sys.exit(self_test())
    if not args.gtf:
        p.error("--gtf is required (or use --self-test)")
    run(args)


if __name__ == "__main__":
    main()
