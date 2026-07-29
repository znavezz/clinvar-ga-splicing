#!/usr/bin/env python3
"""
spliceai_sites.py — DB#3: SpliceAI delta VCF -> "positions that AFFECT splicing" BED.

For each SNV, max delta = max(DS_AG, DS_AL, DS_DG, DS_DL). We keep positions whose max
delta >= --min-delta (default 0.2 = the lowest analysis cutoff), and write the raw max
delta as the score so the 0.2 / 0.5 / 0.8 cutoffs are applied later at analysis time.
Harmonizes chrom naming to GENCODE style (1 -> chr1).

INFO format: SpliceAI=ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL
(may be comma-separated for multiple genes/alleles; we take the overall max).

Output: BED6+  chrom start end name score strand | alt gene ds_ag ds_al ds_dg ds_dl

The VCF is ~27 GB, so we tabix-query only windows around the ClinVar variants (never
full-parse). Requires a LOCAL tabix-indexed VCF (remote tabix fails on this htslib).

Usage:
  python3 spliceai_sites.py --variants db1.bed --vcf spliceai...vcf.gz --window 10000 --out db3.bed
  python3 spliceai_sites.py --self-test
"""
import argparse, os, subprocess, sys, tempfile, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from genome_utils import to_chr   # shared chrom normalization (single source across DB1/DB2/DB3)


def spliceai_field(info):
    """The raw value of the SpliceAI INFO key, or None if the record carries no prediction.

    Matched by prefix rather than by parsing the whole INFO column: this runs once per line over a
    ~27 GB VCF, so the cheap scan is worth it."""
    for kv in info.split(";"):
        if kv.startswith("SpliceAI="):
            return kv[len("SpliceAI="):]
    return None


def best_entry(field):
    """field: possibly comma-separated SpliceAI entries. Return (maxDS, alt, gene, ds4) for the
    entry with the largest max delta."""
    best = None
    for entry in field.split(","):
        p = entry.split("|")
        if len(p) < 6:
            continue
        alt, gene = p[0], p[1]
        try:
            ds = [float(x) for x in p[2:6]]
        except ValueError:
            continue
        m = max(ds)
        if best is None or m > best[0]:
            best = (m, alt, gene, ds)
    return best


def iter_sites(lines, min_delta, on_line=None):
    """Stream VCF lines and yield one BED row per position whose best delta reaches `min_delta`.

    A generator, not a list: the source VCF is ~27 GB and must never be held in memory. Records with
    no SpliceAI field, or whose best delta is below the floor, are skipped silently -- most positions
    are uninteresting by design.

    `on_line` is an optional heartbeat called with (chrom, pos) for every data line, so a long scan
    can report progress; it fires on every line, including the skipped ones, which is the point."""
    for line in lines:
        if not line or line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            continue
        chrom, pos, info = f[0], f[1], f[7]
        if on_line:
            on_line(chrom, int(pos))      # heartbeat hook: current (chrom, pos) per VCF data line
        field = spliceai_field(info)
        if not field:
            continue
        be = best_entry(field)
        if be is None or be[0] < min_delta:
            continue
        m, alt, gene, ds = be
        p = int(pos)
        yield [to_chr(chrom), str(p - 1), str(p), alt or ".", f"{m:.4f}", ".",
               alt, gene] + [f"{x:.4f}" for x in ds]


def _build_merged(args, td):
    """ClinVar variants -> ±window BED -> sort + bedtools merge = disjoint query regions. Returns path."""
    regions = os.path.join(td, "regions.bed")
    merged = os.path.join(td, "merged.bed")
    with open(args.variants) as fh, open(regions, "w") as w:
        for line in fh:
            f = line.split("\t")
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]   # chr1 -> 1 (Ensembl naming)
            chrom = "MT" if chrom == "M" else chrom
            s = max(0, int(f[1]) - args.window)
            e = int(f[2]) + args.window
            w.write(f"{chrom}\t{s}\t{e}\n")
    subprocess.run(f"sort -k1,1 -k2,2n {regions} | bedtools merge -i - > {merged}",
                   shell=True, check=True)
    return merged


def _load_regions(merged):
    """Return (regs, cum): regs = [(chrom,start,end)], cum = cumulative bp span (for the progress %)."""
    regs = []
    with open(merged) as mh:
        for ln in mh:
            p = ln.split("\t")
            regs.append((p[0], int(p[1]), int(p[2])))
    cum = [0] * (len(regs) + 1)
    for i, (_c, s, e) in enumerate(regs):
        cum[i + 1] = cum[i] + (e - s)
    return regs, cum


def _scan_serial(args, merged, out, label="[spliceai]"):
    """One `tabix -R merged` | iter_sites -> out (open handle). Returns positions kept. Emits a
    %-progress heartbeat every ~20 s (tabix emits regions in file order, so cumulative span is
    monotonic). The heartbeat is wrapped in try/except so a progress bug can never abort the build."""
    regs, cum = _load_regions(merged)
    nreg = len(regs); total_bp = cum[-1] or 1
    n = 0
    proc = subprocess.Popen(["tabix", args.vcf, "-R", merged], stdout=subprocess.PIPE, text=True)
    t0 = time.time(); last = [t0]; seen = [0]; ri = [0]
    def on_line(chrom, pos):
        seen[0] += 1
        now = time.time()
        if now - last[0] < 20:
            return
        last[0] = now
        try:
            while ri[0] < nreg - 1:                       # advance to the region holding this record
                rc, rs, re = regs[ri[0]]
                if chrom == rc and pos <= re:
                    break
                ri[0] += 1
            rc, rs, re = regs[ri[0]]
            covered = cum[ri[0]] + min(max(pos - rs, 0), re - rs)
            pct = 100.0 * covered / total_bp
            eta = int((now - t0) * (total_bp - covered) / covered) if covered > 0 else 0
            sys.stderr.write(f"{label} +{int(now - t0):>5d}s  ~{pct:4.1f}%  region {ri[0] + 1:,}/{nreg:,}"
                             f"  ETA ~{eta:>5d}s  read {seen[0]:,} VCF lines, kept {n:,} positions\n")
        except Exception:
            sys.stderr.write(f"{label} +{int(now - t0):>5d}s  read {seen[0]:,} VCF lines, kept {n:,}\n")
        sys.stderr.flush()
    for rec in iter_sites(proc.stdout, args.min_delta, on_line=on_line):
        out.write("\t".join(rec) + "\n"); n += 1
    proc.wait()
    return n


def _scan_parallel(args, merged, td, out, jobs):
    """Split the disjoint merged regions round-robin into `jobs` chunks and run `jobs` worker
    processes (this script, --regions chunk --jobs 1) concurrently, then concatenate their outputs.
    Regions don't overlap (bedtools merge) so chunks never double-count; the Makefile sorts the
    concatenated result, so parallel output is identical to serial. Returns total positions kept."""
    chunk_paths = [os.path.join(td, f"chunk{k}.bed") for k in range(jobs)]
    fhs = [open(p, "w") for p in chunk_paths]
    with open(merged) as mh:
        for i, ln in enumerate(mh):
            fhs[i % jobs].write(ln)                       # round-robin -> balanced load across chunks
    for fh in fhs:
        fh.close()
    procs, outs = [], []
    for k, cbed in enumerate(chunk_paths):
        if not os.path.getsize(cbed):
            continue
        cout = os.path.join(td, f"chunk{k}.out")
        outs.append(cout)
        cmd = [sys.executable, os.path.abspath(__file__), "--vcf", args.vcf,
               "--regions", cbed, "--min-delta", str(args.min_delta), "--jobs", "1",
               "--tag", f"w{k + 1}/{jobs}", "--out", cout]
        # workers write results to `cout`; keep their stdout off the parent's output pipe (stderr = heartbeats)
        procs.append(subprocess.Popen(cmd, stdout=subprocess.DEVNULL))
    sys.stderr.write(f"[spliceai] launched {len(procs)} parallel workers (--jobs {jobs})\n")
    sys.stderr.flush()
    rc = 0
    for p in procs:
        rc |= p.wait()
    if rc != 0:
        raise RuntimeError("[spliceai] a parallel worker exited non-zero")
    n = 0
    for cout in outs:
        with open(cout) as fh:
            for ln in fh:
                out.write(ln); n += 1
    return n


def run(args):
    """Build DB#3: the SpliceAI positions whose delta clears the floor, as a sorted BED.

    Never full-parses the source. See the comment below for why and how."""
    # The SpliceAI VCF is ~27 GB, so we NEVER full-parse it — we tabix-query only windows around the
    # ClinVar variants. Temp files live in an auto-cleaned TemporaryDirectory (removed on success OR
    # exception); the merged regions file ends in .bed so tabix -R uses the 0-based BED parser.
    n = 0
    with tempfile.TemporaryDirectory() as td:
        merged = args.regions if args.regions else _build_merged(args, td)   # --regions = a worker's chunk
        regs, cum = _load_regions(merged)
        total_bp = cum[-1] or 1
        parallel = args.jobs > 1 and not args.regions
        label = f"[spliceai {args.tag}]" if args.tag else "[spliceai]"
        sys.stderr.write(f"{label} {len(regs)} regions ({total_bp:,} bp) -> tabix over "
                         f"{os.path.basename(args.vcf)}"
                         + (f"; {args.jobs} parallel workers\n" if parallel
                            else " (single stream; this is the slow stage)...\n"))
        sys.stderr.flush()
        with (sys.stdout if args.out == "-" else open(args.out, "w")) as out:
            n = _scan_parallel(args, merged, td, out, args.jobs) if parallel \
                else _scan_serial(args, merged, out, label)
    sys.stderr.write(f"[spliceai] {os.path.basename(args.vcf)} -> {n} positions, maxDelta >= {args.min_delta}\n")


def self_test():
    vcf = [
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "1\t100\t.\tG\tA\t.\t.\tSpliceAI=A|ABCA4|0.01|0.85|0.00|0.02|-10|5|1|2",   # keep, maxDS 0.85
        "1\t200\t.\tC\tT\t.\t.\tSpliceAI=T|X|0.05|0.10|0.03|0.19|1|2|3|4",          # drop, max 0.19 < 0.2
        "2\t300\t.\tG\tA\t.\t.\tSpliceAI=A|Y|0.30|0.00|0.00|0.00|1|1|1|1",          # keep, 0.30
        "3\t400\t.\tA\tG\t.\t.\tGENEINFO=Z:1",                                       # drop, no SpliceAI
    ]
    recs = list(iter_sites(vcf, 0.2))
    ok = True
    def ck(c, m):
        nonlocal ok; ok = ok and c; print(("  PASS " if c else "  FAIL ") + m)
    ck(len(recs) == 2, f"2 positions kept at min-delta 0.2 (got {len(recs)})")
    ck(recs[0][:3] == ["chr1", "99", "100"], "0-based BED + chr prefix")
    ck(recs[0][4] == "0.8500", "max delta = 0.85 (max of the 4 DS)")
    ck(recs[1][7] == "Y", "gene parsed from SpliceAI field")
    print("\nSELF-TEST:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    p = argparse.ArgumentParser(description="SpliceAI delta VCF -> affect-splicing positions "
                                            "BED (tabix in windows around the variants).")
    p.add_argument("--variants", help="ClinVar variants BED (defines the regions to query)")
    p.add_argument("--vcf", help="local tabix-indexed SpliceAI VCF (~27 GB; queried, not parsed)")
    p.add_argument("--window", type=int, default=10000, help="bp around each variant to search")
    p.add_argument("--min-delta", type=float, default=0.2)
    p.add_argument("--jobs", type=int, default=4,
                   help="parallel tabix workers over disjoint region chunks (default 4; 1 = single stream)")
    p.add_argument("--regions", help="internal: pre-built merged-regions BED for a parallel worker "
                                     "(skips variant windowing)")
    p.add_argument("--tag", default="", help="internal: heartbeat label for a parallel worker")
    p.add_argument("--out", default="-")
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args()
    if a.self_test:
        sys.exit(self_test())
    if not (a.vcf and (a.variants or a.regions)):
        p.error("--vcf plus --variants (or --regions) required (or --self-test)")
    run(a)


if __name__ == "__main__":
    main()
