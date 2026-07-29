#!/usr/bin/env python3
"""
fig_distance_percent.py - distance-distribution figures for G>A variants (is_ga==1), ONE FILE PER
FEATURE (so canonical splice junctions and SpliceAI affect-splicing sites are shown separately):

  results/figures/dist_ga_canonical.svg -> distance to nearest CANONICAL splice junction (DB2)
  results/figures/dist_ga_spliceai.svg       -> distance to nearest non-junction SpliceAI position (DB3: delta >= strong AND
                                           more than +/-5 nt from a splice junction - the junction-exclusion refinement)

Each figure has two panels:
  (left)  per-nt % of G>A at each exact distance, 0..--zoom nt (shows the near-splice structure/spike)
  (right) cumulative % of G>A within N nt, 0..--fullmax nt (shows the full range; markers at 30/50/100/500)

Also prints the headline "% within N nt" numbers. Distances are |dist| (the sign in ga_distances.tsv
is genomic orientation; magnitude is what we plot).
"""
import argparse, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _config import CFG, region_filter, load_ga_table

CUTS = CFG.require("SPLICEAI_CUTOFFS").split()   # the precomputed dist_spliceai_<c> grid
INF = float("inf")


def make_fig(title, xlabel, dist, outpath, zoom, fullmax, within, color):
    """Draw the two-panel distance figure for one feature type and return (path, n, headline pct).

    `dist` is a Series of distances; NaN (no feature within range) is dropped, so n is the number of
    variants that HAVE a distance, not the whole cohort. Distances are expected already absolute --
    the sign in ga_distances.tsv is genomic orientation, and magnitude is what is plotted.

    Left panel (Figure 1C): the percentage of variants at each exact distance, 0..`zoom` nt, which
    is where the near-junction structure lives. Right panel (Figure 1D): the cumulative percentage
    within N nt, 0..`fullmax`, with dotted markers at `within`/50/100/500 nt. The `within` marker is
    boxed in red because it is the value quoted in the text."""
    d = dist.dropna()
    n = len(d)
    v = d.values
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))

    # left: per-nt % (0..zoom)
    xs = np.arange(0, zoom + 1)
    pn = [100.0 * np.mean(v == k) for k in xs]
    ax[0].bar(xs, pn, color=color, width=0.9, label=f"Total G>A (n={n:,})")
    ax[0].set_xlabel(xlabel)
    ax[0].set_ylabel("% of G>A variants")
    ax[0].grid(axis="y", alpha=.3)
    ax[0].legend()

    # right: cumulative % within N (0..fullmax)
    xr = np.arange(0, fullmax + 1)
    cum = [100.0 * np.mean(v <= k) for k in xr]
    ax[1].plot(xr, cum, color=color, lw=2)
    for k in (within, 50, 100, 500):
        if k <= fullmax:
            pctk = 100.0 * np.mean(v <= k)
            ax[1].axvline(k, ls=":", lw=0.8, color="grey")
            if k == within:
                # highlight the headline "% within <within> nt" with a red-bordered label box (integer %)
                ax[1].annotate(f"{pctk:.0f}% ≤ {k} nt", xy=(k, pctk), xytext=(10, -6),
                               textcoords="offset points", fontsize=9, color="red", fontweight="bold",
                               bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="red", lw=1.2))
            else:
                ax[1].annotate(f"{pctk:.0f}% ≤ {k} nt", xy=(k, pctk),
                               xytext=(4, -10), textcoords="offset points", fontsize=8)
    ax[1].set_xlabel("Distance threshold N (nt)")
    ax[1].set_ylabel("% of G>A variants within N nt")
    ax[1].set_ylim(0, 100)
    ax[1].grid(alpha=.3)

    # panel labels
    for a, lab in zip(ax, ("C", "D")):   # Figure 1: B = breakdown, C = per-nt, D = cumulative
        a.text(-0.08, 1.05, lab, transform=a.transAxes,
               fontsize=15, fontweight="bold", va="top", ha="right")

    fig.tight_layout()
    fig.savefig(outpath, dpi=140)
    plt.close(fig)
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", default="data/processed/ga_distances.tsv")
    ap.add_argument("--outdir", default="results/figures")
    ap.add_argument("--region", nargs="+", choices=["exonic_intronic", "all", "exonic", "intronic", "intergenic"],
                    default=["exonic_intronic"],
                    help="exonic_intronic = exonic+intronic (in a MANE transcript; the paper's scope, default); "
                         "all = every G>A incl. intergenic; or one/several `region` value(s) (union)")
    ap.add_argument("--within", type=int, default=int(CFG.require("WITHIN_NT")),
                    help="headline distance threshold (default: config.env WITHIN_NT)")
    ap.add_argument("--strong", default=CFG.require("SPLICEAI_DELTA_STRONG"),
                    help="DB3 delta cutoff -> picks the dist_spliceai_<strong> column (default: SPLICEAI_DELTA_STRONG)")
    ap.add_argument("--zoom", type=int, default=50, help="x-range of the per-nt panel (nt)")
    ap.add_argument("--spliceai-zoom", type=int, default=200,
                    help="per-nt panel x-range for the DB3 figure only (DB3 distances are far more "
                         "dispersed than canonical: median ~49 nt, so 0-50 would cut off half)")
    ap.add_argument("--fullmax", type=int, default=1000, help="x-range of the cumulative panel (nt)")
    ap.add_argument("--format", default=CFG.require("FIG_FORMAT"),
                    help="figure file format: pdf | png | svg (default: config.env FIG_FORMAT)")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    df = load_ga_table(a.table)   # is_ga numeric; strand-ambiguous G>A/C>T candidates omitted from totals
    for c in df.columns:
        if c.startswith("dist_"):
            df[c] = pd.to_numeric(df[c], errors="coerce")
    d = region_filter(df[df["is_ga"] == 1], a.region)
    dj = d["dist_ss_mane_select"].abs()
    W = a.within

    def pct(s, k):
        return 100.0 * np.mean(np.nan_to_num(s.values, nan=INF) <= k)

    print(f"[distance] n(G>A) = {len(d):,}")
    print(f"  within {W} nt of a canonical splice junction: {pct(dj, W):.1f}%")

    make_fig("Distance of pathogenic G>A to the nearest CANONICAL splice junction",
             "Distance to nearest beginning/end of an exon (nt)",
             dj, f"{a.outdir}/dist_ga_canonical.{a.format}", a.zoom, a.fullmax, W, "#1f77b4")
    print(f"[figure 1C/D] wrote dist_ga_canonical.{a.format} in {a.outdir}/")


if __name__ == "__main__":
    main()
