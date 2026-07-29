#!/usr/bin/env python3
"""
fig_breakdown.py - Figure 1B: breakdown of G>A variants into splice classes (bar chart + printout).
  Classes are POSITIONAL off the junction - Donor/Acceptor site, Intronic (splice region), Deep intronic -
  plus the exonic classes (an exonic variant whose own SpliceAI delta clears the cutoff is "splicing
  suspected"). Every in-scope variant lands in exactly one class, so the bars account for 100%.

Reads ga_distances.tsv (needs the `region` column + spliceai_ds_ag/dg + spliceai_own_maxdelta).
`--region {all,exonic}` restricts the variant set = the two analysis versions. All cutoffs from
config.env (SPLICEAI_DELTA_STRONG = 0.8). +1..+5 buckets are HGVS positions, so |dist|
is converted to the HGVS offset (anchor-aware) - those counts don't move with the DB2 anchor.
"""
import argparse, os, sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _config import (CFG, CLASS_ORDER, DISPLAY_ORDER, bar_colors, splice_relevant_mask,
                     classify_splice, drop_unclassifiable, region_filter, region_label, load_ga_table)


def main():
    """Build Figure 1B and print the same numbers to stdout.

    Reads ga_distances.tsv, keeps sense-strand G>A within the requested region, assigns each variant
    exactly one splice class via _config.classify_splice, and draws one horizontal bar per class.

    Two behaviours worth knowing: variants that cannot be classified (exonic with no SpliceAI score,
    so the exonic split is undecidable) are DROPPED rather than imputed into a class, and the count
    is reported -- percentages are therefore over the classified variants, not over all G>A. And the
    printed numbers are the figure's numbers, so a rebuild cannot leave the text and the plot
    disagreeing."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", default="data/processed/ga_distances.tsv")
    ap.add_argument("--outdir", default="results/figures")
    ap.add_argument("--region", choices=["exonic_intronic", "all", "exonic", "intronic", "intergenic"],
                    default="exonic_intronic",
                    help="exonic_intronic = exonic+intronic (in a MANE transcript; the paper's scope, default); "
                         "all = every G>A incl. intergenic; or a single `region` value")
    ap.add_argument("--spliceAI_cutoff", type=float, default=float(CFG.require("SPLICEAI_DELTA_STRONG")),
                    help="SpliceAI DELTA cutoff for 'affects splicing' + pseudoexon gain (default: SPLICEAI_DELTA_STRONG)")
    ap.add_argument("--format", default=CFG.require("FIG_FORMAT"),
                    help="figure file format: pdf | png | svg (default: config.env FIG_FORMAT)")
    ap.add_argument("--order", choices=["size", "fixed"], default="size",
                    help="bar order: size = largest on top (default); fixed = the manual _config.CLASS_ORDER")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    df = load_ga_table(a.table)   # is_ga numeric; strand-ambiguous G>A/C>T candidates omitted from totals
    d = region_filter(df[df["is_ga"] == 1], a.region).reset_index(drop=True)   # 'exonic_intronic' = in-MANE
    cut = a.spliceAI_cutoff
    cls = pd.Series(classify_splice(d, cut))   # single-source splice-class definition (_config.py)
    # OMIT variants we could not classify (unscored exonic) rather than impute them into a class
    d, cls, n_omitted = drop_unclassifiable(d, cls)
    d["class"] = cls
    n = len(d)
    own = pd.to_numeric(d["spliceai_own_maxdelta"], errors="coerce")
    counts = d["class"].value_counts()

    print(f"[figure 1B] region={region_label(a.region)}  n(G>A)={n:,}  (cutoff = delta >= {cut}; "
          f"omitted {n_omitted:,} unclassifiable = exonic with no SpliceAI score)")
    splice_rel = int(splice_relevant_mask(d, d["class"], cut).sum())
    for k in CLASS_ORDER:
        c = int(counts.get(k, 0))
        print(f"  {k:28s} {c:7d}  {(100.0*c/n if n else 0):5.1f}%")
    print(f"  {'--> splicing-relevant':28s} {splice_rel:7d}  {(100.0*splice_rel/n if n else 0):5.1f}%")

    def _bar_fig(cls, outname, panel=None):
        """Draw one horizontal bar per class and return the path written.

        Bars are ordered largest-first by default (`--order fixed` uses the manual CLASS_ORDER
        instead), coloured as a gradient from dark at the top to light at the bottom, and labelled
        with both the percentage and the raw n so the figure is readable without the table."""
        cnt = cls.value_counts()
        present = [k for k in cnt.index]
        order = ([k for k in DISPLAY_ORDER if k in present] if a.order == "fixed"
                 else sorted(present, key=lambda k: cnt.get(k, 0), reverse=True))
        cols = bar_colors(len(order))
        tot = [100.0 * int(cnt.get(k, 0)) / n if n else 0.0 for k in order]
        ns_ = [int(cnt.get(k, 0)) for k in order]
        y = list(range(len(order)))
        fig, ax = plt.subplots(figsize=(10.5, 4.6))
        ax.barh(y, tot, color=cols)
        ax.set_xlabel("% of G>A variants")
        ax.set_yticks(y); ax.set_yticklabels(order); ax.invert_yaxis()
        for i in range(len(order)):
            ax.text(tot[i] + 0.3, i, f"{tot[i]:.1f}%  (n={ns_[i]:,})", va="center", fontsize=9)
        ax.set_xlim(0, (max(tot) if tot else 1) * 1.18)
        fig.tight_layout()
        if panel:   # bold panel label (Figure 1: B = breakdown, C/D = the distance panels)
            fig.text(0.01, 0.97, panel, fontsize=16, fontweight="bold", va="top", ha="left")
        out = f"{a.outdir}/{outname}.{a.format}"
        fig.savefig(out, dpi=140); plt.close(fig)
        return out

    out = _bar_fig(d["class"], "ga_splice_breakdown", panel="B")
    print(f"[figure 1B] wrote {out}")


if __name__ == "__main__":
    main()
