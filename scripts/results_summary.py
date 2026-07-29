#!/usr/bin/env python3
"""
results_summary.py - the reproducible source for every number cited in the Results text, whether or not it
backs a figure. Reads ga_distances.tsv and writes results/results_summary.csv (section, metric, group,
value) plus a readable stdout summary. Numbers-without-a-figure (e.g. the deep-intronic G>A fraction) live
here so the manuscript never hand-types a value that could drift on a rebuild.

Run standalone or via `make figures` / `make all`; `--self-test` needs no data.
"""
import argparse, csv, os, sys, tempfile
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _config import (CFG, load_ga_table, region_filter, classify_splice, drop_unclassifiable, SPLICE_RELEVANT,
                     DISPLAY_ORDER, splice_relevant_mask)


def compute(df, cut):
    """Rows of (section, metric, n, percent, percent_of, lower, upper) - one row per reported number.

    `n` and `percent` sit side by side, and `percent_of` names the denominator, so no row depends on
    remembering which population it belongs to. `lower`/`upper` are filled ONLY where a value depends on a
    SpliceAI prediction and some variants are unscored: `percent` = `lower` (an unscored variant fails the
    positive claim) and `upper` assumes they all cleared the cutoff. An empty `upper` means the value is
    exact - positions are known whether or not SpliceAI scored the variant.

    `df` is the load_ga_table() frame (is_ga numeric 0/1; strand-ambiguous G>A/C>T rows already dropped)."""
    rows = []
    def add(sec, metric, n="", out_of="", percent="", rng=""):
        """One row = one number. Reads left to right: n out of `out_of` = percent."""
        rows.append((sec, metric, str(n), str(out_of), str(percent), str(rng)))

    def pct(num, den):
        return f"{100.0 * num / den:.1f}%" if den else "NA"

    # ---- the cohort: exonic + intronic inside a MANE Select transcript ----
    all_subs = region_filter(df, "exonic_intronic").reset_index(drop=True)
    ga_only = all_subs[all_subs["is_ga"] == 1].reset_index(drop=True)
    site_nt, region_nt = int(CFG.require("SPLICE_SITE_NT")), int(CFG.require("SPLICE_REGION_NT"))
    n_cohort, n_ga = len(all_subs), len(ga_only)

    # classification first, so every cohort count can be stated together
    ga_class_raw = pd.Series(classify_splice(ga_only, cut))
    ga_only, ga_class, n_unclassifiable = drop_unclassifiable(ga_only, ga_class_raw)
    n_classified = len(ga_only)
    all_subs_class_raw = pd.Series(classify_splice(all_subs, cut))
    all_subs_kept, all_subs_class, _ = drop_unclassifiable(all_subs, all_subs_class_raw)
    n_unscored = int(pd.to_numeric(all_subs["spliceai_own_maxdelta"], errors="coerce").isna().sum())

    add("cohort", "P/LP SNVs analysed (exonic + intronic within MANE)", n_cohort)
    add("cohort", "G>A variants analysed (Figure 1C and 1D)", n_ga)
    add("cohort", "G>A variants classified (Figure 1B)", n_classified)
    add("cohort", "excluded: intergenic / outside MANE", len(df) - n_cohort)
    add("cohort", "excluded from Figure 1B: exonic G>A with no SpliceAI score", n_unclassifiable)
    add("cohort", "variants with no SpliceAI score - any substitution", n_unscored)

    # ---- panels C and D: distance to the nearest canonical junction ----
    dist = pd.to_numeric(ga_only.reset_index(drop=True)["dist_ss_mane_select"], errors="coerce").abs()
    dist_all = pd.to_numeric(df[df["is_ga"] == 1]["dist_ss_mane_select"], errors="coerce").abs()
    dist_ga = pd.to_numeric(region_filter(df[df["is_ga"] == 1], "exonic_intronic")["dist_ss_mane_select"],
                            errors="coerce").abs()
    for nt in (0, 1, 30, 50, 100, 500):
        n_within = int((dist_ga <= nt).sum())
        add("distance", f"G>A within {nt} nt of a junction", n_within, n_ga, pct(n_within, n_ga))

    # ---- panel B: the splice classes ----
    for class_name in DISPLAY_ORDER:
        in_class = ga_class == class_name
        n_in = int(in_class.sum())
        bounded = class_name == "Exonic (splicing suspected)"   # the only class defined by a SpliceAI score
        rng = (f"{pct(n_in, n_classified)}-{pct(n_in + n_unclassifiable, n_classified + n_unclassifiable)}"
               if bounded else "")
        add("splice classes", class_name, n_in, n_classified, pct(n_in, n_classified), rng)
    n_rel = int(splice_relevant_mask(ga_only, ga_class, cut).sum())
    add("splice classes", "TOTAL splice-associated (every class except Exonic)", n_rel, n_classified,
        pct(n_rel, n_classified),
        f"{pct(n_rel, n_classified)}-{pct(n_rel + n_unclassifiable, n_classified + n_unclassifiable)}")

    # ---- deep intronic across all substitutions (the Results sentence on deep intronic variants) ----
    n_deep_all = int((all_subs_class == "Deep intronic").sum())
    n_deep_ga = int((ga_class == "Deep intronic").sum())
    add("deep intronic", f"deep intronic - more than {region_nt} nt into an intron - any substitution",
        n_deep_all, n_cohort, f"{100.0 * n_deep_all / n_cohort:.2f}%")
    add("deep intronic", "of those - G>A", n_deep_ga, n_deep_all, pct(n_deep_ga, n_deep_all))
    return rows


HEADER = ["section", "metric", "n", "out_of", "percent", "range"]


def write_csv(rows, path):
    """Write the summary as plain ASCII UTF-8.

    Every field is ASCII by construction (the self-test enforces it), so the file reads identically
    under UTF-8 and under the legacy cp1252 codepage that Excel on Windows applies to a BOM-less
    .csv - no BOM needed. Naming the encoding also stops the write raising UnicodeEncodeError under
    a C/POSIX locale, where the default would be ASCII."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:   # writer quotes any field with a comma
        w = csv.writer(fh)                                      # excel dialect -> CRLF, as Excel expects
        w.writerow(HEADER)
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", default="data/processed/ga_distances.tsv")
    ap.add_argument("--out", default="results/results_summary.csv")
    ap.add_argument("--spliceAI_cutoff", type=float, default=float(CFG.require("SPLICEAI_DELTA_STRONG")))
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        sys.exit(self_test())
    rows = compute(load_ga_table(a.table), a.spliceAI_cutoff)
    write_csv(rows, a.out)
    for sec, metric, n, out_of, percent, rng in rows:
        val = f"{n}" + (f" of {out_of} = {percent}" if percent else "")
        print(f"  [{sec}] {metric}: {val}" + (f"   (range {rng})" if rng else ""))
    print(f"[results-summary] wrote {a.out}")


def self_test():
    """Run compute() over a nine-row synthetic frame covering every class and edge case; needs no data.

    The frame deliberately includes an unscored exonic G>A (excluded from the class breakdown but
    kept in the distance analyses) and an intergenic variant (out of scope entirely), because those
    two are what make the cohort and the classified count differ. Also asserts every emitted field
    is ASCII -- the file has to open in Excel on Windows, which decodes a BOM-less CSV as cp1252."""
    cut = 0.8
    n = float("nan")
    #  is_ga region      dist type       own  ds_ag ds_dg
    rows = [
        (1, "intronic",   1, "donor",    0.9, 0.0, 0.9),  # G>A Donor site
        (1, "intronic",   1, "acceptor", 0.9, 0.9, 0.0),  # G>A Acceptor site
        (1, "intronic",  20, "donor",    0.9, 0.0, 0.9),  # G>A splice region (gain, but position wins)
        (1, "intronic",  50, "donor",    0.9, 0.0, 0.9),  # G>A deep intronic
        (1, "intronic",  60, "donor",    0.1, 0.0, 0.1),  # G>A deep intronic, no gain
        (0, "intronic",  70, "donor",    0.9, 0.0, 0.9),  # non-G>A deep intronic
        (1, "exonic",   200, ".",        0.1, 0.0, 0.0),  # G>A Exonic
        (1, "exonic",   300, ".",          n, 0.0, 0.0),  # G>A exonic, UNSCORED -> excluded from panel B
        (1, "intergenic", 900, ".",      0.9, 0.0, 0.9),  # OUT OF SCOPE
    ]
    df = pd.DataFrame(rows, columns=["is_ga", "region", "dist_ss_mane_select", "type_ss_mane_select",
                                     "spliceai_own_maxdelta", "spliceai_ds_ag", "spliceai_ds_dg"])
    out = compute(df, cut)
    by = {(sec, m): (n_, of, p, rng) for sec, m, n_, of, p, rng in out}
    ok = True
    def ck(condition, message):
        nonlocal ok; ok = ok and condition; print(("  PASS " if condition else "  FAIL ") + message)

    # every row must name its denominator whenever it reports a percentage
    ck(all(abs(100.0 * int(n_) / int(of) - float(p.rstrip("%"))) < 0.06
           for _s, _m, n_, of, p, _r in out if p),
       "every row is self-checking: n / out_of = percent")
    ck(not any("," in m for _s, m, *_ in out), "no metric name contains a comma (nothing needs CSV quoting)")
    # cohort accounting
    ck(by[("cohort", "P/LP SNVs analysed (exonic + intronic within MANE)")][0] == "8", "cohort = 8 (9 rows - 1 intergenic)")
    ck(by[("cohort", "G>A variants analysed (Figure 1C and 1D)")][0] == "7", "G>A analysed = 7")
    ck(by[("cohort", "G>A variants classified (Figure 1B)")][0] == "6", "G>A classified = 6 (unscored exonic excluded)")
    ck(by[("cohort", "excluded: intergenic / outside MANE")][0] == "1", "1 intergenic excluded")
    ck(by[("cohort", "excluded from Figure 1B: exonic G>A with no SpliceAI score")][0] == "1", "1 unscored exonic G>A excluded")
    # panel B: classes sum to the total, and only the exonic split is bounded
    parts = sum(int(by[("splice classes", c)][0]) for c in SPLICE_RELEVANT)
    ck(str(parts) == by[("splice classes", "TOTAL splice-associated (every class except Exonic)")][0],
       f"splice-associated = sum of its classes ({parts})")
    ck(by[("splice classes", "Exonic (splicing suspected)")][3] != "", "the exonic split carries a range")
    ck(by[("splice classes", "Deep intronic")][3] == "", "a positional class carries no range")
    # deep intronic reported across all substitutions, with the G>A share beneath it
    ck(by[("deep intronic", "deep intronic - more than 30 nt into an intron - any substitution")][0] == "3",
       "deep intronic, any substitution = 3")
    ck(by[("deep intronic", "of those - G>A")] [0] == "2", "of those, 2 are G>A")
    ck(by[("deep intronic", "of those - G>A")][1] == "3", "its denominator is the deep-intronic count")
    # the file has to open in Excel on Windows, which decodes a BOM-less .csv as cp1252
    ck(all(f.isascii() for r in out for f in r),
       "every emitted field is pure ASCII (nothing can mojibake in Excel on Windows)")
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "results_summary.csv")
        write_csv(out, p)
        ck(open(p, "rb").read().isascii(), "the written file is ASCII end to end, and carries no BOM")
        with open(p, newline="", encoding="utf-8") as fh:
            back = list(csv.reader(fh))
        ck(back[0] == HEADER, "the header is written as declared")
        ck(back[1:] == [list(r) for r in out], "every row round-trips unchanged")
    print("\nSELF-TEST:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    main()
