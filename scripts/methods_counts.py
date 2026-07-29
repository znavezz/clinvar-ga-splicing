#!/usr/bin/env python3
"""methods_counts.py — the funnel counts the Methods quotes that results_summary.csv does not carry.

`results_summary.csv` backs the RESULTS. The Methods additionally quotes cohort-funnel numbers -- how many
P/LP SNVs there were, how many junctions, how the strand and gene cascades resolved -- and several of those
exist only in `data/processed/make_all.log`, which every build overwrites and git ignores. Four of them went
stale unnoticed after a rebuild (985/115/40,437 and the 726/259 split), so this emits them as a tracked,
diffable file: a changed count shows up as a diff instead of as a wrong sentence in the manuscript.

Each row carries its own provenance:  metric <TAB> value <TAB> source

INTERNAL ONLY. Not a supplementary file, never cited in the manuscript -- it protects the writing process,
not the reader.

  python3 scripts/methods_counts.py                       # write results/methods_counts.tsv
  python3 scripts/methods_counts.py --check DRAFT.md      # assert the quoted counts still appear in a manuscript draft
  python3 scripts/methods_counts.py --self-test
"""
import argparse, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# The counts the Methods actually quotes. Everything else this script emits is provenance for the
# repository, not text in the manuscript, so --check does not enforce it.
QUOTED_IN_METHODS = {
    "total_pl_snvs", "cohort", "excluded_strand_ambiguous", "strand_unresolved", "junctions",
    "unscored_cohort", "unscored_cohort_exonic", "unscored_cohort_intronic", "chrm_dropped",
}

LOG_PATTERNS = [
    # metric,                      regex over the build log,                              description
    ("chrm_dropped",               r"dropped (\d+) chrM SNV",             "clinvar_variants.py stderr"),
    ("strand_mane",                r"MANE=([\d,]+), ClinVar=",            "clinvar_variants.py stderr"),
    ("strand_clinvar_antisense",   r"antisense ([\d,]+) \+ non-MANE",     "clinvar_variants.py stderr"),
    ("strand_clinvar_nonmane",     r"antisense [\d,]+ \+ non-MANE ([\d,]+)\)", "clinvar_variants.py stderr"),
    ("strand_ambiguous_antisense", r"AMBIGUOUS=[\d,]+ \(antisense ([\d,]+)", "clinvar_variants.py stderr"),
    ("strand_ambiguous_nonmane",   r"AMBIGUOUS=[\d,]+ \(antisense [\d,]+ \+ non-MANE ([\d,]+)\)",
                                                                          "clinvar_variants.py stderr"),
    ("gene_mane",                  r"gene cascade[^:]*: MANE=([\d,]+)",   "clinvar_variants.py stderr"),
    ("gene_clinvar",               r"gene cascade[^:]*: MANE=[\d,]+, ClinVar=([\d,]+)",
                                                                          "clinvar_variants.py stderr"),
    ("gene_unresolved",            r"UNRESOLVED=([\d,]+)",                "clinvar_variants.py stderr"),
    ("multigene_positions",        r"([\d,]+) variants at multi-gene positions", "compute_distances.py stderr"),
    ("multigene_matched",          r"-> ([\d,]+) resolved to the variant's own gene", "compute_distances.py stderr"),
    ("multigene_unscored",         r"([\d,]+) left unscored",             "compute_distances.py stderr"),
]


def from_artifacts(table, variants_bed, sites_bed):
    """Counts recomputed from the built files. Uses _config.load_ga_table so the NA handling matches the
    analysis exactly -- deriving these ad hoc is what produced two wrong answers during review (pandas
    reads the literal string 'NA' as NaN unless told otherwise)."""
    import pandas as pd
    from _config import load_ga_table, region_filter

    rows = []
    raw = pd.read_csv(table, sep="\t", dtype=str, keep_default_na=False)
    rows.append(("total_pl_snvs", len(raw), f"{os.path.basename(table)} row count"))
    rows.append(("excluded_strand_ambiguous", int((raw["is_ga"] == "NA").sum()),
                 f"{os.path.basename(table)} is_ga='NA'"))

    bed = pd.read_csv(variants_bed, sep="\t", header=None, dtype=str, keep_default_na=False)
    rows.append(("strand_unresolved", int((bed[5] == ".").sum()),
                 f"{os.path.basename(variants_bed)} col 6 == '.'"))

    with open(sites_bed) as fh:
        rows.append(("junctions", sum(1 for _ in fh), f"{os.path.basename(sites_bed)} line count"))

    df = load_ga_table(table)                      # drops the is_ga='NA' rows, as the analysis does
    coh = region_filter(df, "exonic_intronic")
    rows.append(("cohort", len(coh), "region exonic+intronic, post load_ga_table"))
    unsc = coh[pd.to_numeric(coh["spliceai_own_maxdelta"], errors="coerce").isna()]
    rows.append(("unscored_cohort", len(unsc), "spliceai_own_maxdelta is NA, in cohort"))
    rows.append(("unscored_cohort_exonic", int((unsc.region == "exonic").sum()), "as above, region=exonic"))
    rows.append(("unscored_cohort_intronic", int((unsc.region == "intronic").sum()), "as above, region=intronic"))
    return rows


def from_log(log_path):
    """Counts that exist only in the build log. Returns [] if it is absent."""
    if not os.path.exists(log_path):
        return []
    text = open(log_path, encoding="utf-8", errors="replace").read()
    out = []
    for metric, pattern, source in LOG_PATTERNS:
        m = re.search(pattern, text)
        if m:
            out.append((metric, int(m.group(1).replace(",", "")), f"{source} ({os.path.basename(log_path)})"))
    return out


def stale_log(log_path, table):
    """True if the log predates the table -- i.e. it describes a different build, so mixing its numbers
    with the artifact-derived ones would silently combine two runs."""
    return (os.path.exists(log_path) and os.path.exists(table)
            and os.path.getmtime(log_path) < os.path.getmtime(table))


def write_tsv(rows, path):
    """Write the counts as `metric <TAB> value <TAB> source`, creating the directory if needed.

    Every row carries its own provenance so a reader never has to work out which build, script or
    log a number came from -- that ambiguity is what let four counts go stale unnoticed."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("metric\tvalue\tsource\n")
        for metric, value, source in rows:
            fh.write(f"{metric}\t{value}\t{source}\n")


def check(rows, methods_path):
    """Assert every count the Methods QUOTES still matches what the pipeline emits.

    Only `QUOTED_IN_METHODS` is enforced: the remaining rows are cascade internals that the Methods
    deliberately does not cite, so requiring them would make the guard fail permanently and be ignored.
    Matching is word-boundary anchored -- plain `str(v) in text` reports a false hit for small numbers
    (`20` inside `2026`, `45` inside `1,145`), which would hide exactly the drift this exists to catch."""
    text = open(methods_path, encoding="utf-8").read()

    def quoted(v):
        return bool(re.search(rf"(?<![\d,]){v:,}(?![\d,])", text) or
                    re.search(rf"(?<![\d,]){v}(?![\d,])", text))

    enforced = [(m, v) for m, v, _ in rows if m in QUOTED_IN_METHODS]
    other    = [(m, v) for m, v, _ in rows if m not in QUOTED_IN_METHODS]
    missing  = [(m, v) for m, v in enforced if not quoted(v)]

    print(f"  quoted in {methods_path} -- these must match:")
    for m, v in enforced:
        print(f"    {'ok ' if quoted(v) else 'STALE':>5}  {m:<28} {v:,}")
    print(f"\n  provenance only, not cited in the Methods:")
    for m, v in other:
        print(f"           {m:<28} {v:,}")
    if missing:
        print(f"\n{len(missing)} quoted count(s) no longer appear in {methods_path}: "
              + ", ".join(f"{m}={v:,}" for m, v in missing))
        print("The Methods is stale against the current build -- update it before submitting.")
        return 1
    print(f"\nall {len(enforced)} quoted counts match the current build")
    return 0


def self_test():
    """Check the TSV round-trips and that --check catches drift; needs no data files.

    The important assertion is the negative one: --check must FAIL on a document quoting a stale
    value. A guard that only ever passes would be worse than no guard, since it would be trusted."""
    import tempfile
    ok = True
    def ck(c, m):
        nonlocal ok; ok = ok and c; print(("  PASS " if c else "  FAIL ") + m)

    rows = [("total_pl_snvs", 189109, "x"), ("junctions", 365637, "y"), ("cohort", 188621, "z")]
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "m.tsv")
        write_tsv(rows, p)
        lines = open(p).read().splitlines()
        ck(lines[0] == "metric\tvalue\tsource", "header is metric/value/source")
        ck(len(lines) == 4, "one line per metric plus the header")
        ck(lines[1].split("\t") == ["total_pl_snvs", "189109", "x"], "a row round-trips unchanged")

        # --check must accept a document quoting the values EITHER bare or comma-grouped ...
        good = os.path.join(td, "good.md")
        open(good, "w").write("we analysed 189,109 variants over 365637 junctions; cohort 188,621.")
        ck(check(rows, good) == 0, "check passes when every value appears (bare or comma-grouped)")
        # ... and must fail on the stale-number case it exists to catch
        bad = os.path.join(td, "bad.md")
        open(bad, "w").write("we analysed 189,109 variants over 365637 junctions; cohort 188,999.")
        ck(check(rows, bad) == 1, "check fails when a value is stale -- the case this guard exists for")

        # the log-staleness guard
        t = os.path.join(td, "table.tsv"); lg = os.path.join(td, "make_all.log")
        open(lg, "w").write("x"); open(t, "w").write("y")
        os.utime(lg, (1, 1))                       # log older than the table
        ck(stale_log(lg, t), "a log older than the table is flagged stale")
        os.utime(lg, None)
        ck(not stale_log(lg, t), "a log newer than the table is not flagged")

        ck(from_log(os.path.join(td, "absent.log")) == [], "a missing log yields no rows, not an error")
        lg2 = os.path.join(td, "l2.log")
        open(lg2, "w").write("[clinvar] canonical-chromosome guard: dropped 118 chrM SNV(s) (mito)\n")
        ck(from_log(lg2) == [("chrm_dropped", 118, "clinvar_variants.py stderr (l2.log)")],
           "a log line is parsed into metric/value/source")
    print("\nSELF-TEST:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", default="data/processed/ga_distances.tsv")
    ap.add_argument("--variants", default="data/processed/clinvar_variants.bed")
    ap.add_argument("--sites", default="data/processed/splice_sites.mane_select.bed")
    ap.add_argument("--log", default="data/processed/make_all.log")
    ap.add_argument("--out", default="results/methods_counts.tsv")
    ap.add_argument("--check", metavar="FILE", help="assert every value appears in this file")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        sys.exit(self_test())

    rows = from_artifacts(a.table, a.variants, a.sites)
    if stale_log(a.log, a.table):
        sys.stderr.write(f"[methods-counts] WARNING: {a.log} is OLDER than {a.table} -- it describes a "
                         f"different build. Log-derived counts are omitted; re-run `make all` to refresh.\n")
    else:
        rows += from_log(a.log)

    if a.check:
        sys.exit(check(rows, a.check))
    write_tsv(rows, a.out)
    for metric, value, source in rows:
        print(f"  {metric:<28} {value:>10,}   {source}")
    print(f"[methods-counts] wrote {a.out} ({len(rows)} counts)")


if __name__ == "__main__":
    main()
