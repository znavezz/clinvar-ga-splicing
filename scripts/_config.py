"""
_config.py - load the single source of truth (../config.env) so that standalone
script runs use the SAME parameter values as the Makefile pipeline.

Usage:
    from _config import CFG
    ap.add_argument("--spliceAI_cutoff", type=float, default=float(CFG.require("SPLICEAI_DELTA_STRONG")))

Use CFG.require("KEY") for every analysis parameter: it RAISES if the key is
missing/empty in config.env instead of silently substituting a default - so a
typo or a dropped line fails loudly rather than quietly changing a cutoff.
"""
import os

_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "config.env")


class Config(dict):
    def require(self, key):
        """Return config.env[key]; raise if it is missing or empty (no silent default)."""
        val = self.get(key, "")
        if val == "":
            raise KeyError(
                f"config.env is missing required key '{key}' "
                f"({os.path.relpath(_PATH)} is the single source of truth). "
                f"Add a '{key}=...' line - refusing to fall back to a silent default."
            )
        return val


def load(path=_PATH):
    """Parse config.env into a Config mapping. A missing file yields an empty config, not an error.

    Deliberately a hand-rolled KEY=VALUE parser rather than dotenv or a shell sourcing: the same file
    is `include`d by the Makefile, so it must stay valid Make syntax, and adding a dependency to read
    six lines would be the only third-party requirement in the pipeline."""
    cfg = Config()
    if not os.path.exists(path):
        return cfg
    # explicit encoding: config.env's comments contain non-ASCII (em dashes, ±, §), and every script
    # imports this module, so a locale-default read makes the whole pipeline die under LANG=C/POSIX
    # (containers and CI, where the default is ASCII). The Dockerfile pins no locale.
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.split("#", 1)[0].strip()   # drop comments (our values have no '#')
            if "=" in line:
                k, v = line.split("=", 1)
                cfg[k.strip()] = v.strip()
    return cfg


CFG = load()


def load_ga_table(path):
    """Read ga_distances.tsv and OMIT strand-ambiguous G>A/C>T candidates (is_ga='NA') from every total,
    reporting the count. Those are variants whose sense-strand G>A status is undetermined (ambiguous
    strand AND a G>A/C>T substitution - the only subs whose G>A status flips with strand); dropping them
    means they never inflate a G>A or control denominator, and their exclusion is declared once here (and
    in Methods). is_ga comes back numeric (0/1); every other column stays str for per-script coercion.
    Single source so all figure/summary scripts apply the exclusion identically."""
    import sys
    import pandas as pd
    df = pd.read_csv(path, sep="\t", dtype=str)
    isga = pd.to_numeric(df["is_ga"], errors="coerce")     # "NA" -> NaN
    keep = isga.notna()
    n_excl = int((~keep).sum())
    df = df.loc[keep].copy()
    df["is_ga"] = isga.loc[keep].astype(int)
    if n_excl:
        sys.stderr.write(f"[config] omitted {n_excl} strand-ambiguous G>A/C>T candidate(s) (is_ga=NA) "
                         f"from all totals - undetermined sense-strand G>A status (declared in Methods)\n")
    return df


# ---------------------------------------------------------------------------
# Shared figure helpers: region scoping + the splice-class definition (single source, so the two
# breakdown scripts can't drift). The paper's plots are exonic+intronic (inside a MANE transcript) -
# see the Methods - so 'exonic_intronic' is the default figure scope; 'all' (incl. intergenic)
# is a cross-check available on demand.
# ---------------------------------------------------------------------------
EXONIC_INTRONIC = ("exonic", "intronic")
REGION_CHOICES = ["exonic_intronic", "all", "exonic", "intronic", "intergenic"]


def region_filter(frame, region):
    """Restrict `frame` by its `region` column. `region` is a str or list of:
      'all'             -> no filter (includes intergenic / non-MANE),
      'exonic_intronic' -> exonic+intronic (inside a MANE Select transcript; the paper's scope),
      or a specific region name. Multiple values take their union."""
    regs = [region] if isinstance(region, str) else list(region)
    if "all" in regs:
        return frame
    want = []
    for r in regs:
        want += list(EXONIC_INTRONIC) if r == "exonic_intronic" else [r]
    return frame[frame["region"].isin(want)]


def region_label(region):
    """Human-readable label for a region selection (for figure titles)."""
    regs = [region] if isinstance(region, str) else list(region)
    if "all" in regs:
        return "all (incl. intergenic)"
    if regs == ["exonic_intronic"]:
        return "exonic+intronic"
    return "+".join(regs)


# canonical splice classes. This LIST is the label SET and the optional MANUAL bar order (--order fixed).
# The DEFAULT plot order is SORTED BY SIZE (largest on top); bar colours come from a sequential gradient
# (bar_colors) that goes DARK (top/largest) -> LIGHT (bottom/smallest), so colour tracks the bar's rank.
# Labels are a positional gradient off the junction: Donor/Acceptor (±1..±site) -> splice region (..±region)
# -> Deep intronic (beyond ±region); plus the exonic classes and the unknown bucket.
# No intergenic class (paper scope = exonic+intronic).
CLASS_ORDER = ["Donor site", "Acceptor site", "Intronic (splice region)",
               "Deep intronic", "Exonic (splicing suspected)", "Exonic"]
DISPLAY_ORDER = list(CLASS_ORDER)
# Sentinel for a variant whose class CANNOT be determined: the exonic split is defined BY the SpliceAI score,
# so an unscored exonic variant is unclassifiable. It is NOT a class - such variants are OMITTED from the
# breakdown (same principle as the strand-ambiguous is_ga='NA' rows dropped by load_ga_table: when we cannot
# determine a value we leave the variant out rather than impute it). Positional classes are unaffected.
UNCLASSIFIABLE = "unclassifiable (no SpliceAI score)"
# The splice-associated classes. The breakdown does NOT subdivide deep intronic by predicted effect, so the
# whole class counts (team decision); the per-class gain counts are still reported by results_summary so a
# gain-filtered version can be recovered later. Every class here is positional except the exonic split.
SPLICE_RELEVANT = ["Donor site", "Acceptor site", "Intronic (splice region)",
                   "Deep intronic", "Exonic (splicing suspected)"]


def drop_unclassifiable(frame, classes):
    """Omit variants whose class could not be determined (unscored exonic; see UNCLASSIFIABLE).
    Returns (frame_kept, classes_kept, n_omitted) with both re-indexed - the breakdown denominator is
    therefore the variants we could actually classify, not an imputed total."""
    frame = frame.reset_index(drop=True)
    classes = classes.reset_index(drop=True)
    keep = classes != UNCLASSIFIABLE
    return frame[keep].reset_index(drop=True), classes[keep].reset_index(drop=True), int((~keep).sum())


def gain_delta(frame):
    """Per-variant strongest predicted splice-site GAIN = max(spliceai_ds_ag, spliceai_ds_dg)."""
    import pandas as pd
    d = frame.reset_index(drop=True)
    return pd.concat([pd.to_numeric(d["spliceai_ds_ag"], errors="coerce"),
                      pd.to_numeric(d["spliceai_ds_dg"], errors="coerce")], axis=1).max(axis=1)


def splice_relevant_mask(frame, classes, cut):
    """Boolean mask of splice-associated variants = membership of SPLICE_RELEVANT. Deep intronic counts in
    full: the breakdown does not subdivide it by predicted effect. The only SpliceAI-dependent member is the
    exonic split; `frame` and `cut` are unused, kept for call-site stability."""
    return classes.reset_index(drop=True).isin(SPLICE_RELEVANT)


def bar_colors(n, cmap_name="viridis"):
    """n sequential bar colours as a gradient DARK (index 0 = top / largest bar) -> LIGHT (bottom /
    smallest). Colour therefore tracks the bar's rank when bars are sorted by size (the default)."""
    import matplotlib.pyplot as plt
    cmap = plt.get_cmap(cmap_name)
    if n <= 1:
        return [cmap(0.2)]
    return [cmap(0.15 + 0.75 * i / (n - 1)) for i in range(n)]


def _self_test():
    """Unit test for classify_splice: the splice classes are POSITIONAL - site (±1..±site_nt) -> splice
    region (..±region_nt) -> deep intronic (beyond, scored or not). The SpliceAI gain is an attribute
    (splice_relevant_mask / gain_delta), never part of a class."""
    import pandas as pd
    ok = True
    def ck(c, m):
        nonlocal ok; ok = ok and c; print(("  PASS " if c else "  FAIL ") + m)
    n = float("nan")
    #        region      dist type       own  ds_ag ds_dg  expected
    rows = [
        ("intronic",   3, "donor",    0.0, 0.0, 0.0, "Donor site"),
        ("intronic",   3, "acceptor", 0.0, 0.0, 0.0, "Acceptor site"),
        ("intronic",  10, "donor",    0.0, 0.0, 0.0, "Intronic (splice region)"),
        ("intronic",  20, "acceptor", 0.9, 0.9, 0.9, "Intronic (splice region)"),  # gain BUT 6..30 -> region wins
        ("intronic",  50, "donor",    0.9, 0.0, 0.9, "Deep intronic"),   # beyond ±30, with a gain
        ("intronic",  50, "donor",    0.1, 0.0, 0.1, "Deep intronic"),   # beyond ±30, no gain - same class
        ("intronic",  50, "donor",      n,   n,   n, "Deep intronic"),   # beyond ±30, UNSCORED - position is known
        ("exonic",   100, ".",        0.9, 0.0, 0.0, "Exonic (splicing suspected)"),
        ("exonic",   100, ".",        0.1, 0.0, 0.0, "Exonic"),
        ("exonic",   100, ".",          n, 0.0, 0.0, UNCLASSIFIABLE),   # exonic, UNSCORED -> cannot classify
    ]
    df = pd.DataFrame(rows, columns=["region", "dist_ss_mane_select", "type_ss_mane_select",
                                     "spliceai_own_maxdelta", "spliceai_ds_ag", "spliceai_ds_dg", "expected"])
    got = classify_splice(df, 0.8)
    for i, exp in enumerate(df["expected"]):
        ck(got[i] == exp, f"row {i}: region={df['region'][i]} dist={df['dist_ss_mane_select'][i]} -> {got[i]!r} (exp {exp!r})")
    ck("intergenic / non-MANE" not in CLASS_ORDER, "intergenic is not a plotted class")
    ck(UNCLASSIFIABLE not in CLASS_ORDER, 'unclassifiable is not a class - those variants are OMITTED')
    ck(DISPLAY_ORDER == CLASS_ORDER, "every class is plotted (bars account for 100% of the cohort)")
    ck(all(k in CLASS_ORDER for k in SPLICE_RELEVANT), "SPLICE_RELEVANT are all valid classes")
    ck(len(bar_colors(5)) == 5 and len(bar_colors(1)) == 1, "bar_colors returns n gradient colours")
    # splice-relevant = the splice classes PLUS deep-intronic variants carrying a predicted gain
    relevant = splice_relevant_mask(df, pd.Series(got), 0.8)
    ck(bool(relevant[4]) and bool(relevant[5]) and bool(relevant[6]),
       "EVERY deep intronic variant is splice-relevant (the class is not subdivided by predicted effect)")
    ck(int(relevant.sum()) == 8, "splice-relevant = donor+acceptor+2 region+3 deep+exonic-suspected")
    ck(float(gain_delta(df)[0]) == 0.0 and float(gain_delta(df)[4]) == 0.9, "gain_delta = max(ds_ag, ds_dg)")
    print("\nSELF-TEST:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def classify_splice(frame, cut):
    """Per-variant splice class (the DB2/DB3 definition; single source for both breakdown scripts).
    Needs columns region, dist_ss_mane_select, type_ss_mane_select, spliceai_ds_ag/ds_dg,
    spliceai_own_maxdelta. Returns a list of CLASS_ORDER labels aligned to `frame`'s row order.
    +1..+5 / -1..-5 use the HGVS offset (anchor-aware) so they don't move with the DB2 anchor."""
    import pandas as pd
    variants = frame.reset_index(drop=True)
    as_number = lambda col: pd.to_numeric(variants[col], errors="coerce")
    # distance to the nearest junction as an HGVS intronic offset (anchor-aware), unsigned: the same
    # bucket applies on the donor (+) and acceptor (-) side.
    offset_nt = as_number("dist_ss_mane_select").abs() + (1 if CFG.require("ANCHOR") == "intron_first" else 0)
    junction_type = variants["type_ss_mane_select"]                 # 'donor' | 'acceptor'
    own_delta = as_number("spliceai_own_maxdelta")                  # this variant's own SpliceAI effect
    region_of = variants["region"]                                  # 'exonic' | 'intronic' | 'intergenic'
    site_nt = int(CFG.require("SPLICE_SITE_NT"))       # ±1..±site_nt              = donor/acceptor site
    region_nt = int(CFG.require("SPLICE_REGION_NT"))   # ±(site_nt+1)..±region_nt  = splice region
    classes = []
    for i in range(len(variants)):
        if region_of[i] == "exonic":
            if pd.isna(own_delta[i]):        # the exonic split needs the score -> cannot classify -> omit
                classes.append(UNCLASSIFIABLE)
            else:
                classes.append("Exonic (splicing suspected)" if own_delta[i] >= cut else "Exonic")
        elif region_of[i] != "intronic":
            classes.append("intergenic / non-MANE")   # not in CLASS_ORDER -> filtered out of the plot
        else:
            offset, junction = offset_nt[i], junction_type[i]
            if 1 <= offset <= site_nt and junction == "donor":
                classes.append("Donor site")
            elif 1 <= offset <= site_nt and junction == "acceptor":
                classes.append("Acceptor site")
            elif offset <= region_nt:            # site_nt < offset <= region_nt
                classes.append("Intronic (splice region)")
            else:                                # beyond ±region_nt - POSITIONAL, no SpliceAI involved, so
                classes.append("Deep intronic")  # an unscored variant is still deep intronic (we know where
    return classes                               # it is; whether it creates a pseudoexon is a separate axis)


if __name__ == "__main__":
    import sys
    if "--self-test" in sys.argv:
        sys.exit(_self_test())
