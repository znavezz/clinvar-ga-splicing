#!/usr/bin/env python3
"""
genome_utils.py - tiny shared helpers for genome coordinate/naming conventions, so the DB#1/DB#2/DB#3
scripts normalize chromosomes ONE way (no drifting copies across clinvar_variants / spliceai_sites /
compute_distances). Imported as a sibling module (scripts/ is on sys.path when a script runs).
"""


def to_chr(c):
    """Harmonize a chromosome name to GENCODE 'chr' style: 1 -> chr1, MT/M -> chrM, chrN -> chrN (as-is)."""
    if c.startswith("chr"):
        return c
    return "chrM" if c in ("MT", "M") else "chr" + c
