#!/usr/bin/env python3
"""
Choose the locus threshold of combine_genesets.py by marker genes
(combine.t_locus_auto in the ab initio combination, which has no intron hints;
LOCUS_THRESHOLD_BUSCO). Runs with intron hints use locus_threshold_introns.py.

combine_genesets.py --t-locus-ladder writes the gene sets selected at the
run's locus threshold and at lower thresholds. A locus whose best candidate
stays below the threshold is dropped with all its candidates, also where the
ab initio gene finder had the right model; on genomes unlike the training
species of the selection classifier (protists) this removes conserved genes
that the ab initio input contains. The completeness of each gene set in BUSCO
markers (compleasm in protein mode, the percentage of complete markers) shows
this loss: the chosen threshold is the highest one whose gene set is at most
--tolerance points less complete than the most complete ab initio input. If
no gene set of the ladder comes that close, the most complete one is chosen
(on a tie the higher threshold). Without an ab initio summary the run's
threshold (the highest of the ladder) stays.

Inputs: compleasm summary.txt files (see completeness_summary.py), given as
NAME=FILE for the ab initio gene sets (--abinitio) and THRESHOLD=FILE for the
gene sets of the ladder (--ladder). A missing or empty summary counts as 0 %
complete (a gene set without proteins).

Output: the chosen threshold on stdout; with --out a TSV

    set  t_locus  complete  single  duplicated  fragmented  missing  n  chosen

with one row per ab initio and per ladder gene set.

Usage:
    choose_locus_threshold.py --abinitio vipsania=v/summary.txt \\
        --ladder 0.225=a/summary.txt 0.1=b/summary.txt --tolerance 1 \\
        --out locus_threshold_busco.tsv > t_locus.txt
"""
from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from completeness_summary import SummaryError, parse_compleasm  # noqa: E402

FIELDS = ("complete", "single", "duplicated", "fragmented", "missing", "n")


def read_summary(path: str) -> dict:
    """The compleasm values of a summary; a missing or empty file is a gene set without proteins."""
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return {"complete": 0.0, "single": 0.0, "duplicated": 0.0, "fragmented": 0.0, "missing": 100.0, "n": ""}
    return parse_compleasm(path)


def pairs(items: list[str], what: str, form: str) -> list[tuple[str, str]]:
    out = []
    for item in items:
        key, sep, path = item.partition("=")
        if not sep or not key or not path:
            sys.exit(f"{what}: {form}, not {item!r}")
        out.append((key, path))
    return out


def choose(abinitio: dict[str, float], ladder: dict[float, float], tolerance: float) -> tuple[float, str]:
    """The chosen threshold and why. abinitio: name -> complete %; ladder: threshold -> complete %."""
    order = sorted(ladder, reverse=True)
    if not abinitio:
        return order[0], "no ab initio gene set: the run's threshold"
    best_name = max(abinitio, key=lambda k: (abinitio[k], k))
    target = abinitio[best_name] - tolerance
    for t in order:
        if ladder[t] >= target:
            return t, (f"highest threshold within {tolerance:g} points of {best_name} "
                       f"({ladder[t]:g} % against {abinitio[best_name]:g} %)")
    t = max(order, key=lambda x: (ladder[x], x))
    return t, (f"no threshold within {tolerance:g} points of {best_name} ({abinitio[best_name]:g} %): "
               f"the most complete gene set ({ladder[t]:g} %)")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--abinitio", nargs="*", default=[], metavar="NAME=FILE",
                    help="compleasm summary of an ab initio gene set")
    ap.add_argument("--ladder", nargs="+", required=True, metavar="THRESHOLD=FILE",
                    help="compleasm summary of the gene set selected at this locus threshold")
    ap.add_argument("--tolerance", type=float, default=1.0,
                    help="points of completeness the chosen gene set may lie below the ab initio input [1]")
    ap.add_argument("--out", help="TSV with the completeness of every gene set and the choice")
    a = ap.parse_args()

    try:
        ab = {name: read_summary(path) for name, path in pairs(a.abinitio, "--abinitio", "NAME=FILE")}
        ld = {}
        for key, path in pairs(a.ladder, "--ladder", "THRESHOLD=FILE"):
            try:
                t = float(key)
            except ValueError:
                sys.exit(f"--ladder: THRESHOLD=FILE with a number, not {key!r}")
            ld[t] = read_summary(path)
    except SummaryError as e:
        sys.exit(str(e))

    chosen, why = choose({k: v["complete"] for k, v in ab.items()}, {k: v["complete"] for k, v in ld.items()},
                         a.tolerance)
    def fmt(v):
        """a percentage with two decimals, as compleasm writes it (S + D is a float sum)"""
        return f"{v:.2f}" if isinstance(v, float) else str(v)

    if a.out:
        with open(a.out, "w") as fh:
            fh.write("set\tt_locus\t" + "\t".join(FIELDS) + "\tchosen\n")
            for name, v in ab.items():
                fh.write(f"{name}\t\t" + "\t".join(fmt(v[f]) for f in FIELDS) + "\t\n")
            for t in sorted(ld, reverse=True):
                fh.write(f"combined\t{t:g}\t" + "\t".join(fmt(ld[t][f]) for f in FIELDS)
                         + f"\t{int(t == chosen)}\n")
    print(f"locus threshold {chosen:g}: {why}", file=sys.stderr)
    print(f"{chosen:g}")


if __name__ == "__main__":
    main()
