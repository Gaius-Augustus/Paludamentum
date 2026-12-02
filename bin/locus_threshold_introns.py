#!/usr/bin/env python3
"""
Choose the locus threshold of combine_genesets.py by the intron hints of the run
(combine.t_locus_auto, LOCUS_THRESHOLD_INTRONS).

combine_genesets.py --t-locus-ladder writes the gene sets selected at the run's
locus threshold and at lower thresholds (ladder.tsv: t_locus, genes,
transcripts, file). A locus whose best candidate stays below the threshold is
dropped with all its candidates, also where the ab initio gene finder had the
right model. For each gene set of the ladder, its introns (the gaps between the
CDS parts of every transcript) are compared with the intron hints of the run:
recall is the share of the hint introns that are introns of the gene set,
precision the share of the gene set's introns that are hints, and the chosen
threshold is the one with the highest F1 against all hints (on a tie the
higher threshold). Hints: the RNA-Seq / Iso-Seq intron hints (bam2hints,
--introns; only those with mult >= --min-mult, as combine_genesets.py counts
an intron as supported) and the protein intron hints (aln2hints of the miniprot
alignments, --protein-introns; all of them). An intron is matched by sequence,
first and last base. Without any hint the run's threshold (the first of the
ladder) stays.

Protist benchmark (Nov 2026, 33 Paludamentum runs on 8 protist genomes, every
gene set of the ladder 0.225 to 0.05 evaluated against held-out RNA-Seq and the
reference genes it confirms): this rule chose 0.05 in nearly every run and
raised the sensitivity on the confirmed multi-exon genes by 2.9 points and the
held-out intron F1 by 3.8 on average against the classifier's threshold, more
than choosing by BUSCO completeness (+0.7 / +0.6); held-out intron F1 fell by
more than 1 point on two of the eight genomes (Aurantiochytrium limacinum,
Dictyostelium discoideum: 1.7 to 3.5 points). With the ladder down to 0.01
(Dec 2026, 27 runs) it chose 0.01 in every run: +1.9 on the confirmed
multi-exon genes and +5.2 held-out intron F1 on average; the gain levels off
below 0.05.

Output: the chosen threshold on stdout; with --out a TSV with one row per gene
set of the ladder:

    t_locus  genes  transcripts  introns  rna_recall  rna_precision  rna_f1
    protein_recall  protein_precision  protein_f1  recall  precision  f1  chosen

Usage:
    locus_threshold_introns.py --ladder ladder/ladder.tsv --introns rna.hints.gff \\
        --protein-introns hints_protein.gff --out locus_threshold.tsv > t_locus.txt
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from collections import defaultdict

PARENT = re.compile(r"Parent=([^;]+)")
MULT = re.compile(r"(?:^|;)\s*mult=(\d+)")


def gene_set_introns(path: str) -> set[tuple[str, int, int]]:
    """the introns (sequence, first base, last base) of every transcript of a GFF3 gene set (CDS lines)"""
    cds = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = PARENT.search(f[8])
            if m:
                for parent in m.group(1).split(","):
                    cds[parent].append((f[0], int(f[3]), int(f[4])))
    out = set()
    for parts in cds.values():
        parts.sort(key=lambda p: p[1])
        for (c, _, end), (_, start, _) in zip(parts, parts[1:]):
            if start - end > 1:
                out.add((c, end + 1, start - 1))
    return out


def hint_introns(paths: list[str], min_mult: int) -> set[tuple[str, int, int]]:
    """the intron hints of GFF files with at least min_mult reads (mult= attribute, else 1); min_mult 0: all"""
    out = set()
    for path in paths:
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "intron":
                    continue
                m = MULT.search(f[8])
                if min_mult and (int(m.group(1)) if m else 1) < min_mult:
                    continue
                out.add((f[0], int(f[3]), int(f[4])))
    return out


def prf(pred: set, hints: set) -> tuple[float, float, float]:
    """recall, precision and F1 of the gene set's introns against the hints (0 where undefined)"""
    hit = len(pred & hints)
    rc = hit / len(hints) if hints else 0.0
    pr = hit / len(pred) if pred else 0.0
    return rc, pr, (2 * rc * pr / (rc + pr) if rc + pr else 0.0)


def choose(f1: dict[float, float]) -> float:
    """the threshold with the highest F1; on a tie the higher threshold"""
    return max(f1, key=lambda t: (f1[t], t))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ladder", required=True, metavar="ladder.tsv",
                    help="the ladder of combine_genesets.py --t-locus-ladder (gene set files next to it)")
    ap.add_argument("--introns", nargs="*", default=[], metavar="GFF",
                    help="RNA-Seq / Iso-Seq intron hints with mult= (bam2hints)")
    ap.add_argument("--protein-introns", nargs="*", default=[], metavar="GFF",
                    help="protein intron hints (aln2hints of the miniprot alignments)")
    ap.add_argument("--min-mult", type=int, default=2, help="minimum mult of an RNA-Seq intron hint [2]")
    ap.add_argument("--out", help="TSV with the intron recall, precision and F1 of every gene set and the choice")
    a = ap.parse_args()

    base = os.path.dirname(os.path.abspath(a.ladder))
    with open(a.ladder) as fh:
        ladder = [r for r in csv.DictReader(fh, delimiter="\t")]
    if not ladder:
        sys.exit(f"{a.ladder}: no gene set")
    rna = hint_introns(a.introns, a.min_mult)
    prot = hint_introns(a.protein_introns, 0)
    hints = rna | prot
    rows, f1 = [], {}
    for r in ladder:
        t = float(r["t_locus"])
        pred = gene_set_introns(os.path.join(base, r["file"]))
        v = prf(pred, rna) + prf(pred, prot) + prf(pred, hints)
        rows.append((t, r["genes"], r["transcripts"], len(pred), v))
        f1[t] = v[8]
    if hints:
        chosen = choose(f1)
        why = (f"highest intron F1 against {len(rna)} RNA-Seq and {len(prot)} protein intron hints "
               f"({f1[chosen]:.4f}; {f1[rows[0][0]]:.4f} at {rows[0][0]:g})")
    else:
        chosen, why = rows[0][0], "no intron hints: the run's threshold"
    if a.out:
        with open(a.out, "w") as fh:
            fh.write("t_locus\tgenes\ttranscripts\tintrons\trna_recall\trna_precision\trna_f1\tprotein_recall\t"
                     "protein_precision\tprotein_f1\trecall\tprecision\tf1\tchosen\n")
            for t, genes, tx, n, v in rows:
                fh.write(f"{t:g}\t{genes}\t{tx}\t{n}\t" + "\t".join(f"{x:.4f}" for x in v) + f"\t{int(t == chosen)}\n")
    print(f"locus threshold {chosen:g}: {why}", file=sys.stderr)
    print(f"{chosen:g}")


if __name__ == "__main__":
    main()
