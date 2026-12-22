"""``paludamentum ena``: the GFF3 for ENA decoupled annotation from the results
of a finished run, for a locus tag prefix that was not known at run time.

The pipeline writes ``ena/paludamentum.ena.gff3`` itself when
``ena.locus_tag_prefix`` is set (process ENA_GFF3). This subcommand runs the
same converter, ``bin/gff3_to_ena.py``, on the published files, without
Nextflow and containers (the converter needs only the Python standard
library):

* ``paludamentum_with_ncRNA.gff3`` if the run annotated ncRNA genes, else
  ``paludamentum.gff3``;
* ``qc/gene_support.tsv`` (hint support of short CDS) and
  ``qc/software_versions.tsv`` (versions for ``/inference``), when present;
* the genome, the translation table and the ``ena.*`` settings from the
  run's ``params.yaml`` (written by the launcher), unless given here.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Sequence

import yaml

from .launcher import pipeline_paths

STEM = "paludamentum"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="paludamentum ena",
        description=(
            "Write the GFF3 for ENA decoupled annotation (ena/paludamentum.ena.gff3, .ids.tsv, .report.txt)\n"
            "from the results of a finished Paludamentum run, e.g. once the locus tag prefix is registered.\n"
            "The same converter as in the pipeline (bin/gff3_to_ena.py); no Nextflow, no containers.\n\n"
            "Genome, translation table and ena.* settings default to the run's params.yaml in RESULTS.\n"
            "ENA takes the annotation only on the sequences of an assembly in INSDC, under their accessions:\n"
            "for a genome from NCBI (RefSeq names such as NC_...) or with renamed sequences give\n"
            "--assembly_report or --seqid_map (docs/postprocessing.md, GFF3 for ENA submission)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Example:\n"
            "  paludamentum ena results/ --locus_tag_prefix ABCD --taxid 2850 "
            "--assembly_report GCA_000150955.2_assembly_report.txt"
        ),
    )
    parser.add_argument("results", help="Output directory of the run (holds paludamentum.gff3).")
    parser.add_argument("--locus_tag_prefix", help="Locus tag prefix registered with ENA (ena.locus_tag_prefix).")
    parser.add_argument("--taxid", help="NCBI taxonomy ID of the species, written as ##species (ena.taxid).")
    parser.add_argument("--seqid_map", help="TSV: sequence name of the genome, INSDC accession (ena.seqid_map).")
    parser.add_argument("--assembly_report",
                        help="NCBI assembly report of the submitted assembly, GCA_*_assembly_report.txt "
                             "(ena.assembly_report).")
    parser.add_argument("--genome", help="Genome FASTA of the run. Default: genome in RESULTS/params.yaml.")
    parser.add_argument("--translation_table", type=int,
                        help="NCBI translation table of the run. Default: RESULTS/params.yaml, else 1.")
    parser.add_argument("--locus_tag_start", type=int, help="First locus tag number (ena.locus_tag_start, 10).")
    parser.add_argument("--locus_tag_step", type=int, help="Step between locus tag numbers (ena.locus_tag_step, 10).")
    parser.add_argument("--locus_tag_digits", type=int,
                        help="Zero-padded digits of the locus tag numbers (ena.locus_tag_digits, 0 = as many as needed).")
    parser.add_argument("--outdir", help="Output directory. Default: RESULTS/ena.")
    return parser


def run_params(results: Path) -> Dict:
    """The run's params.yaml, or {} when there is none."""
    path = results / "params.yaml"
    if not path.is_file():
        return {}
    with path.open() as handle:
        params = yaml.safe_load(handle) or {}
    return params if isinstance(params, dict) else {}


def converter_command(args: argparse.Namespace) -> List[str]:
    """The gff3_to_ena.py command for the files of ``args.results``; stops
    with a message when an input is missing."""
    results = Path(args.results).expanduser().resolve()
    if not results.is_dir():
        raise SystemExit(f"paludamentum ena: no such directory: {results}")
    params = run_params(results)
    ena = params.get("ena") if isinstance(params.get("ena"), dict) else {}

    def setting(key: str):
        value = getattr(args, key)
        return value if value is not None else ena.get(key)

    prefix = setting("locus_tag_prefix")
    if not prefix:
        raise SystemExit("paludamentum ena: --locus_tag_prefix is required (the prefix registered with ENA).")
    gff3 = next((results / name for name in (f"{STEM}_with_ncRNA.gff3", f"{STEM}.gff3")
                 if (results / name).is_file()), None)
    if gff3 is None:
        raise SystemExit(f"paludamentum ena: no {STEM}.gff3 in {results}; is this the output directory of a run?")
    genome = args.genome or params.get("genome")
    if not genome:
        raise SystemExit(f"paludamentum ena: --genome is required ({results}/params.yaml names no genome).")
    genome = Path(str(genome)).expanduser().resolve()
    if not genome.is_file():
        raise SystemExit(f"paludamentum ena: no such genome file: {genome}")
    table = args.translation_table if args.translation_table is not None else params.get("translation_table") or 1

    repo_root, _, _ = pipeline_paths()
    outdir = Path(args.outdir).expanduser().resolve() if args.outdir else results / "ena"
    cmd = [sys.executable, str(repo_root / "bin" / "gff3_to_ena.py"),
           "--gff3", str(gff3), "--genome", str(genome),
           "--locus-tag-prefix", str(prefix), "--translation-table", str(table)]
    taxid = setting("taxid")
    if taxid:
        cmd += ["--taxid", str(taxid)]
    for key in ("seqid_map", "assembly_report"):
        value = setting(key)
        if value:
            path = Path(str(value)).expanduser().resolve()
            if not path.is_file():
                raise SystemExit(f"paludamentum ena: --{key}: no such file: {path}")
            cmd += [f"--{key.replace('_', '-')}", str(path)]
    for option, name in (("--gene-support", "gene_support.tsv"), ("--software-versions", "software_versions.tsv")):
        path = results / "qc" / name
        if path.is_file():
            cmd += [option, str(path)]
    for key in ("locus_tag_start", "locus_tag_step", "locus_tag_digits"):
        value = setting(key)
        if value is not None:
            cmd += [f"--{key.replace('_', '-')}", str(value)]
    cmd += ["-o", str(outdir / f"{STEM}.ena.gff3"), "--id-map", str(outdir / f"{STEM}.ena.ids.tsv"),
            "--report", str(outdir / f"{STEM}.ena.report.txt")]
    return cmd


def main(argv: Sequence[str]) -> None:
    args = build_parser().parse_args(argv)
    cmd = converter_command(args)
    outdir = Path(cmd[cmd.index("-o") + 1]).parent
    outdir.mkdir(parents=True, exist_ok=True)
    print(f"[INFO] {' '.join(cmd)}")
    result = subprocess.run(cmd)
    if result.returncode != 0:
        raise SystemExit(result.returncode)
    print(f"[INFO] ENA GFF3 in {outdir}: {STEM}.ena.gff3, {STEM}.ena.ids.tsv, {STEM}.ena.report.txt")
