"""The minimum intron length of the RNA-Seq / Iso-Seq intron hints (bam2hints --minintronlen):
params.bam2hints_minintronlen, else the clade's bam2hints_minintronlen of conf/hc_genes.yaml (Alveolata and
Ciliophora: 20), else none (the bam2hints default, 32 bp). bam2hintsMinIntronLen of lib_nf/functions.nf is run
with Nextflow; the BAM2HINTS command is checked in the module text."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parent.parent
NEXTFLOW = os.environ.get("NEXTFLOW_BIN") or shutil.which("nextflow")
BAM2HINTS = os.environ.get("BAM2HINTS_BIN") or shutil.which("bam2hints")


def test_alveolata_and_ciliophora_set_20(tmp_path: Path) -> None:
    clades = yaml.safe_load((ROOT / "conf" / "hc_genes.yaml").read_text())["clades"]
    for clade in ("Alveolata", "Ciliophora"):
        assert clades[clade]["bam2hints_minintronlen"] == 20
        assert "classifier_clade" not in clades[clade] and "standard_thresholds" not in clades[clade]
    assert clades["Alveolata"]["vipsania_models"] == ["sd2zcj7u"]


@pytest.mark.skipif(BAM2HINTS is None, reason="bam2hints not found (set BAM2HINTS_BIN)")
def test_bam2hints_knows_the_option() -> None:
    """bam2hints ignores an option it does not know (--intronmin ran with the default of 32 bp)."""
    proc = subprocess.run([BAM2HINTS, "--help"], capture_output=True, text=True)
    assert "--minintronlen=n" in proc.stdout + proc.stderr


def test_bam2hints_command_takes_the_minimum() -> None:
    text = (ROOT / "modules" / "rnaseq.nf").read_text()
    assert "include { bam2hintsMinIntronLen } from '../lib_nf/functions.nf'" in text
    assert '--intronsonly${minintronlen != null ? " --minintronlen=${minintronlen}" : \'\'}' in text


@pytest.mark.nextflow
@pytest.mark.skipif(NEXTFLOW is None, reason="nextflow executable not found")
@pytest.mark.parametrize("params, expected", [
    ({"vipsania": {"model": "sd2zcj7u"}}, "20"),
    ({"vipsania": {"model": "Alveolata"}}, "20"),
    ({"vipsania": {"model": "ciliophora"}}, "20"),
    ({"vipsania": {"model": "Fungi"}}, "null"),
    ({}, "null"),
    ({"vipsania": {"model": "Alveolata"}, "bam2hints_minintronlen": 25}, "25"),
    ({"vipsania": {"model": "Fungi"}, "bam2hints_minintronlen": 10}, "10"),
], ids=["model_id", "clade_name", "lower_case", "other_clade", "no_clade", "param_overrides", "param_alone"])
def test_bam2hints_minintronlen_resolution(params: dict, expected: str, tmp_path: Path) -> None:
    assert run_function(tmp_path, params) == expected


@pytest.mark.nextflow
@pytest.mark.skipif(NEXTFLOW is None, reason="nextflow executable not found")
def test_bam2hints_minintronlen_must_be_a_positive_whole_number(tmp_path: Path) -> None:
    proc = run_function(tmp_path, {"bam2hints_minintronlen": "short"}, check=False)
    assert proc.returncode != 0 and "bam2hints_minintronlen: a whole number >= 1, not 'short'" in proc.stdout + proc.stderr


def run_function(tmp_path: Path, params: dict, check: bool = True):
    (tmp_path / "main.nf").write_text(
        f"include {{ bam2hintsMinIntronLen }} from '{ROOT / 'lib_nf' / 'functions.nf'}'\n"
        "workflow { println \"minintronlen=${bam2hintsMinIntronLen(params)}\" }\n")
    pf = tmp_path / "params.yaml"
    pf.write_text(yaml.safe_dump({"hc_table": str(ROOT / "conf" / "hc_genes.yaml"), **params}))
    proc = subprocess.run([NEXTFLOW, "run", "main.nf", "-params-file", str(pf)], cwd=tmp_path,
                          capture_output=True, text=True, env=dict(os.environ, NXF_ANSI_LOG="false"))
    if not check:
        return proc
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    return next(line.split("=", 1)[1] for line in proc.stdout.splitlines() if line.startswith("minintronlen="))
