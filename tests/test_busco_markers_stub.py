"""Stub runs of the BUSCO markers of the combine step (combine.busco_markers, combine.busco_genome_models; both on
by default, both need qc.busco_lineage): BUSCO_CANDIDATES and BUSCO_GENOME_MODELS in HC_COMBINED, compleasm on the
genome once (POSTPROCESS takes the summary of BUSCO_GENOME_MODELS instead of running COMPLEASM_GENOME), and the
methods text. Needs a ``nextflow`` executable (or NEXTFLOW_BIN), like tests/test_stub_run.py."""
from __future__ import annotations

from pathlib import Path

import pytest

from test_locus_threshold_auto_stub import ABINITIO_BOTH, processes
from test_postprocess_stub_run import COMBINED_PROTEINS, COMBINED_RNASEQ, busco_cache
from test_stub_run import NEXTFLOW, assert_ok, run_pipeline

pytestmark = [
    pytest.mark.nextflow,
    pytest.mark.skipif(NEXTFLOW is None, reason="nextflow executable not found"),
]

MARKERS_TEXT = "BUSCO markers were kept in the selection"
GENOME_TEXT = "BUSCOs complete in the genome (compleasm in genome mode"


def qc(tmp_path: Path) -> dict:
    return {"busco_lineage": "eukaryota", "busco_download_path": busco_cache(tmp_path)}


@pytest.mark.parametrize("evidence", [COMBINED_RNASEQ, COMBINED_PROTEINS], ids=["rnaseq", "proteins"])
def test_markers_and_genome_models_by_default(evidence: dict, tmp_path: Path) -> None:
    proc, published = run_pipeline(tmp_path, {**evidence, "qc": qc(tmp_path)})
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:BUSCO_CANDIDATES") == 1
    assert names.count("HC_COMBINED:BUSCO_GENOME_MODELS") == 1
    # compleasm runs once on the genome: the completeness assessment takes the summary of the combine step
    assert not any(n.endswith("COMPLEASM_GENOME") for n in names)
    assert any(n.endswith("COMPLEASM_PROTEINS") for n in names)
    assert {"intermediate/busco/busco_candidates.tsv", "intermediate/busco/busco_genome_models.gff3",
            "intermediate/busco/busco_genome_models.tsv", "qc/compleasm_genome/summary.txt",
            "qc/completeness.tsv"} <= published
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert MARKERS_TEXT in methods and GENOME_TEXT in methods
    assert "not independent of these markers" in methods


def test_genome_models_can_be_switched_off(tmp_path: Path) -> None:
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "qc": qc(tmp_path),
                                              "combine": {"busco_genome_models": False}})
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:BUSCO_CANDIDATES") == 1
    assert "HC_COMBINED:BUSCO_GENOME_MODELS" not in names
    assert sum(n.endswith("COMPLEASM_GENOME") for n in names) == 1
    assert "qc/compleasm_genome/summary.txt" in published
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert MARKERS_TEXT in methods and GENOME_TEXT not in methods


def test_markers_can_be_switched_off(tmp_path: Path) -> None:
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "qc": qc(tmp_path),
                                              "combine": {"busco_markers": False}})
    assert_ok(proc)
    names = processes(tmp_path)
    assert not any("BUSCO_CANDIDATES" in n or "BUSCO_GENOME_MODELS" in n for n in names)
    assert sum(n.endswith("COMPLEASM_GENOME") for n in names) == 1
    assert "intermediate/busco/busco_candidates.tsv" not in published
    assert MARKERS_TEXT not in (tmp_path / "out" / "methods.md").read_text()


def test_no_markers_without_a_lineage(tmp_path: Path) -> None:
    proc, published = run_pipeline(tmp_path, COMBINED_RNASEQ)
    assert_ok(proc)
    names = processes(tmp_path)
    assert not any("BUSCO_CANDIDATES" in n or "BUSCO_GENOME_MODELS" in n or "BUSCO_CACHE" in n for n in names)
    assert MARKERS_TEXT not in (tmp_path / "out" / "methods.md").read_text()


def test_markers_in_the_abinitio_combination(tmp_path: Path) -> None:
    proc, _ = run_pipeline(tmp_path, {**ABINITIO_BOTH, "qc": qc(tmp_path)})
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:BUSCO_CANDIDATES") == 1
    assert names.count("HC_COMBINED:BUSCO_GENOME_MODELS") == 1
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert MARKERS_TEXT in methods and "proteins of the two *ab initio* gene sets" in methods
