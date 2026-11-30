"""Stub runs of the locus threshold by marker genes (combine.t_locus_busco): the ladder run of
combine_genesets.py, LOCUS_THRESHOLD_BUSCO and the run with the chosen threshold, and when the option does not
apply. Needs a ``nextflow`` executable (or NEXTFLOW_BIN), like tests/test_stub_run.py."""
from __future__ import annotations

from pathlib import Path

import pytest

from test_postprocess_stub_run import COMBINED_RNASEQ, busco_cache
from test_stub_run import NEXTFLOW, assert_ok, run_pipeline

pytestmark = [
    pytest.mark.nextflow,
    pytest.mark.skipif(NEXTFLOW is None, reason="nextflow executable not found"),
]


def processes(tmp_path: Path) -> list[str]:
    """The process names of the trace (one per task)."""
    lines = (tmp_path / "trace.txt").read_text().splitlines()
    col = lines[0].split("\t").index("name")
    return [line.split("\t")[col].split(" (")[0] for line in lines[1:]]


@pytest.mark.parametrize("ready", [True, False], ids=["cached", "download"])
def test_threshold_by_marker_genes_runs_the_ladder_and_combines_again(ready: bool, tmp_path: Path) -> None:
    qc = {"busco_lineage": "eukaryota", "busco_download_path": busco_cache(tmp_path, ready=ready)}
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "qc": qc, "combine": {"t_locus_busco": True}})
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:COMBINE_GENESETS_LADDER") == 1
    assert names.count("HC_COMBINED:LOCUS_THRESHOLD_BUSCO") == 1
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1
    # the lineage is downloaded once for the threshold and the completeness of the final annotation
    assert names.count("BUSCO_CACHE:DOWNLOAD_BUSCO_LINEAGE") == (0 if ready else 1)
    assert {"qc/locus_threshold_busco.tsv", "intermediate/locus_threshold/ladder/ladder.tsv",
            "intermediate/locus_threshold/combined.settings.tsv", "intermediate/combined.gff3",
            "qc/completeness.tsv"} <= published
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "chosen by BUSCO markers" in methods and "0.2, 0.15, 0.1, 0.05" in methods


@pytest.mark.parametrize("combine, lineage, message", [
    ({"t_locus_busco": True}, False, "combine.t_locus_busco needs a BUSCO lineage (qc.busco_lineage)"),
    ({"t_locus_busco": True, "t_locus": 0.3}, True, "combine.t_locus_busco has no effect while combine.t_locus is set"),
    ({"t_locus_busco": True, "classifier": False, "classifier_vipsania": False}, True,
     "combine.t_locus_busco needs the classifier"),
], ids=["no_lineage", "t_locus_set", "tier_rules"])
def test_threshold_by_marker_genes_off_where_it_does_not_apply(combine: dict, lineage: bool, message: str,
                                                               tmp_path: Path) -> None:
    params = {**COMBINED_RNASEQ, "combine": combine}
    if lineage:
        params["qc"] = {"busco_lineage": "eukaryota", "busco_download_path": busco_cache(tmp_path)}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert message in proc.stdout + proc.stderr
    names = processes(tmp_path)
    assert "HC_COMBINED:LOCUS_THRESHOLD_BUSCO" not in names and "HC_COMBINED:COMBINE_GENESETS_LADDER" not in names
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1
    assert "qc/locus_threshold_busco.tsv" not in published
    assert "chosen by BUSCO markers" not in (tmp_path / "out" / "methods.md").read_text()


def test_default_runs_combine_once(tmp_path: Path) -> None:
    qc = {"busco_lineage": "eukaryota", "busco_download_path": busco_cache(tmp_path)}
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "qc": qc})
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1 and "HC_COMBINED:LOCUS_THRESHOLD_BUSCO" not in names
    assert not [f for f in published if "locus_threshold" in f]
