"""Stub runs of the locus threshold from the threshold ladder (combine.t_locus_auto): the ladder run of
combine_genesets.py, LOCUS_THRESHOLD_INTRONS (runs with RNA-Seq or protein evidence) or LOCUS_THRESHOLD_BUSCO (the
ab initio combination) and the run with the chosen threshold, and when the option does not apply. The option is
on by default (combine.t_locus_auto true, rule precision with 0.5 points). Needs a
``nextflow`` executable (or NEXTFLOW_BIN), like tests/test_stub_run.py."""
from __future__ import annotations

from pathlib import Path

import pytest

from test_postprocess_stub_run import COMBINED_PROTEINS, COMBINED_RNASEQ, busco_cache
from test_stub_run import BOTH_FINDERS, EVIDENCE, NEXTFLOW, assert_ok, run_pipeline

pytestmark = [
    pytest.mark.nextflow,
    pytest.mark.skipif(NEXTFLOW is None, reason="nextflow executable not found"),
]

ABINITIO_BOTH = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"]}
LADDER_TEXT = "0.2, 0.15, 0.1, 0.05, 0.03, 0.02, 0.01"
PRECISION_TEXT = "the lowest one whose gene set's introns had a precision at most {} points below that at the model's threshold"
F1_TEXT = "the one whose gene set's introns had the highest F1 against the RNA-Seq intron hints"


def processes(tmp_path: Path) -> list[str]:
    """The process names of the trace (one per task)."""
    lines = (tmp_path / "trace.txt").read_text().splitlines()
    col = lines[0].split("\t").index("name")
    return [line.split("\t")[col].split(" (")[0] for line in lines[1:]]


@pytest.mark.parametrize("evidence", [COMBINED_RNASEQ, COMBINED_PROTEINS], ids=["rnaseq", "proteins"])
def test_runs_with_evidence_choose_by_the_intron_hints(evidence: dict, tmp_path: Path) -> None:
    """No BUSCO lineage needed: the RNA-Seq and protein intron hints decide. The option is on by default, with
    and without the explicit setting."""
    proc, published = run_pipeline(tmp_path, evidence)
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:COMBINE_GENESETS_LADDER") == 1
    assert names.count("HC_COMBINED:LOCUS_THRESHOLD_INTRONS") == 1
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1
    assert "HC_COMBINED:LOCUS_THRESHOLD_BUSCO" not in names and "BUSCO_CACHE:DOWNLOAD_BUSCO_LINEAGE" not in names
    assert {"qc/locus_threshold.tsv", "intermediate/locus_threshold/ladder/ladder.tsv",
            "intermediate/locus_threshold/combined.settings.tsv", "intermediate/combined.gff3"} <= published
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "chosen by the intron hints" in methods and LADDER_TEXT in methods
    assert PRECISION_TEXT.format("0.5") in methods and "highest F1" not in methods      # the default rule
    # the explicit setting is the same run
    other = tmp_path / "explicit"
    other.mkdir()
    proc, _ = run_pipeline(other, {**evidence, "combine": {"t_locus_auto": True}})
    assert_ok(proc)
    assert (other / "out" / "methods.md").read_text() == methods


@pytest.mark.parametrize("evidence", [COMBINED_RNASEQ, COMBINED_PROTEINS], ids=["rnaseq", "proteins"])
def test_the_rule_and_the_precision_drop_are_settings(evidence: dict, tmp_path: Path) -> None:
    """combine.t_locus_rule f1 gives the F1 wording, combine.t_locus_precision_drop the points of the precision
    rule; the processes are the same (the rule is a value input of LOCUS_THRESHOLD_INTRONS)."""
    f1 = tmp_path / "f1"
    f1.mkdir()
    proc, _ = run_pipeline(f1, {**evidence, "combine": {"t_locus_rule": "f1"}})
    assert_ok(proc)
    assert processes(f1).count("HC_COMBINED:LOCUS_THRESHOLD_INTRONS") == 1
    methods = (f1 / "out" / "methods.md").read_text()
    assert F1_TEXT in methods and "precision at most" not in methods
    drop = tmp_path / "drop"
    drop.mkdir()
    proc, _ = run_pipeline(drop, {**evidence, "combine": {"t_locus_rule": "precision", "t_locus_precision_drop": 1.5}})
    assert_ok(proc)
    assert processes(drop).count("HC_COMBINED:LOCUS_THRESHOLD_INTRONS") == 1
    methods = (drop / "out" / "methods.md").read_text()
    assert PRECISION_TEXT.format("1.5") in methods and "highest F1" not in methods


def test_the_rule_does_not_change_the_busco_choice(tmp_path: Path) -> None:
    qc = {"busco_lineage": "eukaryota", "busco_download_path": busco_cache(tmp_path)}
    proc, _ = run_pipeline(tmp_path, {**ABINITIO_BOTH, "qc": qc, "combine": {"t_locus_rule": "f1"}})
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:LOCUS_THRESHOLD_BUSCO") == 1 and "HC_COMBINED:LOCUS_THRESHOLD_INTRONS" not in names
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "chosen by BUSCO markers" in methods and "highest F1" not in methods and "precision at most" not in methods


@pytest.mark.parametrize("ready", [True, False], ids=["cached", "download"])
def test_abinitio_combination_chooses_by_busco(ready: bool, tmp_path: Path) -> None:
    qc = {"busco_lineage": "eukaryota", "busco_download_path": busco_cache(tmp_path, ready=ready)}
    proc, published = run_pipeline(tmp_path, {**ABINITIO_BOTH, "qc": qc})        # on by default
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:COMBINE_GENESETS_LADDER") == 1
    assert names.count("HC_COMBINED:LOCUS_THRESHOLD_BUSCO") == 1
    assert "HC_COMBINED:LOCUS_THRESHOLD_INTRONS" not in names
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1
    # the lineage is downloaded once for the threshold and the completeness of the final annotation
    assert names.count("BUSCO_CACHE:DOWNLOAD_BUSCO_LINEAGE") == (0 if ready else 1)
    assert {"qc/locus_threshold_busco.tsv", "intermediate/locus_threshold/ladder/ladder.tsv",
            "qc/completeness.tsv"} <= published
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "chosen by BUSCO markers" in methods and LADDER_TEXT in methods


@pytest.mark.parametrize("params, message", [
    (ABINITIO_BOTH,         # the default: the warning names the option although the run did not set it
     "combine.t_locus_auto without intron hints (ab initio combination) chooses by BUSCO and needs a BUSCO lineage"),
    ({**ABINITIO_BOTH, "combine": {"t_locus_auto": True}},
     "combine.t_locus_auto without intron hints (ab initio combination) chooses by BUSCO and needs a BUSCO lineage"),
    ({**COMBINED_RNASEQ, "combine": {"t_locus_auto": True, "t_locus": 0.3}},
     "combine.t_locus_auto has no effect while combine.t_locus is set"),
    ({**COMBINED_RNASEQ, "combine": {"t_locus_auto": True, "classifier": False, "classifier_vipsania": False}},
     "combine.t_locus_auto needs the classifier"),
], ids=["abinitio_no_lineage_default", "abinitio_no_lineage", "t_locus_set", "tier_rules"])
def test_off_where_it_does_not_apply(params: dict, message: str, tmp_path: Path) -> None:
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert message in proc.stdout + proc.stderr
    names = processes(tmp_path)
    assert not [n for n in names if "LOCUS_THRESHOLD" in n or n.endswith("COMBINE_GENESETS_LADDER")]
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1
    assert not [f for f in published if "locus_threshold" in f]
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "chosen by BUSCO markers" not in methods and "chosen by the intron hints" not in methods


def test_switched_off_runs_combine_once(tmp_path: Path) -> None:
    """The earlier default (combine.t_locus_auto false): one combine run, no ladder, no threshold file, no
    threshold wording, and no warning."""
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "combine": {"t_locus_auto": False}})
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1
    assert not [n for n in names if "LOCUS_THRESHOLD" in n or n.endswith("COMBINE_GENESETS_LADDER")]
    assert not [f for f in published if "locus_threshold" in f]
    assert "combine.t_locus_auto" not in proc.stdout + proc.stderr
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "chosen by the intron hints" not in methods and "a lower threshold" not in methods


def test_default_runs_the_ladder_and_combine_twice(tmp_path: Path) -> None:
    """Without any setting: the ladder run, the choice by the intron hints and the run with the chosen threshold."""
    proc, published = run_pipeline(tmp_path, COMBINED_RNASEQ)
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:COMBINE_GENESETS_LADDER") == 1
    assert names.count("HC_COMBINED:LOCUS_THRESHOLD_INTRONS") == 1
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1
    assert "qc/locus_threshold.tsv" in published and "intermediate/locus_threshold/ladder/ladder.tsv" in published
    assert "combine.t_locus_auto" not in proc.stdout + proc.stderr          # no warning where it applies


def test_mixed_mode_has_no_ladder_by_default(tmp_path: Path) -> None:
    """Mixed mode (short and Iso-Seq reads): the ladder is off unless combine.t_locus_auto_mixed is set (on the
    benchmark the run's own threshold was the most accurate one in every mixed run). One combine run, no
    threshold file, no threshold wording, no warning."""
    proc, published = run_pipeline(tmp_path, {**BOTH_FINDERS, **EVIDENCE["mixed"]})
    assert_ok(proc)
    assert "Running mode: mixed" in proc.stdout
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1
    assert not [n for n in names if "LOCUS_THRESHOLD" in n or n.endswith("COMBINE_GENESETS_LADDER")]
    assert not [f for f in published if "locus_threshold" in f]
    assert "combine.t_locus_auto" not in proc.stdout + proc.stderr
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "chosen by the intron hints" not in methods and "a lower threshold" not in methods


def test_mixed_mode_runs_the_ladder_when_asked(tmp_path: Path) -> None:
    """combine.t_locus_auto_mixed true: the ladder as in the other evidence modes; combine.t_locus_auto false
    still switches it off."""
    proc, published = run_pipeline(tmp_path, {**BOTH_FINDERS, **EVIDENCE["mixed"],
                                              "combine": {"t_locus_auto_mixed": True}})
    assert_ok(proc)
    names = processes(tmp_path)
    assert names.count("HC_COMBINED:COMBINE_GENESETS_LADDER") == 1
    assert names.count("HC_COMBINED:LOCUS_THRESHOLD_INTRONS") == 1
    assert names.count("HC_COMBINED:COMBINE_GENESETS") == 1
    assert "qc/locus_threshold.tsv" in published
    assert "chosen by the intron hints" in (tmp_path / "out" / "methods.md").read_text()
    other = tmp_path / "off"
    other.mkdir()
    proc, published = run_pipeline(other, {**BOTH_FINDERS, **EVIDENCE["mixed"],
                                           "combine": {"t_locus_auto": False, "t_locus_auto_mixed": True}})
    assert_ok(proc)
    assert not [n for n in processes(other) if "LOCUS_THRESHOLD" in n or n.endswith("COMBINE_GENESETS_LADDER")]
