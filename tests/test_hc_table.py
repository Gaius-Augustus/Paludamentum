"""conf/hc_genes.yaml: the clade table (classifier_clade and max_intron_len per clade). Pure Python, no Nextflow."""
from __future__ import annotations

from pathlib import Path

import pytest
import yaml

TABLE = Path(__file__).resolve().parent.parent / "conf" / "hc_genes.yaml"


@pytest.fixture(scope="module")
def clades() -> dict:
    return yaml.safe_load(TABLE.read_text())["clades"]


@pytest.mark.parametrize("clade, classifier_clade", [
    ("Mesangiospermae", "embryophyta"),
    ("Fungi", "fungi"),
    ("Vertebrata", "vertebrates"),
    ("Mammalia", "vertebrates"),
    ("Insecta", "insects"),
    ("Lepidoptera", "insects"),
])
def test_classifier_clade(clades: dict, clade: str, classifier_clade: str) -> None:
    assert clades[clade]["classifier_clade"] == classifier_clade


@pytest.mark.parametrize("clade", ["Chlorophyta", "Bacillariophyta"])
def test_clades_unseen_by_the_classifier_use_standard_thresholds(clades: dict, clade: str) -> None:
    """Not training clades of the classifier, but listed: standard_thresholds instead of classifier_clade."""
    assert clades[clade]["standard_thresholds"] is True
    assert "classifier_clade" not in clades[clade]


def test_chlorophyta_vipsania_model(clades: dict) -> None:
    assert clades["Chlorophyta"]["vipsania_models"] == ["faeijtmk"]


def test_no_drusilla_model_key(clades: dict) -> None:
    """Drusilla runs one model for all clades (params.drusilla.model); the table does not choose it."""
    assert not [k for k, v in clades.items() if "drusilla_model" in (v or {})]
    assert "drusilla_model" not in yaml.safe_load(TABLE.read_text())


@pytest.mark.parametrize("clade, longest", [
    ("Fungi", 20000), ("Chlorophyta", 20000), ("Bacillariophyta", 20000),
    ("Vertebrata", 500000), ("Mammalia", 500000), ("Insecta", 500000), ("Lepidoptera", 500000),
    ("Mesangiospermae", 500000),
])
def test_max_intron_len_per_clade(clades: dict, clade: str, longest: int) -> None:
    """The longest intron of the clade (max_intron_len); clades not listed get 500000 in lib_nf/functions.nf."""
    assert clades[clade]["max_intron_len"] == longest
