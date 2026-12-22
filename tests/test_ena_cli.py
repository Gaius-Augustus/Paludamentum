"""``paludamentum ena`` (paludamentum/ena.py): the ENA GFF3 from the results
of a finished run, with bin/gff3_to_ena.py, without Nextflow. The results
directory is built from the inputs of tests/test_ena_module.py."""
from __future__ import annotations

import shutil
from pathlib import Path

import pytest
import yaml

from paludamentum.cli import main
from paludamentum.ena import build_parser, converter_command
from test_ena_module import inputs


def results_dir(tmp_path: Path, params: dict | None = None) -> Path:
    files = inputs(tmp_path)
    results = tmp_path / "results"
    (results / "qc").mkdir(parents=True)
    shutil.copy(files["gff3"], results / "paludamentum.gff3")
    shutil.copy(files["support"], results / "qc" / "gene_support.tsv")
    shutil.copy(files["versions"], results / "qc" / "software_versions.tsv")
    run = {"genome": str(files["genome"]), "outdir": str(results), "translation_table": 1}
    (results / "params.yaml").write_text(yaml.safe_dump({**run, **(params or {})}))
    return results


def test_ena_gff3_from_the_results(tmp_path: Path) -> None:
    """Genome and ena.taxid come from the run's params.yaml; hint support and
    versions from qc/."""
    results = results_dir(tmp_path, {"ena": {"taxid": 4932}})
    main(["ena", str(results), "--locus_tag_prefix", "PALUD", "--locus_tag_digits", "5",
          "--locus_tag_start", "1", "--locus_tag_step", "1"])
    ena = results / "ena"
    gff3 = (ena / "paludamentum.ena.gff3").read_text()
    assert "##species https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/4932\n" in gff3
    assert "inference=ab initio prediction:Paludamentum:0.7.1" in gff3
    assert "locus_tag=PALUD_00001" in gff3 and "locus_tag=PALUD_00002" in gff3
    assert "short_cds_kept_with_hint_support\t1" in (ena / "paludamentum.ena.report.txt").read_text()
    assert (ena / "paludamentum.ena.ids.tsv").read_text().startswith("ena_seqid\tgene_id\ttranscript_id\tlocus_tag\n")


def test_options_and_files(tmp_path: Path) -> None:
    """The annotation with ncRNA genes is preferred; options override
    params.yaml; a run's prefix is the default."""
    results = results_dir(tmp_path, {"translation_table": 6, "ena": {"locus_tag_prefix": "RUNPFX"}})
    (results / "paludamentum_with_ncRNA.gff3").write_text((results / "paludamentum.gff3").read_text())
    seqid_map = tmp_path / "map.tsv"
    seqid_map.write_text("S1\tCP001141.1\n")
    cmd = converter_command(build_parser().parse_args(
        [str(results), "--translation_table", "1", "--seqid_map", str(seqid_map), "--outdir", str(tmp_path / "x")]))
    value = {cmd[i]: cmd[i + 1] for i in range(2, len(cmd) - 1) if cmd[i].startswith("-")}
    assert value["--gff3"] == str(results / "paludamentum_with_ncRNA.gff3")
    assert value["--locus-tag-prefix"] == "RUNPFX"
    assert value["--translation-table"] == "1"
    assert value["--seqid-map"] == str(seqid_map)
    assert value["-o"] == str(tmp_path / "x" / "paludamentum.ena.gff3")
    assert "--taxid" not in value and "--locus-tag-start" not in value
    cmd = converter_command(build_parser().parse_args([str(results)]))
    assert cmd[cmd.index("--translation-table") + 1] == "6"


@pytest.mark.parametrize("change,args,message", [
    (None, [], "--locus_tag_prefix is required"),
    ("no-gff3", ["--locus_tag_prefix", "PALUD"], "no paludamentum.gff3"),
    ("no-params", ["--locus_tag_prefix", "PALUD"], "--genome is required"),
    (None, ["--locus_tag_prefix", "PALUD", "--seqid_map", "/no/such/map.tsv"], "--seqid_map: no such file"),
], ids=["prefix", "gff3", "genome", "seqid-map"])
def test_missing_inputs(change, args, message, tmp_path: Path) -> None:
    results = results_dir(tmp_path)
    if change == "no-gff3":
        (results / "paludamentum.gff3").unlink()
    if change == "no-params":
        (results / "params.yaml").unlink()
    with pytest.raises(SystemExit) as stop:
        main(["ena", str(results), *args])
    assert message in str(stop.value)


def test_converter_errors_stop_with_its_exit_code(tmp_path: Path, capfd) -> None:
    """A RefSeq name without assembly report: the converter's message and a
    non-zero exit."""
    results = results_dir(tmp_path)
    gff3 = results / "paludamentum.gff3"
    gff3.write_text(gff3.read_text().replace("S1\t", "NC_011669.1\t"))
    genome = Path(yaml.safe_load((results / "params.yaml").read_text())["genome"])
    genome.write_text(genome.read_text().replace(">S1", ">NC_011669.1"))
    with pytest.raises(SystemExit) as stop:
        main(["ena", str(results), "--locus_tag_prefix", "PALUD"])
    assert stop.value.code != 0
    assert "is a RefSeq accession" in capfd.readouterr().err
