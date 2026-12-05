"""ENA_GFF3 (modules/ena.nf) run for real, not as a stub, in a one-process
workflow with the real bin/gff3_to_ena.py on a synthetic genome with one gene,
like tests/test_drusilla_model.py: the optional inputs and params.ena reach the
script, and the published GFF3 carries them. Needs a ``nextflow`` executable
(or NEXTFLOW_BIN) and python3.
"""
from __future__ import annotations

import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
NEXTFLOW = os.environ.get("NEXTFLOW_BIN") or shutil.which("nextflow")

pytestmark = [
    pytest.mark.nextflow,
    pytest.mark.skipif(NEXTFLOW is None, reason="nextflow executable not found"),
]

WORKFLOW = f"""nextflow.enable.dsl=2
include {{ ENA_GFF3 }} from '{ROOT.as_posix()}/modules/ena.nf'
def optional(name) {{ params[name] ? file(params[name]) : [] }}
workflow {{
    ENA_GFF3('paludamentum', file(params.gff3), file(params.genome), optional('support'),
             optional('versions'), optional('seqid_map'), optional('assembly_report'))
}}
"""

# conf/base.config is not loaded; params.ena as there, with the test's values
CONFIG = """process {
  executor = 'local'
  cpus     = 1
  memory   = '1 GB'
}
singularity.enabled = false
docker.enabled      = false
params.outdir = '%s'
params.translation_table = 1
params.ena = [locus_tag_prefix: 'PALUD', taxid: %s, seqid_map: null, assembly_report: null,
              locus_tag_start: %s, locus_tag_step: %s, locus_tag_digits: %s]
"""

SENSE = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
         if a + b + c not in ("TAA", "TAG", "TGA", "ATG")]


def inputs(tmp_path: Path) -> dict:
    """A complete 30-aa gene from the combined flow (source combined) on S1,
    and a complete 16-aa gene that ENA takes only with hint support."""
    rng = random.Random(3)
    seq = list("".join(rng.choice("ACGT") for _ in range(2000)))
    for pos, n in ((1001, 29), (1501, 15)):
        gene = "ATG" + "".join(rng.choice(SENSE) for _ in range(n)) + "TAA"
        seq[pos - 1:pos - 1 + len(gene)] = list(gene)
    (tmp_path / "genome.fa").write_text(">S1 test\n" + "".join(seq) + "\n")
    rows = []
    for gid, start, end in (("g1", 1001, 1093), ("g2", 1501, 1551)):
        rows += [f"S1\tcombined\tgene\t{start}\t{end}\t.\t+\t.\tID={gid}",
                 f"S1\tcombined\tmRNA\t{start}\t{end}\t.\t+\t.\tID={gid}.t1;Parent={gid}",
                 f"S1\tcombined\texon\t{start}\t{end}\t.\t+\t.\tParent={gid}.t1",
                 f"S1\tcombined\tCDS\t{start}\t{end}\t.\t+\t0\tParent={gid}.t1"]
    (tmp_path / "paludamentum.gff3").write_text("##gff-version 3\n" + "\n".join(rows) + "\n")
    (tmp_path / "software_versions.tsv").write_text("tool\tversion\timage\nPaludamentum\t0.7.1\t-\n")
    head = ["gene_id", "transcript_id", "introns_sup_any", "exons_sup_any"]
    (tmp_path / "gene_support.tsv").write_text(
        "\t".join(head) + "\n" + "g1\tg1.t1\t0\t1\n" + "g2\tg2.t1\t0\t1\n")
    return {"gff3": tmp_path / "paludamentum.gff3", "genome": tmp_path / "genome.fa",
            "support": tmp_path / "gene_support.tsv", "versions": tmp_path / "software_versions.tsv"}


def run_ena(tmp_path: Path, files: dict, taxid="null", start="10", step="10", digits="0") -> Path:
    (tmp_path / "main.nf").write_text(WORKFLOW)
    outdir = tmp_path / "results"
    (tmp_path / "test.config").write_text(CONFIG % (outdir, taxid, start, step, digits))
    args = [arg for key, path in files.items() for arg in (f"--{key}", str(path))]
    env = {**os.environ, "PATH": f"{ROOT / 'bin'}{os.pathsep}{os.environ['PATH']}", "NXF_ANSI_LOG": "false"}
    proc = subprocess.run(
        [NEXTFLOW, "run", str(tmp_path / "main.nf"), "-c", str(tmp_path / "test.config"), *args,
         "-work-dir", str(tmp_path / "work")],
        cwd=tmp_path, env=env, capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]
    return outdir / "ena"


def test_ena_gff3_with_all_inputs(tmp_path: Path) -> None:
    ena = run_ena(tmp_path, inputs(tmp_path), taxid="4932", start="1", step="1", digits="5")
    gff3 = (ena / "paludamentum.ena.gff3").read_text()
    assert "##species https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/4932\n" in gff3
    assert "inference=ab initio prediction:Paludamentum:0.7.1" in gff3
    # the 16-aa gene is kept with hint support
    assert "locus_tag=PALUD_00001" in gff3 and "locus_tag=PALUD_00002" in gff3
    report = (ena / "paludamentum.ena.report.txt").read_text()
    assert "short_cds_kept_with_hint_support\t1" in report
    ids = (ena / "paludamentum.ena.ids.tsv").read_text().splitlines()
    assert ids[0] == "ena_seqid\tgene_id\ttranscript_id\tlocus_tag" and len(ids) == 3


def test_ena_gff3_without_optional_inputs(tmp_path: Path) -> None:
    """No gene_support.tsv (mode abinitio): the 16-aa gene is left out; no
    software_versions.tsv: no version in /inference."""
    files = inputs(tmp_path)
    del files["support"], files["versions"]
    ena = run_ena(tmp_path, files)
    gff3 = (ena / "paludamentum.ena.gff3").read_text()
    assert "##species" not in gff3
    assert "inference=ab initio prediction:Paludamentum;" in gff3
    assert "locus_tag=PALUD_000010" in gff3 and "PALUD_000020" not in gff3
    assert "dropped_short_cds_without_hint_support\t1" in (ena / "paludamentum.ena.report.txt").read_text()
