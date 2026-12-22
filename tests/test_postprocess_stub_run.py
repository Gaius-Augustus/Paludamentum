"""Stub runs of the post-processing (subworkflows/postprocess.nf): which
processes run and which files are published for each switch.

Needs a ``nextflow`` executable (or NEXTFLOW_BIN), like tests/test_stub_run.py.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from test_stub_run import (DATA, EVIDENCE, GENEFINDER, BOTH_FINDERS, NEXTFLOW, assert_ok, citations_text,
                           final_files, run_pipeline)

pytestmark = [
    pytest.mark.nextflow,
    pytest.mark.skipif(NEXTFLOW is None, reason="nextflow executable not found"),
]

# evidence modes and mode proteins run both gene finders; the published stem is paludamentum in every mode
COMBINED_RNASEQ = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"], **EVIDENCE["rnaseq"]}
COMBINED_PROTEINS = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"], **EVIDENCE["proteins"]}


def busco_cache(tmp_path: Path, lineage: str = "eukaryota_odb12", ready: bool = True) -> str:
    """A lineage cache as DOWNLOAD_BUSCO_LINEAGE leaves it (or an empty one)."""
    cache = tmp_path / "busco"
    lineages = cache / "lineages"
    (lineages / lineage).mkdir(parents=True)
    if ready:
        odb = lineage.split("_")[1]
        (lineages / lineage / "dataset.cfg").write_text("name=x\n")
        for marker in (f"{lineage}.done", f"eukaryota_{odb}.done", "placement_files.done", "file_versions.tsv.done"):
            (lineages / marker).write_text("")
    return str(cache)


def test_postprocess_abinitio_publishes_proteins(tmp_path: Path) -> None:
    """The ab initio mode gets the same final files as the evidence modes, under the same names."""
    proc, published = run_pipeline(tmp_path, GENEFINDER["tiberius"])
    assert_ok(proc)
    assert {"paludamentum.gff3", "paludamentum_proteins.fa", "paludamentum.gtf",
            "paludamentum_cds.fa", "intermediate/tiberius_ab_initio.gff3"} <= published
    # no hints, no transcripts: neither gene support nor UTRs
    assert "GENE_SUPPORT" not in proc.stdout and "ADD_UTRS" not in proc.stdout
    # without fantasia.run there is no GPU probe
    assert "FANTASIA_GPU_CHECK" not in proc.stdout
    assert "Completeness assessment off (no qc.busco_lineage)" in proc.stdout


@pytest.mark.parametrize("mode", ["proteins", "rnaseq"])
def test_utrs_only_with_transcripts(mode: str, tmp_path: Path) -> None:
    params = COMBINED_RNASEQ if mode == "rnaseq" else COMBINED_PROTEINS
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert ("ADD_UTRS" in proc.stdout) == (mode == "rnaseq")
    assert ("qc/utr_report.tsv" in published) == (mode == "rnaseq")


def test_utrs_can_be_switched_off(tmp_path: Path) -> None:
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "postprocess": {"utr": False}})
    assert_ok(proc)
    assert "ADD_UTRS" not in proc.stdout
    assert final_files("paludamentum") <= published
    assert "qc/utr_report.tsv" not in published


@pytest.mark.parametrize("ready", [True, False], ids=["cached", "download"])
def test_completeness_with_a_lineage(ready: bool, tmp_path: Path) -> None:
    qc = {"busco_lineage": "eukaryota", "busco_download_path": busco_cache(tmp_path, ready=ready)}
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "qc": qc})
    assert_ok(proc)
    assert ("DOWNLOAD_BUSCO_LINEAGE" in proc.stdout) != ready
    assert {
        "qc/compleasm_genome/summary.txt", "qc/compleasm_proteins/summary.txt",
        "qc/busco_genome_short_summary.txt", "qc/busco_proteins_short_summary.txt", "qc/completeness.tsv",
        "qc/paludamentum_longest_isoform.gff3", "qc/paludamentum_longest_isoform_proteins.fa",
    } <= published
    text = citations_text(tmp_path)
    assert "**BUSCO**" in text and "**compleasm**" in text


def test_completeness_compleasm_only(tmp_path: Path) -> None:
    qc = {"busco_lineage": "eukaryota_odb12", "busco": False, "busco_download_path": busco_cache(tmp_path)}
    proc, published = run_pipeline(tmp_path, {**GENEFINDER["tiberius"], "qc": qc})
    assert_ok(proc)
    assert "BUSCO_GENOME" not in proc.stdout and "COMPLEASM_GENOME" in proc.stdout
    assert {"qc/completeness.tsv", "qc/compleasm_genome/summary.txt"} <= published
    assert "qc/busco_genome_short_summary.txt" not in published
    assert "**BUSCO**" not in citations_text(tmp_path)


def rfam_dir(tmp_path: Path) -> str:
    rfam = tmp_path / "rfam"
    rfam.mkdir()
    (rfam / "Rfam.cm").write_text("")
    (rfam / "Rfam.clanin").write_text("")
    return str(rfam)


NCRNA_FILES = {"ncrna/rRNA.gff3", "ncrna/tRNAs.gff3", "ncrna/tRNAs.txt", "ncrna/infernal.tblout",
               "ncrna/ncRNAs_infernal.gff3"}


@pytest.mark.parametrize("mode", ["abinitio", "rnaseq"])
def test_ncrna(mode: str, tmp_path: Path) -> None:
    base = COMBINED_RNASEQ if mode == "rnaseq" else GENEFINDER["tiberius"]
    params = {**base, **EVIDENCE[mode], "ncrna": {"run": True, "rfam_dir": rfam_dir(tmp_path)}}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    stem = "paludamentum"
    assert NCRNA_FILES | {f"{stem}_with_ncRNA.gff3"} <= published
    assert "DOWNLOAD_RFAM" not in proc.stdout
    # one cmscan task per genome chunk (the stub of SPLIT_GENOME makes two),
    # on the chunks of the gene finder. Ab initio (Tiberius): split once. Rnaseq
    # runs both finders; the genome may be split more than once (Vipsania splits
    # when ncrna.run is on), so only require a split.
    assert proc.stdout.count("CMSCAN") >= 2
    if mode == "abinitio":
        assert proc.stdout.count("SPLIT_GENOME") == 1, proc.stdout
    else:
        assert proc.stdout.count("SPLIT_GENOME") >= 1, proc.stdout
    lnc = {"ncrna/lncRNAs.gff3", "ncrna/feelnc_classifier.txt"}
    assert (lnc <= published) == (mode == "rnaseq")
    text = citations_text(tmp_path)
    for tool in ("tRNAscan-SE", "Infernal", "Rfam", "barrnap"):
        assert f"**{tool}" in text, text
    assert ("**FEELnc**" in text) == (mode == "rnaseq")


def test_ncrna_with_an_existing_result_splits_the_genome(tmp_path: Path) -> None:
    """A reused prediction reads no chunks; the genome is split for cmscan alone."""
    result = tmp_path / "previous.gff3"
    result.write_text("##gff-version 3\n")
    params = {"tiberius": {"run": True, "result": str(result)}, "ncrna": {"run": True, "rfam_dir": rfam_dir(tmp_path)}}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert "RUN_TIBERIUS" not in proc.stdout
    assert proc.stdout.count("SPLIT_GENOME") == 1, proc.stdout
    assert proc.stdout.count("CMSCAN") >= 2
    assert NCRNA_FILES | {"paludamentum_with_ncRNA.gff3"} <= published


def test_ncrna_rfam_dir_without_rfam_files(tmp_path: Path) -> None:
    (tmp_path / "empty").mkdir()
    params = {**GENEFINDER["tiberius"], "ncrna": {"run": True, "rfam_dir": str(tmp_path / "empty")}}
    proc, _ = run_pipeline(tmp_path, params)
    assert proc.returncode != 0
    assert "no Rfam.cm and Rfam.clanin" in proc.stdout + proc.stderr


def fantasia_dirs(tmp_path: Path) -> dict:
    for name in ("hf", "lookup"):
        (tmp_path / name).mkdir()
    return {"run": True, "hf_cache_dir": str(tmp_path / "hf"), "lookup_dir": str(tmp_path / "lookup")}


@pytest.mark.parametrize("ncrna", [False, True], ids=["coding", "with-ncrna"])
def test_fantasia(ncrna: bool, tmp_path: Path) -> None:
    params = {**COMBINED_RNASEQ, "fantasia": fantasia_dirs(tmp_path)}
    if ncrna:
        params["ncrna"] = {"run": True, "rfam_dir": rfam_dir(tmp_path)}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert {"paludamentum_go.gff3", "qc/fantasia/results.csv", "qc/fantasia/fantasia_summary.txt",
            "qc/fantasia/fantasia_go_terms.tsv", "qc/fantasia/fantasia_go_categories.png",
            "qc/fantasia/model_provenance.yaml", "qc/fantasia/run_metadata.yaml"} <= published
    assert ("paludamentum_with_ncRNA_go.gff3" in published) == ncrna
    # the GPU probe that fails a run without a usable GPU at the start
    assert "FANTASIA_GPU_CHECK" in proc.stdout
    assert "**FANTASIA" in citations_text(tmp_path)


def test_fantasia_on_cpu_needs_no_gpu_probe(tmp_path: Path) -> None:
    """fantasia.device = cpu: the embeddings on the CPU, no FANTASIA_GPU_CHECK."""
    params = {**COMBINED_RNASEQ, "fantasia": {**fantasia_dirs(tmp_path), "device": "cpu"}}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert {"paludamentum_go.gff3", "qc/fantasia/results.csv"} <= published
    assert "FANTASIA_GPU_CHECK" not in proc.stdout


@pytest.mark.parametrize("device,per_task,tasks", [("cpu", 1, 2), ("cpu", 0, 1), ("cuda", None, 1)],
                         ids=["cpu-chunks", "cpu-one-task", "cuda-default"])
def test_fantasia_proteins_per_task(device: str, per_task, tasks: int, tmp_path: Path) -> None:
    """One FANTASIA_ANNOTATE task per chunk of fantasia.proteins_per_task proteins
    (the stub annotation has two), joined by FANTASIA_MERGE; with cuda all in one task."""
    fantasia = {**fantasia_dirs(tmp_path), "device": device}
    if per_task is not None:
        fantasia["proteins_per_task"] = per_task
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "fantasia": fantasia})
    assert_ok(proc)
    assert proc.stdout.count("FANTASIA_ANNOTATE (chunk") == tasks
    assert "FANTASIA_MERGE" in proc.stdout
    assert {"paludamentum_go.gff3", "qc/fantasia/results.csv", "qc/fantasia/model_provenance.yaml",
            "qc/fantasia/run_metadata.yaml"} <= published


def test_fantasia_proteins_per_task_is_a_whole_number(tmp_path: Path) -> None:
    fantasia = {**fantasia_dirs(tmp_path), "device": "cpu", "proteins_per_task": -5}
    proc, _ = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "fantasia": fantasia})
    assert proc.returncode != 0
    assert "fantasia.proteins_per_task: a whole number >= 0, not '-5'" in proc.stdout + proc.stderr


def test_fantasia_device_is_cuda_or_cpu(tmp_path: Path) -> None:
    params = {**COMBINED_RNASEQ, "fantasia": {**fantasia_dirs(tmp_path), "device": "gpu"}}
    proc, _ = run_pipeline(tmp_path, params)
    assert proc.returncode != 0
    assert "fantasia.device: cuda or cpu, not 'gpu'" in proc.stdout + proc.stderr


def test_fantasia_needs_its_directories(tmp_path: Path) -> None:
    proc, _ = run_pipeline(tmp_path, {**GENEFINDER["tiberius"], "fantasia": {"run": True}})
    assert proc.returncode != 0
    assert "fantasia.run = true needs fantasia.hf_cache_dir" in proc.stdout + proc.stderr


@pytest.mark.parametrize("ready", [True, False], ids=["cached", "download"])
def test_omark_and_gffcompare(ready: bool, tmp_path: Path) -> None:
    """The NCBI taxonomy (ete3's taxa.sqlite) is built once on the submitting host."""
    db = tmp_path / "LUCA.h5"
    db.write_text("")
    reference = tmp_path / "reference.gff3"
    reference.write_text("##gff-version 3\n")
    taxa = tmp_path / "ncbi_taxonomy"
    taxa.mkdir()
    if ready:
        (taxa / "taxa.sqlite").write_text("")
    qc = {"omark": True, "omamer_db": str(db), "reference_annotation": str(reference), "ete_taxa_path": str(taxa)}
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "qc": qc})
    assert_ok(proc)
    assert ("DOWNLOAD_NCBI_TAXONOMY" in proc.stdout) != ready
    assert {"qc/omark_summary.txt", "qc/gffcompare.stats"} <= published
    text = citations_text(tmp_path)
    assert "**OMArk**" in text and "GffCompare" in text


def test_omark_needs_the_database(tmp_path: Path) -> None:
    proc, _ = run_pipeline(tmp_path, {**GENEFINDER["tiberius"], "qc": {"omark": True}})
    assert proc.returncode != 0
    assert "qc.omark = true needs the OMAmer database" in proc.stdout + proc.stderr


def test_report_and_statistics_can_be_switched_off(tmp_path: Path) -> None:
    qc = {"report": False, "statistics": False, "gene_support": False}
    proc, published = run_pipeline(tmp_path, {**COMBINED_RNASEQ, "qc": qc})
    assert_ok(proc)
    assert "report.html" not in published
    assert not [f for f in published if f.endswith(".png")]
    assert "qc/gene_support.tsv" not in published
    assert {"paludamentum.gff3", "paludamentum.gtf"} <= published


# ---------------------------------------------------------------- ENA GFF3

ENA_FILES = {"ena/paludamentum.ena.gff3", "ena/paludamentum.ena.ids.tsv", "ena/paludamentum.ena.report.txt"}


def ena_staged(tmp_path: Path) -> set[str]:
    """The inputs staged in the task directory of ENA_GFF3 (in a stub run the
    .command.sh holds the stub, so the inputs show what the task was given)."""
    tasks = [p.parent for p in (tmp_path / "work").rglob(".command.sh")
             if "paludamentum.ena.report.txt" in p.read_text()]
    assert len(tasks) == 1, tasks
    task = tasks[0]
    return {str(p.relative_to(task)) for p in task.rglob("*")
            if p.is_symlink() and not p.name.startswith(".")}


@pytest.mark.parametrize("ncrna", [False, True], ids=["coding", "with-ncrna"])
def test_ena_gff3(ncrna: bool, tmp_path: Path) -> None:
    """ena.locus_tag_prefix: ena/paludamentum.ena.gff3 from the annotation with
    ncRNA genes when there is one, with hint support, the software versions and
    the assembly report (tests/test_ena_module.py runs the process itself)."""
    report = tmp_path / "GCA_000000001.1_assembly_report.txt"
    report.write_text("# GenBank assembly accession: GCA_000000001.1\n")
    params = {**COMBINED_RNASEQ, "ena": {"locus_tag_prefix": "PALUD", "taxid": 4932,
                                         "assembly_report": str(report)}}
    if ncrna:
        params["ncrna"] = {"run": True, "rfam_dir": rfam_dir(tmp_path)}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert ENA_FILES <= published
    staged = ena_staged(tmp_path)
    gff3 = "paludamentum_with_ncRNA.gff3" if ncrna else "paludamentum.gff3"
    assert {gff3, "support/gene_support.tsv", "versions/software_versions.tsv",
            f"assembly_report/{report.name}"} <= staged
    assert not any(s.startswith("seqid_map/") for s in staged)


def test_ena_gff3_without_gene_support_in_mode_abinitio(tmp_path: Path) -> None:
    proc, published = run_pipeline(tmp_path, {**GENEFINDER["tiberius"], "ena": {"locus_tag_prefix": "PALUD"}})
    assert_ok(proc)
    assert ENA_FILES <= published
    assert not any(s.startswith("support/") for s in ena_staged(tmp_path))


def test_no_ena_gff3_without_prefix(tmp_path: Path) -> None:
    proc, published = run_pipeline(tmp_path, {**GENEFINDER["tiberius"], "ena": {"taxid": 4932}})
    assert_ok(proc)
    assert not any(f.startswith("ena/") for f in published)
    assert "no ENA GFF3 is written" in proc.stdout + proc.stderr


@pytest.mark.parametrize("ena,message", [
    ({"locus_tag_prefix": "palud"}, "ena.locus_tag_prefix 'palud' is invalid"),
    ({"locus_tag_prefix": "PALUD", "taxid": "yeast"}, "ena.taxid must be an NCBI taxonomy ID"),
    ({"locus_tag_prefix": "PALUD", "seqid_map": "/no/such/map.tsv"}, "ena.seqid_map: no such file"),
    ({"locus_tag_prefix": "PALUD", "locus_tag_step": 0}, "ena.locus_tag_step: a whole number >= 1, not '0'"),
], ids=["prefix", "taxid", "seqid-map", "step"])
def test_ena_parameters_are_checked(ena: dict, message: str, tmp_path: Path) -> None:
    proc, _ = run_pipeline(tmp_path, {**GENEFINDER["tiberius"], "ena": ena})
    assert proc.returncode != 0
    assert message in proc.stdout + proc.stderr


def renamed_genome(tmp_path: Path, names: tuple[str, str], gz: bool = False) -> str:
    """tests/data/tiny.fa with its two sequences renamed."""
    text = (DATA / "tiny.fa").read_text().replace(">seq1", f">{names[0]} chromosome 1")
    text = text.replace(">seq2", f">{names[1]}")
    if gz:
        import gzip
        path = tmp_path / "genome.fa.gz"
        path.write_bytes(gzip.compress(text.encode()))
    else:
        path = tmp_path / "genome.fa"
        path.write_text(text)
    return str(path)


@pytest.mark.parametrize("names,gz,message", [
    (("NC_011669.1_10", "NC_011669.1_20"), False,
     "2 sequence name(s) of the genome cannot be read by ENA"),
    (("NC_011669.1_10", "CP001141.1"), True, "e.g. 'NC_011669.1_10'"),
    (("NC_011669.1", "CP001141.1"), False,
     "1 sequence name(s) of the genome are RefSeq accessions, which ENA does not know, e.g. 'NC_011669.1'"),
], ids=["unreadable", "unreadable-gz", "refseq"])
def test_ena_sequence_names_are_checked_before_the_run(names, gz, message, tmp_path: Path) -> None:
    """Without ena.seqid_map and ena.assembly_report the genome's sequence names
    are the ENA names: names ENA cannot read and RefSeq accessions stop the run
    before the first task, not at ENA_GFF3 after the annotation."""
    params = {**GENEFINDER["tiberius"], "genome": renamed_genome(tmp_path, names, gz),
              "ena": {"locus_tag_prefix": "PALUD"}}
    proc, _ = run_pipeline(tmp_path, params)
    assert proc.returncode != 0
    out = proc.stdout + proc.stderr
    assert message in out and "paludamentum ena" in out
    trace = tmp_path / "trace.txt"
    assert not trace.exists() or len(trace.read_text().splitlines()) <= 1


@pytest.mark.parametrize("key", ["seqid_map", "assembly_report", None])
def test_ena_sequence_names_with_map_report_or_without_prefix(key, tmp_path: Path) -> None:
    """With a seqid map or an assembly report the converter translates the
    names (and checks the sequences with genes); without a prefix nothing is
    checked."""
    ena = {"locus_tag_prefix": "PALUD"} if key else {}
    if key:
        path = tmp_path / f"{key}.txt"
        path.write_text("NC_011669.1_10\tCP001141.1\n")
        ena[key] = str(path)
    params = {**GENEFINDER["tiberius"], "genome": renamed_genome(tmp_path, ("NC_011669.1_10", "NC_011669.1_20")),
              "ena": ena}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert (ENA_FILES <= published) == bool(key)
