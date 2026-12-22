"""Static checks of the Nextflow modules (no Nextflow needed)."""
from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
MODULES = sorted((ROOT / "modules").glob("*.nf"))


def script_lines():
    for path in MODULES:
        for number, line in enumerate(path.read_text().splitlines(), 1):
            if not line.strip().startswith("//"):
                yield path.name, number, line


def test_tools_use_the_reserved_cpus():
    """Thread options must follow task.cpus, not params.threads: otherwise a task
    reserves N CPUs on the cluster and runs a different number of threads."""
    thread_option = re.compile(r"(--threads|-t|-p|-@)\s+\$\{params\.threads\}")
    offenders = [f"{name}:{n}" for name, n, line in script_lines() if thread_option.search(line)]
    assert not offenders, offenders


def test_every_diamond_call_sets_threads():
    """Without --threads DIAMOND uses every core of the node."""
    missing = []
    for path in MODULES:
        text = path.read_text()
        for match in re.finditer(r"diamond\}?\s+(makedb|blastp)", text):
            # the command may continue over several lines ending in a backslash
            end = match.end()
            while True:
                nl = text.find("\n", end)
                if nl == -1 or not text[end:nl].rstrip().endswith("\\"):
                    break
                end = nl + 1
            command = text[match.start(): nl if nl != -1 else len(text)]
            if "--threads ${task.cpus}" not in command:
                missing.append(f"{path.name}: {command.splitlines()[0].strip()}")
    assert not missing, missing


def test_base_config_reserves_params_threads_by_default():
    text = (ROOT / "conf" / "base.config").read_text()
    assert re.search(r"^\s*cpus\s*=\s*\{\s*params\.threads", text, re.MULTILINE)


POSTPROCESS_MODULES = ("finalize.nf", "qc.nf", "completeness.nf", "ncrna.nf", "fantasia.nf", "ena.nf")


def base_config_cpus_by_name():
    """Process names of the withName selectors of base.config that set cpus."""
    text = (ROOT / "conf" / "base.config").read_text()
    names = set()
    for match in re.finditer(r"withName:\s*'([^']+)'\s*\{([^}]*)\}", text):
        if re.search(r"^\s*cpus\s*=", match.group(2), re.MULTILINE):
            names.update(match.group(1).split("|"))
    return names


def test_postprocess_tasks_do_not_reserve_the_default_cpus():
    """A post-processing task whose tools do not run with task.cpus threads
    sets its cpus in base.config; otherwise it reserves the 48 of the default
    (a single-threaded report on 48 CPUs, FANTASIA with 48 CPUs on a GPU node)."""
    with_cpus = base_config_cpus_by_name()
    missing = []
    for name in POSTPROCESS_MODULES:
        text = (ROOT / "modules" / name).read_text()
        for match in re.finditer(r"^process\s+(\w+)\s*\{(.*?)^\}", text, re.MULTILINE | re.DOTALL):
            process, body = match.groups()
            if "label 'download'" in body or "${task.cpus}" in body:
                continue
            if process not in with_cpus:
                missing.append(f"{name}: {process}")
    assert not missing, missing


def base_config_tool_defaults():
    """{params.tools key: default executable name} from the tools block of base.config."""
    text = (ROOT / "conf" / "base.config").read_text()
    block = re.search(r"^  tools \{(.*?)^  \}", text, re.MULTILINE | re.DOTALL)
    assert block, "conf/base.config has no tools block"
    return dict(re.findall(r"^\s*(\w+)\s*=\s*\"([^\"]+)\"", block.group(1), re.MULTILINE))


def test_every_configured_tool_is_called_through_its_override():
    """A tool with a params.tools key must be called as ${params.tools.<key>}:
    a bare name in a script block silently ignores the override (which
    --check_tools does check and docs/parameters.md does document)."""
    defaults = base_config_tool_defaults()
    assert "gffread" in defaults and "omark" in defaults, sorted(defaults)
    # the executable at command position: start of line, or after a pipe, a
    # command separator, a $( or the ) of a case branch
    patterns = {
        key: re.compile(r"(?:^|[|;&)]|\$\()\s*" + re.escape(name) + r"(?=\s)")
        for key, name in defaults.items()
    }
    offenders = []
    for name, number, line in script_lines():
        for key, pattern in patterns.items():
            if pattern.search(line):
                offenders.append(f"{name}:{number}: {defaults[key]} (params.tools.{key})")
    assert not offenders, offenders


def test_cmscan_annotates_overlaps_within_clans():
    """bin/infernal_to_gff3.py reads the olp field (--fmt 2) and keeps the best
    hit of an overlapping set. --oclan restricts the overlap annotation to the
    families of one Rfam clan and needs --clanin and --fmt 2 (cmscan(1))."""
    text = (ROOT / "modules" / "ncrna.nf").read_text()
    call = re.search(r"\$\{params\.tools\.cmscan\}(.*?)> /dev/null", text, re.S)
    assert call, "no cmscan call in modules/ncrna.nf"
    for option in ("--clanin", "--oclan", "--fmt 2"):
        assert option in call.group(1), option


def test_feelnc_container_has_the_task_directory_as_tmp():
    """FEELnc writes its feature databases to a fixed /tmp, too small (64 MB)
    in a contained Singularity container; the label feelnc binds the task
    directory there and runs without scratch (the task directory would then
    lie under /tmp itself)."""
    text = (ROOT / "conf" / "base.config").read_text()
    block = text[text.index("withLabel: feelnc {"):]
    block = block[:block.index("}")]
    assert """containerOptions = '-B "$NXF_TASK_WORKDIR":/tmp'""" in block
    assert "scratch          = false" in block


def test_fantasia_device_reaches_the_pipeline_and_the_probe():
    """FANTASIA_ANNOTATE passes fantasia.device to fantasia_pipeline.py and runs
    the GPU probe only with cuda."""
    text = (ROOT / "modules" / "fantasia.nf").read_text()
    annotate = text[text.index("process FANTASIA_ANNOTATE"):]
    assert "--device ${device}" in annotate
    assert "--device cuda" not in annotate
    assert "device == 'cuda' ? 'fantasia_gpu_check.sh'" in annotate


def test_fantasia_runs_the_published_image_with_its_own_embedder():
    """FANTASIA-Lite >= 1.1 from the project's GHCR image, pinned to a commit
    tag; nothing of bin/ is bound over the image, the label gpu gives --nv; the
    task reads the ProtT5 revision from the image and runs offline."""
    text = (ROOT / "conf" / "base.config").read_text()
    block = text[text.index("withLabel: fantasia {"):]
    block = block[:block.index("}")]
    assert re.search(r'container = "oras://ghcr\.io/cbbio/fantasia-lite:sha-[0-9a-f]{40}"', block)
    annotate = text[text.index("withName: 'FANTASIA_ANNOTATE' {"):]
    annotate = annotate[:annotate.index("}")]
    assert "containerOptions" not in annotate
    module = (ROOT / "modules" / "fantasia.nf").read_text()
    module = module[module.index("process FANTASIA_ANNOTATE"):module.index("process FANTASIA_MERGE")]
    assert "/opt/fantasia/venv/bin/python /opt/fantasia/src/fantasia_pipeline.py" in module
    assert "MODEL_REGISTRY as R; print(R['prot_t5']['revision'])" in module
    for var in ("HF_HUB_OFFLINE=1", "TRANSFORMERS_OFFLINE=1", "HF_HOME=", "unset PYTHONHOME"):
        assert var in module, var
    # the revision check runs offline already, with the image's PYTHONPATH
    # (the module generate_embeddings is in /opt/fantasia/src; unset, the
    # import fails) and a writable HF_HOME (--no-home: no ~/.cache)
    assert "unset PYTHONPATH" not in module
    check = module.index("MODEL_REGISTRY as R")
    for var in ("export PYTHONPATH=/opt/fantasia/src", "HF_HUB_OFFLINE=1", 'HF_HOME="\\$PWD/fantasia/hf_home"'):
        assert module.index(var) < check, var
    assert "opt/fantasia-lite" not in module


def test_feelnc_codpot_trains_in_the_task_directory():
    """FEELnc_codpot.pl writes its shuffled training sequences to /tmp, the
    64 MB session directory of a contained Singularity container, unless
    --keeptmp; fasta_ushuffle accepts only A, C, G, T and N, so it gets the
    genome copy with IUPAC codes as N."""
    text = (ROOT / "modules" / "ncrna.nf").read_text()
    call = re.search(r"FEELnc_codpot\.pl(.*?)\n\s*rm -rf", text, re.S)
    assert call, "no FEELnc_codpot.pl call in modules/ncrna.nf"
    for option in ("--keeptmp", "--verbosity=0", "-g genome_acgtn.fa"):
        assert option in call.group(1), option
    assert "gsub(/[^ACGTNacgtn]/, \"N\")" in text


@pytest.mark.parametrize("module,process,tool", [
    ("genefinder.nf", "RUN_TIBERIUS", "Tiberius"),
    ("vipsania.nf", "RUN_VIPSANIA", "Vipsania"),
])
def test_gene_finder_tasks_write_their_version_line(module, process, tool):
    """qc/software_versions.tsv gets its gene finder line from these tasks."""
    text = (ROOT / "modules" / module).read_text()
    body = text.split(f"process {process} {{", 1)[1].split("\n}", 1)[0]
    assert re.search(r'path "versions.tsv",\s+emit: versions', body), body
    assert rf"printf '{tool}\\t" in body, body


def test_protein_from_gff_forwards_the_internal_stop_warning():
    """check_internal_stops.py only prints a warning to stdout; without
    `debug true` the process does not show it in the log of the run."""
    text = (ROOT / "modules" / "genefinder.nf").read_text()
    body = text.split("process PROTEIN_FROM_GFF {", 1)[1].split("\n}", 1)[0]
    assert re.search(r"^\s*debug true\s*$", body, re.MULTILINE), body
    assert "check_internal_stops.py" in body, body
    assert (ROOT / "bin" / "check_internal_stops.py").is_file()


# ---- drusilla.filter_transcripts: Drusilla gets all StringTie transcripts by default ------------------------------


def test_base_config_defaults_of_the_drusilla_transcript_filter():
    text = (ROOT / "conf" / "base.config").read_text()
    assert re.search(r"^\s*filter_transcripts\s*=\s*false\s*$", text, re.M)
    # drop_unstranded is an option of the filter and stays off
    assert re.search(r"^\s*drop_unstranded\s*=\s*false\s*$", text, re.M)


def test_parameters_template_lists_filter_transcripts_with_its_default():
    text = (ROOT / "conf" / "parameters.yaml").read_text()
    assert re.search(r"^#\s+filter_transcripts: false\b", text, re.M)
    # and it is a key of the commented drusilla block, like drop_unstranded
    assert re.search(r"^#\s+drop_unstranded: false\b", text, re.M)


def test_filter_stringtie_is_called_only_with_the_filter_switch():
    """FILTER_STRINGTIE has one call site, guarded by drusilla.filter_transcripts; without it DRUSILLA_ANNOTATE
    reads the merged StringTie assembly."""
    text = (ROOT / "subworkflows" / "hc_combined.nf").read_text()
    code = "\n".join(line for line in text.splitlines() if not line.strip().startswith("//"))
    assert len(re.findall(r"FILTER_STRINGTIE\(", code)) == 1, code
    assert re.search(r"def filterTx\s*=\s*truthy\(d\.filter_transcripts\)", code)
    assert re.search(r"def dru_in\s*=\s*filterTx\s*\?\s*FILTER_STRINGTIE\(merged_asm\.gtf\)\.gtf\s*:\s*merged_asm\.gtf", code)
    assert re.search(r"DRUSILLA_ANNOTATE\(dru_in,", code)


def test_parameter_docs_list_filter_transcripts_with_its_default():
    text = (ROOT / "docs" / "parameters.md").read_text()
    assert re.search(r"^\| `drusilla\.filter_transcripts` \| `false` \|", text, re.M)


def test_locus_threshold_introns_gets_the_rule_and_the_drop():
    """The stub runs do not render the script of LOCUS_THRESHOLD_INTRONS: check that the value inputs reach
    locus_threshold_introns.py, that the subworkflow passes the settings, and the defaults of base.config."""
    module = (ROOT / "modules" / "combine.nf").read_text()
    block = module[module.index("process LOCUS_THRESHOLD_INTRONS"):module.index("process LOCUS_THRESHOLD_BUSCO")]
    assert re.search(r"val\s+rule\b", block) and re.search(r"val\s+max_drop\b", block)
    assert "--rule ${rule} --max-precision-drop ${max_drop}" in block
    flow = (ROOT / "subworkflows" / "hc_combined.nf").read_text()
    call = flow[flow.index("LOCUS_THRESHOLD_INTRONS("):]
    call = call[:call.index("LOCUS_THRESHOLD_BUSCO(")]
    assert "(c.t_locus_rule ?: 'precision')" in call
    assert "c.t_locus_precision_drop != null ? c.t_locus_precision_drop : 0.5" in call
    base = (ROOT / "conf" / "base.config").read_text()
    assert re.search(r"^\s*t_locus_auto\s*=\s*true\s*$", base, re.M)
    assert re.search(r"^\s*t_locus_auto_mixed\s*=\s*false\s*$", base, re.M)   # mixed mode: off by default
    hc = (ROOT / "subworkflows" / "hc_combined.nf").read_text()
    assert "def auto = tLocusAuto(params_map, mixed as boolean)" in hc
    assert re.search(r"^\s*t_locus_rule\s*=\s*'precision'\s*$", base, re.M)
    assert re.search(r"^\s*t_locus_precision_drop\s*=\s*0\.5\s*$", base, re.M)


def test_rescues_apply_without_tiberius_and_are_listed_in_the_helpers():
    """rescueOpts builds all three rescues; the subworkflow and main.nf no longer limit them to runs with
    Tiberius."""
    functions = (ROOT / "lib_nf" / "functions.nf").read_text()
    body = functions[functions.index("def rescueOpts"):]
    for option in ("--rescue-protein-cov", "--rescue-diamond-cov", "--rescue-rna-introns"):
        assert option in body.split("\n}\n")[0], option
    flow = (ROOT / "subworkflows" / "hc_combined.nf").read_text()
    assert "rescueOpts(params_map, clfParam && transcripts)" in flow
    assert "clfParam && transcripts && tiberius)" not in flow.split("def rescue_opts")[1].split("\n")[0]
    main = (ROOT / "main.nf").read_text()
    assert not re.search(r"rescueOpts\(params, clfModel != null && transcriptMode && runTiberius\)", main)
