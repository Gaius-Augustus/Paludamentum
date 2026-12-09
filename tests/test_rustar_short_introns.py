"""rustar instead of HISAT2 (rnaseq_aligner), very short introns (min_intron_len) as in BRAKER4, and the
longest intron (max_intron_len: the run parameter, else the clade's value in conf/hc_genes.yaml, else 500000).

- launcher: the command line options, the checks before Nextflow starts, the longest intron and the rustar
  warning;
- stub runs: which processes run, the refusals of main.nf, methods text and citations;
- real runs of RUSTAR_INDEX, RUSTAR_MAP, RUN_PYVARUS, HISAT2_MAP_PAIRED, MINIMAP2_MAP and BAM2HINTS with
  stand-in tools that record their arguments (no rustar, HISAT2, minimap2, pyVARUS or AUGUSTUS needed, only
  ``nextflow``).
"""
from __future__ import annotations

import math
import os
import re
import subprocess
from pathlib import Path

import pytest

from paludamentum import cli, launcher
from test_bam_stub_run import write_bam
from test_stub_run import (BOTH_FINDERS, DATA, EVIDENCE, NEXTFLOW, PROTEINS, ROOT, SHORT_READS, assert_ok,
                           citations_text, run_pipeline)

needs_nextflow = pytest.mark.skipif(NEXTFLOW is None, reason="nextflow executable not found")
GENOME = str(DATA / "tiny.fa")
VARUS_RUN = {"varus": {"run": True, "species": "Schizosaccharomyces pombe"}}
RUSTAR = {"rnaseq_aligner": "rustar"}


def cli_args(*argv: str):
    return cli.build_parser().parse_args(list(argv))


# ---------------------------------------------------------------- launcher

def test_command_line_options_reach_the_params(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    base = ["--genome", GENOME, "--model_cfg", str(DATA / "tiny.fa"), "--model", "Fungi",
            "--proteins", str(DATA / "tiny_proteins.faa"), "--rnaseq_bam", write_bam(tmp_path / "r.bam", "coordinate")]
    _finder, params = launcher.merge_run_params(cli_args(*base, "--rnaseq_aligner", "rustar",
                                                         "--min_intron_len", "15", "--max_intron_len", "20000"))
    assert params["rnaseq_aligner"] == "rustar" and params["min_intron_len"] == 15
    assert params["max_intron_len"] == 20000
    _finder, params = launcher.merge_run_params(cli_args(*base))
    assert "rnaseq_aligner" not in params and "min_intron_len" not in params and "max_intron_len" not in params
    with pytest.raises(SystemExit):
        cli_args(*base, "--rnaseq_aligner", "star")


def test_launcher_ranges_agree_with_the_pipeline():
    text = (ROOT / "lib_nf" / "functions.nf").read_text()
    assert "return [" + ", ".join(f"'{a}'" for a in launcher.RNASEQ_ALIGNERS) + "]" in text
    assert "return [" + ", ".join(str(n) for n in launcher.MIN_INTRON_RANGE) + "]" in text
    assert re.search(r"def hisat2MinIntron\(\) \{\s*return %d\s*\}" % launcher.HISAT2_MIN_INTRON, text)
    assert re.search(r"def maxIntronMin\(\) \{\s*return %d\s*\}" % launcher.MAX_INTRON_MIN, text)
    assert re.search(r"def maxIntronDefault\(\) \{\s*return %d\s*\}" % launcher.MAX_INTRON_DEFAULT, text)


BASE = {"genome": GENOME, "proteins": [str(DATA / "tiny_proteins.faa")],
        "tiberius": {"model_cfg": "x.yaml"}, "vipsania": {"model": "Fungi"}}


@pytest.mark.parametrize("extra", [
    {"rnaseq_paired": "r_{1,2}.fq", "min_intron_len": 15, **RUSTAR},     # rustar aligns 15 bp introns
    {"rnaseq_paired": "r_{1,2}.fq", "min_intron_len": 20},               # HISAT2 from 20 bp
    {"rnaseq_single": ["r.fq"], "min_intron_len": "38"},
    {"rnaseq_bam": ["r.bam"], "min_intron_len": 15},                     # a BAM brings its introns
    {**VARUS_RUN, "min_intron_len": 15, **RUSTAR},
    {"rnaseq_sra_paired": ["SRR1"], **RUSTAR},
    {"rnaseq_bam": ["r.bam"], "min_intron_len": None, "rnaseq_aligner": None},
    {"rnaseq_paired": "r_{1,2}.fq", "max_intron_len": 20000, **RUSTAR},
    {"rnaseq_bam": ["r.bam"], "max_intron_len": "20"},
    {"rnaseq_bam": ["r.bam"], "min_intron_len": 30, "max_intron_len": 31},
    {"rnaseq_bam": ["r.bam"], "max_intron_len": None},
])
def test_supported_settings(extra):
    assert launcher.check_mode({**BASE, **extra}) == "rnaseq"


@pytest.mark.parametrize("extra,message", [
    ({"rnaseq_paired": "r_{1,2}.fq", "min_intron_len": 15}, "needs rnaseq_aligner rustar"),
    ({"rnaseq_sra_single": ["SRR1"], "min_intron_len": 19}, "needs rnaseq_aligner rustar"),
    ({**VARUS_RUN, "min_intron_len": 15}, "needs rnaseq_aligner rustar"),
    ({"rnaseq_bam": ["r.bam"], "min_intron_len": 14}, "from 15 to 38"),
    ({"rnaseq_bam": ["r.bam"], "min_intron_len": 39}, "from 15 to 38"),
    ({"rnaseq_bam": ["r.bam"], "min_intron_len": "short"}, "from 15 to 38"),
    ({"rnaseq_bam": ["r.bam"], "rnaseq_aligner": "star"}, "'hisat2' \\(default\\) or 'rustar'"),
    ({"rnaseq_bam": ["r.bam"], "max_intron_len": 19}, "max_intron_len: '19' is not supported; .* at least 20\\.$"),
    ({"rnaseq_bam": ["r.bam"], "max_intron_len": "20 kb"}, "max_intron_len: '20 kb' is not supported"),
    ({"rnaseq_bam": ["r.bam"], "max_intron_len": 2.5e4}, "max_intron_len: '25000.0' is not supported"),
    ({"rnaseq_bam": ["r.bam"], "min_intron_len": 30, "max_intron_len": 30}, "greater than min_intron_len 30"),
])
def test_refused_settings(extra, message):
    with pytest.raises(SystemExit, match=message):
        launcher.check_mode({**BASE, **extra})


@pytest.mark.parametrize("params,expected", [
    ({"vipsania": {"model": "Fungi"}}, (20000, "clade Fungi")),
    ({"vipsania": {"model": "faeijtmk"}}, (20000, "clade Chlorophyta")),        # a Vipsania model id of the clade
    ({"vipsania": {"model": "Vertebrata"}}, (500000, "clade Vertebrata")),
    ({"vipsania": {"model": "Alveolata"}}, (500000, "default")),               # not in the table
    ({"vipsania": {"model": "Stramenopiles"}}, (500000, "default")),           # diatoms with Vipsania alone
    ({"translation_table": 6}, (500000, "default")),                             # no model, no clade
    ({"vipsania": {"model": "Fungi"}, "max_intron_len": 30000}, (30000, "max_intron_len")),
    ({"vipsania": {"model": "Alveolata"}, "max_intron_len": "1000"}, (1000, "max_intron_len")),
])
def test_longest_intron_of_the_run(params, expected):
    assert launcher.resolved_max_intron_len(params) == expected


def test_longest_intron_from_the_tiberius_model_and_another_table(tmp_path: Path):
    cfg = tmp_path / "diatoms.yaml"
    cfg.write_text('target_species: "Bacillariophyta"\n')
    # the Tiberius target_species wins over the Vipsania model, as in hcClade
    params = {"tiberius": {"model_cfg": str(cfg)}, "vipsania": {"model": "Stramenopiles"}}
    assert launcher.resolved_max_intron_len(params) == (20000, "clade Bacillariophyta")
    table = tmp_path / "hc.yaml"
    table.write_text("clades:\n  Alveolata:\n    max_intron_len: 5000\n  Fungi:\n    max_intron_len: 10\n")
    assert launcher.resolved_max_intron_len({"vipsania": {"model": "alveolata"}, "hc_table": str(table)}) == \
        (5000, "clade Alveolata")
    with pytest.raises(SystemExit, match="max_intron_len of clade Fungi in the HC table \\(hc_table\\): '10'"):
        launcher.resolved_max_intron_len({"vipsania": {"model": "Fungi"}, "hc_table": str(table)})


CILIATE = ["--genome", GENOME, "--translation_table", "6", "--proteins", str(DATA / "tiny_proteins.faa")]
READS = ["--rnaseq_paired", str(DATA / "reads_{1,2}.fastq")]


@pytest.mark.parametrize("argv,longest,warned", [
    ([*CILIATE, *READS, "--rnaseq_aligner", "rustar"], "500000 bp (default)", True),
    ([*CILIATE, *READS, "--rnaseq_aligner", "rustar", "--max_intron_len", "20000"], "20000 bp (max_intron_len)", False),
    ([*CILIATE, *READS], "500000 bp (default)", False),                                   # HISAT2
    ([*CILIATE, "--rnaseq_bam", "r.bam", "--rnaseq_aligner", "rustar"], "500000 bp (default)", False),  # no alignment
    (["--genome", GENOME, "--model", "Fungi", "--no_auto_model", "--proteins", str(DATA / "tiny_proteins.faa"),
      *READS, "--rnaseq_aligner", "rustar"], "20000 bp (clade Fungi in the HC table)", False),
])
def test_launcher_names_the_longest_intron_and_warns_for_rustar(argv, longest, warned, tmp_path: Path, monkeypatch,
                                                                capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "run_nextflow_pipeline", lambda *a, **kw: None)
    cli.main(argv)
    out = capsys.readouterr().out
    assert f"[INFO] Longest intron: {longest}" in out
    assert ("10 to 24 times slower at 500 kb than at 20 kb" in out) == warned, out
    if warned:
        assert "set --max_intron_len" in out


# ---------------------------------------------------------------- stub runs


@pytest.mark.nextflow
@needs_nextflow
def test_rustar_aligns_the_reads_instead_of_hisat2(tmp_path: Path) -> None:
    params = {**BOTH_FINDERS, **EVIDENCE["rnaseq"], **RUSTAR, "min_intron_len": 15,
              "rnaseq_single": [str(DATA / "reads_1.fastq")]}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    for name in ("RUSTAR_INDEX", "RUSTAR_MAP", "STRAND_FIX_BAM", "BAM2HINTS_RNA", "STRINGTIE_ASSEMBLE_RNA"):
        assert name in proc.stdout, name
    assert "HISAT2" not in proc.stdout and "CALC_ALIGNMENT_RATE" not in proc.stdout
    assert "qc/software_versions.tsv" in published
    text = citations_text(tmp_path)
    assert "**rustar-aligner**" in text and "**STAR**" in text and "**HISAT2**" not in text
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "aligned to the genome with rustar-aligner (Ferguson, 2026)" in methods
    assert "`--alignIntronMin 15`" in methods and "`--minintronlen=15`" in methods
    # the longest intron of the clade (the stub models' Vipsania model Fungi)
    assert "Longest intron: 20000 bp (clade Fungi in the HC table)" in proc.stdout
    assert ("introns from 15 bp (`--alignIntronMin 15`) and a limit of 20,000 bp for introns and for the gap between "
            "the mates of a pair (`--alignIntronMax 20000 --alignMatesGapMax 20000`)") in methods
    assert ("(introns from 15 bp instead of 32 bp, `--minintronlen=15`, and of at most 20,000 bp, "
            "`--maxintronlen=20000`)") in methods
    assert "Short-read libraries of which rustar-aligner placed less than 50 % of the reads on the genome" in methods


@pytest.mark.nextflow
@needs_nextflow
def test_hisat2_with_a_short_intron_is_refused_before_any_task(tmp_path: Path) -> None:
    proc, _ = run_pipeline(tmp_path, {**BOTH_FINDERS, **EVIDENCE["rnaseq"], "min_intron_len": 15})
    assert proc.returncode != 0
    out = proc.stdout + proc.stderr
    assert "params.min_intron_len 15 needs rnaseq_aligner = 'rustar'" in out
    assert "HISAT2_BUILD" not in proc.stdout


@pytest.mark.nextflow
@needs_nextflow
@pytest.mark.parametrize("params,message", [
    ({"rnaseq_aligner": "star"}, "params.rnaseq_aligner: 'star' is not supported"),
    ({"min_intron_len": 10}, "params.min_intron_len: '10' is not supported"),
    ({"max_intron_len": 10}, "params.max_intron_len: '10' is not supported; the longest intron in bp"),
    ({"min_intron_len": 30, "max_intron_len": 30}, "greater than min_intron_len 30"),
])
def test_wrong_values_are_refused(tmp_path: Path, params, message) -> None:
    proc, _ = run_pipeline(tmp_path, {**BOTH_FINDERS, **PROTEINS, "rnaseq_bam": [write_bam(tmp_path / "r.bam", "coordinate")],
                                      **params})
    assert proc.returncode != 0
    assert message in proc.stdout + proc.stderr


@pytest.mark.nextflow
@needs_nextflow
def test_bam_with_short_introns_keeps_hisat2_default(tmp_path: Path) -> None:
    """With BAM files only nothing is aligned: min_intron_len 15 is accepted and only changes the hints."""
    params = {**BOTH_FINDERS, **PROTEINS, "rnaseq_bam": [write_bam(tmp_path / "r.bam", "coordinate")],
              "min_intron_len": 15}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "introns from 15 bp instead of 32 bp, `--minintronlen=15`" in methods
    assert "HISAT2" not in methods and "rustar" not in methods


@pytest.mark.nextflow
@needs_nextflow
def test_rustar_without_reads_to_align_warns(tmp_path: Path) -> None:
    params = {**BOTH_FINDERS, **PROTEINS, "rnaseq_bam": [write_bam(tmp_path / "r.bam", "coordinate")], **RUSTAR}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert "rnaseq_aligner 'rustar' is not used" in proc.stdout + proc.stderr
    assert "RUSTAR" not in proc.stdout


@pytest.mark.nextflow
@needs_nextflow
def test_pyvarus_with_rustar_and_short_introns(tmp_path: Path) -> None:
    proc, _ = run_pipeline(tmp_path, {**BOTH_FINDERS, **PROTEINS, **VARUS_RUN, **RUSTAR, "min_intron_len": 15})
    assert_ok(proc)
    assert "RUN_PYVARUS" in proc.stdout and "RUSTAR_INDEX" not in proc.stdout   # pyVARUS aligns its own reads
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert ("aligns them to the genome with rustar-aligner (Ferguson, 2026), a Rust reimplementation of STAR "
            "(Dobin et al., 2013), until further batches add little coverage, with introns from 15 bp "
            "(`--min-intron-len 15`)") in methods
    text = citations_text(tmp_path)
    assert "**rustar-aligner**" in text and "**HISAT2**" not in text


@pytest.mark.nextflow
@needs_nextflow
def test_default_methods_text_names_hisat2_and_the_longest_intron(tmp_path: Path) -> None:
    proc, _ = run_pipeline(tmp_path, {**BOTH_FINDERS, **PROTEINS, **VARUS_RUN, **SHORT_READS})
    assert_ok(proc)
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert ("were aligned to the genome with HISAT2 (Kim et al., 2019) with introns of at most 20,000 bp "
            "(`--max-intronlen 20000`), and the alignments were sorted") in methods
    assert ("aligns them to the genome with HISAT2 (Kim et al., 2019) until further batches add little coverage, "
            "with introns of at most 20,000 bp (`--max-intron-len 20000`).") in methods
    assert "(introns of at most 20,000 bp, `--maxintronlen=20000`)" in methods
    assert "(`samtools flagstat`) were discarded" in methods
    assert "rustar" not in methods and "minintronlen" not in methods


@pytest.mark.nextflow
@needs_nextflow
def test_min_alignment_rate_0_discards_nothing_and_says_nothing(tmp_path: Path) -> None:
    params = {**BOTH_FINDERS, **EVIDENCE["rnaseq"], **RUSTAR, "min_alignment_rate": 0,
              "rnaseq_single": [str(DATA / "reads_1.fastq")]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "aligned to the genome with rustar-aligner" in methods
    assert "placed less than" not in methods and "alignment rate below" not in methods


@pytest.mark.nextflow
@needs_nextflow
def test_max_intron_len_of_the_run_wins_over_the_clade(tmp_path: Path) -> None:
    proc, _ = run_pipeline(tmp_path, {**BOTH_FINDERS, **EVIDENCE["rnaseq"], "max_intron_len": 30000})
    assert_ok(proc)
    assert "Longest intron: 30000 bp (max_intron_len)" in proc.stdout
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert "with introns of at most 30,000 bp (`--max-intronlen 30000`)" in methods


@pytest.mark.nextflow
@needs_nextflow
@pytest.mark.parametrize("vipsania_model,log,minimap2", [
    ("Fungi", "20000 bp (clade Fungi in the HC table)", "`-ax splice:hq -uf -G 20000` (introns of at most 20,000 bp)"),
    # not in the HC table: 500000, and minimap2 keeps its own 200 kb
    ("Alveolata", "500000 bp (default: no max_intron_len for Alveolata in the HC table)", "`-ax splice:hq -uf`, and"),
])
def test_isoseq_gets_the_longest_intron_of_the_clade(tmp_path: Path, vipsania_model, log, minimap2) -> None:
    params = {**BOTH_FINDERS, "vipsania": {"model": vipsania_model}, **EVIDENCE["isoseq"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert f"Longest intron: {log}" in proc.stdout
    methods = (tmp_path / "out" / "methods.md").read_text()
    assert f"Iso-Seq reads were aligned to the genome with minimap2 (Li, 2018) with {minimap2}" in methods


# ---------------------------------------------------------------- real processes with stand-in tools

FAKE_RUSTAR = r"""#!/usr/bin/env bash
# stand-in for rustar-aligner: records its arguments, writes the index files or
# a BAM and a Log.final.out (40 % placed for reads whose name contains 'low')
set -euo pipefail
echo "rustar-aligner $*" >> "$FAKE_ARGS_LOG"
if [[ "$*" == "--version" ]]; then printf 'rustar-aligner 0.2.0\n32fbbc1\n'; exit 0; fi
# rustar's external-memory files go to $TMPDIR: it must be in the task directory, not /tmp
if [[ "${TMPDIR:-}" != "$PWD"/* || ! -d "$TMPDIR" ]]; then echo "TMPDIR '${TMPDIR:-}' not in $PWD" >&2; exit 66; fi
mode=align; prefix=""; gdir=""
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
    case "${args[i]}" in
        --runMode) mode=${args[i+1]} ;;
        --outFileNamePrefix) prefix=${args[i+1]} ;;
        --genomeDir) gdir=${args[i+1]} ;;
    esac
done
if [[ $mode == genomeGenerate ]]; then
    for f in Genome SA SAindex chrName.txt genomeParameters.txt; do echo x > "$gdir/$f"; done
    exit 0
fi
uniq=50.50; multi=12.25; many=20.00
if [[ "$*" == *low* ]]; then uniq=20.00; multi=5.00; many=15.00; fi
printf 'BAM\1fake' > "${prefix}Aligned.sortedByCoord.out.bam"
printf '%48s |\t%s\n' "Number of input reads" 1000 "Uniquely mapped reads %" "$uniq%" \
    "% of reads mapped to multiple loci" "$multi%" "% of reads mapped to too many loci" "$many%" \
    "% of reads unmapped: too short" "17.25%" > "${prefix}Log.final.out"
"""

FAKE_SAMTOOLS = r"""#!/usr/bin/env bash
# stand-in for samtools: quickcheck passes; sort copies stdin (or the input) to -o
set -euo pipefail
echo "samtools $*" >> "$FAKE_ARGS_LOG"
case $1 in
    quickcheck) exit 0 ;;
    sort) shift; out=""; in=""
          while [[ $# -gt 0 ]]; do case $1 in -o) out=$2; shift 2 ;; -@) shift 2 ;; *) in=$1; shift ;; esac; done
          if [[ -n $in ]]; then cp "$in" "$out"; else cat > "$out"; fi ;;
    *) echo "unexpected samtools $1" >&2; exit 64 ;;
esac
"""

FAKE_HISAT2 = r"""#!/usr/bin/env bash
echo "hisat2 $*" >> "$FAKE_ARGS_LOG"
echo "@HD	VN:1.0"
"""

FAKE_VARUS = r"""#!/usr/bin/env bash
# stand-in for varus: records its arguments and writes the files RUN_PYVARUS expects
set -euo pipefail
echo "varus $*" >> "$FAKE_ARGS_LOG"
case $1 in
    runlist) printf 'SRR1\tPAIRED\n' > Runlist.tsv ;;
    index) if [[ "$*" == *"--aligner rustar"* && ( "${TMPDIR:-}" != "$PWD"/* || ! -d "$TMPDIR" ) ]]; then
               echo "TMPDIR '${TMPDIR:-}' not in $PWD" >&2; exit 66
           fi
           mkdir -p genome_index ;;
    run) touch VARUS.bam VARUS.manifest.tsv VARUS.splicedb.log.gz ;;
esac
"""

FAKE_BAM2HINTS = r"""#!/usr/bin/env bash
set -euo pipefail
echo "bam2hints $*" >> "$FAKE_ARGS_LOG"
for a in "$@"; do case $a in --out=*) : > "${a#--out=}" ;; esac; done
"""

FAKE_FILTER_INTRONS = r"""#!/usr/bin/env bash
cat "$2"
"""

FAKE_MINIMAP2 = r"""#!/usr/bin/env bash
echo "minimap2 $*" >> "$FAKE_ARGS_LOG"
echo "@HD	VN:1.0"
"""

# the memory of these processes follows the genome size, at least 16 or 32 GB: a selector overrides it
CONFIG = """process {
  executor = 'local'
  cpus     = 1
  memory   = '1 GB'
  withName: 'RUSTAR_INDEX|RUSTAR_MAP|RUN_PYVARUS' { memory = '1 GB' }
}
singularity.enabled = false
docker.enabled      = false
params.outdir = '%s'
params.varus = [run: true, species: 'Schizosaccharomyces pombe']
params.tools = [samtools: 'samtools', rustar: 'rustar-aligner', hisat2: 'hisat2', bam2hints: 'bam2hints',
                minimap2: 'minimap2']
"""


def has_option(call: str, option: str) -> bool:
    """True if a recorded tool call has the option with exactly this value."""
    return re.search(re.escape(option) + r"(\s|$)", call) is not None


def run_workflow(tmp_path: Path, includes: str, body: str, *args: str) -> tuple[str, list[str]]:
    """Run a small workflow of the pipeline's processes with the stand-in tools on PATH; returns the
    console output and the recorded tool calls."""
    fake_bin = tmp_path / "fakebin"
    fake_bin.mkdir()
    for name, script in (("rustar-aligner", FAKE_RUSTAR), ("samtools", FAKE_SAMTOOLS), ("hisat2", FAKE_HISAT2),
                         ("varus", FAKE_VARUS), ("bam2hints", FAKE_BAM2HINTS), ("minimap2", FAKE_MINIMAP2),
                         ("filterIntronsFindStrand.pl", FAKE_FILTER_INTRONS)):
        (fake_bin / name).write_text(script)
        (fake_bin / name).chmod(0o755)
    log = tmp_path / "calls.log"
    log.write_text("")
    (tmp_path / "main.nf").write_text("nextflow.enable.dsl=2\n" + includes + "\nworkflow {\n" + body + "\n}\n")
    (tmp_path / "test.config").write_text(CONFIG % (tmp_path / "results"))
    env = {**os.environ, "PATH": f"{fake_bin}{os.pathsep}{os.environ['PATH']}", "NXF_ANSI_LOG": "false",
           "FAKE_ARGS_LOG": str(log)}
    proc = subprocess.run(
        [NEXTFLOW, "run", str(tmp_path / "main.nf"), "-c", str(tmp_path / "test.config"),
         "-work-dir", str(tmp_path / "work"), *args],
        cwd=tmp_path, env=env, capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]
    return proc.stdout, log.read_text().splitlines()


RUSTAR_WORKFLOW = """
    idx = RUSTAR_INDEX(file(params.genome))
    libs = channel.of(tuple('good', [file(params.r1), file(params.r2)]), tuple('low', file(params.low)))
    mapped = RUSTAR_MAP(idx.idxdir, libs)
    mapped.bam_rate.view { b, r -> "RATE ${b.name} ${r.text.trim()}" }
    FILTER_BY_RATE(mapped.bam_rate, minAlignmentRate(params, true)).view { f -> "KEPT ${f.name}" }
    idx.versions.view { v -> "VERSIONS ${v.text.trim()}" }
"""


def rustar_run(tmp_path: Path, *args: str) -> tuple[str, list[str]]:
    low = tmp_path / "reads_low.fastq"
    low.write_text((DATA / "reads_1.fastq").read_text())
    includes = (f"include {{ RUSTAR_INDEX; RUSTAR_MAP }} from '{ROOT}/modules/rnaseq.nf'\n"
                f"include {{ FILTER_BY_RATE }} from '{ROOT}/modules/util.nf'\n"
                f"include {{ minAlignmentRate }} from '{ROOT}/lib_nf/functions.nf'")
    return run_workflow(tmp_path, includes, RUSTAR_WORKFLOW, "--genome", GENOME, "--r1", str(DATA / "reads_1.fastq"),
                        "--r2", str(DATA / "reads_2.fastq"), "--low", str(low), *args)


def expected_index_params(fasta: Path) -> tuple[int, int]:
    """--genomeSAindexNbases and --genomeChrBinNbits as BRAKER4 scripts/rustar_index_params.sh."""
    seqs = [line for line in fasta.read_text().splitlines()]
    n = sum(1 for line in seqs if line.startswith(">"))
    length = sum(len(re.sub(r"\s", "", line)) for line in seqs if not line.startswith(">"))
    sa = min(14, max(1, int(math.log(length) / math.log(2) / 2 - 1)))
    cb = min(18, int(math.log(max(length / n, 100)) / math.log(2)))
    return sa, cb


@pytest.mark.nextflow
@needs_nextflow
def test_rustar_index_and_two_pass_alignment(tmp_path: Path) -> None:
    out, calls = rustar_run(tmp_path, "--min_intron_len", "15", "--max_intron_len", "20000")
    index = [c for c in calls if "--runMode genomeGenerate" in c]
    assert len(index) == 1
    sa, cb = expected_index_params(DATA / "tiny.fa")
    assert f"--genomeSAindexNbases {sa} " in index[0] and f"--genomeChrBinNbits {cb} " in index[0]
    aligns = [c for c in calls if c.startswith("rustar-aligner") and "--readFilesIn" in c]
    assert len(aligns) == 2
    for call in aligns:
        for option in ("--twopassMode Basic", "--outSAMtype BAM SortedByCoordinate",
                       "--outSAMstrandField intronMotif", "--alignIntronMin 15", "--limitBAMsortRAM 1073741824",
                       "--alignIntronMax 20000 --alignMatesGapMax 20000"):
            assert option in call, (option, call)
    paired = next(c for c in aligns if "reads_1.fastq" in c)
    assert "--readFilesIn reads_1.fastq reads_2.fastq " in paired
    # the rate: reads mapped uniquely, to multiple and to too many loci (Log.final.out); below the
    # rustar default of 50 the 'low' library is dropped
    assert "RATE good.bam 82.75" in out and "RATE low.bam 40.00" in out
    assert "KEPT good.bam" in out and "KEPT low.bam" not in out
    assert "Removing low (alignment 40.00% < default min_alignment_rate 50.0)" in out
    assert "VERSIONS rustar-aligner\t0.2.0 (32fbbc1)\tnone" in out


@pytest.mark.nextflow
@needs_nextflow
def test_rustar_without_min_intron_len_keeps_its_default(tmp_path: Path) -> None:
    # and a min_alignment_rate that is set replaces the rustar default of 50
    out, calls = rustar_run(tmp_path, "--min_alignment_rate", "30")
    aligns = [c for c in calls if c.startswith("rustar-aligner") and "--readFilesIn" in c]
    assert aligns and not [c for c in aligns if "alignIntronMin" in c]
    # no max_intron_len and no clade (no gene finder model): 500000
    assert all("--alignIntronMax 500000 --alignMatesGapMax 500000" in c for c in aligns), aligns
    assert "KEPT good.bam" in out and "KEPT low.bam" in out and "Removing" not in out


PYVARUS_WORKFLOW = """
    RUN_PYVARUS(file(params.genome), 'Schizosaccharomyces pombe')
"""


@pytest.mark.nextflow
@needs_nextflow
@pytest.mark.parametrize("args,index,extra,absent", [
    ((), "--index genome_index/hisatidx ", ["--max-intron-len 500000"], ["--aligner", "--min-intron-len"]),
    (("--min_intron_len", "25"), "--index genome_index/hisatidx ", ["--min-intron-len 25", "--max-intron-len 500000"],
     ["--aligner"]),
    (("--rnaseq_aligner", "rustar"), "--index genome_index/rustaridx ", ["--aligner rustar", "--max-intron-len 500000"],
     ["--min-intron-len"]),
    (("--rnaseq_aligner", "rustar", "--min_intron_len", "15", "--max_intron_len", "20000"),
     "--index genome_index/rustaridx ", ["--aligner rustar", "--min-intron-len 15", "--max-intron-len 20000"], []),
])
def test_pyvarus_gets_the_aligner_and_the_shortest_intron(tmp_path: Path, args, index, extra, absent) -> None:
    includes = f"include {{ RUN_PYVARUS }} from '{ROOT}/modules/varus.nf'"
    _out, calls = run_workflow(tmp_path, includes, PYVARUS_WORKFLOW, "--genome", GENOME, *args)
    varus_index = next(c for c in calls if c.startswith("varus index "))
    varus_run = next(c for c in calls if c.startswith("varus run "))
    assert ("--aligner rustar" in varus_index) == ("--aligner rustar" in extra), varus_index
    assert index in varus_run and "--keep-bam" in varus_run, varus_run
    for option in extra:
        assert option in varus_run, (option, varus_run)
    for option in absent:
        assert option not in varus_run, (option, varus_run)


@pytest.mark.nextflow
@needs_nextflow
@pytest.mark.parametrize("args,hisat2_option,bam2hints_option,longest", [
    ((), None, None, 500000),
    (("--min_intron_len", "20"), "--min-intronlen 20", "--minintronlen=20", 500000),
    (("--max_intron_len", "20000"), None, None, 20000),
    # the clade of the gene finder model in the HC table
    (("--vipsania.model", "Fungi", "--hc_table", str(ROOT / "conf" / "hc_genes.yaml")), None, None, 20000),
    (("--vipsania.model", "Vertebrata", "--hc_table", str(ROOT / "conf" / "hc_genes.yaml")), None, None, 500000),
])
def test_hisat2_and_bam2hints_get_the_intron_lengths(tmp_path: Path, args, hisat2_option, bam2hints_option,
                                                     longest) -> None:
    (tmp_path / "hisat2_idx").mkdir()
    includes = f"include {{ HISAT2_MAP_PAIRED; BAM2HINTS }} from '{ROOT}/modules/rnaseq.nf'"
    body = """
    HISAT2_MAP_PAIRED(file(params.idx), channel.of(tuple('lib', [file(params.r1), file(params.r2)])))
    BAM2HINTS(file(params.bam), file(params.genome))
"""
    bam = write_bam(tmp_path / "merged.bam", "coordinate")
    _out, calls = run_workflow(tmp_path, includes, body, "--genome", GENOME, "--idx", str(tmp_path / "hisat2_idx"),
                               "--r1", str(DATA / "reads_1.fastq"), "--r2", str(DATA / "reads_2.fastq"),
                               "--bam", bam, *args)
    hisat2 = next(c for c in calls if c.startswith("hisat2 "))
    bam2hints = next(c for c in calls if c.startswith("bam2hints "))
    if hisat2_option:
        assert hisat2_option in hisat2 and bam2hints_option in bam2hints
    else:
        assert "min-intronlen" not in hisat2 and "minintronlen" not in bam2hints
    assert has_option(hisat2, f"--max-intronlen {longest}") and has_option(bam2hints, f"--maxintronlen={longest}"), \
        (hisat2, bam2hints)


@pytest.mark.nextflow
@needs_nextflow
@pytest.mark.parametrize("args,option", [
    ((), None),                                          # 500000: minimap2 keeps its 200 kb
    (("--max_intron_len", "200000"), None),
    (("--max_intron_len", "199999"), "-G 199999"),
    (("--max_intron_len", "20000"), "-G 20000"),
])
def test_minimap2_gets_the_longest_intron_below_its_default(tmp_path: Path, args, option) -> None:
    includes = f"include {{ MINIMAP2_MAP }} from '{ROOT}/modules/isoseq.nf'"
    body = """
    MINIMAP2_MAP(file(params.genome), file(params.reads))
"""
    _out, calls = run_workflow(tmp_path, includes, body, "--genome", GENOME, "--reads", str(DATA / "isoseq.fastq"),
                               *args)
    minimap2 = next(c for c in calls if c.startswith("minimap2 "))
    assert "-ax splice:hq -uf" in minimap2
    if option:
        assert has_option(minimap2, f"-uf {option}"), minimap2
    else:
        assert " -G " not in minimap2, minimap2
