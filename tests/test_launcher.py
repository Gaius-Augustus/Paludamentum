"""Unit tests for the launcher. No Nextflow needed."""
from __future__ import annotations

import os
import stat
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from paludamentum import cli, launcher

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data"
TIBERIUS = ROOT / "tiberius"
needs_tiberius = pytest.mark.skipif(
    not (TIBERIUS / "tiberius.py").is_file(), reason="Tiberius submodule not checked out"
)


def make_args(tmp_path: Path, params: dict, **overrides) -> SimpleNamespace:
    params_file = tmp_path / "params.yaml"
    params_file.write_text(yaml.safe_dump(params))
    values = dict(
        params_yaml=str(params_file), nf_config="local", nextflow_args=[], work_dir=None,
        profile=None, nextflow_bin="nextflow", resume=False, check_tools=False,
        skip_singularity_check=True, dry_run=False, genefinder=None,
    )
    values.update(overrides)
    return SimpleNamespace(**values)


def fake_executable(directory: Path, name: str, body: str = "exit 0") -> Path:
    path = directory / name
    path.write_text(f"#!/bin/sh\n{body}\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


@pytest.fixture
def fake_path(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """PATH with fake nextflow, java (version 17) and python3."""
    bindir = tmp_path / "fakebin"
    bindir.mkdir()
    fake_executable(bindir, "nextflow")
    fake_executable(bindir, "java", "echo 'openjdk version \"17.0.1\" 2021-10-19' >&2")
    fake_executable(bindir, "python3")
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}/usr/bin{os.pathsep}/bin")
    return bindir


# ---------------------------------------------------------------- layout

def test_pipeline_paths_point_into_the_checkout():
    root, main_nf, base_config = launcher.pipeline_paths()
    assert root == ROOT
    assert main_nf == ROOT / "main.nf" and main_nf.is_file()
    assert base_config == ROOT / "conf" / "base.config" and base_config.is_file()


def test_pipeline_paths_root_override(tmp_path: Path):
    root, main_nf, base_config = launcher.pipeline_paths(tmp_path)
    assert (root, main_nf, base_config) == (tmp_path, tmp_path / "main.nf", tmp_path / "conf" / "base.config")


def test_bin_scripts_are_executable():
    """Scripts (with a shebang) are executable; imported modules are not."""
    files = [p for p in (ROOT / "bin").iterdir() if p.is_file()]
    assert files
    for path in files:
        has_shebang = path.read_bytes().startswith(b"#!")
        assert os.access(path, os.X_OK) == has_shebang, path.name


def test_pipeline_root_from_environment(tmp_path: Path, monkeypatch):
    """pip install . copies only the launcher; PALUDAMENTUM_ROOT names the checkout then."""
    monkeypatch.setenv(launcher.ROOT_ENV, str(ROOT))
    assert launcher.pipeline_paths()[0] == ROOT
    monkeypatch.setenv(launcher.ROOT_ENV, str(tmp_path))
    with pytest.raises(SystemExit, match="not a Paludamentum checkout"):
        launcher.pipeline_paths()


def test_installed_launcher_without_checkout_explains(tmp_path: Path, monkeypatch):
    fake_site = tmp_path / "site-packages" / "paludamentum"
    fake_site.mkdir(parents=True)
    monkeypatch.delenv(launcher.ROOT_ENV, raising=False)
    monkeypatch.setattr(launcher, "__file__", str(fake_site / "launcher.py"))
    with pytest.raises(SystemExit, match="pip install -e"):
        launcher.pipeline_paths()


def test_base_config_references_existing_scoring_matrix():
    text = (ROOT / "conf" / "base.config").read_text()
    assert '"${projectDir}/conf/blosum62.csv"' in text
    assert (ROOT / "conf" / "blosum62.csv").is_file()


# ---------------------------------------------------------------- submodules

def test_submodules_are_declared():
    text = (ROOT / ".gitmodules").read_text()
    for name, path in launcher.SUBMODULES.items():
        assert f"path = {path}\n" in text, name
        assert launcher.submodule_root(name) == ROOT / path


def test_container_tags_of_base_config():
    tags = launcher.container_tags(ROOT / "conf" / "base.config")
    assert set(tags) >= {"tiberius", "vipsania", "drusilla", "paludamentum-evidence"}
    assert "latest" not in tags.values()


IMAGE_LABELS = {"container", "tiberius", "vipsania", "drusilla", "postprocess", "busco", "feelnc",
                "omark", "fantasia", "pyvarus", "rustar"}


def test_every_process_has_at_most_one_image_label():
    """A config selector of one image label would override the image of another."""
    import re

    for module in sorted((ROOT / "modules").glob("*.nf")):
        for name, body in re.findall(r"^process\s+(\w+)\s*\{(.*?)^\}", module.read_text(), re.S | re.M):
            labels = set()
            for line in re.findall(r"^\s*label\s+(.+)$", body, re.M):
                labels |= set(re.findall(r"""['"]([\w-]+)['"]""", line))
            assert len(labels & IMAGE_LABELS) <= 1, f"{module.name}:{name} {sorted(labels)}"


def test_tiberius_runs_in_the_tiberius_image():
    text = (ROOT / "modules" / "genefinder.nf").read_text()
    body = text.split("process RUN_TIBERIUS {", 1)[1].split("\n}", 1)[0]
    assert "'tiberius'" in body and "'container'" not in body


@pytest.mark.skipif(
    not all(launcher.submodule_version(n) for n in launcher.SUBMODULES),
    reason="submodules not checked out",
)
def test_submodule_versions_match_the_image_tags():
    """The submodule pins the version whose image conf/base.config runs."""
    assert launcher.version_mismatches() == []


def test_version_mismatch_is_reported(tmp_path: Path):
    (tmp_path / "conf").mkdir()
    (tmp_path / "conf" / "base.config").write_text('container = "docker://x/tiberius:9.9.9"\n')
    (tmp_path / "tiberius").mkdir()
    (tmp_path / "tiberius" / "pyproject.toml").write_text('[project]\nversion = "2.0.7"\n')
    problems = launcher.version_mismatches(tmp_path)
    assert len(problems) == 1 and "2.0.7" in problems[0] and "9.9.9" in problems[0]


def test_dev_tag_is_noted_not_a_mismatch(tmp_path: Path):
    """A development image (tag dev) is listed by dev_images, not reported as a mismatch."""
    (tmp_path / "conf").mkdir()
    (tmp_path / "conf" / "base.config").write_text(
        'container = "docker://x/drusilla:dev"\ncontainer = "docker://x/tiberius:2.0.7"\n')
    for name, version in (("drusilla", "0.3.0"), ("tiberius", "2.0.7")):
        (tmp_path / name).mkdir()
        (tmp_path / name / "pyproject.toml").write_text(f'[project]\nversion = "{version}"\n')
    assert launcher.version_mismatches(tmp_path) == []
    assert launcher.dev_images(tmp_path) == ["drusilla"]


@needs_tiberius
def test_nextflow_env_appends_a_callable_tiberius_py(tmp_path: Path, monkeypatch):
    """tiberius.py is not executable in the Tiberius repository: a wrapper makes it callable."""
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    env = launcher.nextflow_env()
    bin_dir = Path(env["PATH"].split(os.pathsep)[-1])
    assert env["PATH"].startswith(os.environ["PATH"])
    script = bin_dir / "tiberius.py"
    assert os.access(script, os.X_OK)
    if bin_dir != TIBERIUS:
        assert str(TIBERIUS / "tiberius.py") in script.read_text()


def test_nextflow_env_without_checkout(tmp_path: Path):
    assert launcher.nextflow_env(tmp_path)["PATH"] == os.environ["PATH"]


# ---------------------------------------------------------------- resolve_model_cfg

@needs_tiberius
@pytest.mark.parametrize("value", ["diatoms", "diatoms.yaml", "diatoms.yml"])
def test_resolve_model_cfg_by_name(value: str, tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert launcher.resolve_model_cfg(value) == TIBERIUS / "model_cfg" / "diatoms.yaml"


def test_resolve_model_cfg_path(tmp_path: Path):
    mine = tmp_path / "my_model.yaml"
    mine.write_text("target_species: x\n")
    assert launcher.resolve_model_cfg(str(mine), tmp_path) == mine


@needs_tiberius
def test_resolve_model_cfg_unknown_name_lists_the_names():
    with pytest.raises(SystemExit, match="Available names: .*diatoms"):
        launcher.resolve_model_cfg("no_such_clade")


def test_resolve_model_cfg_without_submodule(tmp_path: Path):
    with pytest.raises(SystemExit, match="git submodule update --init tiberius"):
        launcher.resolve_model_cfg("diatoms", tmp_path)


# ---------------------------------------------------------------- resolve_nf_config

@pytest.mark.parametrize("value", [
    "slurm_generic", "slurm_generic.config", "conf/slurm_generic.config",
    str(ROOT / "conf" / "slurm_generic.config"),
])
def test_resolve_nf_config_accepts_names_and_paths(value: str, tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)  # 'conf/...' does not exist relative to here
    assert launcher.resolve_nf_config(value) == ROOT / "conf" / "slurm_generic.config"


def test_resolve_nf_config_prefers_existing_user_file(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    mine = tmp_path / "local.config"
    mine.write_text("// mine\n")
    assert launcher.resolve_nf_config("local.config") == mine


def test_resolve_nf_config_missing(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match="Nextflow config not found"):
        launcher.resolve_nf_config("no_such_cluster")


def test_resolve_nf_config_mistyped_path_does_not_fall_back(tmp_path: Path, monkeypatch):
    """~/x/slurm_generic.config must not silently become conf/slurm_generic.config."""
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match="Nextflow config not found"):
        launcher.resolve_nf_config(str(tmp_path / "x" / "slurm_generic.config"))


# ---------------------------------------------------------------- input validation

def test_validate_input_data_ok(tmp_path: Path):
    params = {
        "genome": str(DATA / "tiny.fa"),
        "proteins": [str(DATA / "tiny_proteins.faa")],
        "rnaseq_paired": str(DATA / "reads_{1,2}.fastq"),
        "isoseq": str(DATA / "iso*.fastq"),
    }
    assert launcher.validate_input_data(params, tmp_path / "params.yaml") == []


def test_validate_input_data_reports_problems(tmp_path: Path):
    errors = launcher.validate_input_data({}, tmp_path / "params.yaml")
    assert any("'genome'" in e for e in errors)
    errors = launcher.validate_input_data(
        {"genome": str(DATA / "tiny.fa"), "rnaseq_single": str(DATA / "nothing*.fq")},
        tmp_path / "params.yaml",
    )
    assert any("No files matched" in e for e in errors)


def test_relative_paths_are_resolved_against_the_launch_directory(tmp_path: Path, monkeypatch):
    """Nextflow resolves relative paths against the launch directory; so does the validation."""
    launch = tmp_path / "launch"
    launch.mkdir()
    (launch / "genome.fa").write_text(">s\nACGT\n")
    (launch / "r_1.fq").write_text("")
    (launch / "r_2.fq").write_text("")
    elsewhere = tmp_path / "out"
    elsewhere.mkdir()
    monkeypatch.chdir(launch)
    params = {"genome": "genome.fa", "rnaseq_paired": "r_{1,2}.fq"}
    assert launcher.validate_input_data(params, elsewhere / "params.yaml") == []
    monkeypatch.chdir(elsewhere)
    assert launcher.validate_input_data(params, launch / "params.yaml")


def test_expand_braces():
    assert launcher.expand_braces("a_{1,2}.fq") == ["a_1.fq", "a_2.fq"]


def test_validate_gene_finder_files(tmp_path: Path):
    genome = str(DATA / "tiny.fa")
    errors = launcher.validate_input_data(
        {"genome": genome, "tiberius": {"run": True, "result": str(tmp_path / "no.gtf")},
         "vipsania": {"model_dir": str(tmp_path / "nodir")}, "rnaseq_bam": [str(tmp_path / "no.bam")]},
        tmp_path / "params.yaml")
    assert any("Tiberius result missing" in e for e in errors)
    assert any("Vipsania model_dir missing" in e for e in errors)
    assert any("RNA-Seq BAM missing" in e for e in errors)
    (tmp_path / "models").mkdir()
    ok = launcher.validate_input_data(
        {"genome": genome, "tiberius": {"run": True, "result": genome},
         "vipsania": {"model_dir": str(tmp_path / "models")}, "rnaseq_bam": genome},
        tmp_path / "params.yaml")
    assert ok == []


def test_validate_varus_directories(tmp_path: Path):
    genome = str(DATA / "tiny.fa")
    (tmp_path / "short").mkdir()
    (tmp_path / "long").mkdir()
    errors = launcher.validate_input_data(
        {"genome": genome, "rnaseq_varus": [str(tmp_path / "short"), str(tmp_path / "nodir")],
         "isoseq_varus": str(tmp_path / "long"), "mixed_varus": genome},
        tmp_path / "params.yaml")
    assert errors == [
        f"pyVARUS directory (rnaseq_varus) missing: {tmp_path / 'nodir'}",
        f"pyVARUS directory (mixed_varus) is not a directory: {genome}",
    ]


def test_stringtie_assembly_from_the_command_line(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _, path = launcher.build_params(cli_args(
        "--genome", str(DATA / "tiny.fa"), "--model", "Fungi", "--proteins", str(DATA / "tiny_proteins.faa"),
        "--stringtie", "assembly.gtf",
    ))
    params = yaml.safe_load(path.read_text())
    assert params["stringtie"] == [str(tmp_path / "assembly.gtf")]
    errors = launcher.validate_input_data(params, path)
    assert errors == [f"StringTie assembly missing: {tmp_path / 'assembly.gtf'}"]
    (tmp_path / "assembly.gtf").write_text("")
    assert launcher.validate_input_data(params, path) == []


def test_chains_from_the_command_line(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _, path = launcher.build_params(cli_args(
        "--genome", str(DATA / "tiny.fa"), "--model", "Fungi", "--chains", "long.gtf",
    ))
    params = yaml.safe_load(path.read_text())
    assert params["chains"] == [str(tmp_path / "long.gtf")]
    errors = launcher.validate_input_data(params, path)
    assert errors == [f"Full-length transcripts (chains) missing: {tmp_path / 'long.gtf'}"]
    (tmp_path / "long.gtf").write_text("")
    assert launcher.validate_input_data(params, path) == []


def test_varus_directories_from_the_command_line(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _, path = launcher.build_params(cli_args(
        "--genome", str(DATA / "tiny.fa"), "--model", "Fungi", "--proteins", str(DATA / "tiny_proteins.faa"),
        "--rnaseq_varus", "a", "b", "--isoseq_varus", "c", "--mixed_varus", "m",
    ))
    params = yaml.safe_load(path.read_text())
    assert params["rnaseq_varus"] == [str(tmp_path / "a"), str(tmp_path / "b")]
    assert params["isoseq_varus"] == [str(tmp_path / "c")]
    assert params["mixed_varus"] == str(tmp_path / "m")


def test_paths_with_whitespace_are_rejected(tmp_path: Path):
    genome = tmp_path / "my genome.fa"
    genome.write_text(">s\nACGT\n")
    errors = launcher.validate_input_data({"genome": str(genome)}, tmp_path / "params.yaml")
    assert any("whitespace" in e for e in errors)


def test_non_path_value_is_an_error_not_a_traceback(tmp_path: Path):
    with pytest.raises(SystemExit, match="'proteins'"):
        launcher.validate_input_data({"genome": str(DATA / "tiny.fa"), "proteins": 42}, tmp_path / "params.yaml")


# ---------------------------------------------------------------- launching

def test_command_assembly(tmp_path: Path, fake_path: Path, monkeypatch):
    calls = []
    real_run = launcher.subprocess.run

    def spy(cmd, *a, **kw):
        if Path(str(cmd[0])).name == "nextflow":
            calls.append(list(cmd))
            return SimpleNamespace(returncode=0)
        return real_run(cmd, *a, **kw)  # the java -version probe

    monkeypatch.setattr(launcher.subprocess, "run", spy)
    args = make_args(
        tmp_path, {"genome": str(DATA / "tiny.fa")},
        resume=True, profile="test", work_dir=str(tmp_path / "w"),
        nextflow_args=["--", "-with-dag", "dag.html"],
    )
    launcher.run_nextflow_pipeline(args, genefinder="tiberius")

    assert len(calls) == 1
    cmd = calls[0]
    assert cmd[:3] == ["nextflow", "run", str(ROOT / "main.nf")]
    assert cmd[cmd.index("-params-file") + 1] == args.params_yaml
    configs = [cmd[i + 1] for i, part in enumerate(cmd) if part == "-c"]
    assert configs == [str(ROOT / "conf" / "base.config"), str(ROOT / "conf" / "local.config")]
    assert cmd[-7:] == ["-profile", "test", "-resume", "-work-dir", str(tmp_path / "w"), "-with-dag", "dag.html"]



def test_cleanup_adds_cleanup_config(tmp_path: Path, fake_path: Path, monkeypatch):
    calls = []
    real_run = launcher.subprocess.run

    def spy(cmd, *a, **kw):
        if Path(str(cmd[0])).name == "nextflow":
            calls.append(list(cmd))
            return SimpleNamespace(returncode=0)
        return real_run(cmd, *a, **kw)  # the java -version probe

    monkeypatch.setattr(launcher.subprocess, "run", spy)
    for cleanup in (False, True):
        launcher.run_nextflow_pipeline(make_args(tmp_path, {"genome": str(DATA / "tiny.fa")}, cleanup=cleanup),
                                       genefinder="tiberius")

    configs = [[cmd[i + 1] for i, part in enumerate(cmd) if part == "-c"] for cmd in calls]
    assert configs[0] == [str(ROOT / "conf" / "base.config"), str(ROOT / "conf" / "local.config")]
    assert configs[1] == configs[0] + [str(ROOT / "conf" / "cleanup.config")]
    lines = [line.strip() for line in (ROOT / "conf" / "cleanup.config").read_text().splitlines()]
    assert "cleanup = true" in lines

def test_base_config_is_not_passed_twice(tmp_path: Path, fake_path: Path, monkeypatch):
    calls = []
    real_run = launcher.subprocess.run

    def spy(cmd, *a, **kw):
        if Path(str(cmd[0])).name == "nextflow":
            calls.append(list(cmd))
            return SimpleNamespace(returncode=0)
        return real_run(cmd, *a, **kw)

    monkeypatch.setattr(launcher.subprocess, "run", spy)
    args = make_args(tmp_path, {"genome": str(DATA / "tiny.fa")}, nf_config="base.config")
    launcher.run_nextflow_pipeline(args)
    assert calls[0].count("-c") == 1


def test_dry_run_does_not_start_nextflow(tmp_path: Path, fake_path: Path, monkeypatch):
    real_run = launcher.subprocess.run

    def guard(cmd, *a, **kw):
        assert Path(str(cmd[0])).name != "nextflow", "nextflow must not be started in a dry run"
        return real_run(cmd, *a, **kw)

    monkeypatch.setattr(launcher.subprocess, "run", guard)
    args = make_args(tmp_path, {"genome": str(DATA / "tiny.fa")}, dry_run=True)
    launcher.run_nextflow_pipeline(args)


def test_nextflow_failure_is_propagated(tmp_path: Path, fake_path: Path):
    fake_executable(fake_path, "nextflow", "exit 3")
    args = make_args(tmp_path, {"genome": str(DATA / "tiny.fa")})
    with pytest.raises(SystemExit) as excinfo:
        launcher.run_nextflow_pipeline(args)
    assert excinfo.value.code == 3


def test_missing_genome_fails_validation(tmp_path: Path, fake_path: Path):
    args = make_args(tmp_path, {"genome": str(tmp_path / "missing.fa")})
    with pytest.raises(SystemExit, match="Input validation failed"):
        launcher.run_nextflow_pipeline(args)


def test_unknown_genefinder(tmp_path: Path):
    args = make_args(tmp_path, {"genome": str(DATA / "tiny.fa")})
    with pytest.raises(SystemExit, match="Unknown gene finder"):
        launcher.run_nextflow_pipeline(args, genefinder="augustus")


@pytest.mark.parametrize("finder,cli", sorted(launcher.GENEFINDER_CLI.items()))
def test_check_tools_requires_the_genefinder_cli(finder: str, cli: str, tmp_path: Path, fake_path: Path):
    params = {finder: {"run": True}}
    # tmp_path as root: no submodule checkout that could satisfy the check
    errors, _ = launcher.validate_executables(
        params, nextflow_bin="nextflow", check_tool_binaries=True,
        skip_singularity_check=True, repo_root=tmp_path,
    )
    assert any(f"({cli})" in e for e in errors)
    fake_executable(fake_path, cli)
    errors, _ = launcher.validate_executables(
        params, nextflow_bin="nextflow", check_tool_binaries=True,
        skip_singularity_check=True, repo_root=tmp_path,
    )
    assert not any(f"({cli})" in e for e in errors)


@needs_tiberius
def test_check_tools_accepts_tiberius_from_the_checkout(fake_path: Path):
    """Without an installed tiberius.py, the submodule's copy is used (appended to PATH)."""
    errors, _ = launcher.validate_executables(
        {"tiberius": {"run": True}}, nextflow_bin="nextflow", check_tool_binaries=True,
        skip_singularity_check=True, repo_root=ROOT,
    )
    assert not any("(tiberius.py)" in e for e in errors)


def test_old_java_is_rejected(tmp_path: Path, fake_path: Path):
    fake_executable(fake_path, "java", "echo 'java version \"1.8.0_292\"' >&2")
    errors, _ = launcher.validate_executables(
        {}, nextflow_bin="nextflow", check_tool_binaries=False,
        skip_singularity_check=True, repo_root=ROOT,
    )
    assert any("17+" in e for e in errors)


def test_apptainer_satisfies_the_container_check(tmp_path: Path, fake_path: Path):
    errors, _ = launcher.validate_executables(
        {}, nextflow_bin="nextflow", check_tool_binaries=False,
        skip_singularity_check=False, repo_root=ROOT,
    )
    assert any("singularity or apptainer" in e for e in errors)
    fake_executable(fake_path, "apptainer")
    errors, _ = launcher.validate_executables(
        {}, nextflow_bin="nextflow", check_tool_binaries=False,
        skip_singularity_check=False, repo_root=ROOT,
    )
    assert errors == []


# ---------------------------------------------------------------- params helpers

@pytest.mark.parametrize("finder", sorted(launcher.GENEFINDER_CLI))
def test_default_params_switch_on_one_gene_finder(finder: str):
    params = launcher.default_params(finder)
    assert params["genefinder"] == finder
    assert params["outdir"] == f"{finder}_results"
    assert {name: params[name]["run"] for name in launcher.GENEFINDER_CLI} == {
        name: name == finder for name in launcher.GENEFINDER_CLI
    }
    assert Path(params["scoring_matrix"]) == ROOT / "conf" / "blosum62.csv"


def test_default_params_unknown_gene_finder():
    with pytest.raises(SystemExit, match="Unknown gene finder"):
        launcher.default_params("augustus")


def test_merge_params_is_recursive_and_ignores_none():
    base = {"threads": 48, "vipsania": {"run": True, "model": None}, "proteins": None}
    launcher.merge_params(base, {"threads": None, "vipsania": {"model": "Fungi"}, "proteins": ["p.faa"]})
    assert base == {"threads": 48, "vipsania": {"run": True, "model": "Fungi"}, "proteins": ["p.faa"]}


def test_write_params_yaml(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    params = launcher.default_params("vipsania")
    path = launcher.write_params_yaml(params)
    assert path == tmp_path / "vipsania_results" / "params.yaml"
    written = yaml.safe_load(path.read_text())
    assert written["outdir"] == str(tmp_path / "vipsania_results")
    assert written["vipsania"] == {"run": True}


# ---------------------------------------------------------------- build_params

def cli_args(*argv: str):
    return cli.build_parser().parse_args(list(argv))


@needs_tiberius
def test_build_params_tiberius_from_the_command_line(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    finder, path = launcher.build_params(cli_args(
        "--genome", str(DATA / "tiny.fa"), "--model_cfg", "diatoms",
        "--proteins", str(DATA / "tiny_proteins.faa"), "--rnaseq_paired", "r_{1,2}.fq",
        "--max_parallel", "1", "--model", "Fungi",
    ))
    assert finder == "tiberius"
    assert path == tmp_path / "tiberius_results" / "params.yaml"
    params = yaml.safe_load(path.read_text())
    assert params["genefinder"] == "tiberius"
    assert params["tiberius"] == {
        "run": True, "model_cfg": str(TIBERIUS / "model_cfg" / "diatoms.yaml"), "max_parallel": 1,
    }
    # the Vipsania model of the command line is kept (mode rnaseq runs both gene
    # finders; run is only consulted in abinitio mode with one model)
    assert params["vipsania"] == {"run": False, "model": "Fungi"}
    assert params["proteins"] == [str(DATA / "tiny_proteins.faa")]
    # one value is a glob, not a list; relative paths are written absolute
    assert params["rnaseq_paired"] == str(tmp_path / "r_{1,2}.fq")
    assert params["outdir"] == str(tmp_path / "tiberius_results")


def test_build_params_post_processing_from_the_command_line(tmp_path: Path, monkeypatch):
    """Nested blocks (qc, ncrna, fantasia, ena) from the command line; their paths are written absolute."""
    monkeypatch.chdir(tmp_path)
    params_file = tmp_path / "in.yaml"
    params_file.write_text(yaml.safe_dump({
        "qc": {"omark": True, "omamer_db": "db/LUCA.h5"},
        "fantasia": {"hf_cache_dir": "~/hf", "lookup_dir": "lookup"},
        "ena": {"seqid_map": "seqids.tsv", "assembly_report": "GCA_report.txt", "locus_tag_step": 1},
    }))
    _finder, path = launcher.build_params(cli_args(
        "-p", str(params_file), "--genome", str(DATA / "tiny.fa"), "--model", "Fungi",
        "--busco_lineage", "fungi_odb12", "--reference_annotation", "ref.gff3", "--ncrna", "--fantasia",
        "--ena_locus_tag_prefix", "PALUD", "--ena_taxid", "4932",
    ))
    params = yaml.safe_load(path.read_text())
    assert params["qc"] == {
        "omark": True, "omamer_db": str(tmp_path / "db" / "LUCA.h5"),
        "busco_lineage": "fungi_odb12", "reference_annotation": str(tmp_path / "ref.gff3"),
    }
    assert params["ncrna"] == {"run": True}
    assert params["fantasia"] == {"run": True, "hf_cache_dir": str(Path.home() / "hf"),
                                  "lookup_dir": str(tmp_path / "lookup")}
    assert params["ena"] == {"seqid_map": str(tmp_path / "seqids.tsv"),
                             "assembly_report": str(tmp_path / "GCA_report.txt"), "locus_tag_step": 1,
                             "locus_tag_prefix": "PALUD", "taxid": "4932"}


def test_post_processing_flags_do_not_switch_off(tmp_path: Path, monkeypatch):
    """store_true flags only switch on; without them the params file decides."""
    monkeypatch.chdir(tmp_path)
    params_file = tmp_path / "in.yaml"
    params_file.write_text(yaml.safe_dump({"ncrna": {"run": True}}))
    _finder, path = launcher.build_params(cli_args("-p", str(params_file), "--genome", str(DATA / "tiny.fa"),
                                                   "--model", "Fungi"))
    params = yaml.safe_load(path.read_text())
    assert params["ncrna"] == {"run": True} and "fantasia" not in params and "qc" not in params


def test_check_tools_of_the_post_processing_follow_the_switches():
    base = {"genefinder": "vipsania", "vipsania": {"run": True}}
    keys = lambda p: [key for key, _cmd, _label in launcher.postprocess_tools(p)]
    assert keys(base) == ["gffread", "gt"]
    assert keys({**base, "qc": {"busco_lineage": "eukaryota", "busco": False}}) == ["gffread", "compleasm", "gt"]
    assert keys({**base, "ncrna": {"run": "true"}}) == ["gffread", "trnascan", "cmscan", "cmpress", "barrnap", "gt"]
    assert ("omamer", "my_omamer", "OMAmer (params.tools.omamer)") in launcher.postprocess_tools(
        {**base, "qc": {"omark": True}, "tools": {"omamer": "my_omamer"}})
    # an evidence run without a gene finder has no final annotation
    assert launcher.postprocess_tools({"genefinder": "vipsania", "vipsania": {"run": False}}) == []


def test_build_params_vipsania_from_the_command_line(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    finder, path = launcher.build_params(cli_args(
        "--genome", str(DATA / "tiny.fa"), "--model", "Fungi", "--finetune", "--finetune_epochs", "1",
    ))
    assert finder == "vipsania"   # inferred from --model
    params = yaml.safe_load(path.read_text())
    assert params["vipsania"] == {"run": True, "model": "Fungi", "finetune": True, "finetune_epochs": 1}
    assert params["tiberius"] == {"run": False}
    assert params["outdir"] == str(tmp_path / "vipsania_results")


def test_build_params_merges_file_and_command_line(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    params_file = tmp_path / "params.yaml"
    params_file.write_text(yaml.safe_dump({
        "genome": str(DATA / "tiny.fa"), "threads": 8, "outdir": "out",
        "vipsania": {"run": True, "model": "Fungi", "batch_size": 4},
    }))
    finder, path = launcher.build_params(cli_args("-p", str(params_file), "--threads", "16", "--model", "Insecta"))
    assert finder == "vipsania"   # inferred from the block with run: true
    assert path == tmp_path / "out" / "params.yaml"
    params = yaml.safe_load(path.read_text())
    assert params["threads"] == 16
    assert params["vipsania"] == {"run": True, "model": "Insecta", "batch_size": 4}


def test_build_params_explicit_genefinder_and_result(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    finder, path = launcher.build_params(cli_args(
        "--genefinder", "tiberius", "--genome", str(DATA / "tiny.fa"), "--result", "old.gtf",
    ))
    assert finder == "tiberius"
    params = yaml.safe_load(path.read_text())
    assert params["tiberius"] == {"run": True, "result": str(tmp_path / "old.gtf")}   # no model_cfg needed


@needs_tiberius
def test_build_params_result_with_model_name(tmp_path: Path, monkeypatch):
    """The model of an existing prediction selects the Drusilla flow, so its name is resolved to the file."""
    monkeypatch.chdir(tmp_path)
    _, path = launcher.build_params(cli_args(
        "--genome", str(DATA / "tiny.fa"), "--result", "old.gff3", "--model_cfg", "vertebrates",
    ))
    cfg = yaml.safe_load(path.read_text())["tiberius"]
    assert cfg["result"] == str(tmp_path / "old.gff3")
    assert cfg["model_cfg"] == str(launcher.resolve_model_cfg("vertebrates"))
    assert Path(cfg["model_cfg"]).is_file()


def test_genefinder_option_overrides_the_params_file(tmp_path: Path, monkeypatch):
    """--genefinder vipsania with a Tiberius params file makes Vipsania the chosen gene finder; the Tiberius
    block stays (with both models given, main.nf combines both in abinitio mode)."""
    monkeypatch.chdir(tmp_path)
    params_file = tmp_path / "params.yaml"
    params_file.write_text(yaml.safe_dump({
        "genome": str(DATA / "tiny.fa"), "genefinder": "tiberius",
        "tiberius": {"run": True, "model_cfg": str(DATA / "tiny.fa")},
    }))
    finder, path = launcher.build_params(cli_args("-p", str(params_file), "--genefinder", "vipsania", "--model", "Insecta"))
    assert finder == "vipsania"
    params = yaml.safe_load(path.read_text())
    assert params["genefinder"] == "vipsania"
    assert params["vipsania"] == {"run": True, "model": "Insecta"}
    assert params["tiberius"]["run"] is False


def test_genefinder_option_switches_a_disabled_block_on(tmp_path: Path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    params_file = tmp_path / "params.yaml"
    params_file.write_text(yaml.safe_dump({
        "genome": str(DATA / "tiny.fa"), "vipsania": {"run": False, "model": "Fungi"},
    }))
    _, path = launcher.build_params(cli_args("-p", str(params_file), "--genefinder", "vipsania"))
    assert yaml.safe_load(path.read_text())["vipsania"]["run"] is True
    assert "switches vipsania.run on" in capsys.readouterr().out


def test_two_enabled_blocks_without_a_choice_are_an_error(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    params_file = tmp_path / "params.yaml"
    params_file.write_text(yaml.safe_dump({
        "genome": str(DATA / "tiny.fa"),
        "tiberius": {"run": True, "model_cfg": str(DATA / "tiny.fa")}, "vipsania": {"run": True, "model": "Fungi"},
    }))
    with pytest.raises(SystemExit, match="More than one gene finder"):
        launcher.build_params(cli_args("-p", str(params_file)))


def test_tilde_and_variables_are_expanded_in_the_written_params(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("MYDATA", str(DATA))
    params_file = tmp_path / "params.yaml"
    params_file.write_text(yaml.safe_dump({
        "genome": "$MYDATA/tiny.fa", "proteins": ["~/p.faa"], "tiberius": {"run": True, "result": "~/old.gtf"},
        "rnaseq_paired": [["~/a_1.fq", "~/a_2.fq"]], "vipsania": {"model": "Fungi"},
    }))
    _, path = launcher.build_params(cli_args("-p", str(params_file)))
    params = yaml.safe_load(path.read_text())
    assert params["genome"] == str(DATA / "tiny.fa")
    assert params["proteins"] == [str(tmp_path / "p.faa")]
    assert params["tiberius"]["result"] == str(tmp_path / "old.gtf")
    assert params["rnaseq_paired"] == [[str(tmp_path / "a_1.fq"), str(tmp_path / "a_2.fq")]]


def test_zero_is_a_command_line_value(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _, path = launcher.build_params(cli_args(
        "--genefinder", "vipsania", "--genome", str(DATA / "tiny.fa"), "--model", "Fungi", "--threads", "0"))
    params = yaml.safe_load(path.read_text())
    assert params["threads"] == 0
    assert launcher.validate_input_data(params, path)   # and the validation rejects it


def test_three_paired_files_on_the_command_line_are_rejected(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match="rnaseq_paired"):
        launcher.build_params(cli_args("--genome", str(DATA / "tiny.fa"), "--model", "Fungi",
                                       "--rnaseq_paired", "a_1.fq", "a_2.fq", "b_1.fq"))


def test_mode_has_choices():
    with pytest.raises(SystemExit):
        cli_args("--genome", "g.fa", "--mode", "rnaseqq")


def test_run_without_any_gene_finder_model_is_refused(tmp_path: Path, monkeypatch):
    """A params file that switches the gene finder off and names no model is no run (main.nf would stop too)."""
    monkeypatch.chdir(tmp_path)
    params_file = tmp_path / "params.yaml"
    params_file.write_text(yaml.safe_dump({"genome": str(DATA / "tiny.fa"), "tiberius": {"run": False}}))
    with pytest.raises(SystemExit, match="needs a gene finder model"):
        launcher.build_params(cli_args("-p", str(params_file)))
    assert not (tmp_path / "tiberius_results").exists()


@pytest.mark.parametrize("argv,message", [
    (["--model_cfg", "diatoms"], "genome is required"),
    (["--genome", "g.fa"], "Tiberius needs a model configuration"),
    (["--genome", "g.fa", "--genefinder", "vipsania"], "Vipsania needs a model"),
    (["-p", "missing.yaml"], "Params YAML not found"),
])
def test_build_params_reports_missing_values(argv, message, tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match=message):
        launcher.build_params(cli_args(*argv))


@needs_tiberius
def test_cli_dry_run_writes_params_and_validates(tmp_path: Path, fake_path: Path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    cli.main([
        "--nf_config", "local", "--genome", str(DATA / "tiny.fa"), "--model_cfg", "diatoms",
        "--dry_run", "--skip_singularity_check",
    ])
    out = capsys.readouterr().out
    assert "Mode: abinitio (no evidence); gene finders: tiberius" in out and "Dry run requested" in out
    assert (tmp_path / "tiberius_results" / "params.yaml").is_file()


def test_cli_failed_validation_writes_no_params(tmp_path: Path, fake_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match="Input validation failed"):
        cli.main(["--genefinder", "vipsania", "--genome", str(DATA / "tiny.fa"), "--model", "Fungi",
                  "--proteins", "missing.faa", "--rnaseq_bam", "missing.bam", "--dry_run", "--skip_singularity_check"])
    assert not (tmp_path / "vipsania_results").exists()


def test_cli_forwards_nextflow_args(tmp_path: Path, fake_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    calls = []
    real_run = launcher.subprocess.run

    def spy(cmd, *a, **kw):
        if Path(str(cmd[0])).name == "nextflow":
            calls.append((list(cmd), kw.get("env")))
            return SimpleNamespace(returncode=0)
        return real_run(cmd, *a, **kw)

    monkeypatch.setattr(launcher.subprocess, "run", spy)
    cli.main(["--genefinder", "vipsania", "--genome", str(DATA / "tiny.fa"), "--model", "Fungi",
              "--skip_singularity_check", "--", "-stub-run"])
    cmd, env = calls[0]
    assert cmd[-1] == "-stub-run"
    assert cmd[cmd.index("-params-file") + 1] == str(tmp_path / "vipsania_results" / "params.yaml")
    assert env is not None and "PATH" in env



# ---------------------------------------------------------------- modes

GENOME = str(DATA / "tiny.fa")
PROTEINS = str(DATA / "tiny_proteins.faa")
VIP = {"vipsania": {"model": "Fungi"}}
TIB = {"tiberius": {"model_cfg": "x.yaml"}}


@pytest.mark.parametrize("params,mode", [
    (VIP, "abinitio"),
    (TIB, "abinitio"),
    ({"tiberius": {"result": "t.gff"}, **VIP}, "abinitio"),
    ({"proteins": [PROTEINS], **TIB, **VIP}, "proteins"),
    ({"odb12Partitions": ["Fungi"], **TIB, **VIP}, "proteins"),
    ({"proteins": [PROTEINS], "rnaseq_bam": ["r.bam"], **TIB, **VIP}, "rnaseq"),
    ({"proteins": [PROTEINS], "rnaseq_bam": ["r.bam"], **VIP}, "rnaseq"),           # no Tiberius model
    ({"proteins": [PROTEINS], "stringtie": ["a.gtf"], **VIP}, "rnaseq"),
    ({"proteins": [PROTEINS], "rnaseq_varus": ["d"], **VIP}, "rnaseq"),
    ({"proteins": [PROTEINS], "rnaseq_sra_paired": ["SRR1"], **VIP}, "rnaseq"),
    ({"proteins": [PROTEINS], "isoseq": ["i.fq"], **VIP}, "isoseq"),
    ({"proteins": [PROTEINS], "rnaseq_paired": "r_{1,2}.fq", "isoseq_sra": ["SRR1"], **VIP}, "mixed"),
    ({"mode": "tiberius", **TIB}, "abinitio"),                                      # historic name
    ({"mode": "rnaseq", "proteins": [PROTEINS], "stringtie": ["a.gtf"], **VIP}, "rnaseq"),
])
def test_supported_input_combinations(params, mode):
    assert launcher.infer_mode(params) == mode
    assert launcher.check_mode({"genome": GENOME, **params}) == mode


@pytest.mark.parametrize("params,message", [
    # reads, an assembly or pyVARUS directories without proteins
    ({"rnaseq_bam": ["r.bam"], **VIP}, "without proteins is not a supported mode"),
    ({"rnaseq_paired": "r_{1,2}.fq", **TIB, **VIP}, "without proteins"),
    ({"stringtie": ["a.gtf"], **TIB, **VIP}, "without proteins"),
    ({"isoseq": ["i.fq"], **VIP}, "without proteins"),
    ({"rnaseq_varus": ["d"], "isoseq_varus": ["e"], **VIP}, "without proteins"),
    # proteins without a Tiberius model; evidence without a Vipsania model
    ({"proteins": [PROTEINS], **VIP}, "needs a Tiberius model"),
    ({"proteins": [PROTEINS], **TIB}, "needs vipsania.model"),
    ({"proteins": [PROTEINS], "rnaseq_bam": ["r.bam"], **TIB}, "needs vipsania.model"),
    # a forced mode without its inputs
    ({"mode": "rnaseq", "proteins": [PROTEINS], **TIB, **VIP}, "needs short reads"),
    ({"mode": "isoseq", "proteins": [PROTEINS], "rnaseq_bam": ["r.bam"], **VIP}, "needs Iso-Seq reads"),
    ({"mode": "mixed", "proteins": [PROTEINS], "isoseq": ["i.fq"], **VIP}, "needs short reads"),
    ({"mode": "proteins", **TIB, **VIP}, "needs protein evidence"),
    ({"mode": "fancy", **VIP}, "Unknown mode"),
    # no gene finder at all
    ({"tiberius": {"run": False}}, "needs a gene finder model"),
    ({"proteins": [PROTEINS]}, "needs a Tiberius model"),
])
def test_unsupported_input_combinations_are_refused(params, message):
    with pytest.raises(SystemExit, match=message) as info:
        launcher.check_mode({"genome": GENOME, **params})
    assert "Alternative modes" in str(info.value)


def test_abinitio_warns_about_unused_evidence(capsys):
    params = {"genome": GENOME, "mode": "abinitio", "proteins": [PROTEINS], "rnaseq_bam": ["r.bam"],
              "chains": ["c.gtf"], **VIP}
    assert launcher.check_mode(params) == "abinitio"
    assert "proteins, chains, rnaseq_bam are not used" in capsys.readouterr().out


@pytest.mark.parametrize("params,text", [
    (TIB, "Mode: abinitio (no evidence); gene finders: tiberius"),
    (VIP, "Mode: abinitio (no evidence); gene finders: vipsania"),
    ({**TIB, **VIP}, "Mode: abinitio (no evidence); gene finders: tiberius + vipsania (combined)"),
    ({"proteins": [PROTEINS], **TIB, **VIP}, "Mode: proteins (protein evidence); gene finders: tiberius + vipsania"),
    ({"proteins": [PROTEINS], "rnaseq_bam": ["r.bam"], **VIP},
     "Mode: rnaseq (protein and RNA-Seq evidence); gene finders: vipsania (no Tiberius model)"),
    ({"proteins": [PROTEINS], "rnaseq_bam": ["r.bam"], "isoseq": ["i.fq"], **TIB, **VIP},
     "Mode: mixed (protein, RNA-Seq and Iso-Seq evidence); gene finders: tiberius + vipsania"),
])
def test_describe_run(params, text):
    assert launcher.describe_run(params) == text


def test_both_models_from_the_command_line_are_kept(tmp_path: Path, monkeypatch):
    """--model_cfg and --model together: each gene finder gets its model, whichever one is the chosen one."""
    monkeypatch.chdir(tmp_path)
    model_cfg = str(DATA / "tiny.fa")      # an existing file passes as a model configuration path
    finder, params = launcher.merge_run_params(cli_args(
        "--genome", GENOME, "--model_cfg", model_cfg, "--model", "Fungi", "--proteins", PROTEINS,
        "--max_parallel", "2",
    ))
    assert finder == "tiberius"
    assert params["tiberius"] == {"run": True, "model_cfg": model_cfg, "max_parallel": 2}
    assert params["vipsania"] == {"run": False, "model": "Fungi"}
    finder, params = launcher.merge_run_params(cli_args(
        "--genefinder", "vipsania", "--genome", GENOME, "--model_cfg", model_cfg, "--model", "Fungi",
        "--finetune", "--max_parallel", "2",
    ))
    assert finder == "vipsania"
    assert params["tiberius"] == {"run": False, "model_cfg": model_cfg}
    assert params["vipsania"] == {"run": True, "model": "Fungi", "finetune": True, "max_parallel": 2}


@pytest.mark.parametrize("argv,message", [
    (["--model", "Fungi", "--rnaseq_bam", "r.bam"], "without proteins"),
    (["--model", "Fungi", "--stringtie", "a.gtf"], "without proteins"),
    (["--model", "Fungi", "--proteins", PROTEINS, "--no_auto_model"], "needs a Tiberius model"),
    (["--model", "Nematoda", "--proteins", PROTEINS], "needs a Tiberius model"),
    (["--model", "Fungi", "--proteins", PROTEINS, "--mode", "isoseq"], "needs Iso-Seq reads"),
    (["--model", "Fungi", "--proteins", PROTEINS, "--rnaseq_bam", "r.bam", "--mode", "abinitio", "--model_dir", "x"],
     "Input validation failed"),          # a forced abinitio run passes the mode check, then the data check
])
def test_cli_refuses_unsupported_runs_before_writing_params(argv, message, tmp_path: Path, fake_path: Path,
                                                            monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match=message):
        cli.main(["--genome", GENOME, *argv, "--dry_run", "--skip_singularity_check"])
    assert not (tmp_path / "vipsania_results").exists()


def test_help_documents_the_modes(capsys):
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["--help"])
    out = capsys.readouterr().out
    assert all(mode in out for mode in launcher.MODES)
    assert "Not supported" in out and "Examples:" in out and "--model_cfg" in out
    # the default run comes first, the other modes are named as alternatives
    assert out.index("Default run") < out.index("Alternative modes") < out.index("Not supported")
    assert "paludamentum.gff3" in out and "--no_auto_model" in out


# ---------------------------------------------------------------- version

def test_version_is_the_same_everywhere():
    """paludamentum/__init__.py is the single source; the other places must follow it."""
    import re
    version = launcher.__name__ and __import__("paludamentum").__version__
    manifest = re.search(r"version\s*=\s*'([^']+)'", (ROOT / "nextflow.config").read_text()).group(1)
    assert manifest == version
    assert f"**Status (v{version}).**" in (ROOT / "docs" / "development.md").read_text()
    assert f"\nversion: {version}\n" in (ROOT / "CITATION.cff").read_text()


def test_readme_lists_the_references_of_the_citation_file():
    """Every reference of lib_nf/citations.nf is in the README, with its DOI or URL."""
    import re
    src = (ROOT / "lib_nf" / "citations.nf").read_text()
    readme = (ROOT / "README.md").read_text()
    refs = re.findall(r"ref: '([^']*)',\s*(doi|url): '([^']*)'", src)
    assert len(refs) >= 20
    for ref, _kind, target in refs:
        assert ref in readme, ref
        assert target in readme, target
    section = readme.split("## References", 1)[1].split("\n## ", 1)[0]
    assert set(re.findall(r"https://doi\.org/([^)\s]+)", section)) == {t for _r, kind, t in refs if kind == "doi"}



# ---------------------------------------------------------------- model of the other gene finder

def fake_tiberius(root: Path, **models: str) -> Path:
    """A checkout root whose Tiberius submodule has these model configurations (name=target_species)."""
    cfg_dir = root / "tiberius" / "model_cfg"
    cfg_dir.mkdir(parents=True)
    for name, species in models.items():
        (cfg_dir / f"{name}.yaml").write_text(f'target_species: "{species}"\n')
    return root


def run_params(**extra) -> dict:
    return {"genome": GENOME, "tiberius": {}, "vipsania": {}, **extra}


RNASEQ = {"proteins": [PROTEINS], "rnaseq_bam": ["r.bam"]}


@pytest.mark.parametrize("model,name", [
    ("Fungi", "fungi"), ("fungi", "fungi"), ("fh1kg88z", "fungi"), ("Vertebrata", "vertebrates"),
    ("etb1go6q", "vertebrates"), ("Insecta", "insecta"), ("Streptophyta", "angiosperms"),
    ("Chlorophyta", "chlorophyta"),
])
def test_tiberius_model_is_added_for_a_vipsania_model(model, name, tmp_path: Path):
    root = fake_tiberius(tmp_path, **{name: "x"})
    params = run_params(**RNASEQ, vipsania={"model": model})
    notes = launcher.complete_models(params, root)
    assert params["tiberius"] == {"model_cfg": name}
    assert len(notes) == 1 and notes[0].startswith("[INFO]") and f"Tiberius model '{name}'" in notes[0]
    assert launcher.describe_run(params).endswith("gene finders: tiberius + vipsania")


@pytest.mark.parametrize("name,species,clade", [
    ("fungi", "Fungi", "Fungi"), ("diatoms", "Bacillariophyta", "Stramenopiles"),
    ("mammalia_softmasking_v2", "Mammalia", "Vertebrata"), ("vertebrates", "Vertebrata", "Vertebrata"),
    ("angiosperms", "Mesangiospermae", "Streptophyta"), ("lepidoptera", "Lepidoptera", "Insecta"),
    ("chlorophyta", "Chlorophyta", "Chlorophyta"),
])
def test_vipsania_model_is_added_for_a_tiberius_model(name, species, clade, tmp_path: Path):
    root = fake_tiberius(tmp_path, **{name: species})
    for evidence in (RNASEQ, {"proteins": [PROTEINS]}):      # the default run and mode proteins
        params = run_params(**evidence, tiberius={"model_cfg": name})
        notes = launcher.complete_models(params, root)
        assert params["vipsania"] == {"model": clade}
        assert len(notes) == 1 and f"Vipsania model '{clade}'" in notes[0]
        assert params["tiberius"] == {"model_cfg": name}        # resolved to its file later, as before


@pytest.mark.parametrize("extra", [
    {"vipsania": {"model": "Fungi"}},                                      # mode abinitio: one model, one gene finder
    {"tiberius": {"model_cfg": "fungi"}},
    {**RNASEQ, "vipsania": {"model": "Fungi"}, "auto_model": False},       # switched off
    {**RNASEQ, "vipsania": {"model": "Nematoda"}},                         # clades without a Tiberius model
    {**RNASEQ, "vipsania": {"model": "Stramenopiles"}},
    {**RNASEQ, "vipsania": {"model": "Fungi"}, "tiberius": {"result": "t.gff3"}},      # the gene finder is given
    {**RNASEQ, "tiberius": {"model_cfg": "fungi"}, "vipsania": {"result": "v.gff3"}},
    {**RNASEQ, "tiberius": {"model_cfg": "fungi"}, "vipsania": {"model": "Insecta"}},  # both given: the user's choice
    {**RNASEQ, "tiberius": {"model_cfg": "odd"}},                          # target_species without a Vipsania clade
    {**RNASEQ, "tiberius": {"result": "t.gff3"}},                          # no model to derive the clade from
])
def test_no_model_is_added(extra, tmp_path: Path):
    import copy
    root = fake_tiberius(tmp_path, fungi="Fungi", odd="Tardigrada")
    params = run_params(**copy.deepcopy(extra))
    before = copy.deepcopy(params)
    assert launcher.complete_models(params, root) == []
    assert params == before


def test_missing_tiberius_submodule_gives_a_warning_not_a_failure(tmp_path: Path):
    params = run_params(**RNASEQ, vipsania={"model": "Fungi"})
    notes = launcher.complete_models(params, tmp_path)           # no tiberius/model_cfg here
    assert params["tiberius"] == {}
    assert len(notes) == 1 and notes[0].startswith("[WARN]") and "git submodule update --init tiberius" in notes[0]


@needs_tiberius
def test_default_run_with_one_model_runs_both_gene_finders(tmp_path: Path, monkeypatch, capsys):
    """The safeguard end to end: --model Fungi alone, with evidence, also runs Tiberius fungi; and the reverse."""
    monkeypatch.chdir(tmp_path)
    _finder, params = launcher.merge_run_params(cli_args(
        "--genome", GENOME, "--model", "Fungi", "--proteins", PROTEINS, "--rnaseq_bam", "r.bam"))
    assert params["tiberius"]["model_cfg"] == str(TIBERIUS / "model_cfg" / "fungi.yaml")
    assert params["vipsania"]["model"] == "Fungi"
    assert "using the Tiberius model 'fungi'" in capsys.readouterr().out
    _finder, params = launcher.merge_run_params(cli_args(
        "--genome", GENOME, "--model_cfg", "vertebrates", "--proteins", PROTEINS, "--rnaseq_bam", "r.bam"))
    assert params["vipsania"]["model"] == "Vertebrata"
    assert "using the Vipsania model 'Vertebrata'" in capsys.readouterr().out
    # mode proteins no longer stops for a clade that has a Tiberius model
    _finder, params = launcher.merge_run_params(cli_args("--genome", GENOME, "--model", "Fungi", "--proteins", PROTEINS))
    assert launcher.describe_run(params) == "Mode: proteins (protein evidence); gene finders: tiberius + vipsania"
    # switched off: Vipsania alone, as given
    _finder, params = launcher.merge_run_params(cli_args(
        "--genome", GENOME, "--model", "Fungi", "--proteins", PROTEINS, "--rnaseq_bam", "r.bam", "--no_auto_model"))
    assert not params["tiberius"].get("model_cfg") and params["auto_model"] is False
    # an ab initio run with one model stays a run of one gene finder
    _finder, params = launcher.merge_run_params(cli_args("--genome", GENOME, "--model", "Fungi"))
    assert not params["tiberius"].get("model_cfg")


# ---------------------------------------------------------------- every read type as FASTQ, SRA, BAM, assembly

@pytest.mark.parametrize("extra,mode", [
    ({"isoseq_bam": ["i.bam"]}, "isoseq"),
    ({"isoseq_stringtie": ["l.gtf"]}, "isoseq"),
    ({"rnaseq_stringtie": ["s.gtf"]}, "rnaseq"),
    ({"rnaseq_bam": ["r.bam"], "isoseq_bam": ["i.bam"]}, "mixed"),
    ({"rnaseq_stringtie": ["s.gtf"], "isoseq_stringtie": ["l.gtf"]}, "mixed"),
    ({"rnaseq_sra_paired": ["SRR1"], "isoseq_stringtie": ["l.gtf"]}, "mixed"),
    ({"rnaseq_stringtie": ["s.gtf"], "isoseq": ["i.fq"]}, "mixed"),
    ({"rnaseq_stringtie": ["s.gtf"], "rnaseq_bam": ["r.bam"], "isoseq_bam": ["i.bam"], "isoseq_sra": ["SRR2"]}, "mixed"),
    ({"mode": "isoseq", "isoseq_stringtie": ["l.gtf"]}, "isoseq"),
    ({"mode": "mixed", "rnaseq_bam": ["r.bam"], "isoseq_stringtie": ["l.gtf"]}, "mixed"),
])
def test_read_types_come_as_bam_or_assembly(extra, mode):
    params = {"proteins": [PROTEINS], **TIB, **VIP, **extra}
    assert launcher.infer_mode(params) == mode
    assert launcher.check_mode({"genome": GENOME, **params}) == mode


@pytest.mark.parametrize("extra,message", [
    ({"stringtie": ["all.gtf"], "rnaseq_stringtie": ["s.gtf"]}, "stringtie is the one assembly of all reads"),
    ({"stringtie": ["all.gtf"], "isoseq_stringtie": ["l.gtf"]}, "stringtie is the one assembly of all reads"),
    ({"rnaseq_stringtie": ["a.gtf", "b.gtf"]}, "rnaseq_stringtie: one StringTie assembly"),
    ({"isoseq_stringtie": ["a.gtf", "b.gtf"]}, "isoseq_stringtie: one StringTie assembly"),
    ({"isoseq_stringtie": ["l.gtf"], "rnaseq_varus": ["d"]}, "brings its own StringTie"),
    ({"isoseq_bam": ["i.bam"], "proteins": None}, "without proteins"),
    ({"mode": "mixed", "isoseq_bam": ["i.bam"]}, "needs short reads"),
    ({"mode": "isoseq", "rnaseq_stringtie": ["s.gtf"]}, "needs Iso-Seq reads"),
])
def test_refused_bam_and_assembly_inputs(extra, message):
    params = {"genome": GENOME, "proteins": [PROTEINS], **TIB, **VIP, **extra}
    with pytest.raises(SystemExit, match=message):
        launcher.check_mode(params)


def test_new_inputs_from_the_command_line_are_absolute_paths(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_cfg = str(DATA / "tiny.fa")
    _finder, params = launcher.merge_run_params(cli_args(
        "--genome", GENOME, "--model_cfg", model_cfg, "--model", "Fungi", "--proteins", PROTEINS,
        "--rnaseq_stringtie", "short.gtf", "--isoseq_stringtie", "long.gtf", "--isoseq_bam", "a.bam", "b.bam"))
    assert params["rnaseq_stringtie"] == [str(tmp_path / "short.gtf")]
    assert params["isoseq_stringtie"] == [str(tmp_path / "long.gtf")]
    assert params["isoseq_bam"] == [str(tmp_path / "a.bam"), str(tmp_path / "b.bam")]
    assert launcher.describe_run(params).startswith("Mode: mixed")


def test_missing_new_input_files_fail_the_validation(tmp_path: Path, capsys):
    params = {"genome": GENOME, "isoseq_bam": [str(tmp_path / "missing.bam")],
              "rnaseq_stringtie": [str(tmp_path / "missing.gtf")]}
    errors = launcher.validate_input_data(params, tmp_path / "params.yaml")
    assert any("Iso-Seq BAM" in e for e in errors) and any("short reads" in e for e in errors), errors


# ---------------------------------------------------------------- pyVARUS inside the pipeline (opt-in)

VARUS = {"varus": {"run": True, "species": "Schizosaccharomyces pombe"}}


def test_a_pyvarus_run_is_short_read_evidence():
    params = {"proteins": [PROTEINS], **TIB, **VIP, **VARUS}
    assert launcher.infer_mode(params) == "rnaseq"
    assert launcher.check_mode({"genome": GENOME, **params}) == "rnaseq"
    assert launcher.infer_mode({**params, "isoseq": ["i.fq"]}) == "mixed"
    # a forced rnaseq mode has its reads with a pyVARUS run
    assert launcher.check_mode({"genome": GENOME, "mode": "rnaseq", **params}) == "rnaseq"


@pytest.mark.parametrize("varus", [
    {"run": False, "species": "Schizosaccharomyces pombe"},       # the species alone does not switch it on
    {"species": "Schizosaccharomyces pombe"},
    {},
])
def test_pyvarus_does_not_run_unless_asked_for(varus):
    params = {"proteins": [PROTEINS], **TIB, **VIP, "varus": varus}
    assert not launcher.varus_run(params)
    assert launcher.infer_mode(params) == "proteins"


@pytest.mark.parametrize("extra,message", [
    ({"varus": {"run": True}}, "needs varus.species"),
    ({"varus": {"run": True, "species": "pombe"}}, "binomial species name"),
    ({"varus": {"run": True, "species": "S. pombe; rm -r x"}}, "binomial species name"),
    ({**VARUS, "stringtie": ["a.gtf"]}, "leave out the StringTie assembly"),
    ({**VARUS, "rnaseq_stringtie": ["s.gtf"]}, "leave out the StringTie assembly"),
    ({**VARUS, "proteins": None}, "without proteins"),            # reads of pyVARUS need proteins like any reads
])
def test_pyvarus_run_requirements(extra, message):
    params = {"genome": GENOME, "proteins": [PROTEINS], **TIB, **VIP, **extra}
    with pytest.raises(SystemExit, match=message):
        launcher.check_mode(params)


def test_pyvarus_in_a_mode_without_short_reads_warns(capsys):
    params = {"genome": GENOME, "mode": "proteins", "proteins": [PROTEINS], **TIB, **VIP, **VARUS}
    assert launcher.check_mode(params) == "proteins"
    assert "varus.run is not used in mode 'proteins'" in capsys.readouterr().out


def test_varus_species_on_the_command_line_switches_pyvarus_on(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_cfg = str(DATA / "tiny.fa")
    base = ["--genome", GENOME, "--model_cfg", model_cfg, "--model", "Fungi", "--proteins", PROTEINS]
    _finder, params = launcher.merge_run_params(cli_args(
        *base, "--varus_species", "Schizosaccharomyces pombe", "--varus_email", "me@example.org", "--varus_logan"))
    assert params["varus"] == {"run": True, "species": "Schizosaccharomyces pombe", "email": "me@example.org",
                               "logan": True}
    assert launcher.describe_run(params).startswith("Mode: rnaseq")
    # without the option nothing about pyVARUS enters the params, and the run is a protein-only run
    _finder, params = launcher.merge_run_params(cli_args(*base))
    assert "varus" not in params
    assert launcher.describe_run(params).startswith("Mode: proteins")


@pytest.mark.parametrize("extra", [{"isoseq": ["i.fq"]}, {"isoseq_bam": ["i.bam"]}, {"isoseq_stringtie": ["l.gtf"]},
                                   {"rnaseq_bam": ["r.bam"], "isoseq_sra": ["SRR1"]}])
def test_a_pyvarus_run_with_isoseq_input_is_a_mixed_run(extra):
    params = {"genome": GENOME, "proteins": [PROTEINS], **TIB, **VIP, **VARUS, **extra}
    assert launcher.check_mode(params) == "mixed"
