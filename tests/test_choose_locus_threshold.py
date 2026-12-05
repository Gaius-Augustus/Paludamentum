"""Tests of choose_locus_threshold.py (combine.t_locus_busco): the locus threshold of combine_genesets.py
chosen by the BUSCO completeness (compleasm, protein mode) of the gene sets of its threshold ladder."""
from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "bin"
SCRIPT = BIN / "choose_locus_threshold.py"


def load():
    sys.path.insert(0, str(BIN))
    spec = importlib.util.spec_from_file_location("choose_locus_threshold", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


clt = load()


def summary(path: Path, single: float, duplicated: float = 0.0, n: int = 200) -> str:
    missing = round(100 - single - duplicated - 1.0, 2)
    path.write_text(f"## lineage: ciliophora_odb12\nS:{single}%, {round(single * n / 100)}\n"
                    f"D:{duplicated}%, {round(duplicated * n / 100)}\nF:1.00%, 2\nM:{missing}%, 0\nN:{n}\n")
    return str(path)


def run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True)


def test_choose_highest_threshold_within_tolerance():
    ladder = {0.225: 70.0, 0.2: 71.0, 0.15: 72.5, 0.1: 73.4, 0.05: 73.6}
    assert clt.choose({"vipsania": 74.3}, ladder, 1.0)[0] == 0.1
    assert clt.choose({"vipsania": 74.3}, ladder, 2.0)[0] == 0.15
    # the run's threshold already within tolerance: unchanged
    assert clt.choose({"vipsania": 70.5}, ladder, 1.0)[0] == 0.225
    # the boundary is inclusive
    assert clt.choose({"vipsania": 73.5}, ladder, 1.0)[0] == 0.15


def test_choose_uses_the_most_complete_abinitio_set():
    ladder = {0.25: 90.0, 0.1: 95.0}
    assert clt.choose({"tiberius": 96.0, "vipsania": 91.0}, ladder, 1.0)[0] == 0.1
    assert clt.choose({"tiberius": 90.5, "vipsania": 89.0}, ladder, 1.0)[0] == 0.25


def test_choose_falls_back_to_the_most_complete_set_and_without_abinitio_keeps_the_runs_threshold():
    t, why = clt.choose({"vipsania": 99.0}, {0.225: 80.0, 0.1: 90.0, 0.05: 90.0}, 1.0)
    assert t == 0.1 and "no threshold within" in why          # tie: the higher threshold
    t, why = clt.choose({}, {0.225: 80.0, 0.1: 90.0}, 1.0)
    assert t == 0.225 and "no ab initio" in why


def test_script_writes_the_table_and_prints_the_threshold(tmp_path):
    ab = summary(tmp_path / "vip.txt", 72.0, 2.3)                       # 74.3 complete
    ld = [f"0.225={summary(tmp_path / 'a.txt', 68.0, 2.0)}",          # 70.0
          f"0.1={summary(tmp_path / 'b.txt', 71.0, 2.5)}",            # 73.5
          f"0.05={summary(tmp_path / 'c.txt', 71.4, 2.6)}"]           # 74.0
    out = tmp_path / "t.tsv"
    r = run("--abinitio", f"vipsania={ab}", "--ladder", *ld, "--tolerance", "1", "--out", str(out))
    assert r.returncode == 0, r.stderr
    assert r.stdout == "0.1\n"
    assert "locus threshold 0.1: highest threshold within 1 points of vipsania" in r.stderr
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    assert rows[0] == ["set", "t_locus", "complete", "single", "duplicated", "fragmented", "missing", "n", "chosen"]
    assert [(r[0], r[1], r[2], r[-1]) for r in rows[1:]] == [
        ("vipsania", "", "74.30", ""), ("combined", "0.225", "70.00", "0"),
        ("combined", "0.1", "73.50", "1"), ("combined", "0.05", "74.00", "0")]


def test_completeness_is_rounded_to_two_decimals(tmp_path):
    out = tmp_path / "t.tsv"
    r = run("--ladder", f"0.225={summary(tmp_path / 'a.txt', 65.29, 5.34)}", "--out", str(out))
    assert r.returncode == 0, r.stderr
    row = out.read_text().splitlines()[1].split("\t")
    assert row[:5] == ["combined", "0.225", "70.63", "65.29", "5.34"]


def test_missing_or_empty_summary_counts_as_zero_complete(tmp_path):
    (tmp_path / "empty.txt").write_text("")
    ab = summary(tmp_path / "vip.txt", 50.0)
    r = run("--abinitio", f"vipsania={ab}", "--ladder", f"0.3={tmp_path / 'empty.txt'}",
            f"0.1={summary(tmp_path / 'b.txt', 49.5)}", f"0.05={tmp_path / 'absent.txt'}")
    assert r.returncode == 0, r.stderr
    assert r.stdout == "0.1\n"


@pytest.mark.parametrize("args, message", [
    (["--ladder", "0.1"], "--ladder: THRESHOLD=FILE"),
    (["--ladder", "low=x.txt"], "with a number"),
    (["--abinitio", "vipsania", "--ladder", "0.1=x.txt"], "--abinitio: NAME=FILE"),
])
def test_malformed_arguments_are_refused(args, message):
    r = run(*args)
    assert r.returncode != 0 and message in r.stderr


def test_summary_without_result_lines_is_an_error(tmp_path):
    (tmp_path / "bad.txt").write_text("## lineage: ciliophora_odb12\nnothing\n")
    r = run("--ladder", f"0.1={tmp_path / 'bad.txt'}")
    assert r.returncode != 0 and "no compleasm line" in r.stderr
