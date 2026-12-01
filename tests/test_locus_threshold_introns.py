"""Tests of locus_threshold_introns.py (combine.t_locus_auto with intron hints): the locus threshold of
combine_genesets.py chosen by the intron F1 of the gene sets of its threshold ladder against the run's
RNA-Seq and protein intron hints."""
from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "bin" / "locus_threshold_introns.py"
spec = importlib.util.spec_from_file_location("locus_threshold_introns", SCRIPT)
lti = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lti)


def gene(gid: str, parts: list[tuple[int, int]], seq: str = "c1") -> str:
    tid = f"{gid}.t1"
    lines = [f"{seq}\tcombined\tgene\t{parts[0][0]}\t{parts[-1][1]}\t.\t+\t.\tID={gid}",
             f"{seq}\tcombined\tmRNA\t{parts[0][0]}\t{parts[-1][1]}\t.\t+\t.\tID={tid};Parent={gid}"]
    lines += [f"{seq}\tcombined\tCDS\t{a}\t{b}\t.\t+\t0\tID={tid}.cds{i};Parent={tid}" for i, (a, b) in enumerate(parts, 1)]
    return "\n".join(lines) + "\n"


def write_ladder(d: Path, sets: dict[str, list[str]]) -> Path:
    """sets: threshold -> genes (GFF3 text); highest threshold first, as combine_genesets.py writes it"""
    d.mkdir()
    rows = ["t_locus\tgenes\ttranscripts\tfile"]
    for t, genes in sets.items():
        (d / f"t{t}.gff3").write_text("##gff-version 3\n" + "".join(genes))
        rows.append(f"{t}\t{len(genes)}\t{len(genes)}\tt{t}.gff3")
    (d / "ladder.tsv").write_text("\n".join(rows) + "\n")
    return d / "ladder.tsv"


def hints(path: Path, introns: list[tuple[int, int, str]]) -> Path:
    """introns: (first, last, attributes)"""
    path.write_text("".join(f"c1\tb2h\tintron\t{a}\t{b}\t0\t+\t.\t{attr}\n" for a, b, attr in introns))
    return path


def run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True)


A = gene("g1", [(100, 200), (231, 300)])              # intron 201-230
B = gene("g2", [(1000, 1100), (1131, 1200)])          # intron 1101-1130
C = gene("g3", [(5000, 5100), (5141, 5200)])          # intron 5101-5140, no hint


def test_gene_set_introns_are_the_gaps_between_cds_parts(tmp_path: Path) -> None:
    f = tmp_path / "s.gff3"
    f.write_text("##gff-version 3\n" + gene("g", [(1, 10), (11, 20), (31, 40)]))
    assert lti.gene_set_introns(str(f)) == {("c1", 21, 30)}     # 10/11 touch: no intron


def test_rna_hints_need_min_mult_protein_hints_do_not(tmp_path: Path) -> None:
    f = hints(tmp_path / "h.gff", [(201, 230, "mult=1;src=E"), (1101, 1130, "mult=5;src=E"), (7, 9, "src=P")])
    assert lti.hint_introns([str(f)], 2) == {("c1", 1101, 1130)}
    assert lti.hint_introns([str(f)], 0) == {("c1", 201, 230), ("c1", 1101, 1130), ("c1", 7, 9)}


def test_choose_takes_the_highest_f1_and_on_a_tie_the_higher_threshold() -> None:
    assert lti.choose({0.225: 0.5, 0.1: 0.7, 0.05: 0.6}) == 0.1
    assert lti.choose({0.225: 0.7, 0.1: 0.7, 0.05: 0.6}) == 0.225


def test_the_gene_set_with_more_supported_introns_wins(tmp_path: Path) -> None:
    lad = write_ladder(tmp_path / "ladder", {"0.225": [A], "0.1": [A, B], "0.05": [A, B, C]})
    rna = hints(tmp_path / "rna.gff", [(201, 230, "mult=3;src=E"), (1101, 1130, "mult=2;src=E")])
    out = tmp_path / "t.tsv"
    r = run("--ladder", str(lad), "--introns", str(rna), "--out", str(out))
    assert r.returncode == 0, r.stderr
    assert r.stdout == "0.1\n"                       # recall 1, precision 1; at 0.05 precision 2/3
    assert "highest intron F1 against 2 RNA-Seq and 0 protein intron hints" in r.stderr
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    assert rows[0][:4] == ["t_locus", "genes", "transcripts", "introns"] and rows[0][-1] == "chosen"
    assert [(r[0], r[3], r[12], r[13]) for r in rows[1:]] == [
        ("0.225", "1", "0.6667", "0"), ("0.1", "2", "1.0000", "1"), ("0.05", "3", "0.8000", "0")]


def test_protein_hints_count_and_rna_hints_below_min_mult_do_not(tmp_path: Path) -> None:
    lad = write_ladder(tmp_path / "ladder", {"0.225": [A], "0.1": [A, B], "0.05": [A, B, C]})
    rna = hints(tmp_path / "rna.gff", [(201, 230, "mult=3;src=E"), (1101, 1130, "mult=1;src=E")])
    prot = hints(tmp_path / "prot.gff", [(5101, 5140, "src=P;grp=x")])
    r = run("--ladder", str(lad), "--introns", str(rna), "--protein-introns", str(prot))
    assert r.returncode == 0, r.stderr
    # hints: 201-230 (RNA) and 5101-5140 (protein); 0.225: F1 2/3; 0.1: 0.5; 0.05: 0.8
    assert r.stdout == "0.05\n"


def test_without_hints_the_runs_threshold_stays(tmp_path: Path) -> None:
    lad = write_ladder(tmp_path / "ladder", {"0.3": [A], "0.1": [A, B]})
    (tmp_path / "empty.gff").write_text("")
    r = run("--ladder", str(lad), "--introns", str(tmp_path / "empty.gff"))
    assert r.returncode == 0, r.stderr
    assert r.stdout == "0.3\n" and "no intron hints" in r.stderr


def test_an_empty_ladder_is_an_error(tmp_path: Path) -> None:
    (tmp_path / "ladder.tsv").write_text("t_locus\tgenes\ttranscripts\tfile\n")
    r = run("--ladder", str(tmp_path / "ladder.tsv"))
    assert r.returncode != 0 and "no gene set" in r.stderr
