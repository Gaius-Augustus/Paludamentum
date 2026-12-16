"""BUSCO markers in the combine step: combine_genesets.py --busco-candidates / --busco-genome-models (busco_enforce)
and bin/busco_genome_models.py (gene models of the BUSCOs that compleasm finds complete in the genome)."""
from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "bin"
COMBINE = BIN / "combine_genesets.py"
MODELS = BIN / "busco_genome_models.py"
CLASSIFIER = ROOT / "conf" / "combiner_classifier_v1.json"

sys.path.insert(0, str(BIN))
import busco_genome_models as bgm  # noqa: E402
import combine_genesets as cg  # noqa: E402


# ---------------------------------------------------------------- busco_enforce on structures

def _s(ix, segs, p, keep, why, cluster=0, sub=0, rank=1, contig="chr1", strand="+"):
    segs = tuple(segs)
    return {"_ix": ix, "segs": segs, "contig": contig, "strand": strand, "cds_len": sum(b - a + 1 for a, b in segs),
            "p_clf": p, "keep": keep, "why": why, "cluster": cluster, "sub": sub, "rank": rank, "tier": 0,
            "tools": {"tiberius"}, "members": [{"tool": "tiberius", "orig_id": f"t{ix}"}]}


def _by_cl(S):
    by = {}
    for s in S:
        by.setdefault(s["cluster"], []).append(s)
    return by


def test_a_complete_candidate_replaces_the_fragment_that_was_selected():
    """the case of the beetle run: a shorter model is primary, the complete one is rejected as an isoform"""
    frag = _s(0, [(1001, 1300)], 0.40, True, "primary")
    comp = _s(1, [(1001, 1300), (1401, 1900)], 0.03, False, "isoform_rejected", rank=2)
    S = [frag, comp]
    stats = cg.busco_enforce(S, _by_cl(S), {1: {"b1"}}, [], "cds", lambda s: s["p_clf"] >= 0.25,
                             lambda s: s["p_clf"])
    assert comp["keep"] and comp["why"] == "primary_busco" and comp["rank"] < frag["rank"]
    assert frag["keep"] and frag["why"] == "primary"           # P >= t_iso: stays as an isoform
    assert stats["busco_kept"] == 1 and stats["busco_selected"] == 0


def test_the_replaced_primary_goes_if_it_would_not_be_an_isoform():
    frag = _s(0, [(1001, 1300)], 0.20, True, "primary")
    comp = _s(1, [(1001, 1300), (1401, 1900)], 0.03, False, "isoform_rejected", rank=2)
    S = [frag, comp]
    cg.busco_enforce(S, _by_cl(S), {1: {"b1"}}, [], "cds", lambda s: s["p_clf"] >= 0.25, lambda s: s["p_clf"])
    assert comp["keep"] and not frag["keep"] and frag["why"] == "replaced_busco"


def test_a_locus_below_the_threshold_comes_back_as_a_gene():
    comp = _s(0, [(1001, 1300), (1401, 1900)], 0.06, False, "locus_below_min", sub=None)
    other = _s(1, [(1001, 1200)], 0.05, False, "locus_below_min")
    S = [comp, other]
    cg.busco_enforce(S, _by_cl(S), {0: {"b1"}}, [], "cds", lambda s: s["p_clf"] >= 0.25, lambda s: s["p_clf"])
    assert comp["keep"] and comp["why"] == "primary_busco" and comp["sub"] == 0
    assert not other["keep"]


def test_a_selected_complete_model_is_left_alone():
    comp = _s(0, [(1001, 1900)], 0.6, True, "primary")
    alt = _s(1, [(1001, 2000)], 0.1, False, "isoform_rejected", rank=2)
    S = [comp, alt]
    stats = cg.busco_enforce(S, _by_cl(S), {0: {"b1"}, 1: {"b1"}}, [], "cds", lambda s: s["p_clf"] >= 0.25,
                             lambda s: s["p_clf"])
    assert comp["why"] == "primary" and not alt["keep"]
    assert stats["busco_selected"] == 1 and stats["busco_kept"] == 0


def test_a_candidate_overlapping_another_complete_marker_gene_is_not_taken():
    """a fusion of two marker genes: taking it would lose the other marker"""
    g1 = _s(0, [(1001, 1500)], 0.7, True, "primary")
    fusion = _s(1, [(1001, 1500), (1601, 3000)], 0.05, False, "isoform_rejected", rank=2)
    S = [g1, fusion]
    stats = cg.busco_enforce(S, _by_cl(S), {0: {"b1"}, 1: {"b1", "b2"}}, [], "cds",
                             lambda s: s["p_clf"] >= 0.25, lambda s: s["p_clf"])
    assert g1["keep"] and not fusion["keep"]
    assert stats["busco_conflict"] == 1


def test_of_several_complete_candidates_the_one_replacing_one_gene_wins_then_p():
    a = _s(0, [(1001, 1300)], 0.5, True, "primary", sub=0)
    b = _s(1, [(1601, 1900)], 0.5, True, "primary_split", sub=1, rank=3)
    span_both = _s(2, [(1001, 1300), (1601, 1900)], 0.20, False, "isoform_rejected", rank=2)
    one_a = _s(3, [(1001, 1300), (1351, 1500)], 0.05, False, "isoform_rejected", rank=4)
    one_b = _s(4, [(1001, 1300), (1351, 1520)], 0.08, False, "isoform_rejected", rank=5)
    S = [a, b, span_both, one_a, one_b]
    cg.busco_enforce(S, _by_cl(S), {2: {"x"}, 3: {"x"}, 4: {"x"}}, [], "cds", lambda s: s["p_clf"] >= 0.25,
                     lambda s: s["p_clf"])
    assert one_b["keep"] and one_b["why"] == "primary_busco" and one_b["sub"] == 0
    assert not span_both["keep"] and not one_a["keep"] and a["keep"] and b["keep"]


def test_a_complete_candidate_over_two_fragments_replaces_both():
    """the gene finders split the marker gene in two genes"""
    a = _s(0, [(1001, 1300)], 0.5, True, "primary", sub=0)
    b = _s(1, [(1601, 1900)], 0.5, True, "primary_split", sub=1, rank=3)
    whole = _s(2, [(1001, 1300), (1601, 1900)], 0.20, False, "isoform_rejected", rank=2)
    S = [a, b, whole]
    cg.busco_enforce(S, _by_cl(S), {2: {"x"}}, [], "cds", lambda s: s["p_clf"] >= 0.25, lambda s: s["p_clf"])
    assert whole["keep"] and not a["keep"] and not b["keep"]
    assert a["why"] == b["why"] == "replaced_busco" and whole["sub"] == 0   # the only gene left in the locus


def _model(segs, contig="chr1", strand="+", tid="busco_b9.t1"):
    t = {"contig": contig, "strand": strand, "cds": list(segs), "stop": [], "exons": list(segs),
         "tool": "busco_genome", "orig_id": tid}
    return cg.normalise(t)


def test_a_genome_model_is_added_as_a_new_locus_and_removed_before_the_next_selection():
    g = _s(0, [(1001, 1300)], 0.5, True, "primary")
    S = [g]
    by_cl = _by_cl(S)
    stats = cg.busco_enforce(S, by_cl, {}, [(_model([(5001, 5300), (5401, 5600)]), "b9")], "cds",
                             lambda s: s["p_clf"] >= 0.25, lambda s: s["p_clf"])
    added = [s for m in by_cl.values() for s in m if s.get("busco_genome")]
    assert stats["busco_genome_added"] == 1 and len(added) == 1
    assert added[0]["keep"] and added[0]["why"] == "primary_busco_genome" and added[0]["cluster"] not in (0,)
    cg.drop_busco_genome(by_cl)
    assert not [s for m in by_cl.values() for s in m if s.get("busco_genome")] and list(by_cl) == [0]


def test_a_genome_model_is_not_added_over_a_gene_with_another_complete_marker():
    g = _s(0, [(1001, 1300)], 0.5, True, "primary")
    S = [g]
    stats = cg.busco_enforce(S, _by_cl(S), {0: {"b1"}}, [(_model([(1101, 1400)]), "b9")], "cds",
                             lambda s: s["p_clf"] >= 0.25, lambda s: s["p_clf"])
    assert stats["busco_genome_added"] == 0 and stats["busco_genome_conflict"] == 1


def test_a_genome_model_replaces_the_fragment_of_its_marker():
    g = _s(0, [(1001, 1300)], 0.2, True, "primary")
    S = [g]
    by_cl = _by_cl(S)
    cg.busco_enforce(S, by_cl, {}, [(_model([(1001, 1300), (1401, 1700)]), "b9")], "cds",
                     lambda s: s["p_clf"] >= 0.25, lambda s: s["p_clf"])
    added = [s for s in by_cl[0] if s.get("busco_genome")]
    assert len(added) == 1 and added[0]["keep"] and added[0]["sub"] == 0
    assert not g["keep"] and g["why"] == "replaced_busco"


def test_a_genome_model_is_not_used_for_a_marker_that_is_kept():
    g = _s(0, [(1001, 1300)], 0.5, True, "primary")
    S = [g]
    stats = cg.busco_enforce(S, _by_cl(S), {0: {"b9"}}, [(_model([(5001, 5300)]), "b9")], "cds",
                             lambda s: s["p_clf"] >= 0.25, lambda s: s["p_clf"])
    assert stats["busco_genome_added"] == 0


def test_busco_ids_of_protein_and_genome_mode_are_the_same_key():
    assert cg.busco_key("1600187at50557") == cg.busco_key("1600187") == "1600187"


# ---------------------------------------------------------------- the script, end to end

def write_gtf(path: Path, src: str, recs: list) -> Path:
    with open(path, "w") as fh:
        for tid, segs, strand in recs:
            for a, b in segs:
                fh.write(f'chr1\t{src}\tCDS\t{a}\t{b}\t.\t{strand}\t0\tgene_id "{tid}"; transcript_id "{tid}";\n')
    return path


@pytest.fixture
def synth(tmp_path: Path) -> Path:
    A = [(1001, 1300), (1401, 1600)]      # four tools agree
    D = [(5001, 5300), (5401, 5900)]      # Vipsania alone: below the locus threshold
    write_gtf(tmp_path / "tiberius.gtf", "Tiberius", [("tA", A, "+")])
    write_gtf(tmp_path / "vipsania.gtf", "Vipsania", [("vA", A, "+"), ("vD", D, "+")])
    write_gtf(tmp_path / "drusilla.gtf", "Drusilla", [("dA", A, "+")])
    write_gtf(tmp_path / "td2.gtf", "TD2", [("xA", A, "+")])
    (tmp_path / "busco.tsv").write_text("# Busco id\tStatus\tSequence\tScore\tLength\n"
                                        "777\tSingle\tvipsania|vD\t300.0\t200\n"
                                        "888\tFragmented\ttiberius|tA\t30.0\t40\n")
    with open(tmp_path / "models.gff3", "w") as fh:
        fh.write("##gff-version 3\n"
                 "chr1\tbusco_genome\tgene\t8001\t8600\t.\t-\t.\tID=busco_999at1;busco=999at1\n"
                 "chr1\tbusco_genome\tmRNA\t8001\t8600\t.\t-\t.\tID=busco_999at1.t1;Parent=busco_999at1;busco=999at1\n"
                 "chr1\tbusco_genome\tCDS\t8001\t8600\t.\t-\t0\tID=c1;Parent=busco_999at1.t1\n")
    return tmp_path


def combine(synth: Path, name: str, *extra: str):
    out, rep, st = synth / f"{name}.gff3", synth / f"{name}.report.tsv", synth / f"{name}.settings.tsv"
    cmd = [sys.executable, str(COMBINE)] + [x for t in ("tiberius", "vipsania", "drusilla", "td2")
                                             for x in (f"--{t}", str(synth / f"{t}.gtf"))]
    cmd += ["--classifier", str(CLASSIFIER), "-o", str(out), "--report", str(rep), "--settings", str(st), *extra]
    r = subprocess.run(cmd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rows = list(csv.DictReader(open(rep), delimiter="\t"))
    settings = dict(line.rstrip("\n").split("\t") for line in open(st))
    return out.read_text(), rows, settings, r.stderr


def test_end_to_end_the_marker_locus_is_kept_and_the_genome_model_added(synth):
    pytest.importorskip("numpy")
    gff, rows, _, _ = combine(synth, "plain")
    assert "vipsania" not in [r["tools"] for r in rows if r["kept"] == "1"]
    gff, rows, settings, err = combine(synth, "busco", "--busco-candidates", str(synth / "busco.tsv"),
                                       "--busco-genome-models", str(synth / "models.gff3"))
    by_tools = {r["tools"]: r for r in rows}
    assert by_tools["vipsania"]["kept"] == "1" and by_tools["vipsania"]["reason"] == "primary_busco"
    assert by_tools["vipsania"]["busco"] == "777"
    assert by_tools["busco_genome"]["reason"] == "primary_busco_genome" and by_tools["busco_genome"]["busco"] == "999"
    assert "tools=busco_genome" in gff and "source_id=busco_999at1.t1" in gff
    assert settings["busco_kept"] == "1" and settings["busco_genome_added"] == "1"
    assert "BUSCO markers:" in err


def test_end_to_end_with_the_threshold_ladder(synth):
    """the ladder selects again for every threshold; the genome model is added once per gene set"""
    pytest.importorskip("numpy")
    combine(synth, "ladder", "--busco-candidates", str(synth / "busco.tsv"),
            "--busco-genome-models", str(synth / "models.gff3"), "--t-locus-ladder", "0.1,0.05",
            "--ladder-dir", str(synth / "ladder"))
    for f in (synth / "ladder").glob("t*.gff3"):
        assert f.read_text().count("tools=busco_genome") == 1, f.name


def test_end_to_end_with_the_tier_rules(synth):
    gff, rows, settings, _ = combine(synth, "tier", "--busco-candidates", str(synth / "busco.tsv"))
    by_tools = {r["tools"]: r for r in rows}
    assert by_tools["vipsania"]["kept"] == "1"


# ---------------------------------------------------------------- busco_genome_models.py

CODONS = ["GCT", "GAA", "CTG", "AAA", "TTC", "CAG", "GGT", "ACC"]


def _orf(n_codons):
    return "ATG" + "".join(CODONS[i % len(CODONS)] for i in range(n_codons)) + "TAA"


def make_genome(tmp_path: Path):
    """chr1: 200 nt spacer, exon 1 (ATG + 29 codons = 90 nt), intron GT..AG (60 nt), exon 2 (60 codons + TAA)"""
    orf = _orf(89)                                      # 3 + 267 + 3 = 273 nt
    ex1, ex2 = orf[:90], orf[90:]
    intron = "GT" + "C" * 56 + "AG"
    spacer = "CCCTTTCCCTTT" * 17                        # no ATG, stops only in other frames
    seq = spacer[:200] + ex1 + intron + ex2 + spacer[:200]
    (tmp_path / "genome.fa").write_text(">chr1\n" + seq + "\n")
    s1 = 201
    e1 = s1 + len(ex1) - 1
    s2 = e1 + len(intron) + 1
    e2 = s2 + len(ex2) - 1
    return seq, (s1, e1), (s2, e2)


def write_inputs(tmp_path, cds, stop=None, frameshift=0, mp_frameshift=0, status="Single", strand="+"):
    (tmp_path / "full_table.tsv").write_text(
        "Gene\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tIdentity\tFraction\t"
        "Frameshift events\tBest gene\tCodons\n"
        f"111at50557\t{status}\tchr1\t{cds[0][0]}\t{cds[-1][1]}\t{strand}\t500\t100\t0.9\t1.0\t{frameshift}\t"
        "111at50557_7227_0:0001\tx\n")
    lines = [f"chr1\tminiprot\tmRNA\t{cds[0][0]}\t{(stop or cds[-1])[1]}\t500\t{strand}\t.\tID=MP000001;Rank=1;"
             + (f"Frameshift={mp_frameshift};" if mp_frameshift else "") + "Target=111at50557_7227_0:0001 1 90"]
    for a, b in cds:
        lines.append(f"chr1\tminiprot\tCDS\t{a}\t{b}\t100\t{strand}\t0\tParent=MP000001;Rank=1")
    if stop:
        lines.append(f"chr1\tminiprot\tstop_codon\t{stop[0]}\t{stop[1]}\t0\t{strand}\t0\tParent=MP000001;Rank=1")
    (tmp_path / "miniprot.gff").write_text("\n".join(lines) + "\n")


def run_models(tmp_path, *extra):
    cmd = [sys.executable, str(MODELS), "--full-table", str(tmp_path / "full_table.tsv"),
           "--miniprot", str(tmp_path / "miniprot.gff"), "--genome", str(tmp_path / "genome.fa"),
           "--out", str(tmp_path / "models.gff3"), "--report", str(tmp_path / "models.tsv"), *extra]
    r = subprocess.run(cmd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return (tmp_path / "models.gff3").read_text(), list(csv.DictReader(open(tmp_path / "models.tsv"), delimiter="\t"))


def test_a_clean_alignment_becomes_a_model_with_its_stop_codon(tmp_path):
    seq, x1, x2 = make_genome(tmp_path)
    write_inputs(tmp_path, [x1, (x2[0], x2[1] - 3)], stop=(x2[1] - 2, x2[1]))
    gff, rep = run_models(tmp_path)
    assert rep[0]["valid"] == "1" and rep[0]["reason"] == "."
    cds = [ln.split("\t") for ln in gff.splitlines() if "\tCDS\t" in ln]
    assert [(int(f[3]), int(f[4])) for f in cds] == [x1, x2]
    assert "busco=111at50557" in gff


def test_a_missing_start_and_stop_are_found_nearby(tmp_path):
    seq, x1, x2 = make_genome(tmp_path)
    write_inputs(tmp_path, [(x1[0] + 6, x1[1]), (x2[0], x2[1] - 9)])
    gff, rep = run_models(tmp_path)
    assert rep[0]["valid"] == "1" and rep[0]["start_extended_nt"] == "6" and rep[0]["stop_extended_nt"] == "9"
    cds = [ln.split("\t") for ln in gff.splitlines() if "\tCDS\t" in ln]
    assert int(cds[0][3]) == x1[0] and int(cds[-1][4]) == x2[1]


@pytest.mark.parametrize("kw,reason", [
    (dict(frameshift=1), "frameshift"), (dict(mp_frameshift=1), "frameshift"),
])
def test_alignments_with_a_frameshift_are_not_models(tmp_path, kw, reason):
    seq, x1, x2 = make_genome(tmp_path)
    write_inputs(tmp_path, [x1, x2], **kw)
    gff, rep = run_models(tmp_path)
    assert rep[0]["valid"] == "0" and rep[0]["reason"] == reason and "\tmRNA\t" not in gff


def test_a_non_canonical_or_short_intron_is_not_a_model(tmp_path):
    seq, x1, x2 = make_genome(tmp_path)
    write_inputs(tmp_path, [(x1[0], x1[1] + 3), x2])          # the intron then starts with 'CC'
    assert run_models(tmp_path)[1][0]["reason"] in ("splice_site", "cds_length_mod3")
    write_inputs(tmp_path, [x1, x2])
    assert run_models(tmp_path, "--min-intron", "100")[1][0]["reason"] == "short_intron"


def test_only_complete_buscos_are_considered(tmp_path):
    seq, x1, x2 = make_genome(tmp_path)
    write_inputs(tmp_path, [x1, x2], status="Fragmented")
    gff, rep = run_models(tmp_path)
    assert rep == [] and "\tmRNA\t" not in gff


def test_the_minus_strand(tmp_path):
    seq, x1, x2 = make_genome(tmp_path)
    rc = bgm.revcomp(seq)
    (tmp_path / "genome.fa").write_text(">chr1\n" + rc + "\n")
    L = len(seq)
    m1, m2 = (L - x2[1] + 1, L - x2[0] + 1), (L - x1[1] + 1, L - x1[0] + 1)
    write_inputs(tmp_path, [(m1[0] + 3, m1[1]), (m2[0], m2[1] - 6)], strand="-")   # stop and start missing
    gff, rep = run_models(tmp_path)
    assert rep[0]["valid"] == "1", rep
    cds = [ln.split("\t") for ln in gff.splitlines() if "\tCDS\t" in ln]
    assert [(int(f[3]), int(f[4])) for f in cds] == [m1, m2]
