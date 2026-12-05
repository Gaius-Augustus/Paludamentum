"""methods.md: the methods text of a run (lib_nf/methods.nf).

Stub runs check that main.nf writes methods.md and that its citations are
those of the citations.md next to it. The exhaustive run-map tests of the
previous flow (methods_check.nf over thousands of maps) are gone with the
unified HC flow; a tighter per-run check lives here instead.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from test_stub_run import (BOTH_FINDERS, EVIDENCE, GENEFINDER, NEXTFLOW, PROTEINS, assert_ok, fake_stringtie_gtf,
                           run_pipeline)

pytestmark = [
    pytest.mark.nextflow,
    pytest.mark.skipif(NEXTFLOW is None, reason="nextflow executable not found"),
]

TITLE = "# Methods of this Paludamentum run"
CITATION = re.compile(r"\(([^()]*?(?:\b(?:19|20)\d\d[a-z]?|n\.d\.))\)")


def citations_of(text: str) -> list[str]:
    return [c.strip() for group in CITATION.findall(text) for c in group.split(";")]


def short_cite(ref: str) -> str:
    end = ref.find(". ")
    authors = [a.strip() for a in (ref[:end] if end > 0 else ref).split(",") if a.strip()]
    et_al = authors and authors[-1] == "et al"
    if et_al:
        authors = authors[:-1]
    def surname(author: str) -> str:
        parts = author.split()
        return " ".join(parts[:-1]) if len(parts) > 1 else author
    if et_al or len(authors) > 2:
        names = f"{surname(authors[0])} et al."
    elif len(authors) == 2:
        names = f"{surname(authors[0])} & {surname(authors[1])}"
    else:
        names = surname(authors[0])
    years = re.findall(r"\. ((?:19|20)\d\d)[;.]", ref)
    return f"{names}, {years[-1] if years else 'n.d.'}"


def citations_md_shorts(text: str) -> set[str]:
    shorts = set()
    for line in text.splitlines():
        if not line.startswith("- **"):
            continue
        m = re.search(r" \(cited as ([^()]+)\)$", line)
        if m:
            shorts.add(m.group(1))
            continue
        ref = line[line.index("). ") + 3:].rsplit(" ", 1)[0]
        shorts.add(short_cite(ref))
    return shorts


def check_format(text: str) -> None:
    assert text.startswith(TITLE + "\n\n"), text[:200]
    assert text.endswith("\n") and not text.endswith("\n\n"), repr(text[-50:])
    paragraphs = text[len(TITLE) + 2:-1].split("\n\n")
    assert paragraphs and all(p and "\n" not in p for p in paragraphs), text
    for p in paragraphs:
        assert not p.startswith(("#", "- ", "* ", "1. ")), p
    for bad in ("null", "None", "[]", "${", "http", "](", "  ", " .", " ,", "..", "unknown"):
        assert bad not in text, (bad, text)
    assert all(m == "*ab initio*" for m in re.findall(r"\*?ab initio\*?", text)), text
    assert text.count("`") % 2 == 0, text


def methods_and_citations(tmp_path: Path) -> tuple[str, str]:
    out = tmp_path / "out"
    return (out / "methods.md").read_text(), (out / "citations.md").read_text()


def check_stub_run(tmp_path: Path) -> str:
    methods, citations = methods_and_citations(tmp_path)
    check_format(methods)
    cited = set(citations_of(methods))
    assert cited and cited <= citations_md_shorts(citations), cited - citations_md_shorts(citations)
    return methods


SPLIT = "shared no CDS base with a selected gene were selected again"


def test_stub_run_combined_rnaseq(tmp_path: Path) -> None:
    """Evidence mode: both gene finders, both ORF callers, combine_genesets."""
    params = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"], **EVIDENCE["rnaseq"]}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert "methods.md" in published
    methods = check_stub_run(tmp_path)
    assert "in mode `rnaseq`" in methods
    for phrase in ("Tiberius", "Vipsania", "StringTie", "miniprot", "TD2", "Drusilla"):
        assert phrase in methods, phrase
    # default selection: the classifier; the stub models' clade (Vipsania model Fungi) has classifier_clade
    # fungi in the HC table, so the t_locus of the classifier model (0.25) applies, not the unknown-clade one
    assert "gradient-boosted tree classifier" in methods and "reached a tier" not in methods
    assert "if its probability reached 0.25 (0.10 on a fragmented assembly, " in methods
    assert "outside the training clades" not in methods
    assert "further models of the locus if theirs reached 0.25" in methods
    # the fragmented-assembly rule of the evidence classifier with Tiberius (defaults: 100 sequences, 0.10 as printed from base.config)
    assert "(0.10 on a fragmented assembly, one whose L50 exceeds 100 sequences;" in methods
    assert "intermediate/combined.settings.tsv" in methods
    # the protein rescue (defaults of base.config: 0.9 coverage, 0.5 of the introns)
    assert ("a locus below the threshold was kept all the same if one of its models had at least two CDS exons, "
            "a best DIAMOND hit covering at least 0.9 of the model and of the protein, and protein hints for at "
            "least 0.5 of its introns") in methods
    # the DIAMOND rescue (defaults of base.config: 0.8 coverage, 3 taxa, P 0.15)
    assert ("a locus below the threshold was also kept if one of its models had a best DIAMOND hit covering at "
            "least 0.8 of the model and of the protein, hits in at least 3 taxa and a probability of at least "
            "0.15") in methods
    # the RNA-Seq rescue (defaults of base.config: 2 introns, all supported, 1.0 of the CDS covered, P 0.10)
    assert ("a locus below the threshold was also kept if one of its models had at least 2 introns, all supported "
            "by RNA-Seq, at least 1.0 of its CDS covered by reads and a probability of at least 0.10 "
            "(the most probable such model), unless one of its models qualified for the protein or the DIAMOND "
            "rescue") in methods
    assert ("0.15 (the most probable such model), unless one of its models qualified for the protein "
            "rescue") in methods
    # the ladder is on by default: the precision rule with 0.5 points, the lower thresholds of the default ladder
    assert ("or a lower threshold (0.2, 0.15, 0.1, 0.05, 0.03, 0.02, 0.01) chosen by the intron hints: the lowest "
            "one whose gene set's introns had a precision at most 0.5 points below that at the model's "
            "threshold, against the RNA-Seq intron hints with at least two reads") in methods
    assert "highest F1" not in methods


def test_stub_run_combined_clade_outside_the_classifier(tmp_path: Path) -> None:
    """A clade not in the HC table (Stramenopiles) gets the conservative locus threshold 0.3 and says so."""
    params = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": {"model": "Stramenopiles"}, **EVIDENCE["rnaseq"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "if its probability reached 0.3 (the threshold for clades outside the training clades" in methods
    assert "if its probability reached 0.25" not in methods    # the model's locus threshold (its isoform one is 0.25 too)


def test_stub_run_combined_tiberius_mesangiospermae(tmp_path: Path) -> None:
    """Tiberius target_species Mesangiospermae (classifier_clade embryophyta) is a known clade; it wins
    over the Vipsania model (Stramenopiles, not in the table)."""
    cfg = tmp_path / "angiosperms.yaml"
    cfg.write_text('target_species: "Mesangiospermae"\n')
    params = {"tiberius": {"model_cfg": str(cfg)}, "vipsania": {"model": "Stramenopiles"}, **EVIDENCE["rnaseq"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "if its probability reached 0.25 (0.10 on a fragmented assembly, " in methods
    assert "outside the training clades" not in methods


def test_stub_run_combined_standard_thresholds_clade(tmp_path: Path) -> None:
    """Chlorophyta is in the HC table with standard_thresholds (no classifier_clade): not a new clade, so the
    t_locus of the classifier model (0.25) applies and the log names standard_thresholds."""
    params = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": {"model": "Chlorophyta"}, **EVIDENCE["rnaseq"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "if its probability reached 0.25 (0.10 on a fragmented assembly, " in methods
    assert "outside the training clades" not in methods
    assert "standard_thresholds" in proc.stdout


def test_stub_run_combined_tiberius_bacillariophyta(tmp_path: Path) -> None:
    """Tiberius target_species Bacillariophyta (standard_thresholds) wins over the Vipsania model
    (Stramenopiles, not in the table): standard thresholds, no unknown-clade note."""
    cfg = tmp_path / "diatoms.yaml"
    cfg.write_text('target_species: "Bacillariophyta"\n')
    params = {"tiberius": {"model_cfg": str(cfg)}, "vipsania": {"model": "Stramenopiles"}, **EVIDENCE["rnaseq"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "if its probability reached 0.25 (0.10 on a fragmented assembly, " in methods
    assert "outside the training clades" not in methods


def test_stub_run_combined_rules_and_thresholds(tmp_path: Path) -> None:
    """combine.classifier = false: the tier rules are described; combine.t_locus overrides the model's."""
    base = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"], **EVIDENCE["rnaseq"]}
    proc, _ = run_pipeline(tmp_path, {**base, "combine": {"classifier": False}})
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "reached a tier of 4" in methods
    assert "classifier" not in methods
    assert SPLIT in methods                         # the locus split applies to the tier rules as well
    other = tmp_path / "t"
    other.mkdir()
    proc, _ = run_pipeline(other, {**base, "combine": {"t_locus": 0.4}})
    assert_ok(proc)
    methods = check_stub_run(other)
    assert "if its probability reached 0.4," in methods
    assert "all supported by RNA-Seq" in methods and "was also kept if one of its models had a best DIAMOND" in methods
    assert "fragmented assembly" not in methods and "combined.settings.tsv" not in methods  # t_locus overrides it
    # the rescue is independent of t_locus; switched off with combine.rescue_protein_cov = null
    assert "kept all the same" in methods and "all supported by RNA-Seq" in methods
    third = tmp_path / "r"
    third.mkdir()
    proc, _ = run_pipeline(third, {**base, "combine": {"rescue_protein_cov": None}})
    assert_ok(proc)
    methods = check_stub_run(third)
    assert "if its probability reached 0.25" in methods and "kept all the same" not in methods
    assert "was also kept if one of its models had a best DIAMOND hit" in methods   # independent of the protein rescue
    assert "all supported by RNA-Seq" in methods                                      # and of the RNA-Seq rescue
    # each rescue is switched off by null; the DIAMOND and the RNA-Seq rescues by their own setting
    fourth = tmp_path / "off"
    fourth.mkdir()
    proc, _ = run_pipeline(fourth, {**base, "combine": {"rescue_diamond_cov": None, "rescue_rna_introns": None}})
    assert_ok(proc)
    methods = check_stub_run(fourth)
    assert "kept all the same" in methods
    assert "was also kept" not in methods and "all supported by RNA-Seq" not in methods
    fifth = tmp_path / "rna"
    fifth.mkdir()
    proc, _ = run_pipeline(fifth, {**base, "combine": {"rescue_rna_introns": 3, "rescue_rna_cov": 0.8,
                                                      "rescue_rna_p": 0.2}})
    assert_ok(proc)
    methods = check_stub_run(fifth)
    assert ("had at least 3 introns, all supported by RNA-Seq, at least 0.8 of its CDS covered by reads and a "
            "probability of at least 0.2 (the most probable such model)") in methods
    # the locus split is on by default ('cds'); 'span' and null change the text
    assert SPLIT in methods
    for name, value, text in (("s", "span", "did not overlap with a selected gene"), ("n", None, None)):
        d = tmp_path / name
        d.mkdir()
        proc, _ = run_pipeline(d, {**base, "combine": {"split_loci": value}})
        assert_ok(proc)
        methods = check_stub_run(d)
        if text:
            assert text in methods
        else:
            assert "selected again" not in methods


def test_stub_run_rnaseq_without_tiberius(tmp_path: Path) -> None:
    """Vipsania as the only ab initio gene set: three gene sets, the classifier for runs without Tiberius,
    no Tiberius anywhere in the methods or the references."""
    params = {"vipsania": {"model": "Nematoda"}, **EVIDENCE["rnaseq"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "Genes were predicted *ab initio* with Vipsania" in methods
    assert "The three gene sets (Vipsania, revised TD2, Drusilla) were integrated" in methods
    assert "gradient-boosted tree classifier for runs without Tiberius" in methods
    assert SPLIT in methods
    assert "RNA and protein features" in methods
    # thresholds of the model, which also apply to clades outside the HC table (Nematoda)
    assert "if its probability reached 0.225" in methods
    assert "fragmented assembly" not in methods     # the fragmented threshold is for the classifier with Tiberius
    # the rescues apply with the classifier in every mode with transcripts, also without Tiberius
    assert "a locus below the threshold was kept all the same if one of its models had at least two CDS exons" in methods
    assert "a locus below the threshold was also kept if one of its models had a best DIAMOND hit" in methods
    assert ("a locus below the threshold was also kept if one of its models had at least 2 introns, all supported "
            "by RNA-Seq") in methods
    assert "further models of the locus if theirs reached 0.25" in methods      # t_iso of the Vipsania model
    assert "further models of the locus if theirs reached 0.3" not in methods
    # Tiberius is named only as the gene set the classifier was trained without, never as a run tool
    for phrase in ("predicted *ab initio* with Tiberius", "(Tiberius, Vipsania", "Tiberius-only", "drop-lone-single-exon"):
        assert phrase not in methods, phrase
    citations = (tmp_path / "out" / "citations.md").read_text()
    assert "**Vipsania**" in citations and "**Tiberius**" not in citations and "gene finder: vipsania" in citations


def test_stub_run_stringtie_without_reads(tmp_path: Path) -> None:
    """A given assembly without reads: the methods say that the intron hints and the coverage track were
    derived from the assembly, and the integration and the gene support count RNA evidence."""
    params = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"], **PROTEINS,
              "stringtie": fake_stringtie_gtf(tmp_path)}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "in mode `rnaseq` (with protein evidence and transcript assemblies)" in methods
    assert "was used as the transcript assembly; no reads were aligned." in methods
    assert "Intron hints were derived from the assembly" in methods
    assert "a coverage track from the coverage values of its exons" in methods
    assert "the intron hints and the coverage track derived from the assembly were used" in methods
    assert "RNA and protein features" in methods
    assert "the hints of the run were the protein hints and the intron hints of the assembly" in methods
    assert "supported by RNA-Seq and protein hints were counted" in methods
    for phrase in ("bam2hints", "genomecov", "HISAT2", "no coverage track and no intron hints"):
        assert phrase not in methods, phrase


def test_stub_run_proteins_combined(tmp_path: Path) -> None:
    """Protein-only mode: both gene finders and combine_genesets.py with the protein-only classifier,
    no transcript steps in the text."""
    cfg = tmp_path / "vertebrates.yaml"
    cfg.write_text('target_species: "Vertebrata"\n')
    params = {"tiberius": {"model_cfg": str(cfg)}, "vipsania": BOTH_FINDERS["vipsania"], **EVIDENCE["proteins"]}
    proc, published = run_pipeline(tmp_path, params)
    assert_ok(proc)
    assert "methods.md" in published
    methods = check_stub_run(tmp_path)
    assert "in mode `proteins` (with protein evidence)" in methods
    for phrase in ("Tiberius", "Vipsania", "miniprot", "DIAMOND", "two *ab initio* gene sets (Tiberius, Vipsania)",
                   "gradient-boosted tree classifier for runs without transcript evidence",
                   "without transcript evidence no ORF caller ran"):
        assert phrase in methods, phrase
    for phrase in ("StringTie", "TD2", "Drusilla", "bedtools", "bam2hints", "RNA and protein features", "UTR"):
        assert phrase not in methods, phrase
    # the protein-only model's thresholds (Vertebrata has classifier_clade vertebrates: no unknown-clade threshold)
    # the ladder (on by default) follows the model's threshold
    assert "if its probability reached 0.2 or a lower threshold (0.2, 0.15, " in methods
    assert "precision at most 0.5 points below that at the model's threshold" in methods
    assert "fragmented assembly" not in methods     # only the classifier with Tiberius and transcript evidence
    assert "kept all the same" not in methods
    assert "was also kept" not in methods           # no rescue without transcripts (any kind)
    assert "further models of the locus if theirs reached 0.3" in methods
    assert SPLIT in methods                         # every mode, not only the classifier with Tiberius
    assert "outside the training clades" not in methods
    assert "reduced to the proteins of 13 species" in methods
    assert "the genus and species in front of the identifiers of reference proteomes" in methods
    citations = (tmp_path / "out" / "citations.md").read_text()
    for tool in ("Tiberius", "Vipsania", "miniprot", "DIAMOND"):
        assert f"**{tool}**" in citations, tool
    for tool in ("StringTie", "TD2", "Drusilla", "PSAURON"):
        assert f"**{tool}**" not in citations, tool


def test_stub_run_proteins_no_species_reduction(tmp_path: Path) -> None:
    cfg = tmp_path / "vertebrates.yaml"
    cfg.write_text('target_species: "Vertebrata"\n')
    params = {"tiberius": {"model_cfg": str(cfg)}, "vipsania": BOTH_FINDERS["vipsania"],
              "protein_top_species": 0, **EVIDENCE["proteins"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "reduced to the proteins of" not in methods


def test_stub_run_proteins_tier_rules(tmp_path: Path) -> None:
    """combine.classifier_proteins = false: the tier rules are described, without RNA rules."""
    params = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"],
              "combine": {"classifier_proteins": False}, **EVIDENCE["proteins"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "reached a tier of 4" in methods and "classifier" not in methods
    assert "adjusted the tier with protein and DIAMOND features" in methods
    assert SPLIT in methods


def test_stub_run_abinitio_both_models(tmp_path: Path) -> None:
    """The ab initio combination: both gene finders and combine_genesets.py without evidence; the methods
    describe the evidence-free classifier at 0.30 / 0.25 and cite no evidence tool."""
    params = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "in mode `abinitio` (without extrinsic evidence)" in methods
    assert "A second set of *ab initio* predictions was made with Vipsania" in methods
    assert "integrated by `combine_genesets.py` without extrinsic evidence" in methods
    assert "gradient-boosted tree classifier for runs without evidence" in methods
    assert "if its probability reached 0.3, and further models of the locus if theirs reached 0.25" in methods
    assert SPLIT in methods
    for phrase in ("miniprot", "DIAMOND", "StringTie", "TD2", "Drusilla", "hints", "UTR"):
        assert phrase not in methods, phrase
    citations = (tmp_path / "out" / "citations.md").read_text()
    for tool in ("Tiberius", "Vipsania", "GffRead", "GenomeTools"):
        assert f"**{tool}" in citations, tool
    for tool in ("miniprot", "DIAMOND", "StringTie", "TD2", "Drusilla"):
        assert f"**{tool}**" not in citations, tool


def test_stub_run_ab_initio_vipsania(tmp_path: Path) -> None:
    proc, _ = run_pipeline(tmp_path, GENEFINDER["vipsania"])
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert "in mode `abinitio`" in methods
    assert "Vipsania" in methods
    assert "miniprot" not in methods and "Tiberius" not in methods


DRUSILLA_ALL = "Drusilla predicted the ORFs of the assembled transcripts"
DRUSILLA_FILTERED = "For Drusilla, assembled transcripts were pre-filtered by length, StringTie coverage and TPM; "


def test_stub_run_methods_drusilla_gets_all_transcripts_by_default(tmp_path: Path) -> None:
    params = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"], **EVIDENCE["rnaseq"]}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert DRUSILLA_ALL in methods and "pre-filtered" not in methods
    assert "scanning both strands of transcripts without an assembled strand" in methods
    assert "and isoforms whose CDS was a subsequence of another were collapsed." in methods


def test_stub_run_methods_drusilla_filter_transcripts(tmp_path: Path) -> None:
    params = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"], **EVIDENCE["rnaseq"],
              "drusilla": {"filter_transcripts": True}}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert DRUSILLA_FILTERED + "Drusilla predicted their ORFs" in methods and DRUSILLA_ALL not in methods
    assert "scanning both strands of transcripts without an assembled strand" in methods


@pytest.mark.parametrize("drusilla,both_strands", [
    ({"filter_transcripts": True, "drop_unstranded": True}, False),   # the filter drops them
    ({"drop_unstranded": True}, True),                                  # no filter: no effect, both strands stay
])
def test_stub_run_methods_drop_unstranded_needs_the_filter(drusilla: dict, both_strands: bool, tmp_path: Path) -> None:
    params = {"tiberius": BOTH_FINDERS["tiberius"], "vipsania": BOTH_FINDERS["vipsania"], **EVIDENCE["rnaseq"],
              "drusilla": drusilla}
    proc, _ = run_pipeline(tmp_path, params)
    assert_ok(proc)
    methods = check_stub_run(tmp_path)
    assert ("scanning both strands of transcripts without an assembled strand" in methods) == both_strands
