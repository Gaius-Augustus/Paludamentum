# Evidence and integration steps (combined HC flow)

This page describes steps 1 to 4 of the [overview](../README.md#what-the-pipeline-does)
in technical detail: the tools and options of each step, the integration with
`bin/combine_genesets.py`, the selection models of the modes and the clade
table. Step 5 is described in [postprocessing.md](postprocessing.md).

<p align="center">
  <img src="../figures/combined_flow.svg" alt="Combined HC-gene step: Tiberius and Vipsania predict genes on the genome; StringTie assembles one transcript set from the reads; TD2 (with shorten + classify + revise) and Drusilla predict ORFs on it; DIAMOND runs on all four protein sets; bedtools genomecov writes the coverage, bam2hints the introns; combine_genesets.py integrates everything into combined.gff3" width="100%">
</p>

## Steps of a run with evidence

1. ***Ab initio* predictions.** Both gene finders run in parallel: Tiberius
   on genome chunks, and Vipsania with `--finetune` on the whole genome
   (default on; one GPU task). An existing Tiberius or Vipsania prediction
   (`--result`) is used instead of running that gene finder, see
   [Existing predictions](../README.md#existing-predictions).
2. **Protein evidence.** Proteins (FASTA files and/or OrthoDB v12
   partitions) are aligned with miniprot, scored with
   miniprot-boundary-scorer, and converted to hints with miniprothint. For
   very large protein databases the Tiberius *ab initio* proteins are used to
   select the most relevant source species first (DIAMOND).
3. **Transcript evidence.** Short reads are aligned with HISAT2, Iso-Seq reads
   with minimap2. Libraries with a low alignment rate are dropped. The
   library strandedness of every short-read BAM is recovered before the
   assembly (`strand_fix`, on by default). One StringTie assembly of all
   reads is made (`stringtie`, `stringtie -L` or `stringtie --mix`). An
   existing StringTie assembly (`--stringtie`) is used instead, see
   [Existing StringTie assemblies](../README.md#existing-stringtie-assemblies).
   Each read type can also come as BAM files (`rnaseq_bam`, `isoseq_bam`)
   or as its own assembly (`rnaseq_stringtie`, `isoseq_stringtie`); a mixed
   run with a given assembly uses the short-read and the Iso-Seq assembly
   side by side, see [parameters.md](parameters.md#stringtie-assemblies).
4. **Combined high-confidence genes.** Two ORF callers run on the StringTie
   assembly: TD2 (with `TD2.LongOrfs`, `TD2.Predict`, then two auxiliary
   DIAMOND passes and `revise_pep.py` for the partial-ORF rescue; the
   revised ORFs are mapped back to the genome with
   `cdna_alignment_orf_to_genome_orf.pl`) and Drusilla (`drusilla annotate` on all
   transcripts, the same input as TD2, with the Drusilla model of all clades;
   an optional length, coverage and TPM filter is `drusilla.filter_transcripts`, see
   [drusilla_flow.md](drusilla_flow.md)). DIAMOND runs on the proteins of
   all four gene sets (Tiberius, Vipsania, revised TD2, Drusilla).
   `bedtools genomecov -bg -split` writes a read-depth bedGraph, and
   `bam2hints --intronsonly` plus `filterIntronsFindStrand.pl` writes intron
   hints. `bin/combine_genesets.py` integrates the four gene sets, the four
   DIAMOND tables, miniprot alignments and miniprothint hints, the bedGraph
   and the introns into one GFF3 (`intermediate/combined.gff3`), which the
   post-processing turns into `paludamentum.gff3`.

The same flow runs for every clade. The clade of the gene finder model only
decides two switches of `combine_genesets.py`, see
[Clade table](#clade-table).

## Integration step by step

Steps of the combined HC flow (the default run; the other modes leave out the inputs they do not have):

1. One StringTie assembly of all reads (short, Iso-Seq with `-L`, or both
   with `--mix`). A `--stringtie` assembly made outside the pipeline is
   used as it is; it must carry the `cov` and `TPM` attributes. The one
   assembly is not passed through `stringtie --merge` (only the GFF3 that
   TD2 needs is written from it); several assemblies would be merged.
2. **Drusilla** filters the StringTie assembly (length, coverage, TPM) and
   predicts the ORFs of the kept transcripts with the one Drusilla model of
   all clades (`drusilla_model`, bundled with Drusilla). Isoforms whose CDS
   is a subsequence of another one are collapsed.
3. **TD2** predicts ORFs on the full StringTie assembly. ORFs are then
   shortened to their first methionine where incomplete,
   `CDS_CLASSIFY_AND_REVISE` runs two auxiliary DIAMOND passes to decide
   whether to keep the original or the trimmed start, and the revised ORFs
   are mapped back to the genome with
   `cdna_alignment_orf_to_genome_orf.pl`.
4. For each of the four gene sets (Tiberius, Vipsania, revised TD2,
   Drusilla), `PROTEIN_FROM_GFF` extracts proteins with gffread (`-S`:
   internal stops are written as `*`, which DIAMOND accepts).
   `bin/check_internal_stops.py` writes a `WARN` line to the run log when
   more than 5% of a gene set's proteins have an internal stop. The usual
   cause is wrong CDS phases in a reused `<tool>.result`, which
   `bin/fix_cds_phases.py` repairs; the run continues.
   `DIAMOND_BLASTP_FULL` searches the proteins against the protein database with
   the 14-column outfmt (`qseqid sseqid pident length mismatch gapopen
   qstart qend sstart send evalue bitscore qlen slen`). It reads GFF3 and
   GTF (the Drusilla ORFs) and keeps at most 10 isoforms per gene; an
   isoform beyond the cap has no DIAMOND hit. The same step drops malformed
   transcripts (CDS parts of one transcript that overlap, or a feature with
   start beyond end) and names them in a warning on stderr, because gffread
   0.12.7 corrupts its heap on them. This affects only the protein extraction:
   the gene set handed to the combiner is unchanged, so such a transcript has
   no protein and no DIAMOND hit.
5. `bedtools genomecov -ibam BAM -bg -split | gzip > rna_cov.bg.gz` writes
   the read-depth bedGraph, and `bam2hints --intronsonly` plus
   `filterIntronsFindStrand.pl` writes the intron hints. In mixed mode both
   intron hint files (short reads and Iso-Seq) go to `combine_genesets.py`,
   which sums them per intron. pyVARUS directories and a `--stringtie`
   assembly without reads have no BAM: `combine_genesets.py` then runs
   without `--coverage` (pyVARUS hints are still used). Transcripts of
   full-length reads (`chains`, or in mixed mode the `stringtie -L` assembly
   of the Iso-Seq reads alone) go to `combine_genesets.py --chains`; the ORF
   callers do not see them.
6. `combine_genesets.py` integrates all of the above. By default
   (`combine.classifier = "${projectDir}/conf/combiner_classifier_v1.json"`)
   it runs in classifier mode: the candidate pool is built as with
   `--keep-all` (every unique CDS structure, all tier rules off), and a
   gradient-boosted tree model (400 trees of depth 3, exported to JSON,
   evaluated with numpy; scikit-learn is not needed at run time) gives each
   candidate P(structure = reference CDS) from 47 features of the report
   (tools, structure, locus context, RNA-Seq intron and coverage evidence,
   DIAMOND and miniprot protein evidence; no clade input). Per locus the
   best candidate is the primary if its P reaches the locus threshold
   (0.25, or 0.10 for a fragmented assembly, see
   [Fragmented assemblies](#fragmented-assemblies)); a locus below the
   threshold is still kept if a multi-exon candidate has a full-length
   protein hit and protein hints for its introns, or a candidate has a
   near full-length DIAMOND hit with hits in several taxa and P >= 0.15, or a
   candidate has at least two introns, all supported by RNA-Seq, a fully
   covered CDS and P >= 0.10 (see [Protein rescue](#protein-rescue),
   [DIAMOND rescue](#diamond-rescue) and [RNA-Seq rescue](#rna-seq-rescue));
   further candidates are
   isoforms if P reaches 0.25; candidates that share no CDS with the gene
   are selected again as genes of their own (see
   [Locus split](#locus-split)). The `reason`
   column of the report is `primary`, `primary_protein_rescue`,
   `primary_diamond_rescue`, `primary_rna_rescue`, `primary_split`, `isoform_classifier`,
   `isoform_rejected`, `locus_below_min` or `dropped_lone_single_exon`, and
   the last column is `p_classifier`. With `combine.classifier = false` the
   tier rules apply (merging, clustering, tiering with the four tool sets,
   RNA / protein / DIAMOND adjustments; `combine.min_locus` is the minimum
   tier of a locus); see [drusilla_flow.md](drusilla_flow.md) and
   `combine_genesets.py --help`. The full-length transcript evidence
   (`--chains`, mixed and Iso-Seq runs) is not a model feature (no training
   species has long reads); in classifier mode it raises the log-odds of a
   structure whose CDS chain lies in one full-length transcript by 1.5
   (`--chain-logit-full`).

## Selection models of the modes

All selection models are gradient-boosted trees of the same recipe, trained
on the keep-all candidate pools of the same 15 species (4 insects, 7 fungi,
2 vertebrates, 2 plants) with gffcompare labels. They differ in the features
that the inputs of the mode provide. The models are clade-agnostic.

| Run | Parameter | File | Features | Thresholds (locus / isoform) |
| --- | --- | --- | --- | --- |
| default run and modes `isoseq`, `mixed` | `combine.classifier` | `conf/combiner_classifier_v1.json` | 47: tools, structure, locus context, RNA-Seq intron and coverage evidence, DIAMOND and miniprot protein evidence | 0.25 / 0.25 (locus 0.30 for a clade outside the clade table; 0.10 on a fragmented assembly, see below); protein, DIAMOND and RNA-Seq rescue of loci below the locus threshold and locus split, see below |
| mode `proteins` | `combine.classifier_proteins` | `conf/combiner_classifier_protonly_v1.json` | 41: no RNA-Seq features | 0.20 / 0.30 (locus 0.30 for a clade outside the clade table) |
| evidence mode without a Tiberius model | `combine.classifier_vipsania` | `conf/combiner_classifier_vipsania_v1.json` | as the default, without the Tiberius gene set | 0.225 / 0.25; protein, DIAMOND and RNA-Seq rescue and locus split, see below |
| mode `abinitio` with both models | `combine.classifier_abinitio` | `conf/combiner_classifier_abinitio_v1.json` | 18: tools, structure and locus context only | 0.30 / 0.25 |

- **Mode `proteins`.** `combine_genesets.py` receives the Tiberius and
  Vipsania gene sets, their two DIAMOND tables and the miniprot and
  miniprothint evidence: no StringTie assembly, no ORF callers, no coverage
  track and no intron hints. `combine.classifier_proteins = false` selects
  with the tier rules, whose RNA rules stay off. `combine.t_locus` sets
  another locus threshold.
- **Evidence mode without a Tiberius model.** Vipsania (fine-tuned on the
  genome by default) is the only *ab initio* gene set, its proteins select
  the species of a large protein database, and `combine_genesets.py`
  integrates three gene sets (Vipsania, revised TD2, Drusilla). The RNA-Seq
  multiplicity is normalised by the median over the structures that all
  tools of the run predicted (three here, four with Tiberius).
- **Mode `abinitio` with both models.** `combine_genesets.py` integrates the
  two predictions without any evidence: no protein database, no DIAMOND, no
  miniprot, no transcripts.

## Fragmented assemblies

In the evidence-mode classifier run with a Tiberius model,
`combine_genesets.py` reads the genome (`--genome`), computes the number of
sequences, length, N50 and L50 (the number of the longest sequences that hold
half of the genome) and, if the L50 exceeds `combine.fragmented_l50` (100),
uses `combine.t_locus_fragmented` (0.10) as locus threshold. Many genes of a
fragmented assembly have only partial models whose low P would cost the whole
locus. Precedence: `combine.t_locus`, then the fragmented threshold, then the
0.30 of a clade new to the classifier (`--unknown-clade`), then the model's.
`combine.fragmented_l50 = null` switches the rule off. The isoform threshold
is unchanged. The other modes and models do not use the rule.

Evidence (Nov 2026, replay of the selection against NCBI RefSeq): two
fragmented assemblies (L50 639 and 1939) gained +0.11 and +0.08 gene-level F1
at 0.10, with exact-CDS F1 unchanged (+0.008, +0.005). Fifteen contiguous
assemblies (L50 <= 33) gain little from a lower threshold (at most +0.03 at
0.15) and lose exact-CDS F1 at 0.10 (-0.01 to -0.07). No benchmark assembly
has an L50 above 56.

## Protein rescue

The classifier's P estimates an exact match to the reference CDS. A conserved
gene whose only model is imperfect (typically predicted by one gene finder
alone, with partial RNA-Seq support) can therefore stay below the locus
threshold and be missing from the gene set, which shows as lower BUSCO
completeness. In classifier mode, a locus whose best candidate stays below the
locus threshold is kept all the same if one of its candidates has

- at least two CDS exons,
- a best DIAMOND hit that covers at least `combine.rescue_protein_cov` (0.9) of
  the candidate and of the protein (report columns `dmd_qcov`, `dmd_tcov`), and
- protein hints for at least `combine.rescue_protein_introns` (0.5) of its
  introns (report column `prot_intron_frac`).

The candidate with the highest P among those becomes the primary transcript
(`reason` = `primary_protein_rescue`); the other candidates of the locus follow
the isoform threshold as usual. Missing evidence never qualifies a candidate.
Genomes with few introns per gene gain little, because the rule needs a
multi-exon candidate.

Scope: the classifier of every mode with transcripts, with or without a
Tiberius model (the fragmented-assembly threshold keeps its narrower scope, the
evidence modes with Tiberius); measured only with Tiberius. Not used in mode
`proteins`, in the ab initio combination or with the tier rules.
The rule acts in addition to whichever locus threshold applies (`combine.t_locus`,
fragmented, unknown clade or the model's). `combine.rescue_protein_cov = null`
switches it off. The script `combine_genesets.py` has it off by default
(`--rescue-protein-cov C`, `--rescue-protein-introns F`); the pipeline passes
both options.

Evidence (Nov 2026, 36 benchmark species, C = 0.9, F = 0.5): BUSCO
completeness +1.1 points on average (vertebrates +1.5); exact-match gene-level
F1 -0.3 (sensitivity +0.5, precision -1.2); exon-level F1 +1.7. Without the
intron condition the rule cost more precision (gene F1 -0.8), because
single-exon candidates with a full-length hit that overlap no reference gene
were let in. An intron share of 0.75 kept less of the BUSCO gain (+0.7).

## DIAMOND rescue

The protein rescue needs a multi-exon candidate with protein hints for its
introns. The DIAMOND rescue has no intron condition and asks instead for hits
in several taxa and a minimum P. In the same scope as the protein rescue, a
locus whose best candidate stays below the locus threshold is also kept if one
of its candidates has

- a best DIAMOND hit that covers at least `combine.rescue_diamond_cov` (0.8)
  of the candidate and of the protein (`dmd_qcov`, `dmd_tcov`),
- DIAMOND hits in at least `combine.rescue_diamond_taxa` (3) taxa
  (`dmd_n_taxa`), and
- P >= `combine.rescue_diamond_p` (0.15), a lower locus threshold for models
  of conserved proteins.

Single-exon candidates qualify. A candidate of the protein rescue goes
first (the one with the highest P), else the DIAMOND candidate with the
highest P becomes the primary transcript (`reason` = `primary_diamond_rescue`,
or `primary_protein_rescue`). Missing
evidence never qualifies a candidate. `combine.rescue_diamond_cov = null`
switches it off; `combine_genesets.py` has it off by default
(`--rescue-diamond-cov C`, `--rescue-diamond-taxa N`, `--rescue-diamond-p P`).

Evidence (Nov 30 2026, replay of the combine step of the benchmark species,
together with the isoform threshold of `combiner_classifier_v1.json`, lowered
from 0.30 to 0.25 at the same time): rescue alone gene F1 -0.06, transcript F1
+0.02, BUSCO +0.15, genes +1.2%; isoform threshold 0.25 alone gene F1 +0.36,
transcript F1 +0.13, no new genes; both (36 species) gene F1 +0.30, transcript
F1 +0.15, BUSCO +0.14, genes +1.0%. On eight vertebrate assemblies with low
completeness the rescue gave BUSCO +0.3 to +2.1 and OMArk missing -0.5 to -2.6.

## RNA-Seq rescue

In the same scope as the protein and DIAMOND rescues, a locus whose best
candidate stays below the locus threshold is also kept if one of its candidates
has

- at least `combine.rescue_rna_introns` (2) introns, all supported by RNA-Seq
  (report column `rna_frac` = 1),
- at least `combine.rescue_rna_cov` (1.0) of its CDS covered by reads
  (`rna_cov`), and
- P >= `combine.rescue_rna_p` (0.10).

A locus takes a candidate of the protein rescue first, else one of the
DIAMOND rescue, else the RNA-Seq candidate with the highest P as the primary
transcript (`reason` = `primary_rna_rescue`; a candidate that also qualifies
for the protein or DIAMOND rescue keeps that reason). An RNA-supported
candidate is often a partial model cut at a transcript boundary, with a higher
P than the full-length, protein-supported model of the locus; when the
candidate with the highest P of any rescue was taken, the protein-supported
model was rejected as an isoform (vertebrate pilot replay, Dec 2026,
GCA_025169545.1: 130 of the 135 BUSCOs no longer complete).
Missing evidence (a run without intron hints or without a coverage track)
never qualifies a candidate. `combine.rescue_rna_introns = null` switches it
off; `combine_genesets.py` has it off by default (`--rescue-rna-introns N
--rescue-rna-cov C --rescue-rna-p P`) and needs `--introns` and `--coverage`.

Evidence (Dec 2026, benchmark of 37 species, offline simulation on the labelled
candidates of the reported gene sets, default mode with Tiberius): the RNA-Seq
rescue alone genes +1.0%, gene sensitivity +0.24, gene precision -0.47, gene
F1 -0.07; 28% of the rescued genes match a reference gene exactly.
Together with the DIAMOND rescue: genes +2.2%, gene F1 -0.13, transcript F1
0.00; with the isoform threshold 0.25 as well: gene F1 +0.28, transcript F1
+0.13. All four together (DIAMOND rescue, RNA-Seq rescue, isoform threshold
0.25 and the threshold ladder with the precision rule) in the default mode:
genes +5.5%, gene sensitivity +1.6, gene precision -2.3, gene F1 -0.24,
transcript F1 -0.10.

## Locus split

Loci are clusters of candidates whose CDS spans overlap on the same strand,
and the selection keeps one gene per cluster: a primary transcript and,
as its isoforms, further candidates (classifier: P >= t_iso; tier rules:
the isoform rules). Because the spans chain,
one long model (typically a gene finder's fusion of neighbouring genes, or a
model that spans a gene nested in its intron) joins several genes into one
cluster. Without the split only one of them was kept, and the others were
rejected or, worse, kept as "isoforms" of a gene they share no sequence with,
so that one gene ID held several genes.

With `combine.split_loci`, after a cluster's gene is selected (primary and
isoforms as above), the candidates that share no CDS base with any kept
transcript of that gene (`cds`, the default) or whose CDS span overlaps none
of them (`span`) are selected again in the same way as a gene of their own
(`reason` = `primary_split`), until no candidate is left. A candidate that
shares CDS with a kept isoform but not with the primary stays an isoform of
that gene, as without the split. Candidates of a new gene must reach the locus
threshold (or qualify for the protein rescue) like any primary; with the tier
rules, they must pass the locus rule (`min_locus`, a model with *ab initio*
support) and get their isoforms by the isoform rules, as a cluster of their own.

Scope: every mode (evidence modes with or without Tiberius, protein-only,
*ab initio*), with the classifier and with the tier rules (Nov 29 2026; measured
first in the evidence modes with Tiberius, see below). `combine.split_loci =
null` switches it off; `combine_genesets.py` splits by default
(`--split-loci cds|span|none`).

Evidence (Nov 2026; replay of the combine step of 23 benchmark species, the
reported gene sets otherwise unchanged): `cds` +125 genes, BUSCO +0.2, exon F1
+0.4, transcript F1 +0.04 and gene (locus) F1 +0.01 on average (sensitivity
+0.3, precision -0.3); vertebrates up to BUSCO +1.0 (*H. sapiens*). `span`
gave nearly the same (insects slightly worse). In vertebrate assemblies with
many merged genes the gain was larger (BUSCO +3.0 to +9.5 on three low-BUSCO
assemblies).

## Locus threshold from the threshold ladder

A locus whose best candidate stays below the locus threshold is dropped with
all its candidates (`locus_below_min`), also where the *ab initio* gene finder
had the right model. On genomes unlike the classifier's training species
(15 species of insects, fungi, vertebrates and plants) many correct models get
a low probability: on protists the ORF callers often disagree with the gene
finder (on ciliates with genetic code 6, the ORFs of the assembled transcripts
start later than the Vipsania model in about a third of the loci), and the
classifier rewards agreement.

With `combine.t_locus_auto` (on by default on this branch; classifier mode;
`combine.t_locus` overrides it; in mixed mode only with
`combine.t_locus_auto_mixed`, see below) the combine step runs twice. The first run (`--t-locus-ladder`) also writes the
gene sets selected at the run's locus threshold and at each lower threshold of
`combine.t_locus_ladder` (`0.2,0.15,0.1,0.05,0.03,0.02,0.01`) to `ladder/`
(`intermediate/locus_threshold/` holds its report, settings and `ladder.tsv`).
`LOCUS_THRESHOLD_INTRONS` (`locus_threshold_introns.py`) compares the introns of
every gene set of the ladder (the gaps between the CDS parts of its
transcripts) with the intron hints of the run: the RNA-Seq / Iso-Seq hints of
bam2hints with at least two reads (`mult >= 2`, as `combine_genesets.py` counts
an intron as supported) and the protein hints of miniprot (aln2hints). Recall
is the share of the hint introns that are introns of the gene set, precision
the share of the gene set's introns that are hints. `combine.t_locus_rule`
sets the choice: `precision` (default) takes the lowest threshold whose intron
precision against all hints is at most `combine.t_locus_precision_drop` (0.5)
points below the precision at the run's threshold; `f1` takes the threshold with
the highest F1 (on a tie the higher threshold), the earlier rule. The pipeline
passes the rule to `locus_threshold_introns.py` (`--rule`,
`--max-precision-drop`), whose own default is `f1`. The second run selects
with it (`--t-locus T --t-locus-source introns`) and gives
`intermediate/combined.*` as usual; `qc/locus_threshold.tsv` lists recall,
precision and F1 of every gene set against the RNA-Seq hints, the protein hints
and both, and marks the chosen one.

The protein, DIAMOND and RNA-Seq rescues keep the threshold they were made
for: the run's own locus threshold (`t_rescue`; in the second run the threshold
without `--t-locus`, recorded in the settings). A locus whose best probability
lies between the lower ladder threshold and `t_rescue` still takes its
rescued candidate (protein rescue first, then DIAMOND, then RNA-Seq) as the primary; only a locus without one is
opened by its best candidate. A lower threshold therefore adds loci but does not
replace a rescued model. Without this, the best candidate of such a locus
(typically a partial model with P just above the ladder threshold) became the
primary and the rescued full-length model was rejected as an isoform below the
isoform threshold: in a replay on the new-Tiberius vertebrate pilot (Dec 2026,
GCA_025169545.1, threshold 0.25 lowered to 0.1), 136 of the 143 BUSCOs that
were no longer complete had been carried by a rescued model.

The ab initio combination (mode abinitio with both gene finders) has no intron
hints. There `LOCUS_THRESHOLD_BUSCO` (needs `qc.busco_lineage`) translates every
gene set of the ladder and the *ab initio* gene sets with the run's genetic
code, runs compleasm in protein mode on each, and `choose_locus_threshold.py`
takes the highest threshold whose gene set is at most
`combine.t_locus_busco_tolerance` (1.0) points less complete than the most
complete *ab initio* gene set; if none comes that close, the most complete gene
set of the ladder (`--t-locus-source busco`, `qc/locus_threshold_busco.tsv`).

Evidence for the precision rule (Dec 2026, 37 benchmark species of the
classifier's clades, every gene set of the ladder evaluated against the
reference annotations): the F1 rule chose 0.01 in 36 of 37 species, with gene F1
-6.5 and genes +30%; the precision rule with 0.5 points chose 0.1 to 0.2 in 34
species, with gene sensitivity +1.0, gene precision -2.4, gene F1 -0.6,
transcript F1 -0.2 and genes +4.7%. In runs without Tiberius (classifier
threshold 0.225) the F1 rule chose 0.01 in all 37 species (gene F1 -4.6); the
precision rule chose 0.2 in 28 (gene F1 -0.2, genes +1.7%). The precision rule
has not been evaluated on the protist benchmark.

The protist-benchmark evidence below was measured with the F1 rule.

Evidence (protist benchmark, Nov 2026: 33 Paludamentum runs on 8 protist
genomes, whole genome and 50 kb and 10 kb fragments, Vipsania with or without
Tiberius; every gene set of the ladder 0.225 to 0.05 evaluated against held-out
RNA-Seq and the reference genes it confirms). Mean change against the
classifier's threshold for the rule of each signal:

| Rule | Sn on confirmed multi-exon genes | Sn on confirmed single-exon genes | Held-out intron F1 | Base F1 | BUSCO C |
|---|---|---|---|---|---|
| Intron F1, RNA-Seq and protein hints (`t_locus_auto`) | +2.88 | +1.65 | +3.82 | +4.00 | +2.72 |
| Intron F1, RNA-Seq hints | +2.38 | +1.43 | +3.65 | +3.44 | +2.51 |
| Intron F1, protein hints | +2.80 | +1.58 | +3.69 | +3.78 | +2.69 |
| BUSCO within 1 point of the *ab initio* input | +0.66 | +0.47 | +0.62 | +1.63 | +0.87 |
| BUSCO within 1 point of the most complete gene set | +1.61 | +0.94 | +2.11 | +2.56 | +2.25 |

The intron rule chose 0.05, the lowest threshold tested, in nearly every run;
the sensitivity on the confirmed genes rose in every run, and the held-out
intron F1 in 26 of the 33 (up to +20.8) but fell by 1.7 to 3.5 points on
*Aurantiochytrium limacinum* and *Dictyostelium discoideum*, a loss the intron
F1 against the run's own hints does not show. BUSCO misses losses outside the
conserved genes: on *Tetrahymena thermophila* compleasm finds 99.0 % of the
markers complete at 0.225 (Vipsania input 99.3 %) while the threshold drops
2,300 other genes (base sensitivity 76.1 against 93.8 for the input; at 0.05:
93.4, held-out intron recall 75.8 → 89.8, precision 91.9 → 84.8).

End to end (protist benchmark, Dec 2026: `t_locus_auto` with the ladder down to
0.01 on 27 of these runs, with intron hints from 20 bp for the Alveolata, branch
`bam2hints-intronmin` merged): the rule chose 0.01 in every run, as the recall
against the run's hints (1.4 to 54 %) gains more at each step than the
precision loses. Mean change of the ladder gene sets against the classifier's
threshold:

| Threshold | Sn on confirmed multi-exon genes | Sn on confirmed single-exon genes | Held-out intron F1 | Base F1 | BUSCO C |
|---|---|---|---|---|---|
| 0.1 | +1.65 | +1.12 | +2.15 | +3.01 | +2.32 |
| 0.05 | +1.82 | +1.36 | +3.78 | +3.60 | +2.78 |
| 0.02 | +1.90 | +1.61 | +5.07 | +3.47 | +2.83 |
| 0.01 | +1.90 | +1.64 | +5.15 | +3.42 | +2.83 |

The gain levels off below 0.05. At 0.01 the sensitivity on the confirmed
multi-exon genes is higher in all 27 runs; the held-out intron F1 is lower in 7
(*A. limacinum* 1.2 to 3.5 points, *D. discoideum* 2.9 and 3.8, two runs by
0.1 and 0.2), and base F1 on *A. limacinum* 10 kb fragments (5.3). Against its
*ab initio* input the final gene set is ahead in all 27 runs on the confirmed
multi-exon genes and the held-out intron F1; at the classifier's threshold with
intron hints from 32 bp, Paludamentum was behind its input on base F1 in 25 of
them.

`intermediate/combined.settings.tsv` (`key`, `value`) records what a run
used: `selection`, `assembly_sequences`, `assembly_length`, `assembly_n50`,
`assembly_l50`, `fragmented_l50`, `fragmented` (0/1) and, in classifier mode,
`t_locus`, `t_locus_source` (`t_locus`, `introns` or `busco` for the threshold
chosen from the ladder, `fragmented_assembly`, `model_unknown_clade` or `model`) and `t_iso`, `t_rescue` (only where
it differs from `t_locus`: the threshold of the rescues with a threshold chosen from the ladder), then `rescue_protein_cov` and
`rescue_protein_introns` (empty when the rescue is off) and `rescued_loci` (the
number of loci with `primary_protein_rescue`), with the DIAMOND rescue on
also `rescue_diamond_cov`, `rescue_diamond_taxa`, `rescue_diamond_p` and
`rescued_loci_diamond`, with the RNA-Seq rescue on also `rescue_rna_introns`,
`rescue_rna_cov`, `rescue_rna_p` and `rescued_loci_rna`; with the tier rules `min_locus`
instead. With the locus split (either selection) it goes on with
`split_loci` (`cds` / `span`) and `split_genes` (the number of genes with
`primary_split`). With the BUSCO markers the file ends with
`busco_candidates` (BUSCOs complete in a candidate), `busco_selected` (of
those, complete in the selection before the markers), `busco_kept` (restored
by the markers), `busco_conflict` (not restored: every complete candidate
overlaps a selected gene with another BUSCO complete), `busco_genome_models`
(valid gene models from the genome), `busco_genome_added` and
`busco_genome_conflict`.

## BUSCO markers

The selection keeps the BUSCO markers that the gene sets have
(`combine.busco_markers`, default on, needs `qc.busco_lineage`).
BUSCO_CANDIDATES runs compleasm in protein mode on the proteins of the four
gene sets (records `<tool>|<transcript id>`, published as
`intermediate/busco/busco_candidates.tsv`), and `combine_genesets.py
--busco-candidates` checks after every selection (also every gene set of
the threshold ladder) which BUSCOs a candidate has complete but no selected
transcript has. For each, one complete candidate becomes a primary
transcript (`primary_busco`):

- candidates that share CDS bases with a selected gene that has another
  BUSCO complete are not taken (a fusion would replace a complete marker
  gene); if no other candidate is left, the BUSCO counts as `busco_conflict`;
- of the others, one that overlaps at most one selected gene is preferred,
  then the one with the highest P (tier rules: the highest rank score);
- it becomes the primary transcript of the selected gene it overlaps, whose
  transcripts stay as isoforms if their P reaches `t_iso` (tier rules: the
  isoform tier) and are otherwise dropped (`replaced_busco`); where it
  overlaps no selected gene it is a gene of its own; where it overlaps
  several (the gene finders split the marker gene) it replaces them.

With `combine.busco_genome_models` (default on) BUSCO_GENOME_MODELS runs
compleasm in genome mode once (its summary is the genome completeness of
the run, `qc/compleasm_genome/summary.txt`), and `busco_genome_models.py`
turns the best miniprot alignment of every complete BUSCO into a gene model
(`intermediate/busco/busco_genome_models.gff3`, with the reason for every
BUSCO in `busco_genome_models.tsv`). A model is valid without a frameshift or
an in-frame stop codon, with introns of at least 20 nt and GT-AG, GC-AG or
AT-AC splice sites, and with a start and a stop codon (looked for up to 100
codons beyond the ends of the alignment where it has none).
`combine_genesets.py --busco-genome-models` adds a valid model for a BUSCO
that no selected transcript has complete, in the same way as a candidate
(`primary_busco_genome`, tool `busco_genome`).

The BUSCO completeness of the final annotation is then not independent of
the selection; `busco_selected` in `combined.settings.tsv` is the count
without the markers.

Beetle run (insecta_odb12, Dec 2026, Paludamentum 0.7.1, without the
markers): 98.97% complete in the genome, 96.3% in the four gene sets
together, 91.2% in the final annotation. The selection had lost 159 BUSCOs
that a candidate had complete: in 98 a shorter model of the locus was primary
and the complete one (93 times Vipsania alone, P median 0.03) was rejected as
an isoform, in 58 the locus stayed below the threshold, 3 were lone
single-exon Tiberius models. Of the 95 BUSCOs complete in the genome but in
no candidate, 82 had a frameshift in the alignment (assembly errors), 5 gave
valid models. Rerun of the combine step on the same gene sets and intron
hints (without the DIAMOND tables of the run): 86.7% complete without the
markers, 96.2% with them (291 BUSCOs restored, 4 conflicts, 5 genome models),
12,784 instead of 12,793 genes.

## Clade table

`conf/hc_genes.yaml` (`hc_table`) lists the known clades of the gene finder
models. It does not select a workflow: the flow is the same for every clade.
It decides two things.

- `classifier_clade` names the training clade of the selection model that
  covers the clade: `Vertebrata` and `Mammalia` use `vertebrates`,
  `Mesangiospermae` (the Tiberius angiosperms model) uses `embryophyta`,
  `Fungi` uses `fungi`, `Insecta` and `Lepidoptera` use `insects`. A clade
  with neither `classifier_clade` nor `standard_thresholds`, or one not in the
  table, is new to the model and the pipeline passes `--unknown-clade`, which
  raises the locus threshold of the default model to 0.30.
- `standard_thresholds: true` marks a clade the classifier has not seen but
  that gets the thresholds of the training clades (0.25 with the evidence-mode
  model) instead of `--unknown-clade`. The Tiberius chlorophyta and diatoms
  models (Chlorophyta, Bacillariophyta) use it: on two chlorophytes and two
  diatoms it was as accurate as 0.30 or slightly better. A Vipsania-only
  diatom run (Vipsania model Stramenopiles, no Tiberius model) still counts
  as an unknown clade, since Stramenopiles covers more than diatoms.
- For `Insecta` and `Lepidoptera` the pipeline passes
  `--drop-lone-single-exon tiberius` to `combine_genesets.py`, because
  Tiberius overpredicts single-exon genes in insects. In classifier mode
  lone single-exon Tiberius structures without a miniprot match are never
  selected (`dropped_lone_single_exon`); in rules mode they are demoted.

A new clade is added to the table with its `classifier_clade` (or with
`standard_thresholds: true`). The Drusilla
model does not depend on the clade (`drusilla.model`, default
`drusilla_model`).
