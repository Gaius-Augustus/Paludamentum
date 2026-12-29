# Post-processing and quality control

After the integration step (or after the gene finder in mode `abinitio`)
the final protein-coding annotation runs through the subworkflow
`POSTPROCESS` ([subworkflows/postprocess.nf](../subworkflows/postprocess.nf)).
It is the port of what BRAKER4 and GALBA2 do after gene prediction, without
the steps that need AUGUSTUS. Evidence runs without a gene finder have no
final annotation and skip it.

The final files have the same names in every mode: `paludamentum.gff3` is
the final gene set. `<tool>` below is `tiberius` or `vipsania`.

| Step | Runs | Parameters |
| --- | --- | --- |
| [Sanity filter](#sanity-filter) | always (report only with `postprocess.sanity_filter: false`) | `postprocess.sanity_filter` |
| [UTRs](#utrs) | modes `rnaseq`, `isoseq`, `mixed` | `postprocess.utr`, `postprocess.max_utr_extension` |
| [Final files](#final-files-and-the-gff3-contract) | always | |
| [Completeness](#completeness) | with `qc.busco_lineage` | `qc.busco_lineage`, `qc.busco_download_path`, `qc.compleasm`, `qc.busco` |
| [Evidence support](#evidence-support-and-statistics) | every mode but `abinitio` (modes `proteins`, `rnaseq`, `isoseq`, `mixed`) | `qc.gene_support` |
| [Gene set statistics](#evidence-support-and-statistics) | always | `qc.statistics` |
| [OMArk](#omark) | `qc.omark: true` | `qc.omamer_db`, `qc.ete_taxa_path` |
| [gffcompare](#gffcompare) | with `qc.reference_annotation` | `qc.reference_annotation` |
| [ncRNA](#ncrna) | `ncrna.run: true` | `ncrna.rfam_dir`, `ncrna.trnascan_high_confidence`, `ncrna.lncrna` |
| [GO terms](#go-terms-with-fantasia-lite) | `fantasia.run: true` (GPU) | `fantasia.*` |
| [Report](#report) | always | `qc.report` |
| [GFF3 for ENA](#gff3-for-ena-submission) | with `ena.locus_tag_prefix` | `ena.*` |

All parameters are in [parameters.md](parameters.md#post-processing-and-quality-control).
On the command line: `--busco_lineage`, `--reference_annotation`, `--ncrna`,
`--fantasia`, `--ena_locus_tag_prefix`, `--ena_taxid`.

## Sanity filter

`bin/sanity_filter_gff3.py` checks every transcript of the merged annotation
(`intermediate/<tool>_merged.gff3`, or the *ab initio* file in mode
`abinitio`) and writes `qc/sanity_filter.tsv` (`gene_id transcript_id action
reason`, counts in `#` lines on top):

| Reason | Action |
| --- | --- |
| `no_cds`: a transcript without CDS | removed |
| `cds_length_mod3`: CDS length, less the phase of the first CDS (a 5' partial transcript starts mid-codon), not a multiple of 3 | removed |
| `cds_structure`: CDS segments overlap or lie on different strands or sequences | removed |
| `cds_outside_exon`: a CDS segment outside the exons of its transcript | removed |
| `internal_stop`: a stop codon before the last codon | removed |
| `extended_stop`: the CDS ends without a stop codon and the next three bases are one; the CDS (and its exon) is extended by 3 bp | kept |
| `no_stop`: the CDS ends without a stop codon (3' partial; a stop codon is only added when all three bases lie in the exon of the CDS end, unless no exon follows; one that reaches into the intron is not, as the GT donor site fakes TA\|G) | kept |
| `non_atg_start`: the first codon is not ATG | kept |

A gene without transcripts is removed. Unlike BRAKER4, broken transcripts are
removed, not predicted again (there are no AUGUSTUS parameters).
`postprocess.sanity_filter: false` writes the report (action `flagged`) and
changes nothing.

**Stop codons.** The CDS of the final annotation includes the stop codon, as
in AUGUSTUS output. This was checked on the final *T. rubripes* annotations of
the TransDecoder flow (2026-10-07): 41,297 of 41,299 Tiberius transcripts and
41,125 of 41,150 Vipsania transcripts end with a stop codon inside the CDS.
The sanity filter on these files removed 0 Tiberius transcripts and 17
Vipsania transcripts (all `cds_length_mod3`), extended none and noted
`no_stop` for 2 and 8 transcripts. The 17 were re-checked against the
phase-aware form of check a (commit 39e27cd) on the two files the merge is
made of: the first CDS of every transcript of `hc.gff3` (17,362) and of
`vipsania_ab_initio.gff3` (23,788) is at phase 0, so all 17 are genuinely out
of frame and none of the numbers above changes with that fix. (`gffread -y`
drops the terminal stop codon from the protein sequences, so the proteins end
without `*`.)

## UTRs

`bin/add_utrs_from_stringtie.py`, a GFF3 port of BRAKER4's
`stringtie2utr.py`: coding transcripts without UTRs get UTRs from the
StringTie assemblies of the run (short reads, and the one assembly of the
Drusilla flow or of `stringtie`, as `--stringtie`; Iso-Seq assemblies of the
TransDecoder flow as `--longread`, whose match wins over a short-read match).
A multi-exon transcript matches a StringTie transcript that contains all its
CDS introns; a single-exon transcript matches an overlapping StringTie
transcript without an intron inside the CDS; of several matches the longest
(spliced length) is used. The parts of the StringTie exons outside the CDS
become `five_prime_UTR`/`three_prime_UTR` (source `stringtie2utr`), and the
exons become the union of CDS and UTRs. The CDS never changes. UTRs reach at
most `postprocess.max_utr_extension` bp (5000) beyond the CDS and stop at the
nearest same-strand gene that is a barrier: one that has its own StringTie
match, or one that already has UTRs (the HC genes).
`qc/utr_report.tsv` lists per coding transcript `matched_by` (`short`, `long`,
`none`, `has_utr`) and the UTR lengths. The annotation before the UTRs is
`intermediate/paludamentum_sanity_filtered.gff3`.

Limitations: a neighbour without a StringTie match and without UTRs does not
stop a UTR, so a read-through StringTie transcript can extend a UTR over it.
Differences to BRAKER4: the HC genes stop a neighbour's UTR (the original
only stops at a matched neighbour), all StringTie transcripts of an intron are
used (the original kept one per intron), StringTie transcript IDs are unique
per sequence and strand, the standard library replaces intervaltree, and a
UTR is added on a side of the CDS only if a StringTie exon contains that end
of the CDS (the original can join a UTR to the CDS by an intron StringTie
does not have).

## Final files and the GFF3 contract

`FINALIZE_ANNOTATION` publishes `paludamentum.gff3`, `paludamentum.gtf` (`gffread -T`;
transcript, exon and CDS lines, no gene lines, no UTR lines), the proteins of
all isoforms `paludamentum_proteins.fa` (`gffread -y -S`) and the coding sequences
`paludamentum_cds.fa` (`gffread -x`).

Every GFF3 that the pipeline publishes (`paludamentum.gff3`,
`paludamentum_with_ncRNA.gff3`, `paludamentum_go.gff3`, `paludamentum_with_ncRNA_go.gff3`,
`qc/paludamentum_longest_isoform.gff3`) satisfies this contract; `bin/normalize_gff3.py`
writes it, `bin/validate_gff3.sh` checks it, and a file that fails the check
fails the run.

1. First line `##gff-version 3`; nine tab-separated columns; attributes
   `key=value` separated by `;`, values percent-encoded where GFF3 requires it.
2. Three levels: `gene` -> transcript -> `exon`, `CDS`, `five_prime_UTR`,
   `three_prime_UTR`. Transcripts are `mRNA` in the coding file; `tRNA`,
   `rRNA`, `snoRNA`, `lnc_RNA`, ... in the ncRNA file. No `start_codon`,
   `stop_codon` or `intron` features.
3. Unique IDs; every feature but a gene has exactly one `Parent`, written
   before it. Gene IDs `gene_000001`, transcripts `gene_000001.t1`, exons
   `<tx>.exon<N>`, CDS `<tx>.cds` (one ID for all segments of a transcript),
   UTRs `<tx>.utr5p<N>`/`<tx>.utr3p<N>`, numbered in genome order. ncRNA IDs
   are `paludamentum-rRNA_<n>_<name>`, `paludamentum-<seq>.trna<n>`, `paludamentum-ncRNA_<i>`,
   `paludamentum-lncRNA_<n>` with genes `gene-<rnaID>`.
4. Coding genes have `gene_biotype=protein_coding`; ncRNA genes their biotype.
5. The gene span is the union of its transcripts, a transcript span the union
   of its exons; CDS and UTR segments lie in exons; exons of a transcript do
   not overlap; the CDS includes the stop codon; CDS phases follow from the
   first segment; features are sorted by sequence, gene start, transcript and
   start.
6. `gt gff3validator` (GenomeTools 1.6.5) accepts the file, and `gffread -E`
   prints no warning.

The real *T. rubripes* annotations of both gene finders pass after the
sanity filter.

## Completeness

With `qc.busco_lineage` (e.g. `eukaryota_odb12`, `vertebrata_odb12`; a name
without `_odbNN` gets `_odb12`), compleasm and BUSCO assess the genome and the
proteome:

| File | Content |
| --- | --- |
| `qc/compleasm_genome/summary.txt`, `qc/compleasm_proteins/summary.txt` | compleasm 0.2.9 |
| `qc/busco_genome_short_summary.txt`, `qc/busco_proteins_short_summary.txt` | BUSCO 6.1.0 |
| `qc/completeness.tsv` | all four as one table (`assessment genome_or_proteome complete single duplicated fragmented missing n`); compleasm's F and I count as fragmented |
| `qc/paludamentum_longest_isoform.gff3`, `qc/paludamentum_longest_isoform_proteins.fa` | the proteome that is assessed |
| `qc/completeness.png` | bar chart, drawn by the report |

The proteome is the longest coding isoform of each gene
(`bin/longest_isoform.py`), not all isoforms as in BRAKER4, so that
alternative isoforms do not count as duplicated BUSCOs. Proteins of 100,000 aa
or more are left out (hmmsearch refuses them).

The lineage is read from `qc.busco_download_path` (default
`~/.cache/paludamentum/busco`), layout `<dir>/lineages/<lineage>/`. A missing
lineage is downloaded once on the submitting host (label `download`) with
`compleasm.py download`, which also fetches what compleasm checks before
every run (`file_versions.tsv`, the `eukaryota` lineage, the placement files
and their `.done` markers); the lineage archive is then extracted completely,
so that BUSCO (`--offline`) finds `dataset.cfg`. A cache made with
`busco --download` alone lacks the compleasm markers and is completed by the
download step. compleasm runs through `bin/compleasm_wrapper.py` (BRAKER4),
which lets compleasm use the cached files when the compute node has no
internet (compleasm's own `URLError` class otherwise shadows urllib's), and
leaves out over-long proteins. compleasm 0.2.7 (the version of the plan) fails
on the current `file_versions.tsv` of busco-data.ezlab.org; 0.2.9 works.

Without `qc.busco_lineage` there is no completeness assessment; the
pipeline and the launcher say so in one line.

## Evidence support and statistics

`qc/gene_support.tsv` (`bin/gene_support.py`, port of BRAKER4's
`gene_support_summary.py`): per coding transcript, the CDS introns and CDS
segments supported by RNA-Seq hints, protein hints and any hint of
`hintsfile.gff`. An intron is supported by an `intron` hint with the same
coordinates and strand, a CDS segment by an overlapping `CDSpart`, `exonpart`,
`CDS` or `exon` hint. Hint sources of Paludamentum:

| `src=` | Evidence class | Written by | Feature types |
| --- | --- | --- | --- |
| `E` | RNA-Seq (short reads and Iso-Seq) | `bam2hints --intronsonly` and `filterIntronsFindStrand.pl` on the merged short-read and Iso-Seq BAMs; pyVARUS `hints.gff`; summed by `merge_intron_hints.py` | `intron` |
| `P` | protein | `aln2hints.pl --prg=miniprot` on miniprothint's scored miniprot alignments | `CDSpart`, `intron` |
| `C` | both | not written by Paludamentum; counted as both, as in BRAKER4 | |

miniprothint's high-confidence hints (`hc.gff`) are not part of
`hintsfile.gff`; the combined HC flow uses them. Short reads and Iso-Seq both
write `src=E` and cannot be told apart. In mode `proteins` `hintsfile.gff`
holds the protein hints only. Without reads (a `--stringtie` assembly alone)
it holds the protein hints and the intron hints derived from the assembly
(`src=E`, written by `bin/assembly_hints.py`). Not in mode `abinitio` (no hints).

`qc/gene_set_statistics.txt` and the plots `qc/isoform_and_exon_structure.png`,
`qc/transcript_lengths.png`, `qc/introns_per_gene.png` and, with the support
table, `qc/evidence_support.png` (`bin/gene_set_statistics.py`, port of
BRAKER4's `gene_set_statistics.py`, PNG only).

## OMArk

`qc.omark: true` with `qc.omamer_db` (the OMAmer database, e.g. `LUCA.h5` of
<https://omabrowser.org/All/>, about 15 GB, downloaded by you): OMAmer places
the proteins of all isoforms, OMArk reads them grouped per gene and writes
`qc/omark_summary.txt`.

OMArk reads the NCBI taxonomy through ete3, which needs it as a database
(`taxa.sqlite`). The pipeline builds it once on the submitting host (label
`download`, image `omark`) in `qc.ete_taxa_path`, by default
`~/.cache/paludamentum/ncbi_taxonomy`, from `taxdump.tar.gz` of
<https://ftp.ncbi.nih.gov/pub/taxonomy/>, which is downloaded there (md5
checked) unless the directory already holds it: for a submitting host without
internet, put the tarball there. The OMArk task gets the database staged
(`omark -e`) and needs no internet. The build takes about six minutes and
3 GB of memory (`taxa.sqlite` is about 0.8 GB). The database stays as built;
delete `taxa.sqlite` to rebuild it from a newer tarball. (ete3 itself never reads a
tarball from `~/.etetoolkit`: without a database it fetches the md5 and the
tarball from NCBI, which is why the task cannot build it on a node without
internet.)

## gffcompare

With `qc.reference_annotation` (GFF3 or GTF, gzipped or not), the CDS of the final annotation
are compared with the CDS of the reference, as the benchmarks of this pipeline
and BRAKER4 do: `gffcompare --strict-match -e 3 -T` on CDS lines.
`qc/gffcompare.stats` has sensitivity and precision at base, exon, intron,
transcript and gene (locus) level.

## ncRNA

`ncrna.run: true` (commands of BRAKER4 `rules/ncrna/`):

| File | Tool |
| --- | --- |
| `ncrna/rRNA.gff3` | pybarrnap 0.5.2 (`--kingdom euk`) |
| `ncrna/tRNAs.gff3`, `ncrna/tRNAs.txt` | tRNAscan-SE 2.0.12 (`-E`; with `ncrna.trnascan_high_confidence` the EukHighConfidenceFilter) |
| `ncrna/infernal.tblout`, `ncrna/ncRNAs_infernal.gff3` | Infernal 1.1.5 `cmscan --cut_ga --rfam --nohmmonly --clanin --oclan` against Rfam 15.1, one task per genome chunk; `bin/infernal_to_gff3.py` keeps the hits above the gathering threshold and, where several hits of one Rfam clan cover the same locus, the best-scoring one (`olp` other than `=`), and types each by its Rfam family |
| `ncrna/lncRNAs.gff3`, `ncrna/feelnc_classifier.txt` | FEELnc 0.2 on the merged StringTie assemblies (modes with transcripts, `ncrna.lncrna`; see below) |
| `paludamentum_with_ncRNA.gff3` | the final annotation plus the ncRNA genes (`bin/merge_ncrna_gff3.py`; priority rRNA > tRNA > Rfam > lncRNA; an ncRNA that overlaps coding exons is dropped) |

Rfam 15.1 (`Rfam.cm`, `Rfam.clanin`, the `cmpress` index) is read from
`ncrna.rfam_dir`, else downloaded once into `~/.cache/paludamentum/rfam` on
the submitting host and checked against its SHA-256. A `rfam_dir` without the
`cmpress` index is pressed in each task. cmscan is the slowest step on large
genomes; it runs on the genome chunks of the gene finder split
(`min_split_size`, `max_files` of the gene finder block; 20 Mb, at most 20
chunks by default), one task per chunk, without a second copy of the genome.
With a reused gene finder `result` or Vipsania finetuning, which read no
chunks, the genome is split for cmscan alone.

FEELnc (`bin/feelnc_to_gff3.py` for the GFF3): `FEELnc_filter.pl` keeps the
assembled transcripts of at least 200 bp with more than one exon that do not
overlap the final annotation (the candidates); `FEELnc_codpot.pl --mode=shuffle`
trains a random forest on the annotated mRNAs and on shuffled copies of them
and keeps the candidates without coding potential; `FEELnc_classifier.pl`
lists the coding genes next to each lncRNA (`feelnc_classifier.txt`, by
StringTie transcript ID, which the `lnc_RNA` features carry as `Alias`).
FEELnc cannot train on fewer than 100 candidates or fewer than 100 annotated
transcripts: `lncRNAs.gff3` is then empty but for a comment line that says so
(also in the task log), as when no candidate is without coding potential. Any
other FEELnc error fails the task and the run; `ncrna.lncrna: false` skips
the step. FEELnc writes to a fixed `/tmp`, which in a contained Singularity
container holds at most 64 MB, too little for the training files of
`FEELnc_codpot.pl` and the feature databases of `FEELnc_classifier.pl` on a
vertebrate annotation: `/tmp` of the FEELnc container is the task directory
(`containerOptions` of the label `feelnc` in `conf/base.config`), and
`FEELnc_codpot.pl` keeps its training files there (`--keeptmp`). It reads a copy of the genome in which IUPAC codes are `N`, the
only other letter its `fasta_ushuffle` accepts.

## GO terms with FANTASIA-Lite

`fantasia.run: true` (GPU, at least 15 GB free GPU memory; commands of
BRAKER4 `rules/postprocessing/run_fantasia.smk`, FANTASIA-Lite 1.2): ProtT5
embeddings of all proteins and GO terms by similarity to the FANTASIA lookup
table.

| Parameter | Content |
| --- | --- |
| `fantasia.hf_cache_dir` | Hugging Face cache with the `Rostlab/prot_t5_xl_uniref50` revision that the image pins (see below): `HF_HOME` (models under `hub/`) or the `hub/` directory itself |
| `fantasia.lookup_dir` | `lookup_table.npz`, `annotations.json`, `accessions.json` (FANTASIA-Lite V1 lookup bundle, DOI [10.5281/zenodo.19742925](https://doi.org/10.5281/zenodo.19742925)) |
| `fantasia.min_score` | minimum score of a GO term (0.5) |
| `fantasia.device` | `cuda` (default) or `cpu` |
| `fantasia.proteins_per_task` | proteins per `FANTASIA_ANNOTATE` task (default 2000 with `cpu`, one task with `cuda`; `0`: one task) |
| `fantasia.additional_params` | appended to `fantasia_pipeline.py` |

Outputs: `paludamentum_go.gff3` (and `paludamentum_with_ncRNA_go.gff3` with `ncrna.run`)
with `Ontology_term` on mRNAs and genes, `qc/fantasia/results.csv`,
`qc/fantasia/failed_sequences.csv`, `qc/fantasia/fantasia_summary.txt`,
`qc/fantasia/fantasia_go_terms.tsv`, `qc/fantasia/fantasia_go_categories.png`
(bar chart of the functional categories; a placeholder figure when no GO term
reaches `fantasia.min_score`), `qc/fantasia/model_provenance.yaml` (model
repository and revision, package versions of the image) and
`qc/fantasia/run_metadata.yaml` (arguments, timings and sequence counts of
FANTASIA-Lite; one YAML document per `FANTASIA_ANNOTATE` task).

The image is the Apptainer image that FANTASIA-Lite publishes on GHCR,
`oras://ghcr.io/cbbio/fantasia-lite:sha-a36aed33328658c50a037e947c0c6bcb377996c8`
(6.5 GB; FANTASIA-Lite main a36aed3, 1.2.0 with the FAISS lookup backend;
CUDA 12.8, PyTorch 2.7.1), run by Nextflow with its own
`generate_embeddings.py`. The image pins the ProtT5 revision it loads
(`973be27c52ee6474de9c945952a8008aeb2a1a73`); `FANTASIA_ANNOTATE` reads the
revision from the image and stops before ProtT5 starts if the image is older
than FANTASIA-Lite 1.1 or `fantasia.hf_cache_dir` lacks that snapshot. The
task runs offline (`HF_HUB_OFFLINE`, `TRANSFORMERS_OFFLINE`) with the cache
as `HF_HOME` and without the Python settings of the host (`PYTHONPATH` is
the image's `/opt/fantasia/src`), as FANTASIA-Lite's own HPC launcher
`scripts/fantasia-hpc`. FANTASIA-Lite 1.2 was tested by
BRAKER4 on an A100 GPU and on the CPU. Give the process a suitable queue in
your config (see
[conf/user_hpc_template.config](../conf/user_hpc_template.config)).

Stage the model cache and the lookup bundle once, before the first run:

```bash
# the image, into the Singularity cache of conf/base.config (or let Nextflow pull it)
singularity pull fantasia_lite.sif \
    oras://ghcr.io/cbbio/fantasia-lite:sha-a36aed33328658c50a037e947c0c6bcb377996c8
# the ProtT5 revision the image pins (about 5 GB)
HF=/path/to/hf_cache
mkdir -p "$HF"
singularity exec --cleanenv -B "$HF" fantasia_lite.sif \
    env HF_HOME="$HF" /opt/fantasia/venv/bin/python -c \
    "from transformers import T5Tokenizer, T5EncoderModel; \
     r = '973be27c52ee6474de9c945952a8008aeb2a1a73'; \
     T5Tokenizer.from_pretrained('Rostlab/prot_t5_xl_uniref50', revision=r); \
     T5EncoderModel.from_pretrained('Rostlab/prot_t5_xl_uniref50', revision=r)"
# the lookup bundle (about 1.8 GB, Zenodo record 21485626)
mkdir -p /path/to/fantasia_lookup && cd /path/to/fantasia_lookup
for f in lookup_table.npz annotations.json accessions.json; do
    wget "https://zenodo.org/records/21485626/files/$f"
done
md5sum -c - <<'MD5'
7ca1ec067808aecde036aa628eb34b5b  lookup_table.npz
63bf7f93b39f3041366048e17b33a3e7  annotations.json
f8e93af95f07f7a2c197eeaae82887cc  accessions.json
MD5
```

A cache staged for an earlier Paludamentum usually holds this revision
already (it was `main` of the model repository). The lookup bundle of Zenodo
record 17720428 has the same three files.

`FANTASIA_GPU_CHECK` (`bin/fantasia_gpu_check.sh`, same labels and so the
same image and queue as `FANTASIA_ANNOTATE`) probes for a CUDA GPU with at
least 15 GB free memory at the start of the run: a run whose `gpu` label
gives no usable GPU stops in the first minutes, instead of failing in
`FANTASIA_ANNOTATE` after hours, with the report never written. The same
probe runs again in `FANTASIA_ANNOTATE` before the model loads.

Without a GPU, or when the GPU queue is full, `fantasia.device: cpu` computes
the embeddings on the CPU: no GPU probe, `--device cpu`, the same model. It
is much slower: 693 *A. fumigatus* proteins took 35 minutes on 48 CPUs (brain,
2026-10-08), about 3 seconds per protein, so a vertebrate proteome of 30,000
proteins takes about a day in one task (25,866 *A. thaliana* proteins: 23 h
on 48 CPUs; a run of 31,933 *T. rubripes* proteins exceeded the 48 h limit of
its job). On the CPU the proteins are therefore split into chunks of
`fantasia.proteins_per_task` (2000, about 2 h on 48 CPUs), one
`FANTASIA_ANNOTATE` task per chunk; the scheduler runs them in parallel on
several nodes, and `FANTASIA_MERGE` joins their `results.csv` and
`failed_sequences.csv` in chunk order, as FANTASIA-Lite joins its own
internal chunks (each row is one protein, GO term and reference; 300
*A. thaliana* proteins in one task and in three chunks gave the same rows,
with distances equal to 3.6e-7 and another row order). The task keeps the label `gpu`, so give it a
CPU queue in your config, for example on SLURM:

```groovy
process {
  withName: 'FANTASIA_ANNOTATE' {
    queue          = 'cpu_queue'
    clusterOptions = ''
    cpus           = 32
    memory         = '64 GB'
    time           = '8h'
  }
}
```

On a GPU all proteins run in one task by default; set
`fantasia.proteins_per_task` there too when the GPU queue has a short time
limit.

## GFF3 for ENA submission

With `ena.locus_tag_prefix`, `ENA_GFF3` (`modules/ena.nf`,
`bin/gff3_to_ena.py`, ported from BRAKER4 `scripts/gff3_to_ena.py` at commit
9ad7352) writes the final annotation (`paludamentum_with_ncRNA.gff3` with
`ncrna.run`, else `paludamentum.gff3`) as GFF3 for submission to ENA as
decoupled annotation (Webin-CLI `-context annotation`, `ANALYSIS_TYPE
DECOUPLED_ANNOTATION`; format: https://ena-docs.readthedocs.io/en/latest/submit/gff3.html).

| Parameter | Content |
| --- | --- |
| `ena.locus_tag_prefix` | the locus tag prefix registered with ENA: 3-12 upper-case letters or digits, starting with a letter; the export runs when it is set |
| `ena.taxid` | NCBI taxonomy ID of the species, written as `##species` |
| `ena.seqid_map` | TSV: sequence name in the genome, ENA sequence name or accession; needed when the genome was submitted under other names, or when a name contains a `.` that is not a version suffix |
| `ena.assembly_report` | NCBI assembly report of the submitted assembly (`GCA_*_assembly_report.txt`): sequences are written under their GenBank accessions (unless `ena.seqid_map` names them), and their lengths are checked against the genome |
| `ena.locus_tag_start`, `ena.locus_tag_step`, `ena.locus_tag_digits` | numbering of the locus tags: genes in genome order from `start` in steps of `step`, zero-padded to `digits` (defaults 10, 10, 0 = as many as needed, at least 6: `PREFIX_000010`, `PREFIX_000020`, ...; a step of 10 leaves room for genes added later). The run stops if the numbers do not fit into the digits |

### Sequence names

ENA takes a decoupled annotation only on the sequences of an assembly that is
in INSDC (ENA, GenBank, DDBJ), yours or someone else's. Column 1 of the GFF3
must be the INSDC accession of each sequence, and the coordinates must be
those of the registered sequence. The genome of the run can name its
sequences differently; the export translates the names:

| Genome of the run | ENA settings |
| --- | --- |
| from ENA or GenBank (GCA), headers start with the accession (`>CP001141.1 ...`) | none |
| from NCBI RefSeq (GCF, `NC_...`, `NW_...`), or with other names (`chr1`) | `ena.assembly_report`: the `GCA_*_assembly_report.txt` of the GenBank assembly; it lists every name of a sequence and its GenBank accession |
| own assembly | submit the assembly first, then `ena.seqid_map` from your names to the accessions ENA assigned (or `ena.assembly_report` once the assembly is at NCBI) |

Sequences that were cut, joined or edited after the submission (e.g.
fragments for a benchmark) cannot be annotated for ENA. Removing sequences
(short contigs) is fine.

With `ena.locus_tag_prefix` and neither `ena.seqid_map` nor
`ena.assembly_report`, the run checks the sequence names of the genome before
the first task. It stops if a name cannot be read by ENA (letters, digits and
symbols without `.`, optionally followed by `.<version>`) or is a RefSeq
accession (`AC_`, `NC_`, `NG_`, `NT_`, `NW_`, `NZ_`), which ENA does not
know. All sequences are checked, as the genes are not known yet. The
converter checks the sequences with genes again, also when a map or report is
given.

### Without a locus tag prefix yet

The prefix is registered with the study at ENA, often after the annotation.
Without `ena.locus_tag_prefix` the run is the same, without `ena/`. Once the
prefix is known, `paludamentum ena` writes the files from the results, with
the same converter, without Nextflow or containers:

```bash
paludamentum ena results/ --locus_tag_prefix ABCD --taxid 2850 \
    --assembly_report GCA_000150955.2_assembly_report.txt
```

It reads `paludamentum_with_ncRNA.gff3` if the run has it, else
`paludamentum.gff3`, and `qc/gene_support.tsv` and `qc/software_versions.tsv`.
The genome, `translation_table` and the `ena.*` settings come from
`results/params.yaml` (written by the launcher) unless given as options
(`--genome`, `--translation_table`, `--seqid_map`, `--locus_tag_start`, ...;
`paludamentum ena --help`). The output goes to `results/ena/` (`--outdir`).

### What the export does

The export

- keeps only INSDC qualifiers (`locus_tag`, `product`, `transl_table`,
  `inference`, `codon_start`, `partial`, `pseudo`, `note`, `Dbxref`); every
  protein has the product `hypothetical protein` and an `inference` of
  `ab initio prediction:<program>:<version>`, with the program from the
  source column of the GFF3: `Paludamentum` for the models of the modes with
  evidence (source `combined`), `Tiberius` or `Vipsania` for a run with one
  gene finder in mode `abinitio`; the version comes from
  `qc/software_versions.tsv` (none for a reused result, `<tool>.result`);
- leaves out complete CDS shorter than 25 amino acids unless their transcript
  has hint support in `qc/gene_support.tsv` (at least one intron or exon
  supported). ENA accepts such short CDS only with evidence. In mode
  `abinitio` there is no hint support, so all of them are left out. Partial
  CDS are not affected;
- assigns the locus tags to each gene and all its parts;
- drops `start_codon`, `stop_codon` and `intron` rows, and includes the stop
  codon in the CDS;
- marks models without a start or stop codon in the genome (of
  `translation_table`) as `partial`, in biological orientation as the ENA
  GFF3 page specifies (`start` is the 5' end, on the minus strand the higher
  coordinate). ENA's validator gff3tools reads it this way from version 6.0.0
  on; gff3tools 5.5.1, bundled with Webin-CLI 11.0.0, accepts the file but
  adds partial markers of its own on minus-strand partial CDS;
- names tRNAs `tRNA-Xxx` and leaves out features ENA rejects: tRNAs outside
  50-150 bp, tRNAs inside a CDS, and rRNAs overlapping a CDS or another rRNA
  on the same strand;
- with `ena.assembly_report`, stops if a sequence with features is missing
  from the assembly or differs in length from it (the annotation must be made
  on the submitted sequences).

Everything left out is listed in `ena/paludamentum.ena.report.txt`, with
counts; `ena/paludamentum.ena.ids.tsv` maps the gene and transcript IDs of
`paludamentum.gff3` to the locus tags. BRAKER4 checked the output of its
converter with gff3tools 5.5.1 and with gff3tools main (commit ad73ea2).

Submission is done by you. [ena_submission.md](ena_submission.md) is a
step-by-step guide with scripts for many genomes. In short:

1. Register the locus tag prefix with ENA.
2. If the assembly is not in INSDC yet, submit it first (Webin-CLI
   `-context genome`); the annotation refers to its sequences.
3. Write a manifest with `ANALYSIS_TYPE DECOUPLED_ANNOTATION`, `PRIMARY_ID`
   set to the assembly's GCA accession (the `assembly_accession` line of
   `paludamentum.ena.report.txt` with `ena.assembly_report`), and `GFF3` set
   to `paludamentum.ena.gff3.gz` (compress the file first, Webin-CLI rejects a
   plain `.gff3`).
   Write species, assembly and Paludamentum version into `DESCRIPTION`,
   Webin-CLI has no field for the species.
4. Run `webin-cli -context annotation` with `-validate` first, then with
   `-submit`.
5. Once the annotation is public,
   [add the species](ena_submission.md#6-add-the-species): link the sample of the
   assembly and put the species name into the title. Without this step ENA shows
   neither scientific name nor taxonomy ID.

`bin/gff3_to_ena.py` needs only the Python standard library and also
converts GFF3 files of other pipelines: it keeps their `product`, `note`,
`inference` and `experiment`, and takes the program for `inference` from
`--inference-program PROGRAM[:VERSION]` when the source column is `.`
(`bin/gff3_to_ena.py --help`).

## Report

`report.html` (`bin/paludamentum_report.py`): the Paludamentum logo, run
summary (version, mode, the evidence the run used: proteins, reads or BAMs,
a given StringTie assembly with or without reads, chains; gene finder, model,
HC genes, output prefix), methods (`methods.md`), output files, gene set statistics,
completeness (chart in the colours of the BUSCO plot), evidence support,
sanity filter, UTRs, ncRNA (bar chart of the ncRNAs per type and tool),
OMArk, gffcompare, FANTASIA, software versions (`qc/software_versions.tsv`)
and the references of `citations.md`. One self-contained file; sections
without data are left out. All plots share one style (`bin/plot_style.py`:
page width, 200 dpi, common font sizes) and the report shows each PNG at its
physical size, so the text of all plots is equally large.

## Outputs

```
<outdir>/
  paludamentum.gff3, paludamentum.gtf, paludamentum_proteins.fa, paludamentum_cds.fa
  paludamentum_with_ncRNA.gff3                       ncrna.run
  paludamentum_go.gff3, paludamentum_with_ncRNA_go.gff3    fantasia.run
  report.html
  intermediate/
    combined.gff3                              output of combine_genesets.py, before the sanity filter
    combined.settings.tsv                      assembly statistics and thresholds used by combine_genesets.py
    <tool>_ab_initio.gff3                      ab initio predictions, before the sanity filter
    paludamentum_sanity_filtered.gff3                after the sanity filter, before the UTRs
  qc/
    sanity_filter.tsv, utr_report.tsv
    gene_support.tsv, gene_set_statistics.txt, *.png
    software_versions.tsv                      gene finder and post-processing tools; reused results as "not run, <tool>.result: <file name>"
    compleasm_genome/summary.txt, compleasm_proteins/summary.txt,
    busco_genome_short_summary.txt, busco_proteins_short_summary.txt,
    completeness.tsv, completeness.png,
    paludamentum_longest_isoform.gff3, paludamentum_longest_isoform_proteins.fa     qc.busco_lineage
    omark_summary.txt                          qc.omark
    gffcompare.stats                           qc.reference_annotation
    fantasia/                                  fantasia.run
  ncrna/                                       ncrna.run
  ena/                                         ena.locus_tag_prefix
    paludamentum.ena.gff3, paludamentum.ena.ids.tsv, paludamentum.ena.report.txt
```

## Checks on real data

On the final *T. rubripes* annotations of the TransDecoder flow (Tiberius
vertebrates and Vipsania etb1go6q, runs of 2026-09-26) with the reference
annotation of the benchmark (`annot_cds.gff`) (gffcompare `--strict-match -e 3 -T` on CDS lines,
sensitivity/precision):

| Annotation | Transcript level | Gene (locus) level |
| --- | --- | --- |
| Tiberius, before the sanity filter | 44.3 / 43.3 | 72.2 / 67.3 |
| Tiberius, after the sanity filter | 44.3 / 43.3 | 72.2 / 67.3 |
| Tiberius, after the UTRs | 44.3 / 43.3 | 72.2 / 67.3 |
| Vipsania, before the sanity filter | 39.6 / 38.8 | 64.6 / 58.9 |
| Vipsania, after the sanity filter | 39.6 / 38.8 | 64.6 / 58.9 |

The UTR step changed no CDS (compared line by line) and added UTRs to 14,421
of the 23,946 Tiberius transcripts without UTRs (the 17,353 HC transcripts
had UTRs already). compleasm 0.2.9 on the longest isoforms (eukaryota_odb12):
S 79.84 %, D 15.50 %, F 2.33 %, M 2.33 %.

## Not ported

From BRAKER4 and GALBA2: re-prediction of transcripts with in-frame stop
codons (needs AUGUSTUS parameters; the sanity filter removes them instead),
TSEBRA (`bin/merge_annotations.py` is the merge), AGAT (the normaliser
replaces it), the BUSCO rescue `best_by_compleasm` (deferred: only the
Drusilla flow drops *ab initio* genes; to be decided with the completeness
numbers of the Drusilla and TransDecoder flows), repeat masking (a step before
the prediction).
