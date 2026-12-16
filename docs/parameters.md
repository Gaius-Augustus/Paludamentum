# Parameters

All inputs and settings of the pipeline go into one YAML file. A commented
template is [conf/parameters.yaml](../conf/parameters.yaml). Pass the file to
the launcher:

```bash
paludamentum --params_yaml parameters.yaml --nf_config slurm_generic
```

`--nf_config` takes a path or the name of a config in `conf/`, see
[hpc.md](hpc.md). The launcher also accepts most parameters on the command
line (`paludamentum --help`); command line values override the file. The
launcher writes the merged parameters of a run to `<outdir>/params.yaml`.

## Input Data
### Genomic Sequences (Required Input)
Path to the genome FASTA file.

Example:
```yaml
genome: /path/to/genome.fa
```

### Protein Sequences (required for every mode except `abinitio`)
Path to one or more FASTA files with protein sequences aligned to the target genome.
Multiple files are concatenated in input order. Evidence runs (`rnaseq`,
`isoseq`, `mixed`) always need protein evidence: `combine_genesets.py`
reads four DIAMOND tables, miniprot alignments and miniprothint hints.

Example:
```yaml
proteins: /path/to/proteins.faa
```

Or a list:
```yaml
proteins: [
  /path/to/proteins1.faa,
  /path/to/proteins2.faa,
]
```

### ODB12 Partitions (Optional)
Provide one or more named partitions to download and merge into the protein evidence.
Available partitions: `Metazoa`, `Vertebrata`, `Viridiplantae`, `Arthropoda`, `Fungi`,
`Alveolata`, `Stramenopiles`, `Amoebozoa`, `Euglenozoa`, `Eukaryota`.

Example:
```yaml
odb12Partitions: [
  Metazoa,
  Fungi,
]
```

### RNA-Seq/Iso-Seq (Local)
The pipeline accepts local long and short read data. Add the absolute paths of your files to:
`rnaseq_single`, `rnaseq_paired`, `isoseq`.

The launcher expands `~` and environment variables and resolves relative
paths against the directory where it is launched, not the directory of
`params.yaml`; Nextflow itself does neither, so a params file that is passed
to `nextflow run` directly needs absolute paths. Paths must not contain spaces.

#### `rnaseq_paired`
Three forms are accepted:

1. **Single glob string** (most concise — matches one or many libraries):
   ```yaml
   rnaseq_paired: "/abs/path/to/rnaseq/*_{1,2}.fastq.gz"
   ```
   A list of glob strings is **not** supported; use one glob that covers
   all libraries, or switch to the explicit list form below.

2. **List of explicit `[r1, r2]` pairs** (one entry per library):
   ```yaml
   rnaseq_paired:
     - ["/abs/path/RNA/SRR37921248_1.fastq", "/abs/path/RNA/SRR37921248_2.fastq"]
     - ["/abs/path/RNA/SRR37921249_1.fastq", "/abs/path/RNA/SRR37921249_2.fastq"]
     - ["/abs/path/RNA/SRR37921250_1.fastq", "/abs/path/RNA/SRR37921250_2.fastq"]
     - ["/abs/path/RNA/SRR37921251_1.fastq", "/abs/path/RNA/SRR37921251_2.fastq"]
   ```

3. **Flat list of exactly two FASTQ files** (treated as a single library):
   ```yaml
   rnaseq_paired:
     - /abs/path/sample_R1.fastq.gz
     - /abs/path/sample_R2.fastq.gz
   ```

#### `rnaseq_single` and `isoseq`
Either a glob string or a YAML list of FASTQ files:
```yaml
rnaseq_single:
  - /abs/path/sample_a.fastq.gz
  - /abs/path/sample_b.fastq.gz
```


### RNA-Seq/Iso-Seq (SRA-download)
RNA-Seq and Iso-Seq libraries can also be automatically downloaded from the Sequence-Read-Archive by specifying their SRA IDs at
`rnaseq_sra_paired`, `rnaseq_sra_single`, `isoseq_sra`.  
An accession whose download fails twice (a network error, or a run that `fasterq-dump` cannot read) is dropped
with an `Error is ignored` note, as a library below `min_alignment_rate` is dropped; the other libraries go on,
and `-resume` tries the dropped accession again. The reads stay in the Nextflow work directory; with
`keep_downloads: true` they are also copied to `sra_downloads/` in `outdir`.


## Parameters
You can also set parameters of the pipeline within the file, default parameters that you can overwrite are:

| Parameter                  | Default Value                          | Description                                                                                                  |
| -------------------------- | -------------------------------------- | ------------------------------------------------------------------------------------------------------------ |
| `threads`                  | `48`                                   | Default number of CPUs reserved per task. Every tool runs with exactly the CPUs reserved for its task (`task.cpus`); a site config that sets `process.cpus` overrides this default. |
| `outdir`                   | `"results"` (the launcher sets `<genefinder>_results`) | Directory where all final results are written.                                                               |
| `scoring_matrix`           | `"conf/blosum62.csv"` | Amino acid substitution scoring matrix used by homology-based tools.                                         |
| `protein_top_species`      | `13`                                   | A protein database of more than 1,000,000 proteins whose ids all name their species (OrthoDB `<taxid>_<n>:<hex>`, or `<Genus>_<species>_<id>` of reference proteomes) is reduced to the proteins of this many species, those with the most best DIAMOND hits of the gene finder proteins, before miniprot. `0` keeps the whole database. |
| `mode`                     | inferred                               | Pipeline mode, see [Mode](#mode).                                                                            |
| `auto_model`               | `true`                                 | Read by the launcher: in a run with evidence and the model of one gene finder only, add the matching model of the other one (Vipsania `Fungi` and Tiberius `fungi`, ...), see [Matching models](../README.md#matching-models). `false` (`--no_auto_model`) runs what was given. |
| `keep_downloads`           | `false`                                | Copy the reads downloaded from SRA to `sra_downloads/` in `outdir`. Off, they are kept in the work directory only, which saves a second copy of every library. |
| `min_alignment_rate`       | `null` (80; 50 with rustar)            | RNA-Seq and Iso-Seq libraries whose alignment rate (percent) is below this value are dropped. Unset, the threshold is 80 for the rate of `samtools flagstat` (HISAT2, minimap2) and 50 for short reads aligned by rustar (`rnaseq_aligner: rustar`, see below). A value given applies to both; 0 keeps every library. If every RNA-Seq (or every Iso-Seq) library is dropped, the run stops with an error. |
| `rnaseq_aligner`           | `hisat2`                               | Aligner of the short-read FASTQ files, the SRA runs and the pyVARUS run (`varus.run`): `hisat2` or `rustar`, see [Short introns and the rustar aligner](#short-introns-and-the-rustar-aligner). `--rnaseq_aligner` on the command line. |
| `min_intron_len`           | none                                   | Shortest intron in bp, from 15 to 38, for species with introns shorter than 32 bp (ciliates). Goes to the aligner, to pyVARUS and to bam2hints; below 20 only with `rnaseq_aligner: rustar` or with BAM files. See [Short introns and the rustar aligner](#short-introns-and-the-rustar-aligner). `--min_intron_len` on the command line. |
| `max_intron_len`           | the clade's value, else `500000`       | Longest intron in bp, a whole number of at least 20 and greater than `min_intron_len`. Unset, `max_intron_len` of the clade of the gene finder model in `hc_table` (20,000 for Fungi, Chlorophyta and Bacillariophyta), else 500,000, the default of HISAT2. Goes to HISAT2 or rustar, to pyVARUS, to bam2hints and, below 200,000, to minimap2. Set it for compact genomes outside those clades, above all with `rnaseq_aligner: rustar`. See [Longest intron](#longest-intron). `--max_intron_len` on the command line. |
| `strand_fix`               | `true`                                 | Recover the library strandedness of every short-read BAM before merging and StringTie (`STRAND_FIX_BAM`, `drusilla strand-fix-bam`): the protocol of each run is inferred from its spliced reads, and the `XS` tag is set on all reads of stranded runs. Reads of unstranded runs are unchanged. Not applied to Iso-Seq BAMs; pyVARUS directories bring no BAM. The per-BAM report is `intermediate/strand_fix/<bam>.strand_runs.tsv`. Set `false` to skip it. |
| `strand_fix_run_regex`     | none                                   | Regex whose group 1 is the run id in the read names of a user BAM (`rnaseq_bam`) that pools several runs, e.g. from VARUS. Without it Drusilla's default is used (leading letters and digits, e.g. `SRR123456`). A HISAT2 BAM of the pipeline is always one run. |
| `hc_table`                 | `"conf/hc_genes.yaml"`                 | Clade table for the combined HC flow: insect clades trigger `--drop-lone-single-exon tiberius`, `classifier_clade` names the training clade of the selection classifier that covers the clade (a clade with neither it nor `standard_thresholds: true` gets the classifier's conservative locus threshold; `standard_thresholds: true` applies the thresholds of the training clades although the classifier has not seen the clade). `max_intron_len` is the longest intron of the clade, unless the run sets `max_intron_len` (see [Longest intron](#longest-intron)). It does not choose the Drusilla model (`drusilla.model`). Today Vertebrata, Mammalia (`classifier_clade: vertebrates`), Insecta, Lepidoptera (`insects`), Mesangiospermae (`embryophyta`), Fungi (`fungi`), and Chlorophyta and Bacillariophyta (`standard_thresholds: true`); `max_intron_len` 20,000 for Fungi, Chlorophyta and Bacillariophyta, 500,000 for the others. |
| `translation_table`        | `1`                                    | NCBI translation table of the nuclear genome: 1, 6, 10, 15, 29 or 30. With another table than 1, Vipsania is trained from scratch on the genome, Tiberius does not run, and TD2, Drusilla, miniprot, the sanity filter and the protein files read the table. See [translation_table.md](translation_table.md). |
| `td2_predict_args`         | none                                   | Options appended to `TD2.Predict`, for example `"--precise"`.                                                |
| `combine.classifier`       | `"conf/combiner_classifier_v1.json"`   | Selection model of `combine_genesets.py --classifier`: gradient-boosted trees (JSON, no extra dependency) that give every candidate structure P(model = reference CDS) from the tools, structure, locus context and RNA / protein evidence; a locus is kept when its best candidate reaches the model's locus threshold (0.25; 0.30 for clades the model was not trained on), further isoforms need 0.25. Full-length transcripts (`--chains`, mixed and Iso-Seq runs) raise the log-odds of a structure whose CDS chain lies in one of them by 1.5 (`combine_genesets.py --chain-logit-full`, calibrated on H. sapiens: +1.2 to +1.7 transcript F1). Trained on 15 species outside the benchmark set; measured +2.6 transcript / +2.4 gene F1 over the tier rules on the 31 benchmark species. `false` selects by the tier rules. |
| `combine.classifier_proteins` | `"conf/combiner_classifier_protonly_v1.json"` | Selection model of mode `proteins` (genome and proteins, no transcript evidence): the same recipe trained on the keep-all pools of the two gene finders of the 15 training species with protein evidence alone (41 features, no RNA-Seq features); a locus is kept when its best candidate reaches 0.20 (0.30 for clades with neither `classifier_clade` nor `standard_thresholds`), further isoforms need 0.30 (the sensitive end of the flat F1 plateau 0.20 to 0.30 of the species-out cross-validation; `combine.t_locus: 0.15` adds about one point of sensitivity for up to one point of gene-level F1). Measured on the 31 benchmark species with OrthoDB protein sets: +5.4 transcript / +8.9 gene F1 over Tiberius alone (29 of 31 species better), +2.7 / +3.5 over the tier rules (30 of 31). `false` selects by the tier rules. |
| `combine.classifier_vipsania` | `"conf/combiner_classifier_vipsania_v1.json"` | Selection model of the evidence modes without a Tiberius model (Vipsania, revised TD2 and Drusilla as gene sets): the same recipe trained on the keep-all pools of the 15 training species without the Tiberius gene set (47 features); locus threshold 0.225, isoforms 0.25, the same for clades outside the HC table (which the clades of this flow are). Measured on the 31 benchmark species with the Tiberius gene set removed: 57.4 transcript / 71.2 gene F1, Vipsania alone 44.2 / 54.8, with Tiberius 60.1 / 74.6. `false` selects by the tier rules, which keep almost nothing without Tiberius. |
| `combine.classifier_abinitio` | `"conf/combiner_classifier_abinitio_v1.json"` | Selection model of mode `abinitio` when both gene finders are given (their two predictions, no evidence): the same recipe trained on the keep-all pools of the 15 training species without any evidence, from the tools, the structure and the locus context (18 features); locus threshold 0.30, isoforms 0.25, the same for clades outside the HC table. Measured on the 31 benchmark species: 49.4 transcript / 63.9 gene F1, Tiberius alone 47.9 / 59.2, Vipsania alone 44.2 / 54.8 (precision-driven; vertebrates lose 3.4 transcript F1). `false` selects by the tier rules. |
| `combine.t_locus`          | none                                   | Classifier mode: locus threshold on P, overriding the model's (0.25, in mode `proteins` 0.20, without a Tiberius model 0.225, in the ab initio combination 0.30; 0.30 for a clade with neither `classifier_clade` nor `standard_thresholds` in the HC table with the first two models). With `-resume` a change reruns only the combine step and the post-processing. |
| `combine.t_iso`            | none                                   | Classifier mode: isoform threshold on P, overriding the model's (0.25 in the default run, modes `isoseq` and `mixed`, without a Tiberius model and in the ab initio combination; 0.30 in mode `proteins`). |
| `combine.fragmented_l50`   | `100`                                  | Evidence modes with Tiberius, classifier mode: an assembly whose L50 (the number of the longest sequences that hold half of the genome) exceeds this is fragmented and gets `combine.t_locus_fragmented` as its locus threshold, also for a clade new to the classifier. `null` switches this off; `combine.t_locus` overrides it. `intermediate/combined.settings.tsv` gives the L50 and the threshold a run used. |
| `combine.t_locus_fragmented` | `0.10`                               | The locus threshold of a fragmented assembly (see `combine.fragmented_l50`). Many genes of such an assembly have only partial models whose low P would cost the whole locus. |
| `combine.rescue_protein_cov` | `0.9`                                | Classifier mode in every mode with transcripts, with or without a Tiberius model (measured only with Tiberius; `combine.fragmented_l50` keeps its narrower scope): protein rescue. A locus whose best candidate stays below the locus threshold is kept if one of its candidates has at least two CDS exons, a best DIAMOND hit covering at least this fraction of the candidate and of the protein, and protein hints for at least `combine.rescue_protein_introns` of its introns; the candidate with the highest P among those becomes the primary transcript (`primary_protein_rescue`). Acts in addition to whichever locus threshold applies. `null` switches it off. See [combined_flow.md](combined_flow.md#protein-rescue). |
| `combine.rescue_protein_introns` | `0.5`                            | Share of the introns of a candidate that needs protein hints for the protein rescue (see `combine.rescue_protein_cov`). Unused when the rescue is off. |
| `combine.rescue_diamond_cov` | `0.8`                                | Same scope as `combine.rescue_protein_cov`: DIAMOND rescue. A locus whose best candidate stays below the locus threshold is also kept if one of its candidates has a best DIAMOND hit covering at least this fraction of the candidate and of the protein, DIAMOND hits in at least `combine.rescue_diamond_taxa` taxa and P of at least `combine.rescue_diamond_p` (no intron condition); the candidate with the highest P among those becomes the primary transcript (`primary_diamond_rescue`). `null` switches it off. See [combined_flow.md](combined_flow.md#diamond-rescue). |
| `combine.rescue_diamond_taxa` | `3`                                 | Minimum number of taxa with a DIAMOND hit for the DIAMOND rescue. Unused when the rescue is off. |
| `combine.rescue_diamond_p` | `0.15`                                 | Minimum P of a candidate for the DIAMOND rescue. Unused when the rescue is off. |
| `combine.rescue_rna_introns` | `2`                                  | Same scope as `combine.rescue_protein_cov`: RNA-Seq rescue. A locus whose best candidate stays below the locus threshold is also kept if one of its candidates has at least this many introns, all supported by RNA-Seq, at least `combine.rescue_rna_cov` of its CDS covered by reads and P of at least `combine.rescue_rna_p`; the candidate with the highest P among those becomes the primary transcript (`primary_rna_rescue`; a candidate that also qualifies for the protein or DIAMOND rescue keeps that reason). Needs intron hints and a coverage track. `null` switches it off. See [combined_flow.md](combined_flow.md#rna-seq-rescue). |
| `combine.rescue_rna_cov`   | `1.0`                                  | Minimum share of the CDS of a candidate covered by RNA-Seq reads for the RNA-Seq rescue. Unused when the rescue is off. |
| `combine.rescue_rna_p`     | `0.10`                                 | Minimum P of a candidate for the RNA-Seq rescue. Unused when the rescue is off. |
| `combine.split_loci`       | `cds`                                  | Every mode, with the classifier and with the tier rules: locus split. After a gene of a cluster is selected, its candidates that share no CDS base with the gene (`cds`) or whose CDS span does not overlap it (`span`) are selected again as a gene of their own, instead of becoming its isoforms or being rejected. Clusters chain overlapping CDS spans, so one long model (e.g. a gene finder's fusion of neighbouring genes) could merge several genes into one. `null` switches it off. See `docs/combined_flow.md`. |
| `combine.t_locus_auto`     | `true`                                 | Classifier mode; `combine.t_locus` overrides it: locus threshold from the threshold ladder. `combine_genesets.py` also writes the gene sets selected at the lower thresholds of `combine.t_locus_ladder`, and the run selects with the one chosen by `combine.t_locus_rule` against its intron hints (RNA-Seq / Iso-Seq hints with at least two reads and the protein hints of miniprot; `qc/locus_threshold.tsv`). The ab initio combination has no intron hints and chooses by BUSCO instead (needs `qc.busco_lineage`; `qc/locus_threshold_busco.tsv`). For genomes unlike the training species of the classifier (protists), where a locus below the threshold loses a correct *ab initio* model. See [combined_flow.md](combined_flow.md#locus-threshold-from-the-threshold-ladder). |
| `combine.t_locus_auto_mixed` | `false`                              | Mixed mode (short and Iso-Seq reads): the threshold ladder of `combine.t_locus_auto` runs only when this is `true`. Off by default, because on the benchmark (Dec 2026, 13 mixed runs) the run's own locus threshold was the most accurate one in every run and the ladder lowered the gene F1 by 1.9 points. |
| `combine.t_locus_rule`     | `'precision'`                          | Rule of `combine.t_locus_auto` with intron hints: `precision` takes the lowest threshold of the ladder whose intron precision against the hints is at most `combine.t_locus_precision_drop` points below that at the run's threshold; `f1` takes the threshold with the highest intron F1 (the earlier rule; it chose 0.01 in 36 of 37 benchmark species and lowered gene F1 by 6.5 points). The ab initio combination chooses by BUSCO and ignores it. |
| `combine.t_locus_precision_drop` | `0.5`                            | Points of intron precision that the `precision` rule accepts below the precision at the run's threshold. |
| `combine.t_locus_ladder`   | `0.2,0.15,0.1,0.05,0.03,0.02,0.01`     | The thresholds below the run's locus threshold that `combine.t_locus_auto` may choose (thresholds at or above the run's are ignored). |
| `combine.t_locus_busco_tolerance` | `1.0`                           | Ab initio combination only: points of BUSCO completeness the chosen gene set may lie below the most complete *ab initio* gene set. |
| `combine.busco_markers`    | `true`                                 | Needs `qc.busco_lineage`. compleasm (protein mode) on the proteins of the four gene sets; every BUSCO that a candidate model has complete stays complete in the selection: the complete model becomes the primary transcript of the gene it overlaps (`primary_busco`), also of a locus below the locus threshold. See [combined_flow.md](combined_flow.md#busco-markers). |
| `combine.busco_genome_models` | `true`                              | With `combine.busco_markers`: compleasm on the genome runs in the combine step (and its summary serves the completeness assessment), and the valid gene models of the BUSCOs complete in the genome but in no candidate are added (`primary_busco_genome`): miniprot alignment without frameshift or internal stop, introns of at least 20 nt with canonical splice sites, start and stop codon. |
| `combine.min_locus`        | `4`                                    | Tier rules only (`combine.classifier = false`): minimum tier of the best model of a locus for `combine_genesets.py` to keep the locus. Everything else uses the script defaults; see `combine_genesets.py --help`. |

The location of the required executables is set by default so that they are available in your path, unless you are using the Singularity container:
| Tool Parameter                       | Default Value                           | Description                                                         |
| ------------------------------------ | --------------------------------------- | ------------------------------------------------------------------- |
| `tools.hisat2`                       | `"hisat2"`                              | Path or module name for HISAT2 aligner.                             |
| `tools.hisat2_build`                 | `"hisat2-build"`                        | Path to HISAT2 genome index builder.                                |
| `tools.rustar`                       | `"rustar-aligner"`                      | rustar-aligner (index and alignment) with `rnaseq_aligner: rustar`. |
| `tools.minimap2`                     | `"minimap2"`                            | Path to Minimap2 aligner (used for Iso-Seq).                        |
| `tools.stringtie`                    | `"stringtie"`                           | Path to StringTie3 for transcript assembly.                          |
| `tools.samtools`                     | `"samtools"`                            | Path to Samtools for BAM/FASTQ operations.                          |
| `tools.transdecoder_util_gtf2fa`     | `"gtf_genome_to_cdna_fasta.pl"`         | Utility for converting GTF + genome → cDNA FASTA.                   |
| `tools.transdecoder_util_orf2genome` | `"cdna_alignment_orf_to_genome_orf.pl"` | Maps the revised TD2 ORFs from transcript to genome coordinates.    |
| `tools.transdecoder_gtf2gff`         | `"gtf_to_alignment_gff3.pl"`            | Converts GTF to alignment-style GFF3 (writes the GFF3 that TD2 needs from the StringTie assembly). |
| `tools.td2_longorfs`                 | `"TD2.LongOrfs"`                        | Long ORF detection of TD2.                                          |
| `tools.td2_predict`                  | `"TD2.Predict"`                         | ORF prediction of TD2.                                              |
| `tools.diamond`                      | `"diamond"`                             | DIAMOND, used both for species selection (12-col) and the four combine_genesets runs (14-col). |
| `tools.miniprot`                     | `"miniprot"`                            | miniprot: protein-to-genome aligner.                                |
| `tools.miniprot_boundary_scorer`     | `"miniprot_boundary_scorer"`            | miniprot boundary scorer for boundary refinement.                   |
| `tools.miniprothint`                 | `"miniprothint.py"`                     | miniprothint wrapper for protein hints.                             |
| `tools.bam2hints`                    | `"bam2hints"`                           | Converts RNA-Seq BAM alignments into intron hints.                  |
| `tools.bedtools`                     | `"bedtools"`                            | `bedtools genomecov -bg -split` writes `rna_cov.bg.gz` for combine_genesets. |



### Aligned RNA-Seq reads (BAM)
Already aligned short reads, for example from VARUS, go to `rnaseq_bam` as a
list of BAM files. They skip the alignment (HISAT2 or rustar). A BAM whose header does not say
`SO:coordinate` is sorted first; a coordinate-sorted one is used as it is.
Like the HISAT2 BAMs, user BAMs go through the strand fix (`strand_fix`); the
run ids are taken from the read names (`strand_fix_run_regex`).

### Aligned Iso-Seq reads (BAM)
Already aligned Iso-Seq reads go to `isoseq_bam` as a list of BAM files
(spliced alignments, as `minimap2 -ax splice:hq -uf` writes them). They skip
minimap2 and the alignment rate filter. A BAM whose header does not say
`SO:coordinate` is sorted first. They are merged with the BAMs of `isoseq`
and `isoseq_sra`, and StringTie (`-L`) and `bam2hints` read the merged BAM.
With short-read input of any kind the run is a mixed run.

### pyVARUS output directories
[pyVARUS](https://github.com/Gaius-Augustus/pyVARUS) writes `stringtie.gtf`
and `hints.gff` next to `VARUS.bam`, made as the pipeline makes them from a
BAM. Pass the output directory instead of the BAM; this also works after
`varus run --drop-bam`. The directories skip mapping, `bam2hints` and
StringTie. A pyVARUS directory brings no BAM: with pyVARUS input only,
there is no coverage track, and `combine_genesets.py` runs without
`--coverage` (the intron hints are used).

```yaml
rnaseq_varus:                # short-read runs
  - /path/to/varus_short
isoseq_varus:                # --longreads runs
  - /path/to/varus_long
```

`rnaseq_varus` counts as short reads and `isoseq_varus` as Iso-Seq when the
mode is inferred. The pipeline checks that the run used the same genome (MD5
in `VARUS.manifest.tsv`) and the right read type. A directory of an older
pyVARUS without `stringtie.gtf` needs
`varus assemble genome.fa --short DIR/VARUS.bam --outdir DIR` first (`--long`
for long reads).

The hints of several sources of one read type (several directories, or
directories and reads) are summed as `bam2hints` would count them on all
reads. In mixed mode both hint files (short reads and Iso-Seq) go to
`combine_genesets.py`, which sums them per intron. The combined HC flow
needs one assembly of all reads of a read type: in `rnaseq` and `isoseq`
mode pass exactly one directory and no other reads of that type. In `mixed`
mode it needs one `stringtie --mix` assembly of both read types:

```sh
varus assemble genome.fa --short varus_short/VARUS.bam --long varus_long/VARUS.bam --outdir varus_mixed
```

```yaml
rnaseq_varus: /path/to/varus_short
isoseq_varus: /path/to/varus_long
mixed_varus:  /path/to/varus_mixed
```

Then pass no other short reads or Iso-Seq. `mixed_varus` is used only in
mixed mode. `varus replay` rebuilds a BAM deleted by
`--drop-bam`.

A mixed run can also use what a pyVARUS run produced without `mixed_varus`,
and then combine it with reads, BAM files or SRA accessions of the other
read type. Pass the files, not the directory:

- the BAM (`varus run --keep-bam`, or rebuilt with `varus replay`) as
  `rnaseq_bam` or `isoseq_bam`: the pipeline assembles both read types
  together, or
- the assembly `stringtie.gtf` as `rnaseq_stringtie` or `isoseq_stringtie`:
  it is used side by side with the assembly of the other read type, and its
  intron hints are derived from the assembly (not taken from `hints.gff`),
  see [StringTie assemblies](#stringtie-assemblies).

### pyVARUS inside the pipeline
The pipeline can run pyVARUS itself, so that a run needs no RNA-Seq data of
your own. It is off by default and only runs with `varus.run: true`
(`--varus_species "Genus species"` on the command line sets both keys).
`RUN_PYVARUS` asks NCBI SRA for the short-read RNA-Seq runs of the species
(`varus runlist`), builds the index of the aligner (`varus index`; HISAT2, or
rustar with `rnaseq_aligner: rustar`) and samples reads until further batches
add little coverage (`varus run --keep-bam --max-intron-len`, see
[Longest intron](#longest-intron); with `min_intron_len` also
`--min-intron-len`, see [Short introns and the rustar aligner](#short-introns-and-the-rustar-aligner)). Its BAM
is used like a BAM of `rnaseq_bam`: strand fix, StringTie assembly, intron
hints and coverage track are made by the pipeline. It combines with
`rnaseq_paired`, `rnaseq_single`, `rnaseq_bam` and the SRA accessions, not
with `stringtie` or `rnaseq_varus`.

```yaml
varus:
  run: true
  species: "Schizosaccharomyces pombe"
  email: you@example.org
```

| Parameter | Default | Description |
| --- | --- | --- |
| `varus.run` | `false` | Run pyVARUS inside the pipeline. |
| `varus.species` (`--varus_species`) | none | Binomial species name whose RNA-Seq runs are sampled; required with `varus.run`. |
| `varus.email` (`--varus_email`) | none | Contact e-mail for NCBI Entrez (recommended by NCBI). |
| `varus.logan` (`--varus_logan`) | `false` | Pre-screen the candidate runs with their Logan contigs first (`varus run --logan`), which avoids downloads of runs that do not fit the genome. |
| `varus.max_batches` | `1000` | Upper bound of download iterations (`varus run --max-batches`). |
| `varus.max_runs` | `0` (all) | Use only the first N runs of the species (`varus runlist --max-runs`). |
| `varus.extra_args` | none | Appended verbatim to `varus run`. |

Notes:

- The task needs internet access and runs on the default executor with
  `threads` CPUs; its memory follows the genome size (`hisat2-build` needs
  about 8 times the FASTA; rustar about 30 times while it inserts the
  junctions it has found into its index), 32 GB at least. Its time limit is 72 h.
- sra-tools may cache downloads in `~/.ncbi/public/sra`. pyVARUS recommends
  to switch that cache off once:
  `echo '/repository/user/cache-disabled = "true"' >> ~/.ncbi/user-settings.mkfg`.
- `<outdir>/varus/` gets `Runlist.tsv`, `RunStatistics.csv`, `Coverage.csv`,
  pyVARUS' `CITATIONS.md`, and `VARUS.manifest.tsv` with
  `VARUS.splicedb.log.gz`, from which `varus replay` rebuilds the BAM
  (see the pyVARUS README). The BAM is published there as `pyvarus_run.bam`
  only with `keep_downloads: true`.
- Short reads only. For long reads run `varus run --longreads` yourself and
  pass the directory as `isoseq_varus`.
- Without containers, `varus` and its tools (HISAT2 or rustar-aligner,
  SAMtools, sra-tools, StringTie) must be on `PATH`.

### Short introns and the rustar aligner
Two settings, the same as in BRAKER4 (`rnaseq_aligner`, `min_intron_len`),
let the pipeline use RNA-Seq introns shorter than 32 bp, as in ciliates
(*Paramecium*: most introns 20 to 35 bp; *Stentor coeruleus*: 15 and 16 bp).
Without them nothing changes.

```yaml
rnaseq_aligner: rustar   # instead of HISAT2, for the reads and for pyVARUS
min_intron_len: 15       # shortest intron, 15 to 38
```

On the command line: `--rnaseq_aligner rustar --min_intron_len 15`. The
combinations:

| Setting | FASTQ files and SRA runs | pyVARUS run (`varus.run`) | Intron hints (bam2hints) |
| --- | --- | --- | --- |
| neither (default) | HISAT2 | HISAT2 | introns from 32 bp |
| `rnaseq_aligner: rustar` | rustar | `varus index/run --aligner rustar` | introns from 32 bp |
| `min_intron_len: N` (N from 20) | HISAT2 `--min-intronlen N` | HISAT2, `varus run --min-intron-len N` | introns from N bp (`--minintronlen=N`) |
| both | rustar `--alignIntronMin N` | `--aligner rustar --min-intron-len N` | introns from N bp |

A test on *Stentor coeruleus* (genome in 10 kb pieces, four libraries of
4 million read pairs, Vipsania genes given, gffcompare 0.12.10 against the
reference; 6953 of its 7031 distinct introns are shorter than 32 bp):

| Run | Transcript sens. / prec. | Intron sens. / prec. | Reference introns < 32 bp found |
| --- | --- | --- | --- |
| HISAT2 (default) | 57.5 / 71.7 | 9.9 / 34.6 | 10.0 % |
| HISAT2, `min_intron_len: 20` | 57.5 / 71.7 | 9.9 / 34.6 | 10.0 % |
| rustar | 56.7 / 72.8 | 8.3 / 35.0 | 8.3 % |
| rustar, `min_intron_len: 15` | 60.6 / 75.4 | 33.1 / 68.7 | 33.6 % |

rustar alone does about as well as HISAT2. The gain comes from the
15 bp introns, which HISAT2 cannot align.

What each part does and what to know:

- **rustar.** [rustar-aligner](https://github.com/scverse/rustar-aligner)
  is a Rust reimplementation of STAR. `RUSTAR_INDEX` builds a STAR-format
  index of the genome (`--genomeSAindexNbases` and `--genomeChrBinNbits` set
  from the genome length and the number of sequences, as the STAR manual
  advises), and `RUSTAR_MAP` aligns each library in two-pass mode
  (`--twopassMode Basic`) with the `XS` strand tag on spliced reads
  (`--outSAMstrandField intronMotif`), which StringTie and the strand fix
  need. The image is `gaiusaugustus/rustar:0.2.0-32fbbc1` (label `rustar`),
  built in BRAKER4; the rustar version goes to `qc/software_versions.tsv`
  and the methods text names the aligner.
- **Memory and time.** rustar needs about 10 bytes of memory per genome base
  for the index (STAR: about 30 GB for a human genome), more in the two-pass
  alignment, which inserts the junctions of the first pass into the index:
  `RUSTAR_INDEX` asks for 11 x the genome size + 4 GB, `RUSTAR_MAP` for
  32 x + 8 GB, pyVARUS with rustar for 32 x + 16 GB (all at least 16 or
  32 GB, doubled on a retry). Large plant genomes may not fit on a node; a
  site config can lower the values with `withName`. rustar is slower than
  HISAT2 (BRAKER4 measured 6 min against 55 s on *O. tauri*, 13 Mb,
  2.3 million read pairs), and much slower with a long `max_intron_len`:
  set it for compact genomes, see [Longest intron](#longest-intron).
- **Alignment rate.** rustar writes no unmapped reads into its BAM, so
  `samtools flagstat` cannot tell the rate. For `min_alignment_rate` it is
  the share of reads that rustar placed on the genome, from its
  `Log.final.out` (STAR's format): mapped uniquely, to multiple loci, or to
  too many loci (more than 10; flagstat counts such reads of HISAT2 as
  mapped, too). A read pair counts only if both mates align, while flagstat
  counts single mates, so the rate is lower than HISAT2's. On four
  *Stentor coeruleus* libraries (4 million pairs each, the genome in 10 kb
  pieces) rustar placed 57 to 66 % of the pairs and HISAT2 aligned 79 to
  85 % of the reads; STAR on the full libraries placed 57 to 66 %, too.
  The default threshold for rustar is therefore 50, not 80; a
  `min_alignment_rate` you set applies to both aligners.
- **HISAT2** does not align introns shorter than 20 bp: such a gap becomes a
  deletion. `min_intron_len` below 20 is refused at startup when the
  pipeline or pyVARUS align reads with HISAT2. With BAM files only
  (`rnaseq_bam`) it is accepted: their introns were found by the aligner
  that made them (for STAR, `--alignIntronMin`).
- **Intron hints.** bam2hints drops an alignment with a gap of 15 to 31 bp
  as a whole (its `--minintronlen` 32); with `min_intron_len` N, introns
  from N bp give hints, also for Iso-Seq alignments. Gaps up to 14 bp are
  still closed as deletions. pyVARUS directories (`rnaseq_varus`) bring
  their own `hints.gff`, made with the setting of that pyVARUS run.
- **What is not changed.** Tiberius and Vipsania predict without intron
  hints and keep their own intron models; very short introns reach the gene
  set through the transcripts (StringTie, TD2, Drusilla) and the intron
  hints that `combine_genesets.py` reads. minimap2 (Iso-Seq) and miniprot
  (proteins) keep their own shortest intron.
- Whether rustar gives better gene sets than HISAT2 on genomes without very
  short introns has not been benchmarked; HISAT2 stays the default.

### Longest intron
`max_intron_len` is the longest intron in bp that the aligners, pyVARUS and
the intron hints accept. Unset, it is the value of the clade of the gene
finder model in `hc_table` (`conf/hc_genes.yaml`), the clade that also sets
the classifier thresholds: the `target_species` of the Tiberius model, else
the Vipsania model (a clade name such as `Fungi`, or a model id listed under
`vipsania_models`).

| Clade | `max_intron_len` |
| --- | --- |
| Fungi, Chlorophyta, Bacillariophyta | 20,000 |
| Vertebrata, Mammalia, Insecta, Lepidoptera, Mesangiospermae | 500,000 |
| any other clade, or no gene finder model | 500,000 (the default of HISAT2) |

A value you set (`max_intron_len: 20000`, `--max_intron_len 20000`) wins
over the table. It is a whole number of at least 20 and greater than
`min_intron_len`. The launcher and the Nextflow log name the value and where
it came from, and the methods text states it. Diatoms run with the Vipsania
model Stramenopiles alone (no Tiberius diatoms model) are not Bacillariophyta
in the table and get 500,000 unless you set it.

| Step | Option |
| --- | --- |
| HISAT2 (FASTQ files, SRA runs) | `--max-intronlen N` |
| rustar (`rnaseq_aligner: rustar`) | `--alignIntronMax N --alignMatesGapMax N` (the second: the gap between the mates of a pair) |
| pyVARUS run (`varus.run`) | `varus run --max-intron-len N` (pyVARUS 2.3.0) |
| bam2hints (short reads and Iso-Seq) | `--maxintronlen=N`: an alignment with a longer gap gives no hint (bam2hints' own default: 350,000) |
| minimap2 (Iso-Seq) | `-G N` when N is below 200,000, minimap2's default for spliced alignment; otherwise minimap2 keeps 200,000 |

minimap2 is not given a value above 200,000 because `-G` also sets its
chaining and alignment band, and a wider band slows spliced alignment; below
it the limit keeps longer introns out of the alignments that StringTie
assembles, not only out of the intron hints.

Why a compact genome needs a short limit (chromosome-level genomes, 200,000
read pairs, one pass, 16 threads):

- **rustar.** Without a limit it searches a window of 589,824 bp, as STAR
  does. It took 242 s against 10 to 11 s with `--alignIntronMax 20000
  --alignMatesGapMax 20000` on *Stentor coeruleus*, and 290 s against 28 s
  on *Paramecium bursaria*; a whole *S. coeruleus* library would need about
  110 h, more than a three-day job limit, and a *P. bursaria* library about
  13 h. The junctions up to 100 bp, which are all the real introns of these
  species, were the same with both settings; the wide window only added
  junctions longer than 20 kb. With `rnaseq_aligner: rustar`, reads to align
  and the 500,000 fallback (neither `max_intron_len` nor a value of the
  clade), the launcher warns.
- **HISAT2** is hardly faster with a limit (6 s against 8 s), but without
  one it aligned more than 1,100 junctions longer than 20 kb per 200,000
  *S. coeruleus* read pairs, which bam2hints would turn into intron hints.

### StringTie assemblies

A StringTie assembly made outside the pipeline goes to `stringtie`
(`--stringtie`): exactly one GTF; several files are an error. It replaces the
assembly. It can be combined with reads, BAM files and Iso-Seq reads: these
are mapped and merged into one BAM only, nothing is assembled. The BAM gives
the coverage track and the intron hints.

```yaml
stringtie: /path/to/stringtie.gtf
```

One assembly per read type goes to `rnaseq_stringtie` (the assembly of the
short reads) and `isoseq_stringtie` (the `stringtie -L` assembly of the
Iso-Seq reads): one GTF each, with the same requirements as `stringtie`.
Each stands for the reads of its type when the mode is inferred, and each
can come with the reads, BAM files or SRA accessions it was made from, which
are then aligned for the BAM only. They cannot be combined with `stringtie`
or with pyVARUS directories.

```yaml
rnaseq_stringtie: /path/to/short_reads.gtf
isoseq_stringtie: /path/to/isoseq_L.gtf
```

In a mixed run (`rnaseq_*` and `isoseq_*` inputs together) the one assembly
of the run is made as follows:

| Short reads | Iso-Seq reads | The one assembly |
| --- | --- | --- |
| FASTQ, SRA, BAM | FASTQ, SRA, BAM | `stringtie --mix` of the two merged BAMs (as before) |
| `rnaseq_stringtie` | `isoseq_stringtie` | the two given assemblies side by side |
| FASTQ, SRA, BAM | `isoseq_stringtie` | the `stringtie` assembly of the short-read BAM and the given one, side by side |
| `rnaseq_stringtie` | FASTQ, SRA, BAM | the given one and the `stringtie -L` assembly of the Iso-Seq BAM, side by side |

"Side by side" is `CONCAT_ASSEMBLIES` (`bin/concat_assemblies.py`): both
GTFs in one file, gene and transcript ids prefixed with `sr.` and `lr.`, all
attributes kept (`intermediate/stringtie_short_and_long.gtf`). It is not
`stringtie --merge`, which drops `cov` and `TPM`. A transcript in both
assemblies is there twice; the ORF callers find its CDS twice, and
`combine_genesets.py` merges identical CDS structures. The effect of this
transcript set on the accuracy, against `stringtie --mix` of both BAMs, has
not been measured: give both read types as reads or BAM files when you can.

The intron hints of a read type come from its BAM; a read type that is given
as an assembly alone gets them from that assembly (`ASSEMBLY_HINTS`). The
coverage track is that of the BAMs of the run, or, without any BAM, that of
the one assembly. In a mixed run the Iso-Seq assembly (given, or made from
the Iso-Seq BAM) is the set of full-length transcripts (`chains`) unless
`chains` is set.

`stringtie` counts as short reads when the mode is inferred, so proteins and
an assembly give the mode `rnaseq`; a forced `isoseq` or `mixed` accepts it
as well. The combined HC flow takes exactly one assembly and uses it as it
is (no `stringtie --merge`). It cannot be combined with pyVARUS directories
(`rnaseq_varus`, `isoseq_varus`, `mixed_varus`): that is an error. The GTF
needs the `cov` and `TPM` attributes that StringTie writes when it assembles
reads; an assembly without them (the output of `stringtie --merge`) stops
the run. A missing file is an error. Without reads there is no BAM for
`bam2hints` and `bedtools genomecov`; the intron hints and the coverage track
are then derived from the assembly itself (`ASSEMBLY_HINTS`,
`bin/assembly_hints.py`): the introns of its transcripts, with the summed
StringTie `cov` of the transcripts sharing an intron as multiplicity, and a
bedGraph from the exon `cov` values, published as
`intermediate/assembly_introns.gff` and `intermediate/assembly_cov.bg.gz`.
`hintsfile.gff` holds these introns next to the protein hints. Measured on the
31 benchmark species against the run with the BAM: -0.4 transcript and -0.2
gene F1, where no RNA evidence at all costs -4.3 / -3.7 (the assembly holds
about 70 % of the read-supported introns; the real coverage track is worth
only 0.1 F1).

### Long-read transcripts (chains)

`chains` (`--chains`) takes one or more GTF or GFF3 files (with exon lines) of
transcripts of full-length reads, typically the `stringtie -L` assembly of
long reads. They go to `combine_genesets.py --chains`. The ORF callers (TD2,
Drusilla) still run on the one assembly of the run; only the combiner sees
these transcripts. A missing file is an error. The parameter works in every
evidence mode (`rnaseq`, `isoseq`, `mixed`) and is ignored, with a warning,
in the other modes.

```yaml
chains:
  - /path/to/isoseq_stringtie_L.gtf
```

The combiner calls the CDS chain of a model `full` when its introns are a
run of the introns of one full-length transcript and its terminal CDS
segments lie in the flanking exons (a single-exon CDS: inside one exon).
Such a chain raises a lone ab initio model to tier 6, adds 1 to the rank of
the model inside its locus, and keeps a further isoform if its tier reaches
4 (`--iso-chain-min-tier`). The report TSV has the columns `chain_support`
(`full`, `partial`, `none`) and `chain_n`.

In `mixed` mode the pipeline makes the chains itself when you give no
`chains`: the `stringtie -L` assembly of the Iso-Seq reads alone.
`ISOSEQ_EVIDENCE` makes it next to the `--mix` assembly, and an
`isoseq_varus` directory brings it. With a `stringtie` assembly and Iso-Seq
reads, the pipeline assembles the Iso-Seq BAM with `-L`
(`STRINGTIE_ASSEMBLE_CHAINS`). A `mixed_varus` directory alone brings no
long-read-only assembly, so there are no chains unless you give `chains`.
Runs in `rnaseq` mode are unchanged unless `chains` is given.

On H. sapiens, the chains raised the transcript F1 (CDS level, gffcompare)
from 51.5 to 52.2 over the `--mix` assembly alone. The gain is bounded by
the long-read depth: the long-read assembly held the full CDS chain of 27.5%
of the reference CDS structures. `--iso-dt-chains` (off) would also require
a chain for Drusilla+TD2 isoforms; it cost 1.5 to 1.8 F1 there.

## Gene finder: Tiberius

In evidence modes and in mode `proteins` Tiberius always runs; set
`tiberius.model_cfg` to a model configuration. In `abinitio` mode set
`tiberius.run: true` as well (one gene finder runs there). The available configurations
are the YAML files in `tiberius/model_cfg/` of the Tiberius submodule (also
listed in
[Tiberius/model_cfg](https://github.com/Gaius-Augustus/Tiberius/tree/main/model_cfg)).

| Parameter | Default | Description |
| --- | --- | --- |
| `tiberius.model_cfg` | none | Name of a Tiberius model configuration, or path to a configuration file. Required in mode `proteins` (unless `tiberius.result` is set). In the evidence modes a run without it and without `tiberius.result` has Vipsania as its only *ab initio* gene set (a species outside the Tiberius clades) and selects with `combine.classifier_vipsania`, see [Species without a Tiberius model](../README.md#species-without-a-tiberius-model). |
| `tiberius.run` | `false` | Only consulted in `abinitio` mode with one model: `true` selects Tiberius as the single gene finder (equivalent to `genefinder: tiberius`). Ignored in evidence modes, in mode `proteins` and in `abinitio` mode with both models, which run both finders. |
| `tiberius.model_dir` | none | Directory that holds the extracted weights directory (the archive name of `weights_url` without `.tar.gz`, e.g. `vertebrates_weights`), instead of the download at the start of the run. Tiberius then runs with `--model` and never downloads. |
| `tiberius.result` | none | Existing Tiberius prediction (GFF3 or GTF). Reused instead of running Tiberius. In evidence modes `tiberius.model_cfg` can then be omitted; the clade comes from `tiberius.model_cfg` (if given) via `target_species`. |
| `tiberius.min_split_size` | `20000000` | Minimal size in bp of a genome chunk. |
| `tiberius.max_files` | `20` | Maximal number of genome chunks, which is the upper limit of parallel Tiberius tasks. |
| `tiberius.max_parallel` | unlimited | Cap of concurrently running Tiberius tasks, e.g. `1` on a single-GPU workstation. |
| `tiberius.batch_size` | automatic | Forwarded to `tiberius.py --batch_size`. |
| `tiberius.seq_len` | automatic | Forwarded to `tiberius.py --seq_len`. |

## Gene finder: Vipsania

In evidence modes and in mode `proteins` Vipsania always runs; set
`vipsania.model` and (default) leave `vipsania.finetune: true`. In `abinitio`
mode set `vipsania.run: true` to pick Vipsania as the single gene finder (or
use `genefinder: vipsania`). All Vipsania-specific parameters are in
[vipsania.md](vipsania.md).

## Drusilla

Drusilla is one of the two ORF callers of the combined HC flow (step 4),
alongside TD2 (see [drusilla_flow.md](drusilla_flow.md)). The parameters
below configure the Drusilla model, the optional transcript filter and the
Drusilla GPU task. By default Drusilla predicts ORFs on all transcripts of
the StringTie assembly, the same input as TD2.

| Parameter | Default | Description |
| --- | --- | --- |
| `drusilla.model` | `drusilla_model` | Released Drusilla model (`drusilla models list`). The default is the bundled model of all clades (one CNN-BiLSTM, trained on 425 species of vertebrates, insects, embryophyta, fungi, diatoms and chlorophyta). It is bundled with Drusilla and in its image. The per-clade models `vertebrates` and `insects` of earlier versions are no longer released (Drusilla 0.3.0). |
| `drusilla.result` | none | Existing Drusilla ORFs GTF: used as the Drusilla gene set instead of running `DRUSILLA_ANNOTATE` and `COLLAPSE_ORFS` (and `FILTER_STRINGTIE`, if `filter_transcripts` is on). The file is passed to `combine_genesets.py` as the `drusilla` input. |
| `drusilla.weights`, `drusilla.config` | none | A local `.weights.h5` file and its architecture YAML instead of a released model. |
| `drusilla.cache_dir` | none | Drusilla model cache (`DRUSILLA_CACHE_DIR`) for a model that is not bundled, filled by `drusilla models download <model>`. The default model needs none. Without it the archive of such a model's `weights_url` in `drusilla/model_cfg/` is downloaded once on the submitting host (label `download`), checked against its `weights_sha256` and staged into the Drusilla task. |
| `drusilla.batch_size` | automatic | Drusilla batch size. |
| `drusilla.shards` | `1` | Parallel Drusilla processes, each on a part of the transcripts. For CPU nodes, where one process uses only one to two cores (e.g. 24 with 48 CPUs). |
| `drusilla.min_coding_length` | `200` | Minimal CDS length of a Drusilla ORF. |
| `drusilla.filter_transcripts` | `false` | `true` filters the StringTie transcripts by length, coverage and TPM (`FILTER_STRINGTIE`) before Drusilla; `false` gives Drusilla all transcripts, as TD2 gets them. |
| `drusilla.min_length`, `min_cov`, `min_tpm` | `300`, `3`, `1` | Options of the filter (only with `filter_transcripts: true`): transcript length, coverage and TPM. |
| `drusilla.long_length`, `min_tpm_long` | `3000`, `0.5` | Options of the filter: relaxed TPM for transcripts of at least `long_length` nt. |
| `drusilla.drop_unstranded` | `false` | Option of the filter: `true` drops transcripts with strand `.`; `false` (or `null`) keeps them. Without `filter_transcripts: true` it is ignored with a warning. |
| `drusilla.unstranded_both_strands` | `true` | `--unstranded-both-strands`: also scan the reverse complement (`<tid>__rc`) of transcripts with strand `.` and keep the orientation with the longer ORF. Has no effect with `filter_transcripts: true` and `drop_unstranded: true` (the run warns), because no such transcript reaches Drusilla. |
| `drusilla.flank_bp` | `500` | Genomic context in bp on both sides of every transcript, with ORF completion into it (`--flank-bp N --flank-3p-bp M --flank-keep`). ORFs truncated at a transcript end carry the attribute `completion "5p\|3p\|5p3p"`. `null` or `0` = off. |
| `drusilla.flank_3p_bp` | `flank_bp` (`500`) | Context on the 3' side alone (`--flank-3p-bp`); enough on its own to turn the completion on. |
| `drusilla.flank_min_tx_frac` | Drusilla default (`0.5`) | `--flank-min-tx-frac`: minimal fraction of the CDS of an ORF inside the transcript; ORFs below it are dropped. Only passed with `flank_bp` or `flank_3p_bp`. |
| `drusilla.orfs_per_tx` | Drusilla default (`1`) | `--orfs-per-tx`: ORFs per transcript, longest first; `0` = all. |

The defaults of `drop_unstranded` to `orfs_per_tx` are the set tested on
several species across clades and need Drusilla 0.3.0, the image the pipeline
runs. A change of a default
needs a measured accuracy gain (see
[drusilla_flow.md](drusilla_flow.md#unstranded-truncated-and-fused-transcripts)).

## Post-processing and quality control

The steps after the integration, see [postprocessing.md](postprocessing.md).
Command line: `--busco_lineage`, `--reference_annotation`, `--ncrna`,
`--fantasia`, `--ena_locus_tag_prefix`, `--ena_taxid`; the other keys go
into the params file.

| Parameter | Default | Description |
| --- | --- | --- |
| `postprocess.sanity_filter` | `true` | Remove transcripts with an internal stop codon, a CDS length that is not a multiple of 3, a broken CDS structure or no CDS; `false`: report only (`qc/sanity_filter.tsv`). |
| `postprocess.utr` | `true` | UTRs from the StringTie assemblies for transcripts without UTRs (modes `rnaseq`, `isoseq`, `mixed`). |
| `postprocess.max_utr_extension` | `5000` | Maximal UTR extension in bp beyond the CDS. |
| `qc.busco_lineage` | none | BUSCO/compleasm lineage, e.g. `eukaryota_odb12`, `vertebrata_odb12` (without `_odbNN`: odb12). Without it there is no completeness assessment. |
| `qc.busco_download_path` | `~/.cache/paludamentum/busco` | Lineage cache, layout `<dir>/lineages/<lineage>/`; a missing lineage is downloaded once on the submitting host. |
| `qc.compleasm`, `qc.busco` | `true` | compleasm and BUSCO on genome and proteome (with `qc.busco_lineage`). |
| `qc.omark` | `false` | OMArk on the proteome; needs `qc.omamer_db`. |
| `qc.omamer_db` | none | OMAmer database (e.g. `LUCA.h5`, about 15 GB). |
| `qc.ete_taxa_path` | `~/.cache/paludamentum/ncbi_taxonomy` | NCBI taxonomy for OMArk: ete3's `taxa.sqlite`, built once on the submitting host from `taxdump.tar.gz`, which is downloaded there unless the directory holds it. |
| `qc.reference_annotation` | none | Reference annotation (GFF3 or GTF, gzipped or not): `gffcompare` at CDS level, `qc/gffcompare.stats`. |
| `qc.gene_support` | `true` | Hint support per transcript, `qc/gene_support.tsv` (every mode but `abinitio`). |
| `qc.statistics` | `true` | Gene set statistics and plots. |
| `qc.report` | `true` | `report.html`. |
| `ncrna.run` | `false` | rRNA, tRNA, Rfam and lncRNA genes, `paludamentum_with_ncRNA.gff3`. |
| `ncrna.rfam_dir` | `~/.cache/paludamentum/rfam` | Directory with `Rfam.cm` and `Rfam.clanin` (Rfam 15.1); unset: downloaded once on the submitting host. |
| `ncrna.trnascan_high_confidence` | `false` | tRNAscan-SE high-confidence filter (EukHighConfidenceFilter). |
| `ncrna.lncrna` | `true` | lncRNA with FEELnc (modes with transcripts). |
| `fantasia.run` | `false` | GO terms with FANTASIA-Lite (GPU), `paludamentum_go.gff3`. |
| `fantasia.hf_cache_dir` | none | Hugging Face cache with the `Rostlab/prot_t5_xl_uniref50` revision that the FANTASIA-Lite image pins (required with `fantasia.run`; see [postprocessing.md](postprocessing.md#go-terms-with-fantasia-lite)). |
| `fantasia.lookup_dir` | none | `lookup_table.npz`, `annotations.json`, `accessions.json` of the FANTASIA-Lite V1 lookup bundle, DOI 10.5281/zenodo.19742925 (required with `fantasia.run`). |
| `fantasia.min_score` | `0.5` | Minimum score of a GO term. |
| `fantasia.device` | `cuda` | `cuda`, or `cpu`: the ProtT5 embeddings on the CPU, no GPU and no GPU probe (much slower; route `FANTASIA_ANNOTATE` to a CPU queue, see [postprocessing.md](postprocessing.md#go-terms-with-fantasia-lite)). |
| `fantasia.proteins_per_task` | none | Proteins per `FANTASIA_ANNOTATE` task; the tasks run in parallel and `FANTASIA_MERGE` joins their results. None: 2000 with `fantasia.device: cpu`, all proteins in one task with `cuda`; `0`: one task. |
| `fantasia.additional_params` | none | Appended to `fantasia_pipeline.py`. |
| `ena.locus_tag_prefix` | none | Locus tag prefix registered with ENA; with it, `ena/paludamentum.ena.gff3` for submission as decoupled annotation (see [postprocessing.md](postprocessing.md#gff3-for-ena-submission)). |
| `ena.taxid` | none | NCBI taxonomy ID, written as `##species`. |
| `ena.seqid_map` | none | TSV: sequence name in the genome, ENA sequence name or accession. |
| `ena.assembly_report` | none | NCBI `GCA_*_assembly_report.txt` of the submitted assembly: GenBank accessions as sequence names, lengths checked. |
| `ena.locus_tag_start`, `ena.locus_tag_step`, `ena.locus_tag_digits` | `10`, `10`, `0` | Numbering of the locus tags (`0` digits: as many as needed, at least 6). |
| `tools.gffread`, `tools.compleasm`, `tools.busco`, `tools.gffcompare`, `tools.trnascan`, `tools.cmscan`, `tools.cmpress`, `tools.barrnap`, `tools.omamer`, `tools.omark` | the names on `PATH` in the images | Executables of the post-processing (`--check_tools` checks those of the steps that are on). GenomeTools (`gt`, GFF3 validation of the final files) has no override and is called by name. |

## Mode

The pipeline infers its mode from the inputs, see the table in the
[README](../README.md#alternative-modes). Set `mode` to force one of
`abinitio`, `proteins`, `rnaseq`, `isoseq`, `mixed`. `tiberius` is accepted as
the historic name of `abinitio`; any other value is an error, as is a forced
mode whose inputs are missing (for example `rnaseq` without reads or a StringTie assembly).
The launcher checks the combination of inputs before it writes the params
file or starts Nextflow, and `main.nf` checks it again before any task:
reads or an assembly without proteins, mode `proteins` without a Tiberius
model, and a run without a genome or without any gene finder model stop with
a message that lists the supported modes (`paludamentum --help` prints it too).
Mode `proteins` (a genome and proteins, no reads) runs both gene finders,
the protein evidence and `combine_genesets.py` without transcript inputs,
selecting with `combine.classifier_proteins`; see
[Protein-only runs](../README.md#protein-only-runs) in the README. An
evidence mode without a Tiberius model runs Vipsania alone with
`combine.classifier_vipsania`, see
[Species without a Tiberius model](../README.md#species-without-a-tiberius-model);
mode `proteins` without a Tiberius model is an error. When a run with
evidence has the model of one gene finder only, the launcher adds the
matching model of the other one (`auto_model`, see
[Matching models](../README.md#matching-models)). Mode `abinitio` with
both gene finders given combines their predictions without evidence with
`combine.classifier_abinitio`, see
[Ab initio runs](../README.md#ab-initio-runs).
