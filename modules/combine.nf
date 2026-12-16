nextflow.enable.dsl=2

include { proteinsCommand; translationTable } from '../lib_nf/functions.nf'

// Integrate the four gene sets (Tiberius, Vipsania, revised TD2, Drusilla)
// with the DIAMOND tables, miniprot/miniprothint protein hints, RNA-Seq
// coverage/intron hints and, when there are any, full-length transcripts
// (--chains: the StringTie -L assembly of long reads, or params.chains) into
// one annotation (combined.gff3). The insect flag (passed from main.nf for
// Insecta/Lepidoptera gene finder models) adds --drop-lone-single-exon
// tiberius. Selection: the learned classifier (params.combine.classifier,
// a JSON model, with the options of clf_opts: --unknown-clade when the clade
// has neither classifier_clade nor standard_thresholds in the HC table, --t-locus / --t-iso from
// params.combine.t_locus / t_iso) or, with the empty placeholder instead of
// a model, the tier rules with --min-locus. The genome goes in for the
// assembly L50: in frag_opts (--fragmented-l50 N --t-locus-fragmented T, from
// params.combine) a fragmented assembly gets the lower locus threshold. The
// same string carries the protein rescue (--rescue-protein-cov C
// --rescue-protein-introns F, from params.combine.rescue_protein_*): a locus
// below the locus threshold is kept if a multi-exon candidate has a
// full-length protein hit and protein hints for its introns, the DIAMOND
// rescue (--rescue-diamond-cov C --rescue-diamond-taxa N --rescue-diamond-p P,
// from params.combine.rescue_diamond_*): such a locus is also kept if a
// candidate has a near full-length DIAMOND hit with hits in several taxa and a
// minimum P, and the locus
// split (--split-loci cds|span, from params.combine.split_loci): candidates
// that share no CDS base with a selected gene become genes of their own. The
// assembly statistics and the thresholds used are written to
// combined.settings.tsv. All other combine_genesets.py thresholds use the
// script defaults.
//
// BUSCO markers (combine.busco_markers, needs qc.busco_lineage): with the
// compleasm table of the candidates (BUSCO_CANDIDATES) every BUSCO that a
// candidate has complete stays complete in the selection, and with the gene
// models of BUSCO_GENOME_MODELS a BUSCO complete in the genome but in no
// candidate is added (combine_genesets.py --busco-candidates,
// --busco-genome-models; reasons primary_busco, primary_busco_genome).
//
// Inputs that may share a file name are staged apart (Nextflow refuses two
// input files of one name): the four DIAMOND tables are all diamond.tsv, and
// in mixed mode both intron hint files are named after the merged BAM.
//
// Mode proteins (HC_COMBINED with transcripts = false) passes the empty
// placeholder for the Drusilla and TD2 gene sets, their DIAMOND tables, the
// intron hints, the coverage track and the chains: combine_genesets.py reads
// an empty gene set and an empty DIAMOND table as no structures and no hits,
// and the RNA rules stay off as without reads. The classifier is then the
// protein-only model (params.combine.classifier_proteins). The ab initio
// combination (mode abinitio with both gene finders) also passes the
// placeholder for the miniprot models, the miniprothint hints and the DIAMOND
// tables of the gene finders, and selects with params.combine.classifier_abinitio.
//
// Locus threshold from the threshold ladder (combine.t_locus_auto): a first run
// with --t-locus-ladder in frag_opts also writes the gene sets of lower locus
// thresholds (ladder/), LOCUS_THRESHOLD_INTRONS (or, without intron hints,
// LOCUS_THRESHOLD_BUSCO) chooses one of them, and a second run selects with it
// (--t-locus T --t-locus-source introns|busco). The first run publishes to
// intermediate/locus_threshold/ (pubsub), the second to intermediate/ as a run
// without the option.
process COMBINE_GENESETS {
  label 'container'
  publishDir { "${params.outdir}/intermediate${pubsub}" }, pattern: "{combined.gff3,combined.report.tsv,combined.settings.tsv,ladder/ladder.tsv}", mode: 'copy', overwrite: true

  input:
    path tib_gff
    path vip_gff
    path dru_gtf, stageAs: 'drusilla/*'        // drusilla_orfs.gtf, or the file of params.drusilla.result
    path td_gff
    // the intron hints per read type and the coverage track (bam2hints and
    // genomecov of the BAM, or both derived from a given assembly by
    // ASSEMBLY_HINTS); an empty placeholder (no BAM: pyVARUS directories)
    // is left out of the command below
    path introns, stageAs: 'introns/?/*'
    path cov, stageAs: 'coverage/*'
    // full-length transcripts (GTF/GFF3 with exon lines) with the placeholder,
    // or the placeholder alone: then combine_genesets.py runs without --chains
    path chains, stageAs: 'chains/?/*'
    path dia_tib, stageAs: 'diamond/tiberius.tsv'
    path dia_vip, stageAs: 'diamond/vipsania.tsv'
    path dia_dru, stageAs: 'diamond/drusilla.tsv'
    path dia_td2, stageAs: 'diamond/td2.tsv'
    // the miniprot models and miniprothint hints, staged apart because all
    // three are the empty placeholder in the ab initio combination (no
    // protein evidence) and are then left out of the command below
    path mp_train, stageAs: 'miniprot_train/*'
    path mp_rep, stageAs: 'miniprot_rep/*'
    path hc_hints, stageAs: 'miniprot_hints/*'
    // the classifier model (JSON), or the empty placeholder for the tier rules
    path classifier, stageAs: 'classifier/*'
    // the genome, read only for its L50 (fragmented assemblies, frag_opts)
    path genome, stageAs: 'genome/*'
    // BUSCO markers (combine.busco_markers): the compleasm table of the candidates (BUSCO_CANDIDATES) and the
    // gene models of the BUSCOs complete in the genome (BUSCO_GENOME_MODELS), or the empty placeholder each
    path busco_cands, stageAs: 'busco/candidates/*'
    path busco_models, stageAs: 'busco/genome/*'
    val  insect
    val  min_locus
    // further classifier options as one string: --unknown-clade, --t-locus X, --t-iso Y (may be empty)
    val  clf_opts
    // --fragmented-l50 N --t-locus-fragmented T (fragmented-assembly threshold) and
    // --rescue-protein-cov C --rescue-protein-introns F (protein rescue),
    // --rescue-diamond-cov C --rescue-diamond-taxa N --rescue-diamond-p P (DIAMOND rescue) and
    // --rescue-rna-introns N --rescue-rna-cov C --rescue-rna-p P (RNA-Seq rescue), each only where it applies, and
    // --split-loci cds|span|none (locus split, every mode; 'none' when combine.split_loci is null: the script splits by default),
    // and in the first run of combine.t_locus_auto --t-locus-ladder T,T,... --ladder-dir ladder
    val  frag_opts
    // publishDir below intermediate: '' or '/locus_threshold' (first run of combine.t_locus_auto)
    val  pubsub

  output:
    path "combined.gff3",         emit: gff3
    path "combined.report.tsv",   emit: report
    path "combined.settings.tsv", emit: settings
    // the gene sets of the threshold ladder (t<T>.gff3) with ladder.tsv, only with --t-locus-ladder
    path "ladder/*", emit: ladder, optional: true

  script:
  def drop = insect ? "--drop-lone-single-exon tiberius" : ""
  """
  # learned selection with the shipped model; the empty placeholder means tier rules
  clf_args=""
  if [ -s ${classifier} ]; then clf_args="--classifier ${classifier} ${clf_opts} ${frag_opts}"; fi
  # RNA-Seq evidence only where there is some: without --introns and
  # --coverage the RNA rules of combine_genesets.py stay off, whereas an
  # empty hints file would count every intron as unsupported
  rna_args=""
  for f in ${introns}; do
      if [ -s "\$f" ]; then rna_args="\$rna_args \$f"; fi
  done
  if [ -n "\$rna_args" ]; then rna_args="--introns\$rna_args"; fi
  if [ -s ${cov} ]; then rna_args="\$rna_args --coverage ${cov}"; fi
  chain_args=""
  for f in ${chains}; do
      if [ -s "\$f" ]; then chain_args="\$chain_args \$f"; fi
  done
  if [ -n "\$chain_args" ]; then chain_args="--chains\$chain_args"; fi
  # protein evidence only where there is some (not in the ab initio combination)
  prot_args=""
  if [ -s ${mp_train} ]; then prot_args="\$prot_args --miniprot-train ${mp_train}"; fi
  if [ -s ${mp_rep} ];   then prot_args="\$prot_args --miniprot-rep ${mp_rep}"; fi
  if [ -s ${hc_hints} ]; then prot_args="\$prot_args --protein-hints ${hc_hints}"; fi
  # BUSCO markers only where there are some
  busco_args=""
  if [ -s ${busco_cands} ];  then busco_args="\$busco_args --busco-candidates ${busco_cands}"; fi
  if [ -s ${busco_models} ]; then busco_args="\$busco_args --busco-genome-models ${busco_models}"; fi
  combine_genesets.py \\
      --tiberius ${tib_gff} \\
      --vipsania ${vip_gff} \\
      --drusilla ${dru_gtf} \\
      --td2      ${td_gff} \\
      --diamond-tiberius ${dia_tib} \\
      --diamond-vipsania ${dia_vip} \\
      --diamond-drusilla ${dia_dru} \\
      --diamond-td2      ${dia_td2} \\
      --diamond-format full \\
      --min-locus ${min_locus} ${drop} \\
      \$prot_args \$clf_args \$rna_args \$chain_args \$busco_args \\
      --genome ${genome} \\
      -o combined.gff3 \\
      --report combined.report.tsv \\
      --settings combined.settings.tsv
  """

  stub:
  def ladder = frag_opts.toString().contains('--t-locus-ladder')
  """
  touch combined.gff3 combined.report.tsv combined.settings.tsv
  ${ladder ? "mkdir -p ladder; touch ladder/t0.225.gff3; printf 't_locus\\tgenes\\ttranscripts\\tfile\\n0.225\\t0\\t0\\tt0.225.gff3\\n' > ladder/ladder.tsv" : ''}
  """
}

// The locus threshold from intron hints (combine.t_locus_auto in the modes with
// RNA-Seq / Iso-Seq or protein evidence): locus_threshold_introns.py takes the
// gene set of the threshold ladder of COMBINE_GENESETS whose introns have the
// highest F1 against the intron hints of the run: the RNA-Seq / Iso-Seq hints of
// BAM2HINTS with mult >= 2 and the protein hints of ALN2HINTS (miniprot). Empty
// placeholders are left out; without any hint the run's threshold stays.
// rule 'precision' (combine.t_locus_rule, the default) takes instead the lowest
// threshold whose intron precision against the hints is at most max_drop points
// (combine.t_locus_precision_drop) below that at the run's threshold.
process LOCUS_THRESHOLD_INTRONS {
  label 'container'
  publishDir "${params.outdir}/qc", pattern: 'locus_threshold.tsv', mode: 'copy', overwrite: true

  input:
    path ladder, stageAs: 'ladder/*'          // t<T>.gff3 and ladder.tsv
    path introns, stageAs: 'introns/?/*'      // the intron hints per read type, or the empty placeholder
    path prot_hints, stageAs: 'protein_hints/*'
    val  rule                                 // 'precision' or 'f1'
    val  max_drop                             // rule precision: accepted loss of intron precision in points

  output:
    path "locus_threshold.tsv", emit: tsv
    path "t_locus.txt",         emit: t_locus

  script:
  """
  rna=""
  for f in ${introns}; do
      if [ -s "\$f" ]; then rna="\$rna \$f"; fi
  done
  prot=""
  for f in ${prot_hints}; do
      if [ -s "\$f" ]; then prot="\$prot \$f"; fi
  done
  locus_threshold_introns.py --ladder ladder/ladder.tsv \${rna:+--introns\$rna} \${prot:+--protein-introns\$prot} \\
      --rule ${rule} --max-precision-drop ${max_drop} --out locus_threshold.tsv > t_locus.txt
  """

  stub:
  """
  head -n 2 ladder/ladder.tsv | tail -n 1 | cut -f 1 > t_locus.txt
  touch locus_threshold.tsv
  """
}

// The locus threshold by marker genes (combine.t_locus_auto in the ab initio
// combination, which has no intron hints): the BUSCO
// completeness (compleasm in protein mode, lineage qc.busco_lineage) of the
// ab initio gene sets and of every gene set of the threshold ladder of
// COMBINE_GENESETS; choose_locus_threshold.py picks the highest threshold
// whose gene set is at most `tolerance` points less complete than the most
// complete ab initio set. Proteins as in PROTEIN_FROM_GFF (isoforms capped,
// the genetic code of the run), filtered for hmmsearch as for the
// completeness of the final proteome; every isoform goes in (complete = S + D
// does not depend on isoforms). The empty placeholder stands for a missing
// Tiberius gene set.
process LOCUS_THRESHOLD_BUSCO {
  label 'postprocess'
  publishDir "${params.outdir}/qc", pattern: 'locus_threshold_busco.tsv', mode: 'copy', overwrite: true

  input:
    path ladder, stageAs: 'ladder/*'          // t<T>.gff3 and ladder.tsv
    path tib_gff, stageAs: 'abinitio/tiberius/*'
    path vip_gff, stageAs: 'abinitio/vipsania/*'
    path genome
    val  lineage
    path cache
    val  tolerance

  output:
    path "locus_threshold_busco.tsv", emit: tsv
    path "t_locus.txt",               emit: t_locus

  script:
  def name = lineage.tokenize('_')[0]
  def odb  = lineage.tokenize('_')[1]
  // the shell variables of score() below: proteinsCommand writes them into the command as they are
  def translate = proteinsCommand(params, '"$capped"', genome, '"$faa"')
  """
  set -euo pipefail
  mkdir -p sets
  # score NAME GENE_SET: compleasm in protein mode -> sets/NAME/summary.txt (none for a set without proteins)
  score() {
      capped=sets/\$1.capped
      faa=sets/\$1.all.faa
      cap_isoforms_per_gene.py --max 10 "\$2" > "\$capped"
      ${translate}
      filter_proteins.py --in "\$faa" --out sets/\$1.faa --max-length 100000 --strip-stop
      if [ -s sets/\$1.faa ]; then
          compleasm_wrapper.py "\$(command -v ${params.tools.compleasm})" protein -p sets/\$1.faa -o sets/\$1 \\
              -t ${task.cpus} -l ${name} --odb ${odb} -L ${cache}/lineages
          rm -rf sets/\$1/*/hmmer_output
      fi
  }
  ab=()
  for tool in tiberius vipsania; do
      for f in abinitio/\$tool/*; do
          if [ -s "\$f" ]; then score "abinitio_\$tool" "\$f"; ab+=("\$tool=sets/abinitio_\$tool/summary.txt"); fi
      done
  done
  ld=()
  while IFS=\$'\\t' read -r t genes transcripts file; do
      score "t\$t" "ladder/\$file"
      ld+=("\$t=sets/t\$t/summary.txt")
  done < <(tail -n +2 ladder/ladder.tsv)
  choose_locus_threshold.py --abinitio "\${ab[@]}" --ladder "\${ld[@]}" --tolerance ${tolerance} \\
      --out locus_threshold_busco.tsv > t_locus.txt
  """

  stub:
  """
  head -n 2 ladder/ladder.tsv | tail -n 1 | cut -f 1 > t_locus.txt
  touch locus_threshold_busco.tsv
  """
}

// The BUSCO markers of the candidates (combine.busco_markers): compleasm in
// protein mode (lineage qc.busco_lineage) on the proteins of the four gene
// sets, every record named <tool>|<transcript id> as combine_genesets.py reads
// it. Proteins as in PROTEIN_FROM_GFF (isoforms capped at 10 per gene, the
// genetic code of the run), filtered for hmmsearch as for the completeness of
// the final proteome. The empty placeholder stands for a gene set the run
// does not have.
process BUSCO_CANDIDATES {
  label 'postprocess'
  publishDir "${params.outdir}/intermediate/busco", pattern: 'busco_candidates.tsv', mode: 'copy', overwrite: true

  input:
    path tib_gff, stageAs: 'sets/tiberius/*'
    path vip_gff, stageAs: 'sets/vipsania/*'
    path dru_gtf, stageAs: 'sets/drusilla/*'
    path td_gff, stageAs: 'sets/td2/*'
    path genome
    val  lineage
    path cache

  output:
    path "busco_candidates.tsv", emit: tsv

  script:
  def name = lineage.tokenize('_')[0]
  def odb  = lineage.tokenize('_')[1]
  def translate = proteinsCommand(params, '"$capped"', genome, '"$faa"')
  """
  set -euo pipefail
  : > candidates.all.faa
  for tool in tiberius vipsania drusilla td2; do
      for f in sets/\$tool/*; do
          [ -s "\$f" ] || continue
          capped=\$tool.capped
          faa=\$tool.faa
          cap_isoforms_per_gene.py --max 10 "\$f" > "\$capped"
          ${translate}
          sed "s/^>/>\$tool|/" "\$faa" >> candidates.all.faa
      done
  done
  filter_proteins.py --in candidates.all.faa --out candidates.faa --max-length 100000 --strip-stop
  if [ -s candidates.faa ]; then
      compleasm_wrapper.py "\$(command -v ${params.tools.compleasm})" protein -p candidates.faa -o candidates \\
          -t ${task.cpus} -l ${name} --odb ${odb} -L ${cache}/lineages
      cp candidates/full_table.tsv busco_candidates.tsv
      rm -rf candidates/*_hmmsearch_output
  else
      : > busco_candidates.tsv
  fi
  """

  stub:
  """
  touch busco_candidates.tsv
  """
}

// The BUSCO markers of the genome (combine.busco_markers with
// combine.busco_genome_models): compleasm in genome mode (miniprot), as
// COMPLEASM_GENOME of the completeness assessment, whose summary this run
// also gives to POSTPROCESS (compleasm runs once on the genome);
// busco_genome_models.py turns the best alignment of every complete BUSCO into
// a gene model and keeps the valid ones (no frameshift, no internal stop,
// canonical splice sites, a start and a stop codon nearby).
process BUSCO_GENOME_MODELS {
  label 'postprocess', 'bigmem'
  publishDir "${params.outdir}/qc", mode:'copy', overwrite: true, pattern: 'compleasm_genome/summary.txt'
  publishDir "${params.outdir}/intermediate/busco", mode:'copy', overwrite: true,
             pattern: '{busco_genome_models.gff3,busco_genome_models.tsv}'

  input:
    path genome
    val  lineage
    path cache

  output:
    path "compleasm_genome/summary.txt", emit: summary
    path "busco_genome_models.gff3",     emit: gff3
    path "busco_genome_models.tsv",      emit: tsv
    path "versions.tsv",                 emit: versions

  script:
  def name = lineage.tokenize('_')[0]
  def odb  = lineage.tokenize('_')[1]
  """
  set -euo pipefail
  compleasm_wrapper.py "\$(command -v ${params.tools.compleasm})" run -a ${genome} -o compleasm_genome -t ${task.cpus} \\
      -l ${name} --odb ${odb} -L ${cache}/lineages
  busco_genome_models.py --full-table compleasm_genome/${lineage}/full_table.tsv \\
      --miniprot compleasm_genome/${lineage}/miniprot_output.gff --genome ${genome} \\
      --translation-table ${translationTable(params)} --out busco_genome_models.gff3 --report busco_genome_models.tsv
  # miniprot alignments and hmmsearch output are large; the summary and the models are kept
  rm -rf compleasm_genome/*/hmmer_output compleasm_genome/*/miniprot_output.gff
  printf 'compleasm\\t%s\\t%s\\n' "\$(${params.tools.compleasm} --version 2>&1 | awk '{print \$NF}')" "${task.container ?: 'none'}" > versions.tsv
  """

  stub:
  """
  mkdir -p compleasm_genome
  touch compleasm_genome/summary.txt busco_genome_models.gff3 busco_genome_models.tsv versions.tsv
  """
}
