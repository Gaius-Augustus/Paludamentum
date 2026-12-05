nextflow.enable.dsl=2

include { translationTable } from '../lib_nf/functions.nf'

// GFF3 for submission to ENA as decoupled annotation (Webin-CLI, -context
// annotation, ANALYSIS_TYPE DECOUPLED_ANNOTATION;
// https://ena-docs.readthedocs.io/en/latest/submit/gff3.html), with
// ena.locus_tag_prefix (docs/postprocessing.md). As BRAKER4
// rules/postprocessing/export_ena_gff3.smk (commit 9ad7352).
//
// Input: <stem>_with_ncRNA.gff3 with ncrna.run, else <stem>.gff3.
// bin/gff3_to_ena.py keeps only INSDC qualifiers, adds locus_tag, product,
// transl_table and inference, marks partial models from start/stop codons in
// the genome, and leaves out what ENA rejects (see the report), among them
// complete CDS below 25 aa whose transcript has no hint support in
// gene_support.tsv (with no gene_support.tsv, in mode abinitio, all of them).
process ENA_GFF3 {
  tag "${stem}"
  label 'container'
  publishDir "${params.outdir}/ena", mode:'copy', overwrite: true

  input:
    val stem
    path gff3
    path genome
    path support, stageAs: 'support/*'
    path versions, stageAs: 'versions/*'
    path seqid_map, stageAs: 'seqid_map/*'
    path assembly_report, stageAs: 'assembly_report/*'

  output:
    path "${stem}.ena.gff3", emit: gff3
    path "${stem}.ena.ids.tsv", emit: ids
    path "${stem}.ena.report.txt", emit: report

  script:
  def ena = params.ena
  def optional = []
  if( ena.taxid ) optional << "--taxid ${ena.taxid}"
  if( seqid_map ) optional << "--seqid-map ${seqid_map}"
  if( assembly_report ) optional << "--assembly-report ${assembly_report}"
  if( support ) optional << "--gene-support ${support}"
  if( versions ) optional << "--software-versions ${versions}"
  // null: the default of the script (10, 10, as many digits as needed)
  if( ena.locus_tag_start != null ) optional << "--locus-tag-start ${ena.locus_tag_start}"
  if( ena.locus_tag_step != null ) optional << "--locus-tag-step ${ena.locus_tag_step}"
  if( ena.locus_tag_digits != null ) optional << "--locus-tag-digits ${ena.locus_tag_digits}"
  """
  gff3_to_ena.py \\
      --gff3 ${gff3} \\
      --genome ${genome} \\
      --locus-tag-prefix ${ena.locus_tag_prefix} \\
      --translation-table ${translationTable(params)} \\
      ${optional.join(' ')} \\
      -o ${stem}.ena.gff3 \\
      --id-map ${stem}.ena.ids.tsv \\
      --report ${stem}.ena.report.txt
  echo "ENA GFF3: \$(grep -c -P '\\tgene\\t' ${stem}.ena.gff3 || true) genes" >&2
  """

  stub:
  """
  touch ${stem}.ena.gff3 ${stem}.ena.ids.tsv ${stem}.ena.report.txt
  """
}
