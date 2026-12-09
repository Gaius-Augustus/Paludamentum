nextflow.enable.dsl=2
include { maxIntronOption } from '../lib_nf/functions.nf'

// The longest intron (maxIntronLen: max_intron_len, the clade's value or
// 500000) goes to minimap2 as -G only when it is below minimap2's default for
// spliced alignment, 200,000 bp. Below it, the limit keeps longer introns out
// of the BAM that StringTie assembles, not only out of the intron hints
// (bam2hints --maxintronlen). Above it, minimap2 keeps 200,000: -G also sets
// its chaining and alignment band, and a wider band slows spliced alignment.
process MINIMAP2_MAP {
  label 'container', 'bigmem'
  input: path genome; path reads
  output: path "isoseq/${reads.baseName}.bam", emit: bam
  script: """
  mkdir -p isoseq
  ${params.tools.minimap2} -ax splice:hq -uf ${maxIntronOption(params, 'minimap2')} ${genome} ${reads} -t ${task.cpus} \
    | ${params.tools.samtools} sort -@ ${task.cpus} -o "isoseq/${reads.baseName}.bam"
  """

  stub:
  """
  mkdir -p isoseq
  touch "isoseq/${reads.baseName}.bam"
  """
}
