nextflow.enable.dsl=2

include { bam2hintsMinIntronLen } from '../lib_nf/functions.nf'
process HISAT2_BUILD {
  label 'container', 'bigmem'
  // hisat2-build segfaults with very high thread counts on large genomes;
  // cap at 32, but honour a lower params.threads if the user set one.
  cpus { Math.min((params.threads ?: 32) as Integer, 32) }

  input:
    path genome

  output:
    path "hisat2_idx", emit: idxdir

  script:
  """
  mkdir -p hisat2_idx
  ${params.tools.hisat2_build} -p ${task.cpus} ${genome} hisat2_idx/genome
  """

  stub:
  """
  mkdir -p hisat2_idx
  """
}

process HISAT2_MAP_SINGLE {
  label 'container', 'bigmem'
  input:
    path idxdir
    path reads
  output:
    path "${reads.simpleName}.bam", emit: bam

  // No --dta (here and in HISAT2_MAP_PAIRED): its longer junction anchors cost
  // 12-21 % of the intron hints and did not improve gene F1 (pyVARUS
  // benchmark, T. rubripes and B. taurus, 2026-10-03)
  script:
  """
  ${params.tools.hisat2} -x ${idxdir}/genome -U ${reads} -p ${task.cpus} \
    | ${params.tools.samtools} sort -@ ${task.cpus} -o "${reads.simpleName}.bam"
  """

  stub:
  """
  touch "${reads.simpleName}.bam"
  """
}

process HISAT2_MAP_PAIRED {
  label 'container', 'bigmem'
  input:
    path idxdir
    tuple val(sample), path(reads)
  output:
    path "${sample}.bam", emit: bam

  script:
  """
  ${params.tools.hisat2} -x ${idxdir}/genome -1 ${reads[0]} -2 ${reads[1]} -p ${task.cpus} \
    | ${params.tools.samtools} sort -@ ${task.cpus} -o "${sample}.bam"
  """

  stub:
  """
  touch "${sample}.bam"
  """
}

// User BAMs (rnaseq_bam) whose header does not say SO:coordinate. The other
// BAMs of the pipeline are coordinate-sorted when they are made (HISAT2,
// minimap2), so merging, bam2hints and StringTie take them as they are.
// As in STRAND_FIX_BAM, the output is <baseName>.bam in the task directory:
// `${bam.name}` is the staged input unsorted/<name>, a symlink to the user's
// file, and sorting onto it would rewrite the original.
process SAMTOOLS_SORT {
  tag "${bam.name}"
  label 'container', 'bigmem'
  input:
    path bam, stageAs: "unsorted/*"

  output:
    path "${bam.baseName}.bam", emit: bam

  script:
  """
  ${params.tools.samtools} sort -@ ${task.cpus} -o "${bam.baseName}.bam" "${bam}"
  """

  stub:
  """
  touch "${bam.baseName}.bam"
  """
}

// Library strandedness of a short-read BAM, recovered before merging and
// StringTie (drusilla strand-fix-bam, Drusilla >= 0.2): the protocol of every
// run in the BAM is inferred from its spliced reads (read orientation against
// the XS strand tag of the aligner), and XS is then set on all reads of
// stranded runs, so StringTie strands single-exon transcripts and separates
// antisense neighbours. Reads of unstranded runs are left as they are.
// run_regex: 'none' = the whole BAM is one library (a HISAT2 BAM of the
// pipeline); '' = Drusilla's default, the run id at the start of the read
// name (SRR..., a VARUS BAM that pools many runs). The output BAM keeps the
// coordinate order of the input.
// The input is staged as unfixed/<name>, a symlink to the original file (a
// user's BAM). The output must never be that path: `${bam.name}` of a staged
// input includes the stage directory (unfixed/<name>), so writing to it
// truncated the original through the symlink. The output is <baseName>.bam in
// the task directory (tests/test_no_writes_to_inputs.py runs the real command).
process STRAND_FIX_BAM {
  tag "${bam.name}"
  label 'drusilla'
  publishDir "${params.outdir}/intermediate/strand_fix", pattern: "*.strand_runs.tsv", mode: 'copy', overwrite: true
  input:
    tuple path(bam, stageAs: "unfixed/*"), val(run_regex)

  output:
    path "${bam.baseName}.bam", emit: bam
    path "${bam.baseName}.strand_runs.tsv", emit: report

  script:
  def regex = run_regex ? "--run-regex '${run_regex}' " : ''
  """
  drusilla strand-fix-bam \\
      --in-bam "${bam}" \\
      --out-bam "${bam.baseName}.bam" \\
      --report-tsv "${bam.baseName}.strand_runs.tsv" \\
      ${regex}--threads ${task.cpus} \\
      --no-index
  """

  stub:
  """
  touch "${bam.baseName}.bam" "${bam.baseName}.strand_runs.tsv"
  """
}

process SAMTOOLS_MERGE {
  label 'container', 'bigmem'
  input:
    // BAMs of different libraries can carry the same file name (Aligned.out.bam)
    path bams, stageAs: "?/*"

  output:
    path "merged.bam", emit: bam

  script:
  """
  ${params.tools.samtools} merge -f -@ ${task.cpus} merged.bam ${bams}
  """

  stub:
  """
  touch merged.bam
  """
}

// One BAM of all coordinate-sorted BAMs, as a value channel. A single BAM is
// passed on as it is; samtools merge would only copy it.
workflow MERGE_BAMS {
  take:
    bams

  main:
    def all = bams.collect().branch { b ->
        one:  b.size() == 1
        many: true
    }
    def merged = SAMTOOLS_MERGE(all.many).bam.mix(all.one.map { b -> b[0] }).first()

  emit:
    bam = merged
}


// The BAM is coordinate-sorted (MERGE_BAMS).
// Intron hints of a BAM. The minimum intron length is bam2hints' default (32 bp)
// unless params.bam2hints_minintronlen or the clade's bam2hints_minintronlen in the HC
// table sets it (bam2hintsMinIntronLen).
process BAM2HINTS {
  label 'container', 'bigmem'
  input: path bam; path genome
  output: path "${bam.simpleName}.hints.gff", emit: hints
  script:
  def minintronlen = bam2hintsMinIntronLen(params)
  """
  ${params.tools.bam2hints} --intronsonly${minintronlen != null ? " --minintronlen=${minintronlen}" : ''} --in=${bam} --out=introns.temp
  filterIntronsFindStrand.pl ${genome} introns.temp --score > "${bam.simpleName}.hints.gff"
  """

  stub:
  """
  touch "${bam.simpleName}.hints.gff"
  """
}
