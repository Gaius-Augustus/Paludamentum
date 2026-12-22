nextflow.enable.dsl=2
include { minIntronOption; maxIntronOption } from '../lib_nf/functions.nf'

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
  // benchmark, T. rubripes and B. taurus, 2026-10-03).
  // params.min_intron_len: --min-intronlen (HISAT2's default 20; main.nf
  // refuses a value below 20 with HISAT2). The longest intron
  // (maxIntronLen: max_intron_len, the clade's value or 500000):
  // --max-intronlen.
  script:
  """
  ${params.tools.hisat2} -x ${idxdir}/genome -U ${reads} -p ${task.cpus} ${minIntronOption(params, 'hisat2')} ${maxIntronOption(params, 'hisat2')} \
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
  ${params.tools.hisat2} -x ${idxdir}/genome -1 ${reads[0]} -2 ${reads[1]} -p ${task.cpus} ${minIntronOption(params, 'hisat2')} ${maxIntronOption(params, 'hisat2')} \
    | ${params.tools.samtools} sort -@ ${task.cpus} -o "${sample}.bam"
  """

  stub:
  """
  touch "${sample}.bam"
  """
}

// rustar-aligner (params.rnaseq_aligner = 'rustar'), a Rust reimplementation
// of STAR, instead of HISAT2, as in BRAKER4 (rules rustar_index and
// rustar_align). It aligns introns shorter than 20 bp, which HISAT2 cannot
// (params.min_intron_len), but is slower and needs more memory: about 10 bytes
// per genome base for the index, and more in the two-pass alignment, which
// inserts the junctions of the first pass into the index (pyVARUS measured
// about 30 bytes per base for that step).
//
// rustar writes the external-memory files of its suffix array build (index,
// and the two-pass insertion of junctions) to $TMPDIR. With Singularity's
// --contain, /tmp of the container is a session directory of 64 MB ("caps-sa
// external-memory I/O failed: No space left on device" on a 60 Mb genome),
// so TMPDIR is a directory in the task directory (rustar_tmp), removed at the end.
//
// RUSTAR_INDEX: the STAR-format index of the genome. --genomeSAindexNbases
// and --genomeChrBinNbits follow the STAR manual for small and fragmented
// genomes (BRAKER4 scripts/rustar_index_params.sh): min(14, log2(length) / 2
// - 1), at least 1, and min(18, log2(max(length / sequences, 100))). The
// version line of rustar-aligner goes to qc/software_versions.tsv.
process RUSTAR_INDEX {
  label 'rustar'
  memory { "${Math.max(16, Math.ceil(11 * genome.size() / 1e9 + 4) as int) * task.attempt} GB" }

  input:
    path genome

  output:
    path "rustar_idx", emit: idxdir
    path "versions.tsv", emit: versions

  script:
  """
  # genome length, number of sequences, --genomeSAindexNbases, --genomeChrBinNbits
  sizes=\$(awk '
      /^>/ { n++; next }
      { gsub(/[ \\t\\r]/, ""); l += length(\$0) }
      END {
          if (n == 0 || l == 0) { print "RUSTAR_INDEX: no sequence in ${genome}" > "/dev/stderr"; exit 1 }
          sa = int(log(l) / log(2) / 2 - 1); if (sa > 14) sa = 14; if (sa < 1) sa = 1
          x = l / n; if (x < 100) x = 100
          cb = int(log(x) / log(2)); if (cb > 18) cb = 18
          printf "%d %d %d %d\\n", l, n, sa, cb
      }' ${genome})
  read -r glen nseq sa_nbases chr_nbits <<< "\$sizes"
  export TMPDIR="\$PWD/rustar_tmp"
  mkdir -p "\$TMPDIR"
  echo "RUSTAR_INDEX: \$glen bp in \$nseq sequences: --genomeSAindexNbases \$sa_nbases --genomeChrBinNbits \$chr_nbits" >&2
  mkdir -p rustar_idx
  ${params.tools.rustar} --runMode genomeGenerate \\
      --runThreadN ${task.cpus} \\
      --genomeDir rustar_idx \\
      --genomeFastaFiles ${genome} \\
      --genomeSAindexNbases "\$sa_nbases" \\
      --genomeChrBinNbits "\$chr_nbits" \\
      --outFileNamePrefix rustar_idx/genomeGenerate_
  for f in Genome SA SAindex chrName.txt genomeParameters.txt; do
      if [ ! -s "rustar_idx/\$f" ]; then
          echo "RUSTAR_INDEX: rustar-aligner wrote no rustar_idx/\$f. Without an error message above, the task probably ran out of memory." >&2
          exit 1
      fi
  done
  rm -rf "\$TMPDIR"
  # "rustar-aligner 0.2.0" and the commit on the next line: "0.2.0 (32fbbc1)"
  version=\$(${params.tools.rustar} --version 2>&1 | awk 'NR == 1 { v = \$2 } NR == 2 { c = \$1 } END { if (v == "") v = "unknown"; print (c != "" ? v " (" c ")" : v) }') || version=unknown
  printf 'rustar-aligner\\t%s\\t%s\\n' "\$version" "${task.container ?: 'none'}" > versions.tsv
  """

  stub:
  """
  mkdir -p rustar_idx
  printf 'rustar-aligner\\tstub\\t%s\\n' "${task.container ?: 'none'}" > versions.tsv
  """
}

// Size of the Genome file of a rustar index (0 before it exists, as in a stub run)
def rustarGenomeBytes(idxdir) {
  def g = idxdir.resolve('Genome')
  return g.exists() ? g.size() : 0
}

// RUSTAR_MAP: one library (single-end: one FASTQ file; paired-end: R1 and R2;
// plain or gzipped, which rustar recognises from the content) in two-pass mode
// (--twopassMode Basic: the junctions of a first pass are inserted into the
// index for the second), as a coordinate-sorted BAM with the XS strand tag on
// spliced reads (--outSAMstrandField intronMotif, needed by StringTie, by the
// strand fix and by bam2hints). params.min_intron_len: --alignIntronMin (a
// shorter gap is aligned as a deletion; rustar's default 21). The longest
// intron (maxIntronLen: max_intron_len, the clade's value or 500000):
// --alignIntronMax and --alignMatesGapMax. Without them rustar searches a
// window of 589,824 bp: on chromosome-level genomes (200,000 read pairs, one
// pass, 16 threads) it took 242 s against 10 s with 20,000 bp (Stentor
// coeruleus) and 290 s against 28 s (Paramecium bursaria), and the junctions
// that the wide window added were all longer than 20 kb.
// rustar writes no unmapped reads into the BAM, so samtools flagstat would
// always report 100 % mapped: the alignment rate for min_alignment_rate is
// the share of reads (pairs) that rustar placed on the genome, from its
// Log.final.out (STAR's format): mapped uniquely, to multiple loci, or to too
// many loci (more than STAR reports; flagstat of HISAT2 counts these too), in
// <sample>.alignment_rate.txt. A pair counts only if both mates align, so the
// rate is lower than HISAT2's; its default threshold is 50 (minAlignmentRate).
// rustar keeps its temporary files (sort bins, the two-pass index) next to
// --outFileNamePrefix, in the task directory; --limitBAMsortRAM is a quarter
// of the task memory, at least 1 GB.
process RUSTAR_MAP {
  tag "${sample}"
  label 'rustar'
  // the Genome file of the index is about as large as the genome sequence
  memory { "${Math.max(16, Math.ceil(32 * rustarGenomeBytes(idxdir) / 1e9 + 8) as int) * task.attempt} GB" }

  input:
    path idxdir
    tuple val(sample), path(reads)

  output:
    tuple path("${sample}.bam"), path("${sample}.alignment_rate.txt"), emit: bam_rate
    path "${sample}.Log.final.out", emit: log

  script:
  def memBytes = task.memory ? task.memory.toBytes() : 0L
  def sortRam = memBytes > 0 ? Math.max(1073741824L, memBytes.intdiv(4) as long) : 4294967296L
  """
  mkdir -p rustar_out rustar_tmp
  export TMPDIR="\$PWD/rustar_tmp"
  ${params.tools.rustar} \\
      --runThreadN ${task.cpus} \\
      --genomeDir ${idxdir} \\
      --readFilesIn ${reads} \\
      --twopassMode Basic \\
      --outSAMtype BAM SortedByCoordinate \\
      --outSAMstrandField intronMotif ${minIntronOption(params, 'rustar')} \\
      ${maxIntronOption(params, 'rustar')} \\
      --outBAMcompression 6 \\
      --limitBAMsortRAM ${sortRam} \\
      --outFileNamePrefix rustar_out/
  if [ ! -s rustar_out/Aligned.sortedByCoord.out.bam ] || [ ! -s rustar_out/Log.final.out ]; then
      echo "RUSTAR_MAP ${sample}: rustar-aligner wrote no BAM or no Log.final.out" >&2
      exit 1
  fi
  mv rustar_out/Aligned.sortedByCoord.out.bam "${sample}.bam"
  ${params.tools.samtools} quickcheck "${sample}.bam"
  cp rustar_out/Log.final.out "${sample}.Log.final.out"
  # percent of the reads placed on the genome: uniquely, to multiple loci, to too many loci
  awk -F '|' '
      { key = \$1; gsub(/^[ \\t]+|[ \\t]+\$/, "", key); val = \$2; gsub(/[^0-9.]/, "", val) }
      key == "Uniquely mapped reads %" { u = val; seen = 1 }
      key == "% of reads mapped to multiple loci" { m = val }
      key == "% of reads mapped to too many loci" { t = val }
      END {
          if (!seen) { print "RUSTAR_MAP: no \\"Uniquely mapped reads %\\" in Log.final.out" > "/dev/stderr"; exit 1 }
          printf "%.2f\\n", u + m + t
      }' "${sample}.Log.final.out" > "${sample}.alignment_rate.txt"
  rm -rf rustar_out rustar_tmp
  """

  stub:
  """
  touch "${sample}.bam" "${sample}.Log.final.out"
  echo 100 > "${sample}.alignment_rate.txt"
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


// The BAM is coordinate-sorted (MERGE_BAMS). params.min_intron_len: introns
// from that length (--minintronlen; bam2hints' default 32 drops every
// alignment with a gap of 15 to 31 bp); gaps up to 14 bp are still closed as
// deletions (--maxgaplen 14). The longest intron (maxIntronLen:
// max_intron_len, the clade's value or 500000): --maxintronlen, an alignment
// with a longer gap is dropped (bam2hints' default 350000). Also for the
// Iso-Seq alignments.
process BAM2HINTS {
  label 'container', 'bigmem'
  input: path bam; path genome
  output: path "${bam.simpleName}.hints.gff", emit: hints
  script: """
  ${params.tools.bam2hints} --intronsonly ${minIntronOption(params, 'bam2hints')} ${maxIntronOption(params, 'bam2hints')} --in=${bam} --out=introns.temp
  filterIntronsFindStrand.pl ${genome} introns.temp --score > "${bam.simpleName}.hints.gff"
  """

  stub:
  """
  touch "${bam.simpleName}.hints.gff"
  """
}
