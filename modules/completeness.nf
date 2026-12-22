nextflow.enable.dsl=2

include { translationTable } from '../lib_nf/functions.nf'

// Completeness of the genome and of the final proteome (docs/postprocessing.md):
// compleasm and BUSCO with one lineage (params.qc.busco_lineage). Both read
// the lineage from one cache directory (params.qc.busco_download_path,
// default ~/.cache/paludamentum/busco) with the layout
// <dir>/lineages/<lineage>/: compleasm with -L <dir>/lineages, BUSCO with
// --download_path <dir> --offline.

// The lineage, once, on the submitting host (label 'download'), written
// straight into the cache directory (staged as `cache`): compleasm downloads
// the BUSCO lineage tarball, the file_versions.tsv, the eukaryota lineage
// and the placement files it checks for (with their .done markers), and the
// tarball is then extracted completely, so that BUSCO finds dataset.cfg.
process DOWNLOAD_BUSCO_LINEAGE {
  tag "${lineage}"
  label 'download', 'postprocess'

  input:
    val lineage
    path cache

  output:
    path "downloaded.txt", emit: done

  script:
  def name = lineage.tokenize('_')[0]
  def odb  = lineage.tokenize('_')[1]
  """
  set -euo pipefail
  lib=${cache}/lineages
  mkdir -p \$lib
  # One download at a time per cache directory: runs that start together
  # share it, and compleasm stops when another process downloads ("<file>.tmp
  # exists"). A run that waited here finds the lineage complete.
  exec 9> \$lib/.paludamentum_download.lock
  flock 9
  if [ -f \$lib/${lineage}/dataset.cfg ] && [ -f \$lib/${lineage}.done ] && [ -f \$lib/eukaryota_${odb}.done ] \\
     && [ -f \$lib/placement_files.done ] && [ -f \$lib/file_versions.tsv.done ]; then
      echo "${lineage} is already in \$lib"
  else
      # under the lock, a .tmp marker is left over from an interrupted download
      rm -f \$lib/*.tmp
      # compleasm fetches eukaryota_<odb> for the placement of every other lineage, without
      # dataset.cfg, and marks it done; as the lineage of the run it is then never downloaded
      # in full (BUSCO needs dataset.cfg), so its marker goes
      if [ ! -f \$lib/${lineage}/dataset.cfg ]; then rm -f \$lib/${lineage}.done; fi
      compleasm_wrapper.py "\$(command -v ${params.tools.compleasm})" download ${name} --odb ${odb} -L \$lib
      for tarball in \$lib/${lineage}.*.tar.gz; do
          [ -e "\$tarball" ] || continue
          tar -xzf "\$tarball" -C \$lib
          rm -f "\$tarball"
      done
      rm -f \$lib/eukaryota_${odb}.*.tar.gz
  fi
  if [ ! -f ${cache}/lineages/${lineage}/dataset.cfg ]; then
      echo "No ${cache}/lineages/${lineage}/dataset.cfg after the download of ${lineage}." >&2
      exit 1
  fi
  echo "${lineage}" > downloaded.txt
  """

  stub:
  """
  echo "${lineage}" > downloaded.txt
  """
}

// Proteins for hmmsearch: no record of 100,000 aa or more (hmmsearch refuses
// them), no stop codon symbols
process FILTER_BUSCO_PROTEINS {
  label 'postprocess'

  input:
    path proteins

  output:
    path "busco_proteins.fa", emit: proteins

  script:
  """
  filter_proteins.py --in ${proteins} --out busco_proteins.fa --max-length 100000 --strip-stop
  """

  stub:
  """
  touch busco_proteins.fa
  """
}

process COMPLEASM_GENOME {
  label 'postprocess', 'bigmem'
  publishDir "${params.outdir}/qc", mode:'copy', overwrite: true, pattern: 'compleasm_genome/summary.txt'

  input:
    path genome
    val lineage
    path cache

  output:
    path "compleasm_genome/summary.txt", emit: summary
    path "versions.tsv", emit: versions

  script:
  def name = lineage.tokenize('_')[0]
  def odb  = lineage.tokenize('_')[1]
  def table = translationTable(params)
  // another genetic code: miniprot -T through a wrapper (bin/miniprot_table_wrapper.sh)
  def wrap = table == 1 ? '' :
      "miniprot_table_wrapper.sh ${table} \$PWD/miniprot_table \"\$(dirname \"\$(command -v ${params.tools.compleasm})\")\""
  def miniprot = table == 1 ? '' : ' --miniprot_execute_path \$PWD/miniprot_table/miniprot'
  """
  ${wrap}
  compleasm_wrapper.py "\$(command -v ${params.tools.compleasm})" run -a ${genome} -o compleasm_genome -t ${task.cpus} \\
      -l ${name} --odb ${odb} -L ${cache}/lineages${miniprot}
  # miniprot alignments and hmmsearch output are large; only the summary is kept
  rm -rf compleasm_genome/*/hmmer_output compleasm_genome/*/miniprot_output.gff
  printf 'compleasm\\t%s\\t%s\\n' "\$(${params.tools.compleasm} --version 2>&1 | awk '{print \$NF}')" "${task.container ?: 'none'}" > versions.tsv
  """

  stub:
  """
  mkdir -p compleasm_genome
  touch compleasm_genome/summary.txt versions.tsv
  """
}

process COMPLEASM_PROTEINS {
  label 'postprocess'
  publishDir "${params.outdir}/qc", mode:'copy', overwrite: true, pattern: 'compleasm_proteins/summary.txt'

  input:
    path proteins
    val lineage
    path cache

  output:
    path "compleasm_proteins/summary.txt", emit: summary

  script:
  def name = lineage.tokenize('_')[0]
  def odb  = lineage.tokenize('_')[1]
  """
  compleasm_wrapper.py "\$(command -v ${params.tools.compleasm})" protein -p ${proteins} -o compleasm_proteins -t ${task.cpus} \\
      -l ${name} --odb ${odb} -L ${cache}/lineages
  rm -rf compleasm_proteins/*/hmmer_output
  """

  stub:
  """
  mkdir -p compleasm_proteins
  touch compleasm_proteins/summary.txt
  """
}

process BUSCO_GENOME {
  label 'busco', 'bigmem'
  publishDir "${params.outdir}/qc", mode:'copy', overwrite: true, pattern: 'busco_genome_short_summary.txt'

  input:
    path genome
    val lineage
    path cache

  output:
    path "busco_genome_short_summary.txt", emit: summary
    path "versions.tsv", emit: versions

  script:
  def table = translationTable(params)
  // another genetic code: BUSCO's miniprot with -T, through a wrapper at the
  // head of PATH (bin/miniprot_table_wrapper.sh)
  def wrap = table == 1 ? '' :
      "miniprot_table_wrapper.sh ${table} \$PWD/miniprot_table && export PATH=\$PWD/miniprot_table:\$PATH"
  """
  ${wrap}
  ${params.tools.busco} -i ${genome} -o genome --out_path . -l ${lineage} -m genome -c ${task.cpus} \\
      --download_path ${cache} --offline
  cp genome/short_summary*.txt busco_genome_short_summary.txt
  rm -rf genome
  printf 'BUSCO\\t%s\\t%s\\n' "\$(${params.tools.busco} --version 2>&1 | head -n 1 | awk '{print \$NF}')" "${task.container ?: 'none'}" > versions.tsv
  """

  stub:
  """
  touch busco_genome_short_summary.txt versions.tsv
  """
}

process BUSCO_PROTEINS {
  label 'busco'
  publishDir "${params.outdir}/qc", mode:'copy', overwrite: true, pattern: 'busco_proteins_short_summary.txt'

  input:
    path proteins
    val lineage
    path cache

  output:
    path "busco_proteins_short_summary.txt", emit: summary

  script:
  """
  ${params.tools.busco} -i ${proteins} -o proteins --out_path . -l ${lineage} -m proteins -c ${task.cpus} \\
      --download_path ${cache} --offline
  cp proteins/short_summary*.txt busco_proteins_short_summary.txt
  rm -rf proteins
  """

  stub:
  """
  touch busco_proteins_short_summary.txt
  """
}

// qc/completeness.tsv from the summaries of the assessments that ran; the
// others are empty placeholder files
process COMPLETENESS_SUMMARY {
  label 'postprocess'
  publishDir "${params.outdir}/qc", mode:'copy', overwrite: true

  input:
    path busco_genome, stageAs: 'in/busco_genome.txt'
    path busco_proteins, stageAs: 'in/busco_proteins.txt'
    path compleasm_genome, stageAs: 'in/compleasm_genome.txt'
    path compleasm_proteins, stageAs: 'in/compleasm_proteins.txt'

  output:
    path "completeness.tsv", emit: tsv

  script:
  """
  completeness_summary.py --out completeness.tsv \\
      --busco-genome ${busco_genome} --busco-proteins ${busco_proteins} \\
      --compleasm-genome ${compleasm_genome} --compleasm-proteins ${compleasm_proteins}
  """

  stub:
  """
  touch completeness.tsv
  """
}
