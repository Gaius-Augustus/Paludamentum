nextflow.enable.dsl=2

// GO terms with FANTASIA-Lite (params.fantasia.run, GPU; docs/postprocessing.md).
// The commands follow BRAKER4 rules/postprocessing/run_fantasia.smk (commit
// 31cf6a7, FANTASIA-Lite 1.2). Nextflow runs the Apptainer image that
// FANTASIA-Lite publishes on GHCR (label fantasia, conf/base.config) with its
// own generate_embeddings.py, which loads the ProtT5 revision the image pins.

// The GPU probe of bin/fantasia_gpu_check.sh in the environment where
// FANTASIA_ANNOTATE will run (same labels, so the same image, queue and
// clusterOptions). No inputs: Nextflow submits it at the start of the run, so
// a missing GPU stops the run in the first minutes instead of after hours,
// when the finished annotation finally reaches FANTASIA_ANNOTATE.
process FANTASIA_GPU_CHECK {
  label 'fantasia', 'gpu'

  script:
  """
  fantasia_gpu_check.sh
  """

  stub:
  """
  true
  """
}

// One chunk of the proteins (fantasia.proteins_per_task); FANTASIA_MERGE
// joins the results of all chunks.
process FANTASIA_ANNOTATE {
  tag "chunk ${chunk}"
  label 'fantasia', 'gpu'

  input:
    tuple val(chunk), path(proteins)
    path hf_cache
    path lookup_dir

  output:
    tuple val(chunk), path("fantasia/results.csv"), emit: results
    tuple val(chunk), path("fantasia/failed_sequences.csv"), optional: true, emit: failed
    tuple val(chunk), path("fantasia/model_provenance.yaml"), path("fantasia/run_metadata.yaml"), emit: provenance

  script:
  def extra = params.fantasia.additional_params ?: ''
  def device = params.fantasia.device
  // cuda: a GPU with enough free memory, checked again on this node
  def probe = device == 'cuda' ? 'fantasia_gpu_check.sh' : 'echo "fantasia.device = cpu: ProtT5 on the CPU" >&2'
  """
  ${probe}
  # no Python settings of the host (as FANTASIA-Lite's scripts/fantasia-hpc);
  # the image's own PYTHONPATH, /opt/fantasia/src, is needed for the
  # revision check (unset, generate_embeddings is not found)
  unset PYTHONHOME
  export PYTHONPATH=/opt/fantasia/src PYTHONNOUSERSITE=1
  # offline from the start, and a writable HF_HOME for the revision check
  # below (the home directory is not writable under --contain); the cache
  # becomes HF_HOME before FANTASIA-Lite starts
  mkdir -p fantasia/tmp fantasia/hf_home
  export HF_HOME="\$PWD/fantasia/hf_home" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 HF_HUB_DISABLE_TELEMETRY=1
  # The image (FANTASIA-Lite >= 1.1, code in /opt/fantasia/src) pins the
  # ProtT5 revision it loads; read it from the image, so that the check
  # stays right for later images. The run is offline, so the cache must
  # hold that snapshot.
  rev=\$(/opt/fantasia/venv/bin/python -c "from generate_embeddings import MODEL_REGISTRY as R; print(R['prot_t5']['revision'])" | tail -n 1 | tr -d '[:space:]') || rev=""
  if ! printf '%s' "\$rev" | grep -qE '^[0-9a-f]{40}\$'; then
      echo "The fantasia image is not FANTASIA-Lite >= 1.1 (no /opt/fantasia/src/generate_embeddings.py with a pinned ProtT5 revision); see docs/containers.md." >&2
      exit 1
  fi
  # fantasia.hf_cache_dir is HF_HOME (models in hub/) or the hub directory itself
  cache=\$(readlink -f ${hf_cache})
  hub=""
  for d in "\$cache/hub" "\$cache"; do
      if [ -d "\$d/models--Rostlab--prot_t5_xl_uniref50" ]; then hub=\$d; break; fi
  done
  snapshot=\$hub/models--Rostlab--prot_t5_xl_uniref50/snapshots/\$rev
  if [ -z "\$hub" ] || [ ! -f "\$snapshot/config.json" ] || \\
     { [ ! -e "\$snapshot/pytorch_model.bin" ] && [ ! -e "\$snapshot/model.safetensors" ]; }; then
      echo "fantasia.hf_cache_dir \$cache has no snapshot \$rev of Rostlab/prot_t5_xl_uniref50 (config.json and weights), the revision this image loads; see docs/postprocessing.md." >&2
      exit 1
  fi
  echo "ProtT5 snapshot: \$snapshot" >&2
  lookup=\$(readlink -f ${lookup_dir})
  filter_proteins.py --in ${proteins} --out proteins.fa --strip-stop
  # the model cache as HF_HOME, offline
  export HF_HOME="\$hub" HF_HUB_CACHE="\$hub" HF_HUB_OFFLINE=1 \\
      TRANSFORMERS_OFFLINE=1 FANTASIA_OFFLINE=1 HF_HUB_DISABLE_TELEMETRY=1 \\
      TMPDIR="\$PWD/fantasia/tmp" OMP_NUM_THREADS=${task.cpus} MKL_NUM_THREADS=${task.cpus}
  /opt/fantasia/venv/bin/python /opt/fantasia/src/fantasia_pipeline.py \\
      --serial-models \\
      --embed-models prot_t5 \\
      --device ${device} \\
      --venv-dir /opt/fantasia/venv \\
      --run-log fantasia/run.log \\
      --run-metadata-yaml fantasia/run_metadata.yaml \\
      --model-provenance-yaml fantasia/model_provenance.yaml \\
      --lookup-npz "\$lookup/lookup_table.npz" \\
      --annotations-json "\$lookup/annotations.json" \\
      --accessions-json "\$lookup/accessions.json" \\
      --embeddings-npz fantasia/query_embeddings.npz \\
      --config-yaml fantasia/fantasia_config.yaml \\
      --results-csv fantasia/results.csv \\
      --topgo \\
      --topgo-dir fantasia/topgo \\
      --chunk-dir fantasia/tmp/fasta_chunks \\
      --chunk-embed-dir fantasia/tmp/chunk_embeddings \\
      --chunk-results-dir fantasia/tmp/chunk_results \\
      --chunk-config-dir fantasia/tmp/chunk_configs \\
      --chunk-failure-dir fantasia/tmp/failures \\
      --failure-report fantasia/failed_sequences.csv \\
      ${extra} \\
      proteins.fa
  rm -rf fantasia/tmp fantasia/hf_home fantasia/query_embeddings.npz
  """

  stub:
  """
  mkdir -p fantasia
  touch fantasia/results.csv fantasia/model_provenance.yaml fantasia/run_metadata.yaml
  """
}

// results.csv and failed_sequences.csv of the FANTASIA_ANNOTATE chunks,
// joined in chunk order (inputs staged as results_1.csv, results_2.csv, ...);
// model_provenance.yaml (model revision, package versions) of the first
// chunk, the same in all but its time stamp, and the run_metadata.yaml of
// all chunks as one YAML file with a document per chunk (with one chunk,
// the file as FANTASIA-Lite wrote it).
process FANTASIA_MERGE {
  label 'postprocess'
  publishDir "${params.outdir}/qc", mode:'copy', overwrite: true

  input:
    path results, stageAs: 'chunks/results_*.csv'
    path failed, stageAs: 'chunks/failed_*.csv'
    path provenance, stageAs: 'chunks/model_provenance_*.yaml'
    path metadata, stageAs: 'chunks/run_metadata_*.yaml'

  output:
    path "fantasia/results.csv", emit: results
    path "fantasia/failed_sequences.csv", optional: true, emit: failed
    path "fantasia/model_provenance.yaml", emit: provenance
    path "fantasia/run_metadata.yaml", emit: metadata

  script:
  """
  mkdir -p fantasia
  fantasia_merge_csv.py -o fantasia/results.csv \$(ls chunks/results_*.csv | sort -V)
  if ls chunks/failed_*.csv > /dev/null 2>&1; then
      fantasia_merge_csv.py -o fantasia/failed_sequences.csv \$(ls chunks/failed_*.csv | sort -V)
  fi
  cp "\$(ls chunks/model_provenance_*.yaml | sort -V | head -n 1)" fantasia/model_provenance.yaml
  first=1
  for f in \$(ls chunks/run_metadata_*.yaml | sort -V); do
      [ "\$first" = 1 ] || echo '---'
      cat "\$f"
      first=0
  done > fantasia/run_metadata.yaml
  """

  stub:
  """
  mkdir -p fantasia
  touch fantasia/results.csv fantasia/model_provenance.yaml fantasia/run_metadata.yaml
  """
}

process FANTASIA_SUMMARY {
  label 'postprocess'
  publishDir "${params.outdir}/qc/fantasia", mode:'copy', overwrite: true

  input:
    path results

  output:
    path "fantasia_summary.txt", emit: summary
    path "fantasia_go_terms.tsv", emit: go_terms
    path "fantasia_go_categories.png", emit: plot

  script:
  """
  fantasia_summary.py --results ${results} --out-dir . --min-score ${params.fantasia.min_score}
  """

  stub:
  """
  touch fantasia_summary.txt fantasia_go_terms.tsv fantasia_go_categories.png
  """
}

// Ontology_term=GO:... on the mRNAs and genes of a GFF3: <name>_go.gff3
process FANTASIA_DECORATE {
  tag "${name}"
  label 'container'
  publishDir "${params.outdir}/", mode:'copy', overwrite: true

  input:
    val name
    path gff3
    path results

  output:
    path "${name}_go.gff3", emit: gff3

  script:
  """
  fantasia_decorate_gff3.py --gff3-in ${gff3} --gff3-out ${name}_go.gff3 --results ${results} \\
      --min-score ${params.fantasia.min_score}
  validate_gff3.sh ${name}_go.gff3
  """

  stub:
  """
  touch ${name}_go.gff3
  """
}
