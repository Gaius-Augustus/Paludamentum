# Containers

| Processes | Image | Built from |
| --- | --- | --- |
| evidence tools (StringTie, HISAT2, minimap2, miniprot, DIAMOND, bedtools, TransDecoder utilities, TD2, GffRead, GenomeTools, ...) | `docker://gaiusaugustus/paludamentum-evidence:0.2.3` | [docker/evidence/Dockerfile](../docker/evidence/Dockerfile) |
| Tiberius | `docker://gaiusaugustus/tiberius:<version>` | `Dockerfile` in the Tiberius repository |
| Vipsania | `docker://gaiusaugustus/vipsania:<version>` | `Dockerfile` in the Vipsania repository |
| Drusilla ORFs (step 4 of the combined HC flow) | `docker://gaiusaugustus/drusilla:<version>` | `docker/Dockerfile` in the Drusilla repository |
| pyVARUS (`RUN_PYVARUS`, only with `varus.run`) | `docker://gaiusaugustus/pyvarus:v2.2.1` | `docker/Dockerfile` in the pyVARUS repository |
| rustar-aligner and SAMtools (`RUSTAR_INDEX`, `RUSTAR_MAP`, only with `rnaseq_aligner: rustar`) | `docker://gaiusaugustus/rustar:0.2.0-32fbbc1` | `containers/rustar/Dockerfile` in the BRAKER4 repository |
| post-processing: compleasm, GffCompare, tRNAscan-SE, Infernal, pybarrnap, gene set statistics, report | `docker://gaiusaugustus/paludamentum-postprocess:0.1.2` | [docker/postprocess/Dockerfile](../docker/postprocess/Dockerfile) |
| BUSCO | `docker://ezlabgva/busco:v6.1.0_cv2` | the BUSCO project |
| FEELnc (lncRNA) | `docker://quay.io/biocontainers/feelnc:0.2--pl526_0` | BioContainers |
| OMArk and OMAmer | `docker://quay.io/biocontainers/omark:0.4.1--pyh7e72e81_0` | BioContainers |
| FANTASIA-Lite (GO terms, GPU) | `oras://ghcr.io/cbbio/fantasia-lite:sha-a36aed33328658c50a037e947c0c6bcb377996c8` | the Apptainer image of the FANTASIA-Lite project (commit a36aed3, 1.2.0 with the FAISS lookup backend) |

The evidence image is Ubuntu 24.04 with every tool pinned: Ubuntu packages
at fixed versions, release archives checked against their SHA-256, and tools
built from source at fixed commits. The versions are those of the image the
pipeline was benchmarked with. Its tag is versioned on its own; bump it
whenever the Dockerfile changes.

The Drusilla image is built in the Drusilla repository by its
`docker/build_push.sh`, from a Drusilla commit and on the same NGC TensorFlow
base as the Tiberius image. It holds Drusilla with its bundled model and
pysam, which `STRAND_FIX_BAM` needs. A release is tagged with the Drusilla
version, which must match the `drusilla/` submodule; the launcher warns when
the two differ. conf/base.config runs `gaiusaugustus/drusilla:0.3.0`.
`DRUSILLA_ANNOTATE` needs Drusilla 0.3.0 or later, which takes the assembly
as `--assembly-gtf`.

The post-processing image is micromamba with one environment of pinned
Bioconda packages (version and build) and compleasm 0.2.9 from its release
archive, checked against its SHA-256. The BUSCO, FEELnc, OMArk and
FANTASIA-Lite images are used as their projects publish them, pinned by tag
(FANTASIA-Lite by the commit tag of its Apptainer image on GHCR, an `oras://`
URI that Singularity and Apptainer pull directly);
they are pulled only when their steps are on.

The images are pinned in [conf/base.config](../conf/base.config) through the
process labels `container` (evidence image), `tiberius`, `vipsania`,
`drusilla`, `pyvarus`, `rustar`, `postprocess`, `busco`, `feelnc`, `omark` and `fantasia`; a
process carries at most one of them (processes that run on the submitting
host carry none). The image tag of a gene finder must match the version of
its submodule; the launcher warns when they differ and only notes a `dev`
tag. The pipeline scripts in
`bin/` are not part of an image. Nextflow adds `bin/` to the `PATH` of
every task and mounts it into the container.

Images are pulled once into `~/.cache/paludamentum/singularity` and shared
by all runs. Set `NXF_SINGULARITY_CACHEDIR`, or `singularity.cacheDir` in
your config, to use another directory. Compressed sizes on Docker Hub:
Tiberius 9.4 GB, Vipsania 9.4 GB, Drusilla 9.4 GB, evidence tools 0.6 GB
(TD2 brings the CPU build of PyTorch). Most of a GPU image is its NGC
TensorFlow base, so an evidence run pulls about 29 GB (Tiberius, Vipsania,
Drusilla, evidence).

The Tiberius, Vipsania and Drusilla images are built on NVIDIA's NGC
TensorFlow image 25.02 (TensorFlow 2.17, CUDA 12.8) and run on NVIDIA GPUs up
to and including the Blackwell generation; Tiberius and Vipsania were run on
RTX PRO 6000 Blackwell cards. A `pip install` of Vipsania outside the
container does not support Blackwell GPUs. See the Vipsania container
documentation.
