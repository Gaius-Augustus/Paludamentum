"""Command line of Paludamentum: ``paludamentum`` or ``python -m paludamentum``.

Runs the evidence integration pipeline with one of the gene finders that are
submodules of this repository. Inputs come from a params YAML file, from the
command line, or both; command line values override the file. The merged
parameters are written to ``<outdir>/params.yaml``.

``paludamentum ena RESULTS ...`` writes the GFF3 for ENA from the results of
a finished run (paludamentum/ena.py).
"""
from __future__ import annotations

import argparse
import sys
from typing import Sequence

from . import __version__
from .launcher import (GENEFINDER_CLI, MAX_INTRON_DEFAULT, MAX_INTRON_MIN, MIN_INTRON_RANGE, MODE_HELP, MODES,
                       RNASEQ_ALIGNERS, aligns_short_reads, describe_run, infer_mode, merge_run_params,
                       min_intron_len, resolved_max_intron_len, rnaseq_aligner, run_nextflow_pipeline, varus_run)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="paludamentum",
        description=(
            "Run the Paludamentum evidence integration pipeline with Nextflow.\n\n" + MODE_HELP + "\n\n"
            "Inputs come from a params YAML file (conf/parameters.yaml), from the command line, or both; command\n"
            "line values override the file. A run whose inputs do not form a supported mode stops here with a\n"
            "message, before Nextflow starts."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  Default run: proteins and RNA-Seq (the Tiberius model 'fungi' is added to match --model Fungi):\n"
            "    paludamentum --nf_config local --genome genome.fa --model Fungi --proteins proteins.faa "
            '--rnaseq_paired "rnaseq/*_{1,2}.fastq.gz"\n'
            "  The same from a params file:\n"
            "    paludamentum --params_yaml params.yaml --nf_config slurm_generic\n"
            "  Default run without RNA-Seq data of your own (pyVARUS samples public reads from SRA):\n"
            "    paludamentum --nf_config slurm_generic --genome genome.fa --model Fungi --proteins proteins.faa "
            '--varus_species "Schizosaccharomyces pombe"\n'
            "Alternative modes:\n"
            "  rnaseq with a StringTie assembly instead of reads:\n"
            "    paludamentum --nf_config local --genome genome.fa --model_cfg angiosperms --model Streptophyta "
            "--proteins proteins.faa --stringtie stringtie.gtf\n"
            "  rnaseq for a species without a Tiberius model (Vipsania only; here Nematoda):\n"
            "    paludamentum --nf_config local --genome genome.fa --model Nematoda --proteins proteins.faa "
            "--rnaseq_bam rnaseq.bam\n"
            "  proteins (genome and proteins, no transcripts):\n"
            "    paludamentum --nf_config local --genome genome.fa --model Fungi --proteins proteins.faa\n"
            "  abinitio, one gene finder (Tiberius, or Vipsania with --model):\n"
            "    paludamentum --nf_config slurm_generic --genome genome.fa --model_cfg angiosperms\n"
            "  abinitio, both gene finders combined (both models given, no evidence):\n"
            "    paludamentum --nf_config local --genome genome.fa --model_cfg fungi --model Fungi\n"
            'Arguments after "--" are forwarded verbatim to Nextflow.\n'
            "GFF3 for ENA from the results of a finished run (e.g. once the locus tag prefix is registered):\n"
            "    paludamentum ena results/ --locus_tag_prefix ABCD   (paludamentum ena --help)"
        ),
    )
    parser.add_argument("--version", action="version", version=f"paludamentum {__version__}")

    general = parser.add_argument_group("General")
    general.add_argument("-p", "--params_yaml",
                         help="Params YAML file, see conf/parameters.yaml. Command line values override it.")
    general.add_argument("-c", "--nf_config", default="base.config",
                         help="Nextflow config: a path, or the name of a config in conf/ "
                              "(e.g. local, slurm_generic). Default: base.config.")
    general.add_argument("--genefinder", choices=sorted(GENEFINDER_CLI),
                         help="Gene finder of an ab initio run with one model, and the one whose model option is "
                              "checked. Default: 'genefinder' or the block with run=true in the params file, else "
                              "vipsania if --model is given, else tiberius. Modes with evidence run Vipsania and, when "
                              "a Tiberius model is given or matches the Vipsania model, Tiberius as well, whatever "
                              "this option says.")
    general.add_argument("--no_auto_model", action="store_true",
                         help="In a run with evidence and the model of one gene finder only, do not add the matching "
                              "model of the other gene finder (auto_model: false in the params file).")

    nextflow = parser.add_argument_group("Nextflow")
    nextflow.add_argument("--profile", help="Nextflow profile(s) to activate (comma-separated).")
    nextflow.add_argument("--nextflow_bin", default="nextflow", help="Nextflow executable.")
    nextflow.add_argument("--resume", action="store_true", help="Pass -resume to Nextflow.")
    nextflow.add_argument("--work_dir", help="Nextflow work directory (-work-dir).")
    nextflow.add_argument("--cleanup", action="store_true",
                          help="Delete the task directories of this run from the work directory after it "
                               "completed successfully (conf/cleanup.config); -resume of this run is then "
                               "no longer possible.")
    nextflow.add_argument("--check_tools", action="store_true",
                          help="Check that all tool binaries are available (for runs without containers).")
    nextflow.add_argument("--skip_singularity_check", action="store_true",
                          help="Do not require a singularity executable.")
    nextflow.add_argument("--dry_run", action="store_true",
                          help="Only write the params file and validate inputs and executables; "
                               "do not start Nextflow.")

    inputs = parser.add_argument_group("Inputs and settings (override the params file)")
    inputs.add_argument("--genome", help="Genome FASTA (required unless set in the params file).")
    inputs.add_argument("--outdir", help="Output directory. Default: <genefinder>_results. The final gene set "
                                         "is paludamentum.gff3 in it.")
    inputs.add_argument("--threads", type=int, help="Thread count for pipeline processes.")
    inputs.add_argument("--proteins", nargs="*", default=[], help="Protein FASTA file(s).")
    inputs.add_argument("--odb12Partitions", nargs="*", default=[],
                        help="OrthoDB v12 partition name(s) to download and append to the proteins.")
    inputs.add_argument("--rnaseq_single", nargs="*", default=[], help="RNA-Seq single-end FASTQ file(s).")
    inputs.add_argument("--rnaseq_paired", nargs="*", default=[],
                        help='Paired-end RNA-Seq: one quoted glob for all libraries ("RNA/*_{1,2}.fastq.gz"), '
                             "or the two files of one library. Several explicit pairs go into the params file.")
    inputs.add_argument("--rnaseq_bam", nargs="*", default=[], help="Aligned short read BAM file(s).")
    inputs.add_argument("--rnaseq_varus", nargs="*", default=[],
                        help="pyVARUS output directory(ies) of short-read runs, instead of their BAM.")
    inputs.add_argument("--rnaseq_sra_single", nargs="*", default=[], help="RNA-Seq single-end SRA accession(s).")
    inputs.add_argument("--rnaseq_sra_paired", nargs="*", default=[], help="RNA-Seq paired-end SRA accession(s).")
    inputs.add_argument("--varus_species",
                        help='Run pyVARUS inside the pipeline: sample short RNA-Seq reads of this species '
                             '("Genus species") from NCBI SRA and use them as the RNA-Seq evidence. Off unless '
                             "given (varus.run and varus.species in the params file). Needs internet access.")
    inputs.add_argument("--varus_email", help="Contact e-mail for NCBI Entrez in the pyVARUS run (varus.email).")
    inputs.add_argument("--varus_logan", action="store_true",
                        help="pyVARUS pre-screens the candidate SRA runs with Logan first (varus.logan).")
    inputs.add_argument("--rnaseq_aligner", choices=RNASEQ_ALIGNERS,
                        help="Aligner of the short-read FASTQ files, SRA runs and the pyVARUS run: hisat2 (default) "
                             "or rustar (rustar-aligner, a Rust reimplementation of STAR; aligns introns shorter than "
                             "20 bp, but is slower and needs about 10 bytes of memory per genome base).")
    inputs.add_argument("--min_intron_len", type=int,
                        help=f"Shortest intron in bp ({MIN_INTRON_RANGE[0]} to {MIN_INTRON_RANGE[1]}), for species "
                             "with very short introns such as ciliates: goes to the aligner, pyVARUS and bam2hints. "
                             "Default: the aligner's own minimum and intron hints from 32 bp. Below 20 only with "
                             "--rnaseq_aligner rustar or with BAM files.")
    inputs.add_argument("--max_intron_len", type=int,
                        help=f"Longest intron in bp (at least {MAX_INTRON_MIN}, greater than --min_intron_len): goes "
                             "to HISAT2 or rustar, pyVARUS, bam2hints and, below 200000, minimap2 (-G). Default: "
                             "max_intron_len of the clade of the gene finder model in conf/hc_genes.yaml (20000 for "
                             f"Fungi, Chlorophyta, Bacillariophyta), else {MAX_INTRON_DEFAULT}. Set it for compact "
                             "genomes outside those clades, above all with --rnaseq_aligner rustar, which is much "
                             "slower with a long limit.")
    inputs.add_argument("--isoseq", nargs="*", default=[], help="Iso-Seq FASTQ file(s).")
    inputs.add_argument("--isoseq_bam", nargs="*", default=[],
                        help="Aligned Iso-Seq read BAM file(s) (e.g. minimap2 -ax splice:hq); they skip the alignment.")
    inputs.add_argument("--isoseq_sra", nargs="*", default=[], help="Iso-Seq SRA accession(s).")
    inputs.add_argument("--isoseq_varus", nargs="*", default=[],
                        help="pyVARUS output directory(ies) of --longreads runs, instead of their BAM.")
    inputs.add_argument("--mixed_varus",
                        help="Output directory of 'varus assemble --short --long': the assembly of the "
                             "Drusilla flow in mixed mode.")
    inputs.add_argument("--stringtie", nargs="*", default=[],
                        help="One StringTie assembly (GTF) of all reads, made outside the pipeline, instead of or in "
                             "addition to reads. Needs --proteins or --odb12Partitions.")
    inputs.add_argument("--rnaseq_stringtie", nargs="*", default=[],
                        help="StringTie assembly (GTF) of the short reads, instead of or in addition to them. With "
                             "Iso-Seq input the run is a mixed run: the short-read and the Iso-Seq assembly are "
                             "used side by side.")
    inputs.add_argument("--isoseq_stringtie", nargs="*", default=[],
                        help="StringTie -L assembly (GTF) of the Iso-Seq reads, instead of or in addition to them; "
                             "in a mixed run also the full-length transcripts of the integration.")
    inputs.add_argument("--chains", nargs="*", default=[],
                        help="Transcripts of full-length reads (GTF/GFF3 with exon lines, e.g. a StringTie -L "
                             "assembly of long reads) as chain evidence for the gene set integration. In mixed "
                             "mode the pipeline makes them from the Iso-Seq reads itself.")
    inputs.add_argument("--mode", choices=MODES,
                        help="Force the pipeline mode instead of inferring it from the inputs (see the modes above); "
                             "a forced mode whose inputs are missing stops the run.")
    inputs.add_argument("--scoring_matrix", help="Scoring matrix CSV for miniprot-boundary-scorer.")
    inputs.add_argument("--translation_table", type=int,
                        help="NCBI translation table of the nuclear genome (default 1; 6, 10, 15, 29, 30). "
                             "Another table than 1: Vipsania is trained from scratch on the genome (no --model), "
                             "Tiberius does not run, and TD2, Drusilla, miniprot and the protein files read the table.")

    finder = parser.add_argument_group("Gene finder (both)")
    finder.add_argument("--result", help="Existing Tiberius or Vipsania prediction (GFF3 or GTF) to use instead of running the gene "
                             "finder; no model option is needed. With --genefinder vipsania for a Vipsania file.")
    finder.add_argument("--min_split_size", type=int, help="Minimal size in bp of a genome chunk.")
    finder.add_argument("--max_files", type=int, help="Maximal number of genome chunks.")
    finder.add_argument("--max_parallel", type=int, help="Cap of concurrently running gene finder tasks.")
    finder.add_argument("--batch_size", type=int, help="Batch size of the gene finder.")

    tiberius = parser.add_argument_group("Tiberius")
    tiberius.add_argument("--model_cfg",
                          help="Model configuration: a path, or a name in model_cfg/ of the Tiberius "
                               "submodule (e.g. diatoms). Together with --model both gene finders run "
                               "(modes proteins, rnaseq, isoseq, mixed, and the ab initio combination). In a run "
                               "with evidence it is derived from --model when it is not given.")
    tiberius.add_argument("--seq_len", type=int, help="Forwarded to tiberius.py --seq_len.")
    finder.add_argument("--model_dir",
                        help="Directory with downloaded models, instead of the download at the start of the run: the "
                             "extracted weights of the Tiberius model configuration, or 'vipsania download -d DIR'.")

    vipsania = parser.add_argument_group("Vipsania")
    vipsania.add_argument("--model", help="Clade name (e.g. Fungi) or model id. Needed in every mode with "
                                          "evidence (derived from --model_cfg when it is not given); together with "
                                          "--model_cfg both gene finders run.")
    vipsania.add_argument("--finetune", action="store_true",
                          help="Finetune on the genome before annotating (one task, no chunks).")
    vipsania.add_argument("--finetune_epochs", type=int, help="Forwarded to vipsania annotate --finetune_epochs.")
    vipsania.add_argument("--context", type=int, help="Forwarded to vipsania annotate -T.")

    post = parser.add_argument_group("Post-processing and quality control (docs/postprocessing.md)")
    post.add_argument("--busco_lineage",
                      help="BUSCO/compleasm lineage (e.g. eukaryota_odb12) for the completeness of genome and "
                           "proteome; without it, no completeness assessment.")
    post.add_argument("--reference_annotation",
                      help="Reference annotation (GFF3 or GTF, gzipped or not): the final annotation is compared with it (gffcompare).")
    post.add_argument("--ncrna", action="store_true",
                      help="Annotate rRNA, tRNA, Rfam families and lncRNA: paludamentum_with_ncRNA.gff3.")
    post.add_argument("--fantasia", action="store_true",
                      help="GO terms with FANTASIA-Lite (GPU; needs fantasia.hf_cache_dir and fantasia.lookup_dir "
                           "in the params file): paludamentum_go.gff3.")
    post.add_argument("--ena_locus_tag_prefix",
                      help="Locus tag prefix registered with ENA: ena/paludamentum.ena.gff3 for submission as "
                           "decoupled annotation (other ena.* keys in the params file). Without it, "
                           "'paludamentum ena' writes the file after the run.")
    post.add_argument("--ena_taxid", help="NCBI taxonomy ID of the species, written as ##species into the ENA GFF3.")

    parser.add_argument("nextflow_args", nargs=argparse.REMAINDER, help=argparse.SUPPRESS)
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["ena"]:
        # subcommand: the ENA GFF3 from the results of a finished run
        from .ena import main as ena_main
        ena_main(argv[1:])
        return
    args = build_parser().parse_args(argv)
    # params.yaml is written only after the validation passed; an unsupported
    # combination of inputs stops in merge_run_params (check_mode) with a message
    genefinder, params = merge_run_params(args)
    print(f"[INFO] {describe_run(params)}")
    if varus_run(params) and infer_mode(params) in ("rnaseq", "mixed"):
        print(f"[INFO] pyVARUS samples RNA-Seq reads of '{params['varus'].get('species')}' from NCBI SRA in this run "
              "(process RUN_PYVARUS; its node needs internet access)")
    if rnaseq_aligner(params) == "rustar" or min_intron_len(params) is not None:
        shortest = min_intron_len(params)
        print(f"[INFO] Short reads: aligner {rnaseq_aligner(params)}, shortest intron "
              f"{f'{shortest} bp (min_intron_len)' if shortest is not None else 'the default of the aligner'}")
    # the longest intron of the aligners, pyVARUS and bam2hints: max_intron_len, the clade's value or 500000
    longest, source = resolved_max_intron_len(params)
    if infer_mode(params) in ("rnaseq", "isoseq", "mixed"):
        print(f"[INFO] Longest intron: {longest} bp "
              f"({f'{source} in the HC table' if source.startswith('clade ') else source})")
    # rustar with the 500 kb fallback: neither max_intron_len nor a value of the clade in the HC table
    if rnaseq_aligner(params) == "rustar" and source == "default" and aligns_short_reads(params):
        print(f"[WARN] rustar aligns with a longest intron of {longest} bp: no max_intron_len, and the clade of the "
              "gene finder model has none in the HC table. On chromosome-level genomes rustar is about 10 to 24 "
              "times slower at 500 kb than at 20 kb. For a compact genome set --max_intron_len (max_intron_len in "
              "the params file), for example 20000.")
    qc = params.get("qc") if isinstance(params.get("qc"), dict) else {}
    if not qc.get("busco_lineage"):
        print("[INFO] Completeness assessment off (no busco_lineage)")
    run_nextflow_pipeline(args, genefinder=genefinder, params=params)


if __name__ == "__main__":
    main()
