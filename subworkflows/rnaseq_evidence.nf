nextflow.enable.dsl=2

include { HISAT2_BUILD; HISAT2_MAP_SINGLE; HISAT2_MAP_PAIRED; RUSTAR_INDEX; RUSTAR_MAP; SAMTOOLS_SORT; STRAND_FIX_BAM;
          MERGE_BAMS as MERGE_BAMS_RNA;
          BAM2HINTS as BAM2HINTS_RNA } from '../modules/rnaseq.nf'

include { FILTER_ALIGNMENT as FILTER_PE; FILTER_ALIGNMENT as FILTER_SE; FILTER_BY_RATE as FILTER_RUSTAR } from '../modules/util.nf'
include { DOWNLOAD_SRA_PAIRED; DOWNLOAD_SRA_SINGLE } from '../modules/download.nf'
include { STRINGTIE_ASSEMBLE_RNA } from '../modules/assembly.nf'
include { EMPTY_FILE } from '../modules/util.nf'
include { VARUS_INPUT as VARUS_INPUT_RNA; MERGE_INTRON_HINTS as MERGE_INTRON_HINTS_RNA; RUN_PYVARUS } from '../modules/varus.nf'
include { asList; varusInputs; bamCoordinateSorted; truthy; rnaseqAligner; minAlignmentRate } from '../lib_nf/functions.nf'

// Library name of a read file: the file name without the FASTQ suffixes and
// without a trailing read-pair marker (_1, _R1, .1). Two libraries with the same
// file name in different directories still collide; see SAMTOOLS_MERGE.
def libraryId(r1) {
    return r1.name
        .replaceFirst(/\.(fastq|fq|fasta|fa)(\.gz)?$/, '')
        .replaceFirst(/([._-]R?1)$/, '')
}

workflow RNASEQ_EVIDENCE {

    take:
    CH_GENOME
    params_map
    asm_mode     // 'per_sample': one StringTie assembly per BAM; 'merged': one of the merged BAM;
                 // 'bam': no assembly, the BAMs are strand-fixed for an assembly made elsewhere
                 // (stringtie --mix); 'none': no assembly and no strand fix (a given assembly)

    main:
    empty_file = EMPTY_FILE()

    def DO_SE_LOCAL = params_map.rnaseq_single && params_map.rnaseq_single.size() > 0
    def DO_PE_LOCAL = params_map.rnaseq_paired && params_map.rnaseq_paired.size() > 0
    def DO_SE = DO_SE_LOCAL || (params_map.rnaseq_sra_single && params_map.rnaseq_sra_single.size() > 0)
    def DO_PE = DO_PE_LOCAL || (params_map.rnaseq_sra_paired && params_map.rnaseq_sra_paired.size() > 0)

    def DO_BAM = params_map.rnaseq_bam && params_map.rnaseq_bam.size() > 0
    // pyVARUS in this run (varus.run, off by default): it samples RNA-Seq reads
    // of varus.species from SRA and gives one BAM, used like a BAM of rnaseq_bam
    def DO_VARUS_RUN = truthy(params_map.varus?.run)
    def DO_READS = DO_SE || DO_PE || DO_BAM || DO_VARUS_RUN

    // pyVARUS directories bring their StringTie assembly and intron hints
    def varus = varusInputs(params_map.rnaseq_varus, 'rnaseq_varus', 'shortreads')
    if( asm_mode == 'merged' && varus && (varus.size() > 1 || DO_READS) )
        error "rnaseq_varus: the Drusilla flow needs one StringTie assembly of all short reads, and a pyVARUS " +
              "directory holds the assembly of its own reads only. Pass a single pyVARUS directory and no other " +
              "short reads, or rebuild the BAMs with `varus replay` and pass them as rnaseq_bam."

    def hints_out    = empty_file
    def asm_gtf_out  = channel.empty()
    def bam_out      = channel.empty()
    def versions_out = channel.empty()
    // params.rnaseq_aligner: HISAT2 (default) or rustar for the FASTQ files
    // and SRA runs (RUN_PYVARUS reads the parameter itself)
    def useRustar = rnaseqAligner(params_map) == 'rustar'

    if( DO_READS ) {

    // Build channels (local + SRA)
    CH_PAIRED_LOCAL = channel.empty()
    if( DO_PE ) {
        def pe = params_map.rnaseq_paired

        /*
        * Case 1: glob pattern or string → use fromFilePairs (NON-flat)
        *   "/path/*_{1,2}.fastq.gz"
        */
        if( pe instanceof CharSequence ) {

            CH_PAIRED_LOCAL =
                channel.fromFilePairs(pe, size: 2, checkIfExists: true)
                // emits: tuple(id, [r1, r2])
        }

        /*
        * Case 2: list of explicit PAIRS
        *   - [r1, r2]
        *   - [r1, r2]
        */
        else if(
            pe instanceof List &&
            pe.every { p -> p instanceof List && p.size() == 2 }
        ) {

            CH_PAIRED_LOCAL =
                channel.fromList(pe)
                .map { pair ->
                    def r1 = file(pair[0])
                    def r2 = file(pair[1])
                    tuple(libraryId(r1), [r1, r2])
                }
        }
        /*
        * Case 3: flat list of exactly two files → treat as ONE library
        *   - r1
        *   - r2
        */
        else if(
            pe instanceof List &&
            pe.size() == 2 &&
            pe.every { p -> p instanceof CharSequence }
        ) {

            def r1 = file(pe[0])
            def r2 = file(pe[1])
            CH_PAIRED_LOCAL =
                channel.of( tuple(libraryId(r1), [r1, r2]) )
        }
        else if (DO_PE_LOCAL) {
            error """Invalid rnaseq_paired format.
Expected one of:
  (a) a single glob string, e.g.
        rnaseq_paired: "/abs/path/RNA/*_{1,2}.fastq.gz"
  (b) a YAML list of [r1, r2] pairs, e.g.
        rnaseq_paired:
          - ["/abs/path/sample1_1.fastq.gz", "/abs/path/sample1_2.fastq.gz"]
          - ["/abs/path/sample2_1.fastq.gz", "/abs/path/sample2_2.fastq.gz"]
  (c) a flat list of exactly two FASTQ files (one library).
Got: ${pe?.getClass()?.simpleName} -> ${pe}"""
        }

        if( params_map.rnaseq_sra_paired ) {
            CH_RNASEQ_SRA_IDS_PAIRED = channel.fromList(asList(params_map.rnaseq_sra_paired))
            CH_RNASEQ_PAIRED_SRA = DOWNLOAD_SRA_PAIRED(CH_RNASEQ_SRA_IDS_PAIRED)
            CH_PAIRED_SRA = CH_RNASEQ_PAIRED_SRA.map { acc, r1, r2 -> tuple(acc, [r1, r2]) }
            CH_PAIRED = CH_PAIRED_LOCAL.mix(CH_PAIRED_SRA)
        } else CH_PAIRED = CH_PAIRED_LOCAL
    }

    CH_SINGLE = channel.empty()
    if( DO_SE ) {
        CH_SINGLE_LOCAL = DO_SE_LOCAL ? channel.fromPath(params_map.rnaseq_single, checkIfExists:true) : channel.empty()
        if( params_map.rnaseq_sra_single ) {
            CH_RNASEQ_SRA_IDS_SINGLE = channel.fromList(asList(params_map.rnaseq_sra_single))
            CH_RNASEQ_SINGLE_SRA = DOWNLOAD_SRA_SINGLE(CH_RNASEQ_SRA_IDS_SINGLE)
            CH_SINGLE = CH_SINGLE_LOCAL.mix(CH_RNASEQ_SINGLE_SRA.map { _acc, f -> f })
        } else CH_SINGLE = CH_SINGLE_LOCAL
    }

    // BAMs of the aligner (one library each) and the user BAMs (rnaseq_bam)
    lib_bams  = channel.empty()
    user_bams = channel.empty()

    if( (DO_SE || DO_PE) && useRustar ) {
        // rustar: one index, one task per library (single-end: the file name
        // without .fastq/.fq/.gz, as the BAM of HISAT2_MAP_SINGLE); the
        // alignment rate comes from rustar's Log.final.out, with its own
        // default threshold (minAlignmentRate)
        def rustar_index = RUSTAR_INDEX(CH_GENOME)
        versions_out = rustar_index.versions
        def libraries = (DO_PE ? CH_PAIRED : channel.empty()).mix(CH_SINGLE.map { f -> tuple(f.simpleName, f) })
        lib_bams = FILTER_RUSTAR(RUSTAR_MAP(rustar_index.idxdir, libraries).bam_rate, minAlignmentRate(params_map, true))
    } else if( DO_SE || DO_PE ) {
        index = HISAT2_BUILD(CH_GENOME)

        if( DO_SE ) {
            map_se = HISAT2_MAP_SINGLE(index.idxdir, CH_SINGLE)
            FILTER_SE(map_se.bam)
            lib_bams = lib_bams.mix(FILTER_SE.out)
        }

        if( DO_PE ) {
            map_pe = HISAT2_MAP_PAIRED(index.idxdir, CH_PAIRED)
            FILTER_PE(map_pe.bam)
            lib_bams = lib_bams.mix(FILTER_PE.out)
        }
    }

    // Merging, bam2hints and StringTie need coordinate-sorted BAMs; HISAT2 and
    // rustar sort their BAMs, a user BAM is sorted unless its header says SO:coordinate
    if( DO_BAM ) {
        def given = channel.fromList(asList(params_map.rnaseq_bam)).map { f -> file(f) }
            .branch { f ->
                sorted:   bamCoordinateSorted(f)
                unsorted: true
            }
        user_bams = given.sorted.mix(SAMTOOLS_SORT(given.unsorted).bam)
    }
    // The BAM of pyVARUS is coordinate-sorted and pools the sampled SRA runs,
    // which the strand fix tells apart by their read names, as in a user BAM.
    if( DO_VARUS_RUN ) {
        user_bams = user_bams.mix(RUN_PYVARUS(CH_GENOME, params_map.varus.species.toString().trim()).bam)
    }

    // Library strandedness recovered in every BAM before merging and StringTie
    // (params.strand_fix, default on): a HISAT2 or rustar BAM is one library ('none'); a
    // user BAM may pool runs (VARUS), which drusilla strand-fix-bam tells apart
    // by their read names (params.strand_fix_run_regex, null = its default).
    // Also for the BAM that stringtie --mix assembles ('bam'). Not with a
    // given assembly (asm_mode 'none'): bam2hints takes intron
    // strands from the splice sites and the coverage track is unstranded.
    if( asm_mode != 'none' && (params_map.strand_fix == null || truthy(params_map.strand_fix)) ) {
        def to_fix = lib_bams.map { b -> tuple(b, 'none') }
            .mix(user_bams.map { b -> tuple(b, params_map.strand_fix_run_regex ?: '') })
        rnaseq_bams = STRAND_FIX_BAM(to_fix).bam
    } else {
        rnaseq_bams = lib_bams.mix(user_bams)
    }

    // Every library below min_alignment_rate (FILTER_ALIGNMENT): no BAM, and
    // the run would end without the HC genes and without a word.
    rnaseq_bams = rnaseq_bams.ifEmpty {
        error "RNA-Seq: every library was dropped, its alignment rate is below min_alignment_rate (${minAlignmentRate(params_map, (DO_SE || DO_PE) && useRustar)} %); see the 'Removing' lines above."
    }
    rnaseq_merged = MERGE_BAMS_RNA(rnaseq_bams)
    rnaseq_hints  = BAM2HINTS_RNA(rnaseq_merged.bam, CH_GENOME)

    if( asm_mode == 'per_sample' )  asm_gtf_out = STRINGTIE_ASSEMBLE_RNA(rnaseq_bams).gtf
    else if( asm_mode == 'merged' ) asm_gtf_out = STRINGTIE_ASSEMBLE_RNA(rnaseq_merged.bam).gtf

    hints_out    = rnaseq_hints.hints
    bam_out      = rnaseq_merged.bam
    }

    if( varus ) {
        vi = VARUS_INPUT_RNA(channel.fromList(varus), channel.value(file(params_map.genome)))
        if( asm_mode == 'per_sample' )  asm_gtf_out = asm_gtf_out.mix(vi.gtf)
        else if( asm_mode == 'merged' ) asm_gtf_out = vi.gtf
        // One hint source is used as it is; several are summed as bam2hints
        // on all reads would count them.
        def sources = DO_READS ? hints_out.mix(vi.hints) : vi.hints
        hints_out = (varus.size() == 1 && !DO_READS) ? vi.hints \
            : MERGE_INTRON_HINTS_RNA(sources.collect(sort: { f -> f.name })).hints
    }

    emit:
    hints    = hints_out
    asm_gtf  = asm_gtf_out
    bam      = bam_out
    versions = versions_out   // version line of rustar-aligner (RUSTAR_INDEX), else empty
}
