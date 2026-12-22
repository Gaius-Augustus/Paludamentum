nextflow.enable.dsl=2

// Post-processing of the final protein-coding annotation (docs/postprocessing.md):
//   1. sanity filter (internal stop codons, CDS length, structure),
//   2. UTRs from the StringTie assemblies (modes with transcripts),
//   3. the published <stem>.gff3, .gtf, _proteins.fa, _cds.fa,
//   4. completeness (compleasm, BUSCO) with qc.busco_lineage,
//   5. hint support, gene set statistics, OMArk, gffcompare,
//   6. ncRNA genes (ncrna.run): <stem>_with_ncRNA.gff3,
//   7. GO terms (fantasia.run): <stem>_go.gff3,
//   8. software versions and report.html,
//   9. GFF3 for ENA (ena.locus_tag_prefix): ena/<stem>.ena.gff3.
// stem: paludamentum in every mode (paludamentum.gff3 is the final gene set).

include { truthy } from '../lib_nf/functions.nf'
include { EMPTY_FILE as EMPTY_PLACEHOLDER } from '../modules/util.nf'
include { SANITY_FILTER; ADD_UTRS; FINALIZE_ANNOTATION; LONGEST_ISOFORM } from '../modules/finalize.nf'
include { DOWNLOAD_BUSCO_LINEAGE; FILTER_BUSCO_PROTEINS; COMPLEASM_GENOME; COMPLEASM_PROTEINS;
          BUSCO_GENOME; BUSCO_PROTEINS; COMPLETENESS_SUMMARY } from '../modules/completeness.nf'
include { GENE_SUPPORT; GENE_SET_STATISTICS; DOWNLOAD_NCBI_TAXONOMY; OMARK; GFFCOMPARE; SOFTWARE_VERSIONS;
          REPORT } from '../modules/qc.nf'
include { DOWNLOAD_RFAM; BARRNAP; TRNASCAN; CMSCAN; INFERNAL_TO_GFF3; FEELNC; FEELNC_TO_GFF3; MERGE_NCRNA } from '../modules/ncrna.nf'
include { STRINGTIE_MERGE as STRINGTIE_MERGE_ALL } from '../modules/assembly.nf'
include { FANTASIA_GPU_CHECK; FANTASIA_ANNOTATE; FANTASIA_MERGE; FANTASIA_SUMMARY; FANTASIA_DECORATE as FANTASIA_DECORATE_CODING;
          FANTASIA_DECORATE as FANTASIA_DECORATE_NCRNA } from '../modules/fantasia.nf'
include { ENA_GFF3 } from '../modules/ena.nf'

// BUSCO lineage with its OrthoDB version (eukaryota -> eukaryota_odb12), or null
def buscoLineage(value) {
    def lineage = value?.toString()?.trim()
    if( !lineage ) return null
    return lineage.contains('_odb') ? lineage : "${lineage}_odb12"
}

// The parameters of POSTPROCESS, checked by main.nf before the first channel
// exists: an error raised while the workflow is built ends the run with its
// channels empty, and the ifEmpty check of the evidence subworkflows ("every
// library was dropped") then replaces the message.
def checkPostprocessParams(params) {
    if( truthy(params.qc.omark) ) {
        if( !params.qc.omamer_db ) error "qc.omark = true needs the OMAmer database: qc.omamer_db (e.g. LUCA.h5 of https://omabrowser.org/All/)."
        def db = file(params.qc.omamer_db.toString())
        if( !db.exists() ) error "qc.omamer_db: no such file: ${db}"
    }
    if( params.qc.reference_annotation ) {
        def reference = file(params.qc.reference_annotation.toString())
        if( !reference.exists() ) error "qc.reference_annotation: no such file: ${reference}"
    }
    if( truthy(params.ncrna.run) && params.ncrna.rfam_dir ) {
        def rfamDir = file(params.ncrna.rfam_dir.toString())
        if( !['Rfam.cm', 'Rfam.clanin'].every { f -> rfamDir.resolve(f).exists() } )
            error "ncrna.rfam_dir: no Rfam.cm and Rfam.clanin in ${rfamDir}; leave ncrna.rfam_dir unset to download Rfam 15.1."
    }
    if( truthy(params.fantasia.run) ) {
        ['hf_cache_dir', 'lookup_dir'].each { key ->
            if( !params.fantasia[key] ) error "fantasia.run = true needs fantasia.${key} (see docs/postprocessing.md)."
            if( !file(params.fantasia[key].toString()).isDirectory() ) error "fantasia.${key}: not a directory: ${params.fantasia[key]}"
        }
        if( !(params.fantasia.device in ['cuda', 'cpu']) )
            error "fantasia.device: cuda or cpu, not '${params.fantasia.device}'."
        def perTask = params.fantasia.proteins_per_task
        if( perTask != null && !(perTask.toString().isInteger() && (perTask as int) >= 0) )
            error "fantasia.proteins_per_task: a whole number >= 0, not '${perTask}'."
    }
    def ena = params.ena
    if( ena.locus_tag_prefix ) {
        if( !(ena.locus_tag_prefix.toString() ==~ /[A-Z][A-Z0-9]{2,11}/) )
            error "ena.locus_tag_prefix '${ena.locus_tag_prefix}' is invalid. ENA needs the registered prefix: " +
                  "3-12 upper-case letters or digits, starting with a letter."
        if( ena.taxid && !(ena.taxid.toString() ==~ /\d+/) )
            error "ena.taxid must be an NCBI taxonomy ID (a number), not '${ena.taxid}'."
        ['seqid_map', 'assembly_report'].each { key ->
            if( ena[key] && !file(ena[key].toString()).exists() ) error "ena.${key}: no such file: ${ena[key]}"
        }
        // null: the default of bin/gff3_to_ena.py
        [locus_tag_start: 0, locus_tag_step: 1, locus_tag_digits: 0].each { key, min ->
            def value = ena[key]
            if( value != null && !(value.toString().isInteger() && (value as int) >= min) )
                error "ena.${key}: a whole number >= ${min}, not '${value}'."
        }
        if( !ena.seqid_map && !ena.assembly_report && params.genome )
            checkEnaSequenceNames(file(params.genome.toString()))
    }
    else if( ena.taxid || ena.seqid_map || ena.assembly_report ) {
        log.warn "ena.taxid, ena.seqid_map or ena.assembly_report is set, but no ena.locus_tag_prefix: no ENA GFF3 is written."
    }
}

// Without ena.seqid_map and ena.assembly_report the ENA GFF3 names the
// sequences as the genome does. ENA takes the annotation only on sequences of
// an assembly in INSDC, under their accessions, so a name that ENA cannot
// read, or a RefSeq accession, stops the run here and not after the
// annotation. All sequences are checked, because the genes are not known
// yet; bin/gff3_to_ena.py checks the sequences with genes again.
def checkEnaSequenceNames(genome) {
    if( !genome.exists() ) return   // INPUTS reports it
    def unreadable = []
    def refseq = []
    def stream = genome.newInputStream()
    if( genome.name.toLowerCase().endsWith('.gz') ) stream = new java.util.zip.GZIPInputStream(stream)
    stream.withReader { reader ->
        reader.eachLine { line ->
            if( line.startsWith('>') ) {
                def words = line.substring(1).trim().tokenize()
                def name = words ? words[0] : ''
                if( !(name ==~ /[^.\s]+(\.\d+)?/) ) unreadable << name
                else if( name ==~ /(AC|NC|NG|NT|NW|NZ)_.*/ ) refseq << name
            }
        }
    }
    def later = "Or leave ena.locus_tag_prefix out and write the ENA GFF3 after the run with 'paludamentum ena' " +
                "(docs/postprocessing.md, GFF3 for ENA submission)."
    if( unreadable )
        error "ena.locus_tag_prefix: ${unreadable.size()} sequence name(s) of the genome cannot be read by ENA " +
              "(only letters, digits and symbols without '.', optionally followed by .<version>), e.g. " +
              "'${unreadable.take(3).join("', '")}'. ENA takes an annotation only on the sequences of an assembly " +
              "in INSDC, under their accessions: give ena.assembly_report (NCBI GCA_*_assembly_report.txt) or " +
              "ena.seqid_map (genome name, INSDC accession). Sequences cut or changed after the submission " +
              "cannot be annotated for ENA. " + later
    if( refseq )
        error "ena.locus_tag_prefix: ${refseq.size()} sequence name(s) of the genome are RefSeq accessions, " +
              "which ENA does not know, e.g. '${refseq.take(3).join("', '")}': give ena.assembly_report " +
              "(NCBI GCA_*_assembly_report.txt of the GenBank assembly; it maps them to the GenBank accessions) " +
              "or ena.seqid_map (genome name, INSDC accession). " + later
}

// A cache directory of downloaded databases: the given path, else
// ~/.cache/paludamentum/<name>. Created, so that tasks can stage it.
def cacheDir(value, String name) {
    def dir = file(value ? value.toString() : "${System.getenv('HOME')}/.cache/paludamentum/${name}")
    dir.mkdirs()
    return dir
}

// The files of the (chunk number, file) tuples of ch as one list, in chunk
// order (the FANTASIA_ANNOTATE results for FANTASIA_MERGE).
def inChunkOrder(ch) {
    return ch.toSortedList { a, b -> a[0] <=> b[0] }.map { l -> l.collect { c -> c[1] } }
}

// The directory of the BUSCO lineage for compleasm and BUSCO (the cache
// directory, params.qc.busco_download_path), with the lineage downloaded once
// on the submitting host if it is not there yet. main.nf runs this once and
// passes the directory to HC_COMBINED (combine.t_locus_auto) and POSTPROCESS,
// so that two downloads never write to the cache at the same time.
workflow BUSCO_CACHE {

    take:
    lineage     // value: the lineage with its OrthoDB version (buscoLineage)

    main:
    def cache = cacheDir(params.qc.busco_download_path, 'busco')
    def lineages = cache.resolve('lineages')
    def odb = lineage.tokenize('_')[1]
    // what compleasm and BUSCO read; compleasm checks the .done markers
    def ready = ["${lineage}/dataset.cfg", "${lineage}.done", "eukaryota_${odb}.done",
                 'placement_files.done', 'file_versions.tsv.done'].every { f -> lineages.resolve(f).exists() }
    def busco_dir = ready ? channel.value(cache) :
        DOWNLOAD_BUSCO_LINEAGE(lineage, cache).done.map { _d -> cache }

    emit:
    dir = busco_dir
}

workflow POSTPROCESS {

    take:
    gff         // channel: final protein-coding GFF3 (0 or 1 item)
    genome      // channel: genome FASTA (value)
    genome_chunks // channel: the genome chunks of the gene finder split (one list; cmscan)
    prefix      // value: name of the gene finder, 'tiberius' or 'vipsania'; 'combined' in the evidence modes
    genefinder_versions // channel: versions.tsv of the gene finder (empty with a reused result)
    mode        // value: pipeline mode
    asm_short   // channel: StringTie assemblies of short reads (may be empty)
    asm_long    // channel: StringTie assemblies of Iso-Seq reads (may be empty)
    hints       // channel: hintsfile.gff (empty in mode abinitio)
    run_info    // value: map for the report (version, mode, evidence, genefinder, model, hc)
    busco_dir   // channel: the BUSCO lineage directory of BUSCO_CACHE (empty without qc.busco_lineage)

    main:
    // the final files have the same names in every mode: paludamentum.gff3, paludamentum.gtf, ...
    def stem = 'paludamentum'
    def transcripts = mode in ['rnaseq', 'isoseq', 'mixed']
    def empty = EMPTY_PLACEHOLDER()
    def versions = genefinder_versions
    def qc_files = channel.empty()

    // ---- the final annotation
    def filtered = SANITY_FILTER(stem, gff, genome)
    qc_files = qc_files.mix(filtered.report)
    def pre_final = filtered.gff
    if( truthy(params.postprocess.utr) && transcripts ) {
        def utr = ADD_UTRS(stem, pre_final, asm_short.collect().ifEmpty([]), asm_long.collect().ifEmpty([]))
        pre_final = utr.gff
        qc_files = qc_files.mix(utr.report)
    }
    def fin = FINALIZE_ANNOTATION(stem, pre_final, genome)
    versions = versions.mix(fin.versions)
    // value channels, like the outputs of every process below: their inputs
    // are value channels (these, the genome, the cache directories), and a
    // .first() on a value channel only makes Nextflow warn
    def final_gff3 = fin.gff3
    def final_gtf  = fin.gtf
    def proteins   = fin.proteins

    // ---- completeness
    def lineage = buscoLineage(params.qc.busco_lineage)
    def doCompleasm = lineage && truthy(params.qc.compleasm)
    def doBusco     = lineage && truthy(params.qc.busco)
    if( !lineage ) log.info "Completeness assessment off (no qc.busco_lineage)"
    if( doCompleasm || doBusco ) {
        def longest = LONGEST_ISOFORM(stem, final_gff3, genome)
        def busco_proteins = FILTER_BUSCO_PROTEINS(longest.proteins).proteins
        def summaries = [busco_genome: empty, busco_proteins: empty, compleasm_genome: empty, compleasm_proteins: empty]
        if( doCompleasm ) {
            def cg = COMPLEASM_GENOME(genome, lineage, busco_dir)
            summaries.compleasm_genome   = cg.summary
            summaries.compleasm_proteins = COMPLEASM_PROTEINS(busco_proteins, lineage, busco_dir).summary
            versions = versions.mix(cg.versions)
        }
        if( doBusco ) {
            def bg = BUSCO_GENOME(genome, lineage, busco_dir)
            summaries.busco_genome   = bg.summary
            summaries.busco_proteins = BUSCO_PROTEINS(busco_proteins, lineage, busco_dir).summary
            versions = versions.mix(bg.versions)
        }
        def completeness = COMPLETENESS_SUMMARY(summaries.busco_genome, summaries.busco_proteins,
                                                summaries.compleasm_genome, summaries.compleasm_proteins)
        qc_files = qc_files.mix(completeness.tsv)
    }

    // ---- hint support and statistics
    def support = channel.value([])
    if( truthy(params.qc.gene_support) && mode != 'abinitio' ) {
        support = GENE_SUPPORT(final_gff3, hints).tsv
        qc_files = qc_files.mix(support)
    }
    if( truthy(params.qc.statistics) ) {
        def stats = GENE_SET_STATISTICS(final_gff3, support)
        qc_files = qc_files.mix(stats.text, stats.plots.flatten())
    }

    // ---- OMArk and gffcompare
    if( truthy(params.qc.omark) ) {
        def db = file(params.qc.omamer_db.toString())
        // the NCBI taxonomy as ete3's taxa.sqlite in the cache directory, built
        // once on the submitting host from taxdump.tar.gz (downloaded unless present)
        def taxaDir = cacheDir(params.qc.ete_taxa_path, 'ncbi_taxonomy')
        def taxa = taxaDir.resolve('taxa.sqlite').exists() ? channel.value(taxaDir) :
            DOWNLOAD_NCBI_TAXONOMY(taxaDir).done.map { _d -> taxaDir }
        def omark = OMARK(proteins, final_gff3, db, taxa)
        qc_files = qc_files.mix(omark.summary)
        versions = versions.mix(omark.versions)
    }
    if( params.qc.reference_annotation ) {
        def reference = file(params.qc.reference_annotation.toString())
        def cmp = GFFCOMPARE(final_gtf, reference)
        qc_files = qc_files.mix(cmp.stats)
        versions = versions.mix(cmp.versions)
    }

    // ---- ncRNA
    def ncrna_files = channel.empty()
    def ncrna_gff3 = null
    if( truthy(params.ncrna.run) ) {
        def rfamDir = cacheDir(params.ncrna.rfam_dir, 'rfam')
        def rfamReady = ['Rfam.cm', 'Rfam.clanin'].every { f -> rfamDir.resolve(f).exists() }
        def rfam = rfamReady ? channel.value(rfamDir) : DOWNLOAD_RFAM(rfamDir).done.map { _d -> rfamDir }
        def rrna = BARRNAP(stem, genome)
        def trna = TRNASCAN(stem, genome)
        // the chunks of the gene finder split (GENEFINDER splits for ncrna.run
        // also where the gene finder reads none), not a second genome copy
        def infernal = INFERNAL_TO_GFF3(stem, CMSCAN(genome_chunks.flatten(), rfam).tblout.collect())
        def lnc = channel.value([])
        if( transcripts && truthy(params.ncrna.lncrna) ) {
            def assemblies = asm_short.mix(asm_long).collect()
            def feelnc = FEELNC(stem, STRINGTIE_MERGE_ALL(assemblies).gtf, final_gtf, genome)
            lnc = FEELNC_TO_GFF3(stem, feelnc.gtf).gff
            ncrna_files = ncrna_files.mix(lnc)
        }
        ncrna_gff3 = MERGE_NCRNA(stem, final_gff3, rrna.gff, trna.gff, infernal.gff, lnc).gff3
        ncrna_files = ncrna_files.mix(rrna.gff, trna.gff, infernal.gff)
        versions = versions.mix(rrna.versions, trna.versions)
    }

    // ---- GO terms
    def fantasia_files = channel.empty()
    def go_files = channel.empty()
    if( truthy(params.fantasia.run) ) {
        // probes the GPU at the start of the run; without it a missing GPU
        // killed the run only hours in, in FANTASIA_ANNOTATE, and report.html
        // was never written. fantasia.device = cpu needs no GPU.
        if( params.fantasia.device == 'cuda' ) FANTASIA_GPU_CHECK()
        // one task per chunk of proteins_per_task proteins (0: one task);
        // default 2000 on the CPU (about 2 h on 48 CPUs, so a vertebrate
        // proteome no longer runs a day in one job), one task on the GPU
        def perTask = params.fantasia.proteins_per_task
        if( perTask == null ) perTask = params.fantasia.device == 'cpu' ? 2000 : 0
        def chunks = (perTask as int) > 0
            ? proteins.splitFasta(by: perTask as int, file: true).toList()
                      .flatMap { files -> (0..<files.size()).collect { i -> [i + 1, files[i]] } }
            : proteins.map { f -> [1, f] }
        def annotated = FANTASIA_ANNOTATE(chunks, file(params.fantasia.hf_cache_dir.toString()),
                                          file(params.fantasia.lookup_dir.toString()))
        def results = FANTASIA_MERGE(inChunkOrder(annotated.results), inChunkOrder(annotated.failed),
                                     inChunkOrder(annotated.provenance),
                                     inChunkOrder(annotated.provenance.map { c -> [c[0], c[2]] })).results
        def summary = FANTASIA_SUMMARY(results)
        fantasia_files = fantasia_files.mix(summary.summary, summary.plot)
        go_files = go_files.mix(FANTASIA_DECORATE_CODING(stem, final_gff3, results).gff3)
        if( ncrna_gff3 != null )
            go_files = go_files.mix(FANTASIA_DECORATE_NCRNA("${stem}_with_ncRNA", ncrna_gff3, results).gff3)
    }

    // ---- software versions and report
    def pipeline_lines = ["Paludamentum\t${run_info.version}\t-"]
    // a reused result (<tool>.result) was not predicted in this run; the prefix
    // of the combined flow names no tool, the flow takes three such results
    def reusable = prefix == 'combined' ? ['tiberius', 'vipsania', 'drusilla'] : [prefix]
    reusable.each { tool ->
        def reused = params[tool]?.result
        if( reused )
            pipeline_lines << "${tool.capitalize()}\tnot run, ${tool}.result: ${file(reused.toString()).name}\t-"
    }
    def sv = SOFTWARE_VERSIONS(pipeline_lines, versions.collect().ifEmpty([]))
    qc_files = qc_files.mix(sv.tsv)

    // ---- GFF3 for ENA decoupled annotation, from the annotation with ncRNA
    // genes when there is one
    if( params.ena.locus_tag_prefix ) {
        def ena = params.ena
        ENA_GFF3(stem, ncrna_gff3 != null ? ncrna_gff3 : final_gff3, genome, support, sv.tsv,
                 ena.seqid_map ? file(ena.seqid_map.toString()) : [],
                 ena.assembly_report ? file(ena.assembly_report.toString()) : [])
    }
    if( truthy(params.qc.report) ) {
        def top = fin.gff3.mix(fin.gtf, fin.proteins, fin.cds, go_files)
        if( ncrna_gff3 != null ) top = top.mix(ncrna_gff3)
        def info = run_info + [stem: stem, busco_lineage: lineage]
        def params_yaml = file("${params.outdir}/params.yaml")   // written by the launcher before the run
        def methods = file("${params.outdir}/methods.md")       // written by main.nf
        REPORT(top.collect(), qc_files.collect(), ncrna_files.collect().ifEmpty([]),
               fantasia_files.collect().ifEmpty([]), file("${params.outdir}/citations.md"),
               hints.collect().ifEmpty([]), params_yaml.exists() ? params_yaml : [],
               methods.exists() ? methods : [], file("${projectDir}/docs/img/logo_report.png"), info)
    }

    emit:
    gff3 = fin.gff3
}
