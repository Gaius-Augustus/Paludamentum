nextflow.enable.dsl=2

// Unified HC-gene step for evidence modes (rnaseq / isoseq / mixed), for the
// protein-only mode (proteins) and for the ab initio combination (mode
// abinitio with both gene finders).
//
// Replaces the three HC flows of the previous pipeline (TransDecoder,
// Drusilla with proteins, Drusilla without proteins). Runs the same chain
// for every clade:
//
//  1. Run both gene finders on the genome: Tiberius (passed in from main.nf,
//     already executed to feed PROTEIN_EVIDENCE), and Vipsania --finetune.
//  2. On the one StringTie assembly (STRINGTIE_MERGE passes it through and
//     writes the GFF3 for TD2), run both ORF callers:
//     - Drusilla (filter + annotate + collapse isoforms),
//     - TD2 with the partial-ORF rescue: SHORTEN_INCOMPLETE_ORFS + two
//       auxiliary 12-column DIAMOND runs + CDS_CLASSIFY_AND_REVISE, then
//       TD_REVISED_TO_GENOME maps the revised peptides to the genome.
//  3. Extract proteins for all four gene sets (gffread via PROTEIN_FROM_GFF)
//     and run DIAMOND_BLASTP_FULL (14-column) on each against the protein DB.
//  4. BAM2COV turns the merged RNA-Seq / Iso-Seq BAM into a bedGraph.
//  5. combine_genesets.py integrates the four gene sets with intron hints,
//     coverage, DIAMOND, miniprot and miniprothint into combined.gff3.
//     Full-length transcripts (the StringTie -L assembly of long reads, or
//     the files of params.chains) go in as --chains when there are any.
//     Selection is learned (params.combine.classifier, the shipped
//     conf/combiner_classifier_v1.json): a clade-agnostic model trained on
//     15 species outside the benchmark; clades without a classifier_clade or
//     standard_thresholds in the HC table get its conservative locus
//     threshold (--unknown-clade).
//     params.combine.classifier = false switches back to the tier rules.
//     For Insecta / Lepidoptera clades, --drop-lone-single-exon tiberius
//     is added in both modes.
//     BUSCO markers (combine.busco_markers, with qc.busco_lineage; default
//     on): compleasm on the proteins of the four gene sets; every BUSCO that
//     a candidate has complete stays complete in the selection (the complete
//     candidate becomes the primary transcript, also of a locus below the
//     locus threshold). With combine.busco_genome_models the valid gene
//     models of the BUSCOs complete in the genome (compleasm genome mode,
//     the miniprot alignment without frameshift or internal stop) are added
//     where no candidate has the BUSCO complete. In the beetle run of Dec
//     2026 the selection lost 159 BUSCOs that a candidate had complete
//     (91.2% complete against 96.3% in the four gene sets together).
//
// Without transcript evidence (transcripts = false, mode proteins) steps 2
// and 4 are skipped: the candidates are the Tiberius and Vipsania gene sets
// alone, with their two DIAMOND tables and the miniprot / miniprothint
// evidence, and the empty placeholder stands for the ORF-caller gene sets,
// their DIAMOND tables, the intron hints, the coverage track and the chains.
// Selection then uses the protein-only classifier
// (params.combine.classifier_proteins, the shipped
// conf/combiner_classifier_protonly_v1.json, trained on the same 15 species
// on candidate pools without transcript evidence); false: the tier rules.
//
// Without a Tiberius model (tiberius = false: no tiberius.model_cfg and no
// tiberius.result, a species outside the Tiberius clades) Vipsania is the only
// ab initio gene set. main.nf then runs Vipsania first (its proteins select
// the species of a large protein database) and passes it in (vip_given), the
// empty placeholder stands for the Tiberius gene set and its DIAMOND table,
// and the selection uses the classifier trained on candidate pools without
// Tiberius (params.combine.classifier_vipsania, the shipped
// conf/combiner_classifier_vipsania_v1.json; thresholds 0.225 / 0.30).
// Measured on 31 benchmark species: 57.4 transcript / 71.2 gene F1 against
// 44.2 / 54.8 for Vipsania alone and 60.1 / 74.6 with Tiberius.
//
// Without any evidence (proteins = false, and so transcripts = false: mode
// abinitio with both gene finders) step 3 is skipped as well: the two gene
// sets go to combine_genesets.py with the placeholder for every evidence
// input, and the selection uses the classifier trained on evidence-free pools
// (params.combine.classifier_abinitio, the shipped
// conf/combiner_classifier_abinitio_v1.json: tool agreement, structure and
// locus context; thresholds 0.30 / 0.25). Measured on 31 benchmark species:
// 49.4 transcript / 63.9 gene F1 against 47.9 / 59.2 for Tiberius alone.
//
// Locus threshold from the threshold ladder (combine.t_locus_auto, with the
// classifier; combine.t_locus overrides it): combine_genesets.py runs once with
// --t-locus-ladder and writes the gene sets of the run's locus threshold and of
// the lower thresholds of combine.t_locus_ladder; LOCUS_THRESHOLD_INTRONS takes
// the one whose introns have the highest F1 against the intron hints of the run
// (RNA-Seq / Iso-Seq and protein hints), and combine_genesets.py runs again with
// that threshold. A locus whose best candidate stays below the threshold is
// dropped with all its candidates, also where the ab initio gene finder had the
// right model; on genomes unlike the training species of the classifier
// (protists) this removes many correct genes. The ab initio combination has no
// intron hints: there LOCUS_THRESHOLD_BUSCO takes the highest threshold whose
// gene set is at most combine.t_locus_busco_tolerance points less complete in
// BUSCO markers (compleasm, protein mode, qc.busco_lineage) than the most
// complete ab initio gene set.

include { GENEFINDER as GENEFINDER_VIPSANIA } from './genefinder.nf'
include { STRINGTIE_MERGE } from '../modules/assembly.nf'
include { TD_ALL; SHORTEN_INCOMPLETE_ORFS; CDS_CLASSIFY_AND_REVISE;
          TD_REVISED_TO_GENOME } from '../modules/transdecoder.nf'
include { FILTER_STRINGTIE; DOWNLOAD_DRUSILLA_MODEL; DRUSILLA_ANNOTATE;
          COLLAPSE_ORFS } from '../modules/drusilla.nf'
include { PROTEIN_FROM_GFF as PROT_TIB; PROTEIN_FROM_GFF as PROT_VIP;
          PROTEIN_FROM_GFF as PROT_TD2; PROTEIN_FROM_GFF as PROT_DRU } from '../modules/genefinder.nf'
include { DIAMOND_MAKEDB;
          DIAMOND_BLASTP as DIAMOND_NORM; DIAMOND_BLASTP as DIAMOND_SHORT;
          DIAMOND_BLASTP_FULL as DIAMOND_TIB; DIAMOND_BLASTP_FULL as DIAMOND_VIP;
          DIAMOND_BLASTP_FULL as DIAMOND_TD2; DIAMOND_BLASTP_FULL as DIAMOND_DRU } from '../modules/diamond.nf'
include { BAM2COV } from '../modules/rnacov.nf'
include { COMBINE_GENESETS; COMBINE_GENESETS as COMBINE_GENESETS_LADDER; LOCUS_THRESHOLD_INTRONS;
          LOCUS_THRESHOLD_BUSCO; BUSCO_CANDIDATES; BUSCO_GENOME_MODELS } from '../modules/combine.nf'
include { EMPTY_FILE as NO_CLASSIFIER; EMPTY_FILE as NO_EVIDENCE; EMPTY_FILE as NO_BUSCO } from '../modules/util.nf'
include { hcClade; classifierUnknownClade; fragmentedOpts; rescueOpts; splitOpts; tLocusAuto; tiberiusModelValue; drusillaSetting; truthy;
          buscoMarkers; buscoGenomeModels } from '../lib_nf/functions.nf'

workflow HC_COMBINED {

    take:
    CH_GENOME
    asm_gtf                // channel: one or more StringTie assembly GTFs (empty without transcripts)
    merged_bam             // channel: one coordinate-sorted BAM of all RNA / Iso-Seq reads (have_bam), else the coverage
                           //   track to use as it is: the bedGraph of a given assembly (ASSEMBLY_HINTS) or an empty placeholder
    have_bam               // value: false without a BAM (a given assembly without reads, pyVARUS directories, mode proteins)
    intron_hints           // channel: the intron hints of BAM2HINTS (two files in mixed mode), or an empty placeholder
    chains                 // channel: full-length transcripts for --chains (with the empty placeholder), or the placeholder alone
    proteindb             // path: preprocessed protein DB (one FASTA), or a placeholder without protein evidence
    miniprot_scored        // path: scored miniprot alignments (miniprot_parsed.gff), or the placeholder
    prot_train_gff         // path: miniprot_trainingGenes.gff, or the placeholder
    prot_hc_hints          // path: miniprothint hc.gff, or the placeholder
    tib_gff                // channel: Tiberius ab initio GFF (produced in main.nf for PROTEIN_EVIDENCE), or the empty placeholder
    tib_proteins           // channel: Tiberius protein FASTA (same, reused as the gffread output), or the empty placeholder
    params_map
    transcripts            // value: true in the evidence modes (StringTie assembly, ORF callers), false in mode proteins
    tiberius               // value: false without a Tiberius model: tib_gff and tib_proteins are the placeholder
    vip_given              // value: true when main.nf ran Vipsania already (no Tiberius model) and passes it in
    vip_gff                // channel: Vipsania ab initio GFF when vip_given, else empty
    vip_proteins           // channel: Vipsania protein FASTA when vip_given, else empty
    proteins               // value: false without protein evidence (ab initio combination): no DIAMOND, placeholders for miniprot
    busco_lineage          // value: the BUSCO lineage of qc.busco_lineage with its OrthoDB version, or null
    busco_dir              // channel: the lineage directory of BUSCO_CACHE (empty without a lineage)
    prot_hints             // path: the protein intron hints of ALN2HINTS (miniprot), or the empty placeholder
    mixed                  // value: true in mixed mode (short and Iso-Seq reads): the threshold ladder needs combine.t_locus_auto_mixed

    main:
    // ---- gene finders: Vipsania runs here unless main.nf ran it first
    def vip_gff_ch
    def pep_vip
    def vip_chunks
    def vip_versions
    if( vip_given ) {
        vip_gff_ch   = vip_gff
        pep_vip      = vip_proteins
        vip_chunks   = channel.empty()
        vip_versions = channel.empty()
    } else {
        def vip = GENEFINDER_VIPSANIA(CH_GENOME, params_map, 'vipsania', false)
        vip_gff_ch   = vip.gff
        pep_vip      = proteins ? PROT_VIP('vipsania', vip.gff, CH_GENOME) : null
        vip_chunks   = vip.chunks
        vip_versions = vip.versions
    }

    // ---- the empty placeholder for the evidence inputs a run does not have
    def none = (!transcripts || !proteins) ? NO_EVIDENCE() : null

    // ---- the protein database for the DIAMOND runs of every gene set
    def db = proteins ? DIAMOND_MAKEDB(proteindb) : null

    // ---- the ORF callers on the one StringTie assembly (evidence modes), or the
    // empty placeholder for their gene sets and DIAMOND tables (mode proteins)
    def d = params_map.drusilla ?: [:]
    def dru_gtf
    def td2_gff3
    def dia_dru
    def dia_td2
    if( transcripts ) {
        // ---- the one StringTie assembly as GTF and GFF3 (merged only if there are several)
        def merged_asm = STRINGTIE_MERGE(asm_gtf.collect())

        // ---- Drusilla ORFs on the StringTie assembly: all transcripts, as TD2 gets them. With
        // drusilla.filter_transcripts the transcripts are first filtered by length, coverage and
        // TPM (FILTER_STRINGTIE, the default until Nov 2026; on the 37 benchmark species the gene
        // sets without the filter were as accurate: gene F1 +0.06, BUSCO unchanged).
        def dru
        if( d.result ) {
            if( !file(d.result).exists() )
                error "params.drusilla.result is set, but the file does not exist: ${d.result}"
            dru = [gtf: channel.fromPath(d.result, checkIfExists: true).toList()]
        } else {
            def filterTx = truthy(d.filter_transcripts)
            if( filterTx && truthy(d.unstranded_both_strands) && truthy(d.drop_unstranded) )
                log.warn "drusilla.unstranded_both_strands has no effect while drusilla.drop_unstranded is true: " +
                         "FILTER_STRINGTIE drops every transcript with strand '.' before Drusilla runs."
            if( !filterTx && truthy(d.drop_unstranded) )
                log.warn "drusilla.drop_unstranded has no effect without drusilla.filter_transcripts: " +
                         "it is an option of the transcript filter."
            def dru_in = filterTx ? FILTER_STRINGTIE(merged_asm.gtf).gtf : merged_asm.gtf
            def drusillaModel = channel.value([])
            def useModel = false
            if( !d.weights && !d.cache_dir ) {
                def manifest = "${projectDir}/drusilla/model_cfg/${drusillaSetting(params_map, 'model')}.yaml"
                def url = tiberiusModelValue(manifest, 'weights_url')
                if( url ) {
                    drusillaModel = DOWNLOAD_DRUSILLA_MODEL(url, tiberiusModelValue(manifest, 'weights_sha256') ?: '').model
                    useModel = true
                }
            }
            def dru_raw = DRUSILLA_ANNOTATE(dru_in, CH_GENOME, useModel, drusillaModel)
            dru        = COLLAPSE_ORFS(dru_raw.gtf)
        }

        // ---- TD2 with the partial-ORF rescue
        def td        = TD_ALL(merged_asm.gtf, CH_GENOME)
        def pep_short = SHORTEN_INCOMPLETE_ORFS(td.pep)
        def dia_norm  = DIAMOND_NORM(td.pep, db.db)
        def dia_short = DIAMOND_SHORT(pep_short.pep_short, db.db)
        def rev       = CDS_CLASSIFY_AND_REVISE(dia_norm.tsv, dia_short.tsv, td.pep, pep_short.pep_short)
        def td2_gff   = TD_REVISED_TO_GENOME(rev.revised_pep, td.cdna, merged_asm.gtf, merged_asm.gff3)

        // ---- proteins of the ORF-caller gene sets and their DIAMOND runs (14-column)
        def pep_td2 = PROT_TD2('td2',      td2_gff.gff3, CH_GENOME)
        def pep_dru = PROT_DRU('drusilla', dru.gtf,     CH_GENOME)
        dru_gtf  = dru.gtf
        td2_gff3 = td2_gff.gff3
        dia_td2  = DIAMOND_TD2(pep_td2, db.db).tsv
        dia_dru  = DIAMOND_DRU(pep_dru, db.db).tsv
    } else {
        if( d.result )
            log.warn "drusilla.result is not used without transcript evidence: no ORF caller runs."
        dru_gtf  = none
        td2_gff3 = none
        dia_td2  = none
        dia_dru  = none
    }

    // ---- the DIAMOND runs of the gene finders (14-column); without Tiberius its
    // placeholder stands for the table as well, without protein evidence both do
    def dia_tib
    def dia_vip
    if( proteins ) {
        dia_tib = tiberius ? DIAMOND_TIB(tib_proteins, db.db).tsv : tib_proteins
        dia_vip = DIAMOND_VIP(pep_vip, db.db).tsv
    } else {
        dia_tib = none
        dia_vip = none
    }

    // ---- RNA-Seq coverage; without a BAM the given track goes on as it is:
    // the bedGraph of a given assembly, or the placeholder (COMBINE_GENESETS
    // then runs combine_genesets.py without --coverage)
    def cov_bg = have_bam ? BAM2COV(merged_bam).bg : merged_bam

    // ---- integrate
    def clade  = hcClade(params_map)
    def insect = clade.name?.toLowerCase() in ['insecta', 'lepidoptera']
    def min_locus = (params_map.combine?.min_locus != null) ? params_map.combine.min_locus : 4
    // learned selection: the model of params.combine.classifier (evidence modes
    // with Tiberius), classifier_vipsania (evidence modes without a Tiberius
    // model), classifier_proteins (mode proteins) or classifier_abinitio (the
    // ab initio combination); false / null: tier rules, the empty placeholder
    // goes in. The clade is known to the model when its HC-table entry names a
    // classifier_clade; an entry with standard_thresholds gets the thresholds
    // of the training clades as well; otherwise the model's threshold for
    // other clades applies (--unknown-clade).
    def clfParam = !transcripts ? (proteins ? params_map.combine?.classifier_proteins : params_map.combine?.classifier_abinitio) :
                   tiberius ? params_map.combine?.classifier : params_map.combine?.classifier_vipsania
    def classifier = clfParam ? channel.value(file(clfParam.toString(), checkIfExists: true)) : NO_CLASSIFIER()
    def unknown_clade = classifierUnknownClade(clade)
    if( clfParam && unknown_clade )
        log.info "combine_genesets: clade ${clade.name ?: 'unknown'} has no classifier_clade in the HC table; " +
                 "the classifier uses its locus threshold for clades outside its training clades (--unknown-clade)."
    else if( clfParam && !(clade.entry?.classifier_clade) )
        log.info "combine_genesets: clade ${clade.name} is not a training clade of the classifier; the HC table " +
                 "sets the thresholds of its training clades (standard_thresholds)."
    // the thresholds of params.combine.t_locus / t_iso override the model's;
    // with -resume a change here reruns only the combine step and what follows
    def clf_opts = [unknown_clade ? '--unknown-clade' : '',
                    params_map.combine?.t_locus != null ? "--t-locus ${params_map.combine.t_locus}" : '',
                    params_map.combine?.t_iso   != null ? "--t-iso ${params_map.combine.t_iso}"     : '']
                   .findAll().join(' ')
    // fragmented assemblies (genome L50 above combine.fragmented_l50 sequences) get the locus threshold
    // combine.t_locus_fragmented: only with the classifier of the evidence modes with Tiberius, the one
    // this was measured with; combine.t_locus still overrides it
    def frag_opts = fragmentedOpts(params_map, clfParam && transcripts && tiberius)
    // protein rescue (combine.rescue_protein_cov / rescue_protein_introns): a locus below the locus
    // threshold is kept if a multi-exon candidate has a full-length protein hit and protein hints for
    // its introns, and DIAMOND rescue (combine.rescue_diamond_cov / _taxa / _p): also kept if a candidate
    // has a best DIAMOND hit covering both sequences, hits in several taxa and a minimum P, and RNA-Seq
    // rescue (combine.rescue_rna_introns / _cov / _p): also kept if a candidate has several introns, all
    // supported by RNA-Seq, a covered CDS and a minimum P; with the classifier in the modes with
    // transcripts, with or without Tiberius (measured with Tiberius only)
    def rescue_opts = rescueOpts(params_map, clfParam && transcripts)
    // locus split (combine.split_loci): candidates that share no CDS base with a selected gene become
    // genes of their own instead of its isoforms; in every mode, with the classifier or the tier rules
    def split_opts = splitOpts(params_map, true)
    def sel_opts = [frag_opts, rescue_opts, split_opts].findAll().join(' ')

    // BUSCO markers (combine.busco_markers, needs qc.busco_lineage): compleasm on the proteins of the four gene
    // sets (BUSCO_CANDIDATES); every BUSCO that a candidate has complete stays complete in the selection. With
    // combine.busco_genome_models also compleasm on the genome (BUSCO_GENOME_MODELS, whose summary POSTPROCESS
    // reuses): the valid gene models of the BUSCOs complete in the genome but in no candidate are added.
    def markers = busco_lineage && buscoMarkers(params_map)
    def genome_models = markers && buscoGenomeModels(params_map)
    def no_busco = (!markers || !genome_models) ? NO_BUSCO() : null
    def busco_cands = markers ?
        BUSCO_CANDIDATES(tib_gff, vip_gff_ch, dru_gtf, td2_gff3, CH_GENOME, busco_lineage, busco_dir).tsv : no_busco
    def bgm = genome_models ? BUSCO_GENOME_MODELS(CH_GENOME, busco_lineage, busco_dir) : null
    def busco_models = genome_models ? bgm.gff3 : no_busco
    if( !busco_lineage && truthy(params_map.combine?.busco_markers) )
        log.info "combine.busco_markers is off without a BUSCO lineage (qc.busco_lineage)."

    // locus threshold from the threshold ladder (combine.t_locus_auto): needs the classifier; chosen by the
    // intron hints where the run has RNA-Seq / Iso-Seq or protein evidence, else (ab initio combination) by
    // BUSCO, which needs a BUSCO lineage; an explicit combine.t_locus wins; off in mixed mode unless
    // combine.t_locus_auto_mixed is set (tLocusAuto)
    def c = params_map.combine ?: [:]
    def auto = tLocusAuto(params_map, mixed as boolean)
    def byIntrons = transcripts || proteins
    if( auto && !clfParam ) {
        log.warn "combine.t_locus_auto needs the classifier (combine.classifier*): the tier rules have no locus threshold."
        auto = false
    } else if( auto && c.t_locus != null ) {
        log.warn "combine.t_locus_auto has no effect while combine.t_locus is set (${c.t_locus})."
        auto = false
    } else if( auto && !byIntrons && !busco_lineage ) {
        log.warn "combine.t_locus_auto without intron hints (ab initio combination) chooses by BUSCO and needs a " +
                 "BUSCO lineage (qc.busco_lineage); the locus threshold stays the classifier's."
        auto = false
    }
    def combined
    if( auto ) {
        def ladder = (c.t_locus_ladder ?: '0.2,0.15,0.1,0.05,0.03,0.02,0.01').toString().replaceAll(/\s+/, '')
        def tolerance = c.t_locus_busco_tolerance != null ? c.t_locus_busco_tolerance : 1.0
        def first = COMBINE_GENESETS_LADDER(
            tib_gff, vip_gff_ch, dru_gtf, td2_gff3,
            intron_hints, cov_bg, chains,
            dia_tib, dia_vip, dia_dru, dia_td2,
            prot_train_gff, miniprot_scored, prot_hc_hints,
            classifier, CH_GENOME, busco_cands, busco_models, insect, min_locus, clf_opts,
            "${sel_opts} --t-locus-ladder ${ladder} --ladder-dir ladder".trim(), '/locus_threshold')
        def source = byIntrons ? 'introns' : 'busco'
        def chosen = byIntrons ?
            LOCUS_THRESHOLD_INTRONS(first.ladder, intron_hints, prot_hints,
                                    (c.t_locus_rule ?: 'precision').toString(),
                                    c.t_locus_precision_drop != null ? c.t_locus_precision_drop : 0.5) :
            LOCUS_THRESHOLD_BUSCO(first.ladder, tib_gff, vip_gff_ch, CH_GENOME, busco_lineage, busco_dir, tolerance)
        def auto_opts = chosen.t_locus.map { f -> [clf_opts, "--t-locus ${f.text.trim()} --t-locus-source ${source}"].findAll().join(' ') }
        combined = COMBINE_GENESETS(
            tib_gff, vip_gff_ch, dru_gtf, td2_gff3,
            intron_hints, cov_bg, chains,
            dia_tib, dia_vip, dia_dru, dia_td2,
            prot_train_gff, miniprot_scored, prot_hc_hints,
            classifier, CH_GENOME, busco_cands, busco_models, insect, min_locus, auto_opts, sel_opts, '')
    } else {
        combined = COMBINE_GENESETS(
            tib_gff, vip_gff_ch, dru_gtf, td2_gff3,
            intron_hints, cov_bg, chains,
            dia_tib, dia_vip, dia_dru, dia_td2,
            prot_train_gff, miniprot_scored, prot_hc_hints,
            classifier, CH_GENOME, busco_cands, busco_models, insect, min_locus, clf_opts, sel_opts, '')
    }

    emit:
    gff      = combined.gff3
    report   = combined.report
    chunks   = vip_chunks            // for cmscan in POSTPROCESS (empty when Vipsania ran in main.nf)
    versions = genome_models ? vip_versions.mix(bgm.versions) : vip_versions
    // the compleasm summary of the genome (BUSCO_GENOME_MODELS), for the completeness assessment of
    // POSTPROCESS; empty without combine.busco_genome_models (main.nf then passes null)
    compleasm_genome = genome_models ? bgm.summary : channel.empty()
}
