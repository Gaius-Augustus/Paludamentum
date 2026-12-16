// Shared functions of the Paludamentum pipeline.

// Gene finders that the pipeline can run. Each one has a params block of the same name.
// Note: in evidence modes both gene finders always run (unified HC flow in HC_COMBINED);
// resolveGenefinder / genefinderEnabled are only consulted in abinitio and proteins modes.
def genefinders() {
    return ['tiberius', 'vipsania']
}

// A params value as a list: YAML/CLI give a single string or a list.
def asList(v) {
    if( v == null ) return []
    return (v instanceof List) ? v : [v]
}

// Interpret YAML/CLI values such as true, 'true', 1, 'yes' as boolean.
def truthy(v) {
    if( v instanceof Boolean ) return v
    return v?.toString()?.trim()?.toLowerCase() in ['true', '1', 'yes', 'y', 'on']
}

// The locus threshold from the threshold ladder (combine.t_locus_auto) for a
// run: on by default, but in mixed mode (short and Iso-Seq reads) only with
// combine.t_locus_auto_mixed. On the benchmark (Dec 2026, 13 mixed runs, every
// gene set of the ladder scored) the run's own threshold was the most accurate
// one in every run, and the ladder lowered the gene F1 by 1.9 points.
def tLocusAuto(Map p, boolean mixed) {
    def c = p.combine ?: [:]
    if( !truthy(c.t_locus_auto) )
        return false
    return mixed ? truthy(c.t_locus_auto_mixed) : true
}

// NCBI translation table of the nuclear genome (params.translation_table,
// default 1). The tables listed are those every step handles: TD2 (-G),
// Drusilla (--translation-table), miniprot (-T), Vipsania (trained from
// scratch with --translation_table), the sanity filter and the protein
// translation (bin/gff3_lib.py REASSIGNED_STOPS holds the same list).
def translationTables() {
    return [1, 6, 10, 15, 29, 30]
}

def translationTable(p) {
    def raw = p.translation_table == null ? '1' : p.translation_table.toString().trim()
    if( !raw.isInteger() || !((raw as Integer) in translationTables()) )
        error "params.translation_table: '${raw}' is not supported. Supported NCBI translation tables: ${translationTables().join(', ')}."
    return raw as Integer
}

// Short-read aligner (params.rnaseq_aligner, default 'hisat2'): it aligns the
// FASTQ files and SRA runs of the pipeline and the batches of the pyVARUS run
// (varus.run). 'rustar' is rustar-aligner, a Rust reimplementation of STAR.
def rnaseqAligners() {
    return ['hisat2', 'rustar']
}

def rnaseqAligner(p) {
    def raw = p.rnaseq_aligner == null ? '' : p.rnaseq_aligner.toString().trim().toLowerCase()
    def aligner = raw ?: 'hisat2'
    if( !(aligner in rnaseqAligners()) )
        error "params.rnaseq_aligner: '${p.rnaseq_aligner}' is not supported; 'hisat2' (default) or 'rustar'."
    return aligner
}

// Shortest intron in bp (params.min_intron_len), for species with very short
// introns (ciliates; Stentor: 15 and 16 bp): null (default) or 15 to 38, the
// range of BRAKER4. HISAT2 aligns no intron below 20 bp.
def minIntronRange() {
    return [15, 38]
}

def hisat2MinIntron() {
    return 20
}

def minIntronLen(p) {
    def raw = p.min_intron_len == null ? '' : p.min_intron_len.toString().trim()
    if( !raw || raw.toLowerCase() == 'null' ) return null
    def range = minIntronRange()
    if( !raw.isInteger() || (raw as Integer) < range[0] || (raw as Integer) > range[1] )
        error "params.min_intron_len: '${raw}' is not supported; an intron length from ${range[0]} to ${range[1]} bp, " +
              "or null (default: the aligner's own minimum and intron hints from 32 bp)."
    return raw as Integer
}

// The min_intron_len option of a tool, or '' without min_intron_len:
// hisat2 (--min-intronlen), rustar (--alignIntronMin), varus (varus run
// --min-intron-len) and bam2hints (--minintronlen; gaps up to 14 bp are still
// closed as deletions, its --maxgaplen, which stays below the shortest value 15).
def minIntronOption(p, String tool) {
    def n = minIntronLen(p)
    if( n == null ) return ''
    def opts = [hisat2: "--min-intronlen ${n}", rustar: "--alignIntronMin ${n}",
                varus: "--min-intron-len ${n}", bam2hints: "--minintronlen=${n}"]
    if( !opts.containsKey(tool) ) error "minIntronOption: unknown tool '${tool}'."
    return opts[tool]
}

// Longest intron in bp: params.max_intron_len if set, else max_intron_len of
// the clade of the gene finder model in the HC table (hcClade; 20000 for
// Fungi, Chlorophyta and Bacillariophyta), else 500000, the default of HISAT2
// (--max-intronlen). A whole number of at least 20 (HISAT2's lower bound of
// --max-intronlen), greater than min_intron_len when that is set.
def maxIntronMin() {
    return 20
}

def maxIntronDefault() {
    return 500000
}

// minimap2's longest intron in spliced alignment (-G of -x splice). minimap2
// gets max_intron_len only below it (maxIntronOption).
def minimap2MaxIntron() {
    return 200000
}

// A max_intron_len value as an Integer, or an error that names its source (what)
def checkedMaxIntron(value, String what, p) {
    def raw = value.toString().trim()
    def shortest = minIntronLen(p)
    def lo = shortest != null ? Math.max(maxIntronMin(), shortest + 1) : maxIntronMin()
    if( !raw.isInteger() || (raw as Integer) < lo )
        error "${what}: '${raw}' is not supported; the longest intron in bp, a whole number of at least ${maxIntronMin()}" +
              (shortest != null ? " and greater than min_intron_len ${shortest}." : '.')
    return raw as Integer
}

// The longest intron of the run and where it comes from: [value: bp,
// source: 'max_intron_len' (the run parameter), 'clade' (the HC table) or
// 'default' (500000), clade: the clade name of hcClade, or null].
def maxIntronSetting(p) {
    def raw = p.max_intron_len == null ? '' : p.max_intron_len.toString().trim()
    if( raw && raw.toLowerCase() != 'null' )
        return [value: checkedMaxIntron(raw, 'params.max_intron_len', p), source: 'max_intron_len', clade: null]
    def clade = hcClade(p)
    def fromTable = clade.entry?.max_intron_len
    if( fromTable != null )
        return [value: checkedMaxIntron(fromTable, "max_intron_len of clade ${clade.name} in the HC table (params.hc_table)", p),
                source: 'clade', clade: clade.name]
    return [value: maxIntronDefault(), source: 'default', clade: clade.name]
}

def maxIntronLen(p) {
    return maxIntronSetting(p).value
}

// The max_intron_len option of a tool: hisat2 (--max-intronlen), rustar
// (--alignIntronMax, and --alignMatesGapMax for the gap between the mates of
// a pair; unset, both follow STAR's alignment window of 589,824 bp), varus
// (varus run --max-intron-len, pyVARUS >= 2.3.0), bam2hints (--maxintronlen;
// its default 350000) and minimap2 (-G, only below minimap2's 200000: -G also
// sets the chaining and alignment band, and a wider one slows spliced
// alignment; '' otherwise).
def maxIntronOption(p, String tool) {
    def n = maxIntronLen(p)
    def opts = [hisat2: "--max-intronlen ${n}", rustar: "--alignIntronMax ${n} --alignMatesGapMax ${n}",
                varus: "--max-intron-len ${n}", bam2hints: "--maxintronlen=${n}",
                minimap2: n < minimap2MaxIntron() ? "-G ${n}" : '']
    if( !opts.containsKey(tool) ) error "maxIntronOption: unknown tool '${tool}'."
    return opts[tool]
}

// Checks of rnaseq_aligner, min_intron_len and max_intron_len before the
// first task. aligns: the run aligns short reads itself (FASTQ files, SRA
// runs or a pyVARUS run). min_intron_len below 20 with HISAT2 is refused only
// then: the introns of a BAM file were found by the aligner that made it.
def checkAlignerParams(p, boolean aligns) {
    def aligner = rnaseqAligner(p)
    def n = minIntronLen(p)
    if( aligns && aligner == 'hisat2' && n != null && n < hisat2MinIntron() )
        error "params.min_intron_len ${n} needs rnaseq_aligner = 'rustar': HISAT2 does not align introns shorter " +
              "than ${hisat2MinIntron()} bp (it closes such gaps as deletions). Set rnaseq_aligner to 'rustar', " +
              "min_intron_len to ${hisat2MinIntron()} or more, or give BAM files (rnaseq_bam)."
    def longest = maxIntronSetting(p)
    return [aligner: aligner, minIntron: n, maxIntron: longest.value, maxIntronSource: longest.source,
            maxIntronClade: longest.clade]
}

// Alignment rate (percent) below which a library is dropped:
// params.min_alignment_rate if set, else 80 (samtools flagstat of HISAT2,
// minimap2) or, for libraries aligned by rustar, 50. rustar's rate is the
// share of read pairs that STAR's rules place on the genome (Log.final.out:
// unique, multiple and too many loci). It is lower than flagstat's: a pair
// counts only with both mates aligned, while flagstat counts single mates.
// On four Stentor coeruleus libraries, rustar: 57 to 66 %, HISAT2: 79 to 85 %.
def minAlignmentRate(p, boolean rustar) {
    if( p.min_alignment_rate != null && p.min_alignment_rate.toString().trim() != '' )
        return p.min_alignment_rate as float
    return rustar ? 50f : 80f
}

// Command that writes the proteins of a GFF3/GTF: gffread with the standard
// code, bin/translate_gff.py (the same records) with any other table.
def proteinsCommand(p, gff, genome, out) {
    def table = translationTable(p)
    return table == 1 ?
        "${p.tools.gffread} ${gff} -g ${genome} -y ${out} -S" :
        "translate_gff.py --gff ${gff} --genome ${genome} --translation-table ${table} --out ${out}"
}

// Name of the selected gene finder for ab initio / proteins mode: params.genefinder,
// else the block with run=true. Falls back to 'tiberius'.
def resolveGenefinder(p) {
    if( p.genefinder ) {
        def chosen = p.genefinder.toString().trim().toLowerCase()
        if( !(chosen in genefinders()) )
            error "Unknown params.genefinder '${p.genefinder}'. Supported: ${genefinders().join(', ')}"
        return chosen
    }
    def enabled = genefinders().findAll { name -> truthy(p[name]?.run) }
    if( enabled.size() > 1 )
        error "More than one gene finder has run=true (${enabled.join(', ')}). Set params.genefinder or disable one."
    return enabled ? enabled[0] : 'tiberius'
}

// True if the selected gene finder shall run (<genefinder>.run). In ab initio
// and proteins modes only; evidence modes always run both.
def genefinderEnabled(p) {
    return truthy(p[resolveGenefinder(p)]?.run)
}

// Pipeline modes; 'tiberius' and 'vipsania' are accepted as historic names of 'abinitio'.
def modes() {
    return ['abinitio', 'proteins', 'rnaseq', 'isoseq', 'mixed']
}

// Mode of a run from its inputs.
def inferMode(boolean hasPaired, boolean hasSingle, boolean hasIso, boolean hasBAM, boolean hasProteins) {
  def hasShortReads = hasPaired || hasSingle || hasBAM
  if( hasShortReads && hasIso ) return 'mixed'
  if( hasIso )                  return 'isoseq'
  if( hasShortReads )           return 'rnaseq'
  return hasProteins ? 'proteins' : 'abinitio'
}

// The existing files of a params value that names GTF files (one path or
// glob, or a list of them); a path without a file is an error that names key.
def gtfFiles(value, String key) {
    return asList(value).findAll { p -> p }.collectMany { p ->
        def f = file(p.toString())
        def found = (f instanceof List) ? f : [f]
        if( !found || found.any { g -> !g.exists() } ) error "${key}: no such file: ${p}"
        return found
    }
}

// params.mode normalised to one of modes(), or an error for anything else.
def normalizeMode(value) {
  def mode = value.toString().trim().toLowerCase()
  if( mode in ['tiberius', 'vipsania'] ) mode = 'abinitio'
  if( !(mode in modes()) )
    error "Unknown params.mode '${value}'. Supported: ${modes().join(', ')}."
  return mode
}

// Value of key in a Tiberius model configuration or a Drusilla model manifest
// (YAML), null if the file cannot be read or has no such key.
def tiberiusModelValue(cfg, String key) {
    try {
        def data = new org.yaml.snakeyaml.Yaml().load(file(cfg.toString()).text)
        return (data instanceof Map) ? data[key]?.toString()?.trim() ?: null : null
    } catch( Exception _e ) {
        return null
    }
}

// target_species of a Tiberius model configuration, null if it has none.
def tiberiusTargetSpecies(cfg) {
    return tiberiusModelValue(cfg, 'target_species')
}

// Clade table (params.hc_table, conf/hc_genes.yaml). Only used to look up
// the clade of the gene finder model (insect flag, classifier_clade,
// max_intron_len).
def hcTable(p) {
    def path = p.hc_table?.toString()?.trim() ?: "${projectDir}/conf/hc_genes.yaml"
    def f = file(path)
    if( !f.exists() ) error "params.hc_table: ${path} not found."
    def data = new org.yaml.snakeyaml.Yaml().load(f.text)
    if( !(data instanceof Map) ) error "params.hc_table: ${path} is not a YAML mapping."
    return data
}

// Clade of the gene finder model in the HC table: [name: the clade (the table's
// spelling when listed), entry: its table entry, or null when not listed].
// Tiberius: target_species of the model configuration. Vipsania: the model,
// a clade name or one of the clade's vipsania_models. Case is ignored.
// In evidence modes both gene finders run; the clade is read from whichever
// model is set (Tiberius first, then Vipsania).
def hcClade(p) {
    def tibCfg = p.tiberius?.model_cfg
    def vipMod = p.vipsania?.model?.toString()?.trim()
    def candidates = []
    if( tibCfg ) {
        def ts = tiberiusTargetSpecies(tibCfg)
        if( ts ) candidates << ts
    }
    if( vipMod ) candidates << vipMod
    def hit = candidates.findResult { name ->
        def key = name.toLowerCase()
        def clades = hcTable(p).clades
        def match = (clades instanceof Map) ? clades.find { k, v ->
            k.toString().toLowerCase() == key ||
                (v instanceof Map && (v.vipsania_models instanceof List) &&
                 v.vipsania_models.any { m -> m.toString().toLowerCase() == key })
        } : null
        match ? [name: match.key.toString(), entry: (match.value instanceof Map) ? match.value : [:]] : null
    }
    if( hit ) return hit
    return [name: candidates ? candidates[0] : null, entry: null]
}

// Whether the selection classifier treats the clade (hcClade) as new to it, with
// its conservative locus threshold (combine_genesets.py --unknown-clade): no
// classifier_clade in the HC table, and no standard_thresholds either.
def classifierUnknownClade(clade) {
    return !(clade.entry?.classifier_clade) && !truthy(clade.entry?.standard_thresholds)
}

// The fragmented-assembly threshold of combine_genesets.py as options
// (--fragmented-l50 N --t-locus-fragmented T), or '' when it does not apply:
// not the classifier of the evidence modes with Tiberius (applies = false),
// combine.t_locus set (it overrides every model threshold), or either of
// combine.fragmented_l50 / combine.t_locus_fragmented null.
def fragmentedOpts(Map p, boolean applies) {
    def c = p.combine ?: [:]
    if( !applies || c.t_locus != null || c.fragmented_l50 == null || c.t_locus_fragmented == null )
        return ''
    return "--fragmented-l50 ${c.fragmented_l50 as Integer} --t-locus-fragmented ${c.t_locus_fragmented}"
}

// The rescues of combine_genesets.py as options, or '' when none applies: the
// protein rescue (--rescue-protein-cov C --rescue-protein-introns F; off with
// combine.rescue_protein_cov null) and the DIAMOND rescue (--rescue-diamond-cov C
// --rescue-diamond-taxa N --rescue-diamond-p P; off with combine.rescue_diamond_cov
// null) and the RNA-Seq rescue (--rescue-rna-introns N --rescue-rna-cov C
// --rescue-rna-p P; off with combine.rescue_rna_introns null). None applies
// outside the classifier modes with transcripts (applies = false).
def rescueOpts(Map p, boolean applies) {
    def c = p.combine ?: [:]
    if( !applies )
        return ''
    def opts = []
    if( c.rescue_protein_cov != null ) {
        def introns = c.rescue_protein_introns != null ? c.rescue_protein_introns : 0.5
        opts << "--rescue-protein-cov ${c.rescue_protein_cov} --rescue-protein-introns ${introns}"
    }
    if( c.rescue_diamond_cov != null ) {
        def taxa = c.rescue_diamond_taxa != null ? c.rescue_diamond_taxa : 3
        def pmin = c.rescue_diamond_p != null ? c.rescue_diamond_p : 0.15
        opts << "--rescue-diamond-cov ${c.rescue_diamond_cov} --rescue-diamond-taxa ${taxa} --rescue-diamond-p ${pmin}"
    }
    if( c.rescue_rna_introns != null ) {
        def cov = c.rescue_rna_cov != null ? c.rescue_rna_cov : 1.0
        def pmin = c.rescue_rna_p != null ? c.rescue_rna_p : 0.10
        opts << "--rescue-rna-introns ${c.rescue_rna_introns} --rescue-rna-cov ${cov} --rescue-rna-p ${pmin}"
    }
    return opts.join(' ')
}

// BUSCO markers in the combine step (combine.busco_markers, default true): a
// BUSCO that a candidate gene model has complete stays complete in the
// selection. Needs a BUSCO lineage (qc.busco_lineage); off without one.
def buscoMarkers(Map p) {
    def lineage = p.qc?.busco_lineage?.toString()?.trim()
    return lineage && truthy(p.combine?.busco_markers)
}

// ... and the gene models of the BUSCOs complete in the genome but in no
// candidate are added (combine.busco_genome_models, default true; only with
// the BUSCO markers).
def buscoGenomeModels(Map p) {
    return buscoMarkers(p) && truthy(p.combine?.busco_genome_models)
}

// The locus split of combine_genesets.py: 'cds' or 'span' (combine.split_loci),
// or null when it is off: combine.split_loci null / false, or applies = false.
// It applies in every mode, with the classifier and with the tier rules.
def splitValue(Map p, boolean applies) {
    def c = p.combine ?: [:]
    def v = c.split_loci
    if( !applies || v == null || v == false || v.toString().toLowerCase() in ['false', 'none'] )
        return null
    v = v.toString().toLowerCase()
    if( !(v in ['cds', 'span']) )
        error "combine.split_loci must be 'cds', 'span' or null, got '${c.split_loci}'."
    return v
}

// ... as the option: combine_genesets.py splits by default, so when it is off
// the option says so (--split-loci none).
def splitOpts(Map p, boolean applies) {
    return "--split-loci ${splitValue(p, applies) ?: 'none'}"
}

// Drusilla model (key 'model'): params.drusilla.model, else drusilla_model,
// the one model of all clades since Drusilla 0.3. The clade does not choose it.
def drusillaSetting(p, String key) {
    if( key != 'model' )
        error "drusillaSetting: only 'model' is supported, got '${key}'."
    return p.drusilla?.model ?: 'drusilla_model'
}

// Header keys (#key=value lines) of a pyVARUS manifest; '# ' lines are comments.
def varusHeader(f) {
    def header = [:]
    def lines = f.readLines().findAll { line -> line.trim() && !line.startsWith('# ') }
    lines.takeWhile { line -> line.startsWith('#') }.each { line ->
        def i = line.indexOf('=')
        if( i > 1 ) header[line.substring(1, i)] = line.substring(i + 1)
    }
    return header
}

// pyVARUS output directories of params key (rnaseq_varus, isoseq_varus,
// mixed_varus), checked at workflow construction: one
// [id, dir, manifest, stringtie.gtf, hints.gff or []] per directory.
// pyVARUS writes stringtie.gtf and hints.gff as Paludamentum makes them from a
// BAM; VARUS.manifest.tsv (varus run) or VARUS.assembly.tsv (varus assemble)
// holds the mode and the genome MD5, which VARUS_INPUT checks.
// mode: 'shortreads', 'longreads' or 'mixed'.
def varusInputs(value, String key, String mode) {
    def takes = [rnaseq_varus: 'short-read runs', isoseq_varus: '--longreads runs',
                 mixed_varus: 'the output of varus assemble --short --long']
    def option = mode == 'longreads' ? '--long' : '--short'
    return asList(value).findAll { v -> v }.collect { v ->
        def dir = file(v.toString())
        if( !dir.exists() ) error "${key}: ${dir} does not exist."
        if( !dir.isDirectory() ) error "${key}: ${dir} is not a directory; pass the output directory of pyVARUS."
        def gtf   = dir.resolve('stringtie.gtf')
        def hints = dir.resolve('hints.gff')
        if( mode == 'mixed' && !gtf.exists() )
            error "${key}: no stringtie.gtf in ${dir}. Make it with `varus assemble GENOME --short A/VARUS.bam --long B/VARUS.bam --outdir ${dir}`."
        if( mode != 'mixed' && !(gtf.exists() && hints.exists()) )
            error "${key}: no stringtie.gtf or hints.gff in ${dir} (pyVARUS older than its assembly step, or a failed run). " +
                  "Make them with `varus assemble GENOME ${option} ${dir}/VARUS.bam --outdir ${dir}`."
        def names = ['VARUS.assembly.tsv', 'VARUS.manifest.tsv']
        def manifest = names.collect { n -> dir.resolve(n) }.find { f -> f.exists() }
        if( !manifest ) error "${key}: no ${names.join(' or ')} in ${dir}; it holds the genome MD5 and the mode of the pyVARUS run."
        def have = varusHeader(manifest).mode ?: 'shortreads'
        if( have != mode )
            error "${key}: ${dir} is a pyVARUS run in mode '${have}' (${manifest.name}), expected '${mode}'. " +
                  "rnaseq_varus takes ${takes.rnaseq_varus}, isoseq_varus ${takes.isoseq_varus}, mixed_varus ${takes.mixed_varus}."
        return [dir.name, dir.toString(), manifest, gtf, mode == 'mixed' ? [] : hints]
    }
}

// True if the header of a BAM file says SO:coordinate (@HD, its first line).
// No @HD line, another sort order, SAM/CRAM or an unreadable file: false.
// BAM is BGZF, a series of gzip members: magic BAM\1, int32 l_text, header text.
def bamCoordinateSorted(f) {
    try {
        new java.util.zip.GZIPInputStream(f.newInputStream()).withCloseable { s ->
            def head = s.readNBytes(8)
            if( head.length < 8 || new String(head, 0, 4, 'ISO-8859-1') != 'BAM' )
                return false
            def lText = java.nio.ByteBuffer.wrap(head, 4, 4).order(java.nio.ByteOrder.LITTLE_ENDIAN).getInt()
            def text = s.readNBytes(Math.min(Math.max(lText, 0), 65536))
            def first = new String(text, 'ISO-8859-1').tokenize('\n')[0] ?: ''
            return first.startsWith('@HD\t') && first.tokenize('\t').contains('SO:coordinate')
        }
    } catch( Exception _e ) {
        return false
    }
}
