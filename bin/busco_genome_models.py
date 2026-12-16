#!/usr/bin/env python3
r"""
busco_genome_models.py - gene models of the BUSCO markers that compleasm finds complete in the genome.

compleasm in genome mode (compleasm run) aligns the reference proteins of every BUSCO with miniprot and calls a
BUSCO complete (Single, Duplicated) from the best alignment ('Best gene' of full_table.tsv). This script turns
each such best alignment (miniprot_output.gff) into a protein-coding gene model and keeps it if it is valid:

  frameshift       no frameshift in the alignment (Frameshift events of full_table.tsv, Frameshift= of miniprot)
  internal_stop    no in-frame stop codon (StopCodon= of miniprot, and the translation of the model)
  cds_length_mod3  a CDS length divisible by 3
  short_intron     every intron at least --min-intron nt long (miniprot bridges frameshifts with tiny gaps)
  splice_site      every intron GT..AG, GC..AG or AT..AC
  no_start         the CDS starts with ATG; otherwise the nearest in-frame ATG upstream within --max-extend
                   codons and before an in-frame stop codon becomes the start
  no_stop          the CDS ends with a stop codon (miniprot's stop_codon feature); otherwise the first in-frame
                   stop codon downstream within --max-extend codons ends it
  no_alignment     the best alignment of full_table.tsv is not in miniprot_output.gff

The valid models go to a GFF3 (gene, mRNA, exon = CDS, CDS with the stop codon) with the attribute busco=<id>
on the mRNA; combine_genesets.py --busco-genome-models adds them to the annotation for the BUSCOs that no
selected gene model has complete. Every complete BUSCO gets one line in the --report TSV.

Usage:
  busco_genome_models.py --full-table full_table.tsv --miniprot miniprot_output.gff --genome genome.fa \
      [--translation-table 1] [--min-intron 20] [--max-extend 100] --out busco_genome_models.gff3 \
      --report busco_genome_models.tsv
"""
import argparse
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gff3_lib import codon_table, read_fasta, revcomp, stop_codons  # noqa: E402

COMPLETE = ('Single', 'Duplicated')
DONOR_ACCEPTOR = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}
REPORT_COLS = ['busco', 'status', 'contig', 'start', 'end', 'strand', 'best_gene', 'frameshift_events',
               'valid', 'reason', 'model_id', 'cds_start', 'cds_end', 'cds_len', 'start_extended_nt',
               'stop_extended_nt']


def read_full_table(path):
    """the complete rows of a compleasm genome full_table.tsv: dicts with busco, status, contig, start, end,
    strand, best_gene, frameshift"""
    rows = []
    with open(path) as fh:
        header = None
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if header is None:
                header = [h.lstrip('# ').strip() for h in f]
                continue
            if not line.strip() or line.startswith('#'):
                continue
            r = dict(zip(header, f))
            if r.get('Status') not in COMPLETE:
                continue
            rows.append({'busco': r['Gene'], 'status': r['Status'], 'contig': r['Sequence'],
                         'start': int(r['Gene Start']), 'end': int(r['Gene End']), 'strand': r['Strand'],
                         'best_gene': r['Best gene'],
                         'frameshift': int(r.get('Frameshift events') or 0)})
    return rows


def _attrs(text):
    d = {}
    for kv in text.strip().strip(';').split(';'):
        if '=' in kv:
            k, v = kv.split('=', 1)
            d[k.strip()] = v.strip()
    return d


def read_miniprot(path, wanted):
    """miniprot --gff alignments of the target proteins in `wanted`: {target: [aln]} with aln = dict(contig,
    strand, start, end, frameshift, stopcodon, cds=[(s, e)], stop=[(s, e)])"""
    by_id, out = {}, defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9:
                continue
            a = _attrs(f[8])
            if f[2] == 'mRNA':
                target = a.get('Target', '').split(' ')[0]
                if target not in wanted:
                    continue
                aln = {'contig': f[0], 'strand': f[6], 'start': int(f[3]), 'end': int(f[4]),
                       'frameshift': int(a.get('Frameshift', 0) or 0), 'stopcodon': int(a.get('StopCodon', 0) or 0),
                       'cds': [], 'stop': []}
                by_id[a['ID']] = aln
                out[target].append(aln)
            elif f[2] in ('CDS', 'stop_codon'):
                aln = by_id.get(a.get('Parent'))
                if aln is not None:
                    aln['cds' if f[2] == 'CDS' else 'stop'].append((int(f[3]), int(f[4])))
    return out


def pick_alignment(row, alns):
    """the alignment of the row's best gene on its contig and strand that overlaps the row's span most"""
    best, best_ov = None, 0
    for a in alns:
        if a['contig'] != row['contig'] or a['strand'] != row['strand']:
            continue
        ov = min(a['end'], row['end']) - max(a['start'], row['start']) + 1
        if ov > best_ov:
            best, best_ov = a, ov
    return best


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def spliced(seq, segs, strand):
    """the CDS of segments (genomic order) in transcription order"""
    s = ''.join(seq[a - 1:b] for a, b in segs)
    return revcomp(s) if strand == '-' else s


def extend_start(seq, segs, strand, max_codons, stops):
    """segments with the first CDS segment moved to the nearest in-frame ATG upstream (none: None) and the
    number of nucleotides added; an in-frame stop codon or the contig end ends the search"""
    segs = [list(x) for x in segs]
    for k in range(1, max_codons + 1):
        if strand == '+':
            a = segs[0][0] - 3 * k
            if a < 1:
                return None, 0
            codon = seq[a - 1:a + 2]
        else:
            b = segs[-1][1] + 3 * k
            if b > len(seq):
                return None, 0
            codon = revcomp(seq[b - 3:b])
        if codon in stops:
            return None, 0
        if codon == 'ATG':
            if strand == '+':
                segs[0][0] = a
            else:
                segs[-1][1] = b
            return [tuple(x) for x in segs], 3 * k
    return None, 0


def extend_stop(seq, segs, strand, max_codons, stops):
    """segments with the last CDS segment extended to the first in-frame stop codon downstream (none: None) and
    the number of nucleotides added"""
    segs = [list(x) for x in segs]
    for k in range(1, max_codons + 1):
        if strand == '+':
            b = segs[-1][1] + 3 * k
            if b > len(seq):
                return None, 0
            codon = seq[b - 3:b]
        else:
            a = segs[0][0] - 3 * k
            if a < 1:
                return None, 0
            codon = revcomp(seq[a - 1:a + 2])
        if codon in stops:
            if strand == '+':
                segs[-1][1] = b
            else:
                segs[0][0] = a
            return [tuple(x) for x in segs], 3 * k
    return None, 0


def build_model(row, aln, genome, table, min_intron, max_extend):
    """(segments, reason, start_ext, stop_ext): the CDS segments with the stop codon (genomic order) of a valid
    model and reason '', or None and the reason it is not valid"""
    if aln is None:
        return None, 'no_alignment', 0, 0
    if row['frameshift'] > 0 or aln['frameshift'] > 0:
        return None, 'frameshift', 0, 0
    if aln['stopcodon'] > 0:
        return None, 'internal_stop', 0, 0
    seq = genome.get(aln['contig'])
    if seq is None:
        return None, 'no_alignment', 0, 0
    strand = aln['strand']
    segs = merge(aln['cds'] + aln['stop'])
    if not segs:
        return None, 'no_alignment', 0, 0
    if sum(e - s + 1 for s, e in segs) % 3:
        return None, 'cds_length_mod3', 0, 0
    for (_, e1), (s2, _) in zip(segs, segs[1:]):
        if s2 - e1 - 1 < min_intron:
            return None, 'short_intron', 0, 0
        intron = seq[e1:s2 - 1]
        if strand == '-':
            intron = revcomp(intron)
        if (intron[:2], intron[-2:]) not in DONOR_ACCEPTOR:
            return None, 'splice_site', 0, 0
    stops = stop_codons(table)
    cds = spliced(seq, segs, strand)
    start_ext = stop_ext = 0
    if cds[:3] != 'ATG':
        segs, start_ext = extend_start(seq, segs, strand, max_extend, stops)
        if segs is None:
            return None, 'no_start', 0, 0
    cds = spliced(seq, segs, strand)
    if cds[-3:] not in stops:
        segs, stop_ext = extend_stop(seq, segs, strand, max_extend, stops)
        if segs is None:
            return None, 'no_stop', start_ext, 0
    cds = spliced(seq, segs, strand)
    code = codon_table(table)
    prot = ''.join(code.get(cds[i:i + 3], 'X') for i in range(0, len(cds) - 3, 3))
    if '*' in prot:
        return None, 'internal_stop', start_ext, stop_ext
    return segs, '', start_ext, stop_ext


def write_gff3(out, models):
    out.write('##gff-version 3\n')
    for m in sorted(models, key=lambda m: (m['contig'], m['segs'][0][0], m['id'])):
        c, st, segs, gid = m['contig'], m['strand'], m['segs'], m['id']
        tid = f'{gid}.t1'
        lo, hi = segs[0][0], segs[-1][1]
        out.write(f'{c}\tbusco_genome\tgene\t{lo}\t{hi}\t.\t{st}\t.\tID={gid};busco={m["busco"]}\n')
        out.write(f'{c}\tbusco_genome\tmRNA\t{lo}\t{hi}\t.\t{st}\t.\tID={tid};Parent={gid};busco={m["busco"]};'
                  f'status={m["status"]};best_gene={m["best_gene"]}\n')
        for i, (a, b) in enumerate(segs, 1):
            out.write(f'{c}\tbusco_genome\texon\t{a}\t{b}\t.\t{st}\t.\tID={tid}.exon{i};Parent={tid}\n')
        done = 0
        order = segs if st == '+' else segs[::-1]
        phases = {}
        for a, b in order:
            phases[(a, b)] = (3 - done % 3) % 3
            done += b - a + 1
        for i, (a, b) in enumerate(segs, 1):
            out.write(f'{c}\tbusco_genome\tCDS\t{a}\t{b}\t.\t{st}\t{phases[(a, b)]}\tID={tid}.cds{i};Parent={tid}\n')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--full-table', required=True, help='full_table.tsv of compleasm run (genome mode)')
    ap.add_argument('--miniprot', required=True, help='miniprot_output.gff of the same compleasm run')
    ap.add_argument('--genome', required=True, help='genome FASTA')
    ap.add_argument('--translation-table', type=int, default=1, help='NCBI translation table [1]')
    ap.add_argument('--min-intron', type=int, default=20, help='shortest intron of a valid model [20]')
    ap.add_argument('--max-extend', type=int, default=100,
                    help='codons searched for a start (upstream) or stop codon (downstream) [100]')
    ap.add_argument('--out', required=True, help='GFF3 of the valid models')
    ap.add_argument('--report', help='TSV: one line per complete BUSCO, valid or the reason it is not')
    a = ap.parse_args(argv)

    rows = read_full_table(a.full_table)
    alns = read_miniprot(a.miniprot, {r['best_gene'] for r in rows})
    genome = read_fasta(a.genome, {r['contig'] for r in rows})
    models, report, reasons = [], [], defaultdict(int)
    n_of = defaultdict(int)
    for r in rows:
        aln = pick_alignment(r, alns.get(r['best_gene'], []))
        segs, why, sx, ex = build_model(r, aln, genome, a.translation_table, a.min_intron, a.max_extend)
        mid = ''
        if segs is not None:
            n_of[r['busco']] += 1
            mid = f'busco_{r["busco"]}' + (f'_{n_of[r["busco"]]}' if n_of[r['busco']] > 1 else '')
            models.append({'id': mid, 'busco': r['busco'], 'status': r['status'], 'best_gene': r['best_gene'],
                           'contig': aln['contig'], 'strand': aln['strand'], 'segs': segs})
        reasons[why or 'valid'] += 1
        report.append([r['busco'], r['status'], r['contig'], r['start'], r['end'], r['strand'], r['best_gene'],
                       r['frameshift'], int(segs is not None), why or '.', mid,
                       segs[0][0] if segs else '', segs[-1][1] if segs else '',
                       sum(e - s + 1 for s, e in segs) if segs else '', sx, ex])
    with open(a.out, 'w') as out:
        write_gff3(out, models)
    if a.report:
        with open(a.report, 'w') as fh:
            fh.write('\t'.join(REPORT_COLS) + '\n')
            for row in report:
                fh.write('\t'.join(map(str, row)) + '\n')
    print(f'busco_genome_models: {len(rows)} complete BUSCO rows, {len(models)} valid models; '
          + ', '.join(f'{k}={v}' for k, v in sorted(reasons.items())), file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
