"""Build the V. cholerae MCH1 fused chromosome from GCF_900205735.1.

Construction follows Val et al. 2012 PLoS Genet 8:e1002472 (doi:10.1371/journal.pgen.1002472):
chrI and chrII were fused by lambda/HK022 Int-mediated recombination between four
engineered att sites, excising [parA2/B2 - oriCII - rctA/B] as an 8 kb circle that was lost.

Usage:
    curl -O https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/900/205/735/\
GCF_900205735.1_N16961_v2/GCF_900205735.1_N16961_v2_genomic.fna.gz
    curl -O .../GCF_900205735.1_N16961_v2_genomic.gff.gz
    python3 build-mch1-genome.py <ref.fna.gz> <ref.gff.gz> <output-basename>

Writes <basename>.fna, <basename>.gff and <basename>.blocks.tsv. The versions
shipped in data/meta/ were built from GCF_900205735.1 (assembly N16961_v2).
"""
import gzip, sys, os

CHR1 = 'NZ_LT906614.1'
CHR2 = 'NZ_LT906615.1'
NEW  = 'NZ_LT906614.1_MCH1'

# --- junction anchors in GCF_900205735.1 coordinates ------------------------
# attL_lambda: inserted between rtxA (ends 1,563,796) and dif1 (1,564,116-1,564,143).
#              exact insertion point unpublished -> midpoint of the 319 bp intergenic gap.
A_LAMBDA_CHR1 = 1563956
# attR_HK:     replaced dif1 exactly (pMP35: Deltadif1::[attR_HK-FRT-aph-FRT]).
B_HK_CHR1     = 1564144            # first chrI base kept after the dif1 deletion
# attR_lambda: inserted between rctB (ends 3,110) and VCA0003 (starts 3,330)
#              -> midpoint of the 219 bp intergenic gap.
A_LAMBDA_CHR2 = 3220
# attL_HK:     inserted between VCA1113 (ends 1,069,962) and parB2 (starts 1,070,022)
#              -> midpoint of the 59 bp intergenic gap.
B_HK_CHR2     = 1069992

# Walking the fused circle once, all segments in native orientation:
BLOCKS = [
    (CHR1, 1,             A_LAMBDA_CHR1),   # oriCI-proximal chrI arm, up to attL_lambda
    (CHR2, A_LAMBDA_CHR2, B_HK_CHR2),       # all of chrII except the excised origin region
    (CHR1, B_HK_CHR1,     None),            # rest of chrI, wrapping back to base 1
]

def load_fasta(path):
    seqs, name, buf = {}, None, []
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                if name: seqs[name] = ''.join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip().upper())
    if name: seqs[name] = ''.join(buf)
    return seqs

def main(fna, gff, outbase):
    seqs = load_fasta(fna)
    blocks = [(c, s, (e if e is not None else len(seqs[c]))) for c, s, e in BLOCKS]

    # --- sequence ---
    parts, offset, mapping = [], 0, []
    for c, s, e in blocks:
        sub = seqs[c][s-1:e]
        mapping.append((c, s, e, offset+1, offset+len(sub)))
        parts.append(sub); offset += len(sub)
    fused = ''.join(parts)
    L = len(fused)

    def lift(c, p):
        for sc, ss, se, ns, _ in mapping:
            if c == sc and ss <= p <= se:
                return ns + (p - ss)
        return None

    with open(outbase + '.fna', 'w') as f:
        f.write(f'>{NEW} Vibrio cholerae O1 biovar El Tor str. N16961 strain MCH1 '
                f'fused chromosome, in silico reconstruction from GCF_900205735.1\n')
        for i in range(0, L, 80):
            f.write(fused[i:i+80] + '\n')

    # --- blocks table ---
    with open(outbase + '.blocks.tsv', 'w') as f:
        f.write('source_seqid\tsource_start\tsource_end\tmch1_start\tmch1_end\tlength\n')
        for sc, ss, se, ns, ne in mapping:
            f.write(f'{sc}\t{ss}\t{se}\t{ns}\t{ne}\t{ne-ns+1}\n')

    # --- GFF lift-over ---
    out, dropped, kept = [], [], 0
    with gzip.open(gff, 'rt') as f:
        for line in f:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#'):
                continue
            fl = line.rstrip('\n').split('\t')
            if len(fl) != 9:
                continue
            c, src, typ, s, e, score, strand, phase, attrs = fl
            if c not in (CHR1, CHR2) or typ == 'region':
                continue
            ns, ne = lift(c, int(s)), lift(c, int(e))
            if ns is None or ne is None or (ne - ns) != (int(e) - int(s)):
                dropped.append((c, typ, s, e, attrs.split(';')[0]))
                continue
            out.append((ns, ne, typ, [c, src, typ, str(ns), str(ne), score, strand, phase, attrs]))
            kept += 1

    # synthetic features describing the construction
    jl = mapping[0][4]                       # last base before the attB_lambda junction
    jh = mapping[1][4]                       # last base before the attB_HK junction
    dif2 = lift(CHR2, 507981)
    extra = [
        (jl, jl+1, 'sequence_feature', [NEW, 'MCH1_build', 'sequence_feature', str(jl), str(jl+1),
          '.', '+', '.',
          f'ID=attB_lambda;Note=chrI x chrII fusion junction (attL_lambda x attR_lambda). '
          f'{CHR1}:{mapping[0][2]} joined to {CHR2}:{mapping[1][1]}. The ~50 bp attB scar is not '
          f'represented;gbkey=misc_feature']),
        (jh, jh+1, 'sequence_feature', [NEW, 'MCH1_build', 'sequence_feature', str(jh), str(jh+1),
          '.', '+', '.',
          f'ID=attB_HK022;Note=chrII x chrI fusion junction (attL_HK x attR_HK). '
          f'{CHR2}:{mapping[1][2]} joined to {CHR1}:{mapping[2][1]}. attR_HK replaced dif1; the '
          f'~50 bp attB scar is not represented;gbkey=misc_feature']),
    ]
    # oriC (ori1): the AT-rich DUE at chrI 1-100 plus a cluster of four DnaA boxes
    # at chrI 74-320. This is the only origin left in MCH1, since oriCII was excised.
    ori_s, ori_e = lift(CHR1, 1), lift(CHR1, 320)
    extra.append((ori_s, ori_e, 'origin_of_replication',
      [NEW, 'MCH1_build', 'origin_of_replication', str(ori_s), str(ori_e), '.', '+', '.',
       'ID=oriC;Name=oriC;Note=oriC;inference=COORDINATES: AT-rich DNA-unwinding element at '
       'chrI 1-100 and a cluster of four DnaA boxes (TTATNCACA) at chrI 74-320. Sole origin '
       'of MCH1 after oriCII was excised during construction;gbkey=rep_origin']))
    if dif2:
        extra.append((dif2, dif2+27, 'sequence_feature',
          [NEW, 'MCH1_build', 'sequence_feature', str(dif2), str(dif2+27), '.', '-', '.',
           'ID=dif2;Name=dif2;Note=XerCD recombination site dif2, the sole dif site of MCH1 '
           '(dif1 was deleted during construction);gbkey=misc_feature']))
    out.extend(extra)
    out.sort(key=lambda r: (r[0], r[1]))

    with open(outbase + '.gff', 'w') as f:
        f.write('##gff-version 3\n')
        f.write(f'##sequence-region {NEW} 1 {L}\n')
        f.write('#!genome-build MCH1 in silico fusion of GCF_900205735.1 chromosomes 1 and 2\n')
        f.write('#!source-assembly GCF_900205735.1 (N16961_v2)\n')
        f.write('#!construction Val et al. 2012 PLoS Genet 8:e1002472 doi:10.1371/journal.pgen.1002472\n')
        for sc, ss, se, ns, ne in mapping:
            f.write(f'#!block {sc}:{ss}-{se} -> {NEW}:{ns}-{ne}\n')
        f.write(f'{NEW}\tMCH1_build\tregion\t1\t{L}\t.\t+\t.\t'
                f'ID={NEW}:1..{L};Dbxref=taxon:243277;Is_circular=true;Name=MCH1;'
                f'gbkey=Src;genome=chromosome;mol_type=genomic DNA;strain=MCH1\n')
        for _, _, _, fl in out:
            fl[0] = NEW
            f.write('\t'.join(fl) + '\n')

    print(f'fused length      : {L:,} bp')
    for sc, ss, se, ns, ne in mapping:
        print(f'  block {sc}:{ss:>9,}-{se:<9,} -> {ns:>9,}-{ne:<9,} ({ne-ns+1:,} bp)')
    print(f'GFF features kept : {kept:,} (+{len(extra)} synthetic)')
    print(f'GFF features dropped (span a junction / excised): {len(dropped)}')
    for d in dropped[:20]:
        print('   drop', d)

main(sys.argv[1], sys.argv[2], sys.argv[3])
