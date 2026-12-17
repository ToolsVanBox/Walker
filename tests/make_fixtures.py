#!/usr/bin/env python3
"""
Synthetic test data for Walker: one contig, one cell (CELL) and a normal (NORMAL, no BAM).

Writes into <outdir>: ref.fa, cell.bam(.bai), germline.vcf.gz(.tbi), somatic.vcf.gz(.tbi), phased.vcf.gz(.tbi)
(CELL's haplotypes; wrong phase for pairs 0-9), expected.json.
Needs samtools, bgzip and tabix on the PATH (no Python packages).

Scenarios (POS 1-based; reads 100 bp, base quality 40, MAPQ 60 unless stated):
  S1  2501  SNV, mutation on the gHet-ALT haplotype, gHet 40 bp away on the same read, 12 concordant fragments.
            A second gHet (+20) is het in NORMAL but hom-ref in CELL and must be ignored.
  S2  7501  as S1 but the mutation is on the gHet-REF haplotype (trans orientation): same evidence, same WS.
  S3  12501 artefact: ALT on half of the gHet-ALT haplotype reads (9 cis, 3 trans).
  S4  17501 gHet 400 bp away, covered only by the mate (10 fragments): scored only with mate linkage.
  S5  22501 overlapping mates, both cover the variant and the gHet: 8 fragments, not 16.
  S6  27501 6 concordant fragments plus 3 supplementary alignments with discordant alleles (must be ignored).
  S7  32501 1 bp insertion: 12 concordant + 2 discordant fragments (gHet ALT without the insertion).
  S8  37501 2 bp deletion: 12 concordant + 2 discordant + 1 fragment with a 4 bp deletion (other).
  S9a 45001 SNV at a bin start (bin size 5000), no reads.
  S9b 49998 5 bp REF deletion spanning the bin boundary at 50001, no reads.
  S10 52501 SNV without a gHet in the window.
  S12 57501 6 concordant fragments (MAPQ 60) + 4 fragments with MAPQ 0 without the mutation (2 cis, 2 trans).
  S14 102501 pooling over two read-linked gHets (opposite phase); S15 107501 two unlinked gHets, joined only by the
            phased VCF; S16 112501 gHet het in NORMAL, hom-ref in CELL's genotype (scored with --ghet-sample NORMAL).
  Pairs 62001-97760: 120 gHet pairs (60 bp apart, 20 fragments each, mates 500 bp downstream) for epsilon:
            every 5th pair has 1 discordant fragment; pairs 116-117: second gHet hom in the reads (one haplotype);
            pairs 118-119: 8 of 20 fragments discordant (excluded as high discordance).
"""

import json
import os
import random
import subprocess
import sys

CONTIG = '1'
LENGTH = 130_000
READ_LEN = 100
BQ = 'I'            # phred 40
BASES = 'ACGT'


def other_base(b, shift=1):
    return BASES[(BASES.index(b) + shift) % 4]


class Builder:
    def __init__(self, seed=1):
        rnd = random.Random(seed)
        self.ref = ''.join(rnd.choice(BASES) for _ in range(LENGTH))
        self.sam = []
        self.germline = {}      # pos0 -> (ref, alt, gt_normal, gt_cell)
        self.phased = {}        # pos0 -> phased GT of CELL (haplotype 0|haplotype 1)
        self.phased_normal = {}  # pos0 -> phased GT of NORMAL
        self.somatic = []       # (pos1, ref, alt[, filter])
        self.expected = {}
        self.n = 0

    # -- reads ----------------------------------------------------------------------------------------------------
    def read(self, start0, subs, ins=None, dele=None):
        seq, cigar, m, r = [], [], 0, start0
        while len(seq) < READ_LEN:
            seq.append(subs.get(r, self.ref[r]))
            m += 1
            if ins and r == ins[0] and len(seq) + len(ins[1]) < READ_LEN:
                cigar.append('%dM' % m)
                m = 0
                seq.extend(ins[1])
                cigar.append('%dI' % len(ins[1]))
            if dele and r == dele[0] and len(seq) < READ_LEN:
                cigar.append('%dM' % m)
                m = 0
                cigar.append('%dD' % dele[1])
                r += dele[1]
            r += 1
        if m:
            cigar.append('%dM' % m)
        return ''.join(seq), ''.join(cigar), r   # r = end0 (exclusive)

    def fragment(self, s1, s2, subs, ins=None, dele=None, mapq=60, supp_subs=None):
        self.n += 1
        name = 'frag%05d' % self.n
        seq1, cig1, end1 = self.read(s1, subs, ins, dele)
        seq2, cig2, end2 = self.read(s2, subs, ins, dele)
        tlen = max(end1, end2) - min(s1, s2)
        self.sam.append('\t'.join(map(str, [name, 99, CONTIG, s1 + 1, mapq, cig1, '=', s2 + 1, tlen, seq1,
                                            BQ * len(seq1), 'RG:Z:rg1'])))
        self.sam.append('\t'.join(map(str, [name, 147, CONTIG, s2 + 1, mapq, cig2, '=', s1 + 1, -tlen, seq2,
                                            BQ * len(seq2), 'RG:Z:rg1'])))
        if supp_subs is not None:
            seq3, cig3, _ = self.read(s1, supp_subs)
            self.sam.append('\t'.join(map(str, [name, 99 + 2048, CONTIG, s1 + 1, 60, cig3, '=', s2 + 1, tlen, seq3,
                                                BQ * len(seq3), 'RG:Z:rg1'])))

    # -- variants -------------------------------------------------------------------------------------------------
    def ghet(self, pos0, alt_hap, cell_gt='0/1', phased_wrong=False):
        ref = self.ref[pos0]
        alt = other_base(ref)
        self.germline[pos0] = (ref, alt, '0/1', cell_gt)
        hap = alt_hap if not phased_wrong else 1 - alt_hap
        het = '0|1' if hap == 1 else '1|0'
        self.phased[pos0] = '0|0' if cell_gt == '0/0' else het
        self.phased_normal[pos0] = het
        return {'pos0': pos0, 'ref': ref, 'alt': alt, 'alt_hap': alt_hap}

    @staticmethod
    def allele(g, hap, flip=False):
        carries_alt = (g['alt_hap'] == hap) != flip
        return g['alt'] if carries_alt else g['ref']

    def snv(self, pos1, name, **exp):
        pos0 = pos1 - 1
        ref = self.ref[pos0]
        alt = other_base(ref, 2)
        self.somatic.append((pos1, ref, alt))
        self.expected[name] = dict(pos=pos1, **exp)
        return pos0, ref, alt

    # -- scenarios ------------------------------------------------------------------------------------------------
    def same_read_snv(self, name, pos1, mut_hap, frags, mapq_of=None, artefact=False, extra_hom_ghet=False,
                      supp=0, **exp):
        pos0, _, alt = self.snv(pos1, name, **exp)
        g = self.ghet(pos0 + 40, alt_hap=1)
        if extra_hom_ghet:
            self.ghet(pos0 + 20, alt_hap=1, cell_gt='0/0')
        for i in range(frags):
            hap = i % 2
            mutated = hap == mut_hap
            if artefact and hap == mut_hap:
                mutated = (i // 2) % 2 == 0          # half of the mutated haplotype's fragments
            if mapq_of is not None:
                mutated_override, mapq = mapq_of(i)
                if mutated_override is not None:
                    mutated = mutated_override
            else:
                mapq = 60
            subs = {g['pos0']: self.allele(g, hap)}
            if mutated:
                subs[pos0] = alt
            s1 = pos0 - 55 + (i % 40)
            supp_subs = None
            if i < supp:
                supp_subs = {g['pos0']: self.allele(g, hap, flip=True)}
                if mutated:
                    supp_subs[pos0] = alt
            self.fragment(s1, s1 + 300, subs, mapq=mapq, supp_subs=supp_subs)

    def build(self):
        # S1, S2, S3
        self.same_read_snv('S1', 2501, mut_hap=1, frags=12, extra_hom_ghet=True, n_cis=12, n_trans=0, fragments=12,
                           ghets_linked=1, composite_c=6)
        self.same_read_snv('S2', 7501, mut_hap=0, frags=12, n_cis=0, n_trans=12, fragments=12, composite_c=6)
        self.same_read_snv('S3', 12501, mut_hap=1, frags=12, artefact=True, n_cis=9, n_trans=3, composite_c=None)

        # S4: mate-only linkage
        pos0, _, alt = self.snv(17501, 'S4', n_cis=10, n_trans=0, fragments=10, mate_only_fragments=10,
                                same_read_fragments=0, composite_c=5)
        g = self.ghet(pos0 + 400, alt_hap=1)
        for i in range(10):
            hap = i % 2
            subs = {g['pos0']: self.allele(g, hap)}
            if hap == 1:
                subs[pos0] = alt
            self.fragment(pos0 - 55 + (i % 40), pos0 + 320 + (i % 40), subs)

        # S5: overlapping mates
        pos0, _, alt = self.snv(22501, 'S5', n_cis=8, n_trans=0, fragments=8, composite_c=4)
        g = self.ghet(pos0 + 30, alt_hap=1)
        for i in range(8):
            hap = i % 2
            subs = {g['pos0']: self.allele(g, hap)}
            if hap == 1:
                subs[pos0] = alt
            s1 = pos0 - 60 + (i % 20)
            self.fragment(s1, s1 + 20, subs)

        # S6: supplementary alignments with discordant alleles
        self.same_read_snv('S6', 27501, mut_hap=1, frags=6, supp=3, n_cis=6, n_trans=0, fragments=6, composite_c=3)

        # S7: insertion
        pos1 = 32501
        pos0 = pos1 - 1
        ref = self.ref[pos0]
        ins = other_base(self.ref[pos0 + 1])
        self.somatic.append((pos1, ref, ref + ins))
        self.expected['S7'] = dict(pos=pos1, n_cis=12, n_trans=2, n_other=0)
        g = self.ghet(pos0 + 50, alt_hap=1)
        for i in range(14):
            hap = i % 2
            mutated = hap == 1 and i < 12
            subs = {g['pos0']: self.allele(g, hap if i < 12 else 1)}
            s1 = pos0 - 40 + (i % 20)
            self.fragment(s1, s1 + 300, subs, ins=(pos0, ins) if mutated else None)

        # S8: deletion of 2 bp (+1 fragment with a 4 bp deletion)
        pos1 = 37501
        pos0 = pos1 - 1
        self.somatic.append((pos1, self.ref[pos0:pos0 + 3], self.ref[pos0]))
        self.expected['S8'] = dict(pos=pos1, n_cis=12, n_trans=2, n_other=1)
        g = self.ghet(pos0 + 60, alt_hap=1)
        for i in range(15):
            hap = i % 2 if i < 12 else 1
            subs = {g['pos0']: self.allele(g, hap)}
            if i < 12:
                dele = (pos0, 2) if hap == 1 else None
            elif i < 14:
                dele = None                      # gHet ALT without the deletion: discordant
            else:
                dele = (pos0, 4)                 # other indel length
            s1 = pos0 - 30 + (i % 20)
            self.fragment(s1, s1 + 300, subs, dele=dele)

        # S9: bin boundaries (bin size 5000 in the tests)
        self.snv(45001, 'S9a', scored=False)
        self.somatic.append((49998, self.ref[49997:50002], self.ref[49997]))
        self.expected['S9b'] = dict(pos=49998, scored=False)

        # S10: no gHet in the window; marked as a known population variant (INFO/GNOMAD_COMMON=1)
        self.snv(52501, 'S10', scored=False, ghets_in_window=0)
        self.somatic[-1] = self.somatic[-1] + ('PASS', 'GNOMAD_COMMON=1')

        # S12: 4 discordant fragments with MAPQ 0
        def mapq_of(i):
            if i < 6:
                return None, 60
            return False, 0                     # hap of i: 6,8 -> hap 0 (ref, concordant); 7,9 -> hap 1 (ref, trans)
        self.same_read_snv('S12', 57501, mut_hap=1, frags=10, mapq_of=mapq_of, n_cis=6, n_trans=0,
                           mapq0_n_trans=2, mapq0_n_cis=8)

        # S13: SNV that failed a SMuRF filter (not a candidate; excluded from the 96-channel profiles)
        pos0 = 60000
        self.somatic.append((pos0 + 1, self.ref[pos0], other_base(self.ref[pos0], 2), 'BadQual'))
        self.expected['S13'] = dict(pos=pos0 + 1, scored=False)
        # haplotype-specific model, supported = WS >= 10 (4 ALT fragments on the mutated haplotype without REF there):
        # S1, S2, S4, S5, S14; S6, S12 (3 ALT, WS 9.4), S15 (2 x 2 ALT) intermediate; S3 contradicted; S9a, S10, S16
        # unscored
        self.expected['profiles'] = {'supported': 5, 'contradicted': 1, 'unscored': 3, 'all candidates': 12,
                                     'non_candidate': 1}

        # gHet pairs for epsilon
        minor = usable = total = 0
        for k in range(120):
            g1p = 62000 + 300 * k
            g1 = self.ghet(g1p, alt_hap=1)
            g2 = self.ghet(g1p + 60, alt_hap=k % 2, phased_wrong=k < 10)   # phased VCF wrong for pairs 0-9
            n_flip = 0
            hom = k in (116, 117)
            if k in (118, 119):
                n_flip = 8
            elif k % 5 == 0:
                n_flip = 1
            for i in range(20):
                hap = i % 2
                b2 = g2['ref'] if hom else self.allele(g2, hap, flip=i < n_flip)
                subs = {g1['pos0']: self.allele(g1, hap), g2['pos0']: b2}
                s1 = g1p - 30 + (i % 20)
                self.fragment(s1, s1 + 500, subs)
            if k < 116:
                usable += 1
                minor += n_flip
                total += 20
        self.pooling_scenarios()
        usable += 1             # the S14 gHet pair: 6 linking fragments, no discordance, phase correct
        total += 6
        self.expected['epsilon'] = dict(pairs_usable=usable, pairs_one_haplotype=2, pairs_high_discordance=2,
                                        minor_fragments=minor, pair_fragments=total,
                                        estimate=(minor + 0.5) / (total + 1),
                                        phase_pairs_compared=usable, phase_agreement=(usable - 10) / usable)

    def pooling_scenarios(self):
        # S14 102501: gHets 90 bp either side (opposite phase), each linked to the candidate by 6 fragments (3 per
        # haplotype); 6 further fragments link the two gHets without covering the candidate (read-backed phase).
        # Per gHet: 6 concordant each (mean = WS of 6); pooled: one block with 12 concordant fragments.
        pos0, _, alt = self.snv(102501, 'S14', n_cis=6, n_trans=6, composite_c=3, haplotype_blocks=1,
                                read_backed_blocks=1, mut_hap_alt=6, mut_hap_ref=0, other_hap_ref=6)
        g1 = self.ghet(pos0 - 90, alt_hap=1)
        g2 = self.ghet(pos0 + 90, alt_hap=0)
        for start, g in ((pos0 - 95, g1), (pos0 - 9, g2)):
            for i in range(6):
                hap = i % 2
                subs = {g['pos0']: self.allele(g, hap)}
                if hap == 1:
                    subs[pos0] = alt
                s1 = start + (i % 5)
                self.fragment(s1, s1 + 400, subs)
        for i in range(6):
            hap = i % 2
            subs = {g1['pos0']: self.allele(g1, hap), g2['pos0']: self.allele(g2, hap)}
            self.fragment(pos0 - 150 + (i % 5), pos0 + 50 + (i % 5), subs)

        # S15 107501: gHet 60 bp before (same read, 4 fragments) and 500 bp after (mate, 4 fragments); no fragment
        # links the two gHets: 2 blocks (WS of 4) without phase, 1 block (WS of 8) with the phased VCF
        pos0, _, alt = self.snv(107501, 'S15', n_cis=4, n_trans=4, composite_c=2, haplotype_blocks=2,
                                read_backed_blocks=2, mut_hap_alt=4, mut_hap_ref=0, other_hap_ref=4)
        g1 = self.ghet(pos0 - 60, alt_hap=1)
        g2 = self.ghet(pos0 + 500, alt_hap=0)
        for i in range(4):
            hap = i % 2
            subs = {g1['pos0']: self.allele(g1, hap)}
            if hap == 1:
                subs[pos0] = alt
            s1 = pos0 - 65 + (i % 4)
            self.fragment(s1, s1 + 300, subs)
        for i in range(4):
            hap = i % 2
            subs = {g2['pos0']: self.allele(g2, hap)}
            if hap == 1:
                subs[pos0] = alt
            self.fragment(pos0 - 50 + (i % 4), pos0 + 420 + (i % 4), subs)

        # S16 112501: gHet het in NORMAL but hom-ref in CELL's genotype, while the cell's reads show both alleles:
        # unscored by default, 8 concordant fragments with --ghet-sample NORMAL
        pos0, _, alt = self.snv(112501, 'S16', scored=False, ghets_in_window=0, normal_n_cis=8)
        g = self.ghet(pos0 + 40, alt_hap=1, cell_gt='0/0')
        for i in range(8):
            hap = i % 2
            subs = {g['pos0']: self.allele(g, hap)}
            if hap == 1:
                subs[pos0] = alt
            s1 = pos0 - 55 + (i % 40)
            self.fragment(s1, s1 + 300, subs)

    # -- files ----------------------------------------------------------------------------------------------------
    def write(self, outdir):
        os.makedirs(outdir, exist_ok=True)
        with open(os.path.join(outdir, 'ref.fa'), 'w') as f:
            f.write('>%s\n' % CONTIG)
            for i in range(0, LENGTH, 80):
                f.write(self.ref[i:i + 80] + '\n')
        sam = os.path.join(outdir, 'cell.sam')
        with open(sam, 'w') as f:
            f.write('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:%s\tLN:%d\n@RG\tID:rg1\tSM:CELL\n' % (CONTIG, LENGTH))
            f.write('\n'.join(self.sam) + '\n')
        bam = os.path.join(outdir, 'cell.bam')
        subprocess.run(['samtools', 'sort', '-o', bam, sam], check=True)
        subprocess.run(['samtools', 'index', bam], check=True)
        os.remove(sam)

        subprocess.run(['samtools', 'faidx', os.path.join(outdir, 'ref.fa')], check=True)
        header = ['##fileformat=VCFv4.2', '##FILTER=<ID=BadQual,Description="Failed QUAL">',
                  '##INFO=<ID=GNOMAD_COMMON,Number=A,Type=Integer,Description="Common gnomAD allele">', '##contig=<ID=%s,length=%d>' % (CONTIG, LENGTH),
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                  '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">']
        germ = os.path.join(outdir, 'germline.vcf')
        with open(germ, 'w') as f:
            f.write('\n'.join(header) + '\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tCELL\n')
            for pos0 in sorted(self.germline):
                ref, alt, gn, gc = self.germline[pos0]
                f.write('%s\t%d\t.\t%s\t%s\t500\tPASS\t.\tGT:AD\t%s:10,10\t%s:10,10\n' % (CONTIG, pos0 + 1, ref, alt,
                                                                                         gn, gc))
        som = os.path.join(outdir, 'somatic.vcf')
        with open(som, 'w') as f:
            f.write('\n'.join(header) + '\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tCELL\n')
            for rec in sorted(self.somatic):
                pos1, ref, alt = rec[:3]
                filt = rec[3] if len(rec) > 3 else 'PASS'
                info = rec[4] if len(rec) > 4 else '.'
                f.write('%s\t%d\t.\t%s\t%s\t200\t%s\t%s\tGT:AD\t0/0:20,0\t0/1:6,6\n' % (CONTIG, pos1, ref, alt, filt,
                                                                                         info))
        phased = os.path.join(outdir, 'phased.vcf')
        with open(phased, 'w') as f:
            f.write('\n'.join(header[:3]) + '\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tCELL\n')
            for pos0 in sorted(self.phased):
                ref, alt = self.germline[pos0][:2]
                f.write('%s\t%d\t.\t%s\t%s\t.\tPASS\t.\tGT\t%s\t%s\n' % (CONTIG, pos0 + 1, ref, alt,
                                                                       self.phased_normal[pos0], self.phased[pos0]))
        # reference signatures (synthetic): flat, C>T-only, and an excluded column
        import itertools
        channels = ['%s[%s]%s' % (a, t, b) for t in ('C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G') for a in 'ACGT'
                    for b in 'ACGT']
        with open(os.path.join(outdir, 'signatures.tsv'), 'w') as f:
            f.write('channel\tSBSblood\tFLAT\tCT_ONLY\n')
            for i, ch in enumerate(channels):
                f.write('%s\t%g\t%g\t%g\n' % (ch, (i % 7) / 300, 1 / 96, (1 / 16) if 32 <= i < 48 else 0))
        for path in (germ, som, phased):
            subprocess.run(['bgzip', '-f', path], check=True)
            subprocess.run(['tabix', '-f', '-p', 'vcf', path + '.gz'], check=True)
        with open(os.path.join(outdir, 'expected.json'), 'w') as f:
            json.dump(self.expected, f, indent=1)


def main(outdir):
    b = Builder()
    b.build()
    b.write(outdir)


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'fixtures')
