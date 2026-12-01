#!/usr/bin/env python3
"""
Walker 3.0.0: the corrected Walker 2.x. Linked-read evidence for somatic variants in single-cell (PTA) WGS.

Same purpose and outputs as Walker 2.2.0 (VCF FORMAT WS per cell; PTATO uses WS to set each cell's PTAprob cutoff),
with the bugs of 2.2.0 fixed and its linked-read test corrected - nothing more. The extended method (noise model, gHet
QC, haplotype-block pooling, learned artefact model with purity, per-cell classes, burden, QC report) is Dioscuri.

For every somatic candidate that is heterozygous in a cell, Walker collects the read pairs (fragments) that cover the
candidate and a nearby germline heterozygous SNV (gHet), on the same read or on the mate. Per gHet the fragments are
split by haplotype (the gHet allele). Only the haplotype that carries the candidate is evidence, as in LiRA (Bohrson et
al., Nat Genet 2019): a true mutation shows ALT on every fragment of it (REF only at the background rate epsilon), an
artefact on part of them (phi = 0.5); the other haplotype shows REF either way. WS = -10 log10 P(artefact | data)
(equal priors) per informative gHet; the candidate's WS is the mean over its informative gHets. epsilon is estimated
per cell from pairs of gHets linked by the same fragments.

Fixed compared with 2.2.0 (see Dioscuri docs/CHANGES.md, tables A and B): likelihood underflow; bin boundaries; indel
classification; file handles shared across processes; reads at query position 0; reads counted twice; mates never
used; the other haplotype counted as support; base qualities used as counts; asymmetric error rates; uninformative
gHets in the mean; MAPQ-0 / secondary / supplementary / improper reads. PTATO thresholds for this WS: supported
WS >= 10, contradicted WS < 1. --legacy-scoring reproduces the 2.2.0 score (numerically stable) for comparisons.
"""

import argparse
import bisect
import collections
import math
import multiprocessing as mp
import os
import statistics
import sys

import pysam

__version__ = '3.0.0'

# ---------------------------------------------------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------------------------------------------------
CIGAR_MATCH = (0, 7, 8)     # M, =, X
CIGAR_INS = 1
CIGAR_DEL = 2
CIGAR_REFSKIP = 3
CIGAR_SOFTCLIP = 4
CIGAR_HARDCLIP = 5

# Somatic allele classes (lower case) and gHet allele classes (upper case)
S_REF, S_ALT, S_OTHER = 'r', 'a', 'o'
G_REF, G_ALT, G_OTHER = 'R', 'A', 'O'

# Walker 2.x scoring (used with --legacy-scoring): probability of a "trans" observation under M_cis, M_fp, M_trans
LEGACY_PROBS = (1e-3, 0.5, 0.9)

MAX_POS = 2 ** 31 - 1

# Worker state (set by worker_init in every process)
CFG = None
STATE = None


# ---------------------------------------------------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------------------------------------------------
def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog='walker.py',
        description='Walker %s (corrected Walker 2.x): linked-read evidence for somatic variants in single PTA cells; '
                    'scores how well each variant is explained by a mutation on one haplotype.' % __version__)
    io = p.add_argument_group('input / output')
    io.add_argument('-g', '--germline', required=True, help='Germline VCF (bgzipped, indexed) with the gHets')
    io.add_argument('-s', '--somatic', required=True, help='Somatic candidate VCF (bgzipped, indexed)')
    io.add_argument('-b', '--bam', action='append', nargs='*', required=True,
                    help='BAM file(s); the read-group SM tag links a BAM to a VCF sample (repeatable)')
    io.add_argument('-o', '--output', required=True, help='Output prefix')
    io.add_argument('-f', '--format', action='append', nargs='*', choices=['vcf', 'bed', 'txt'],
                    help='Output formats (repeatable; default vcf). <prefix>.walker.qc.tsv is always written')
    io.add_argument('-t', '--threads', type=int, default=8, help='Worker processes (default 8)')
    io.add_argument('--sample', action='append', default=None,
                    help='Score only this sample (repeatable). Default: every VCF sample with a BAM')
    io.add_argument('--ghet-sample', default=None,
                    help='Sample whose genotype defines the gHets (default: the scored cell itself, as in 2.2.0; '
                         'PTATO: the normal)')
    io.add_argument('--bin-size', type=int, default=10_000_000, help='Bin size for parallel processing (default 1e7)')
    rd = p.add_argument_group('read selection')
    rd.add_argument('--min-mapq', type=int, default=20, help='Minimum mapping quality (default 20; 2.2.0: 0)')
    rd.add_argument('--min-bq', type=int, default=20,
                    help='Minimum base quality at the somatic and gHet position (default 20; 2.2.0: 0)')
    rd.add_argument('--max-insert', type=int, default=1000,
                    help='Window (bp) around a site in which mates and gHets are searched (default 1000)')
    rd.add_argument('--no-mate-linkage', action='store_true',
                    help='Only link a variant and a gHet on the same read (2.2.0 behaviour)')
    rd.add_argument('--include-improper-pairs', action='store_true',
                    help='Also use reads that are not in a proper pair (2.2.0 behaviour)')
    sc = p.add_argument_group('scoring')
    sc.add_argument('--epsilon', default='auto',
                    help="Background discordance: 'auto' (estimated per cell from gHet pairs; default) or a number")
    sc.add_argument('--epsilon-fixed', type=float, default=1e-3,
                    help='Fallback epsilon and comparison score WS_fixed_epsilon (default 0.001)')
    sc.add_argument('--epsilon-min', type=float, default=1e-4, help='Lower bound of the estimated epsilon')
    sc.add_argument('--epsilon-max', type=float, default=0.2, help='Upper bound of the estimated epsilon')
    sc.add_argument('--epsilon-stride', type=int, default=10,
                    help='Use every n-th gHet as the left member of gHet pairs for the epsilon estimate (default 10)')
    sc.add_argument('--epsilon-min-fragments', type=int, default=4,
                    help='Minimum fragments linking a gHet pair to use the pair (default 4)')
    sc.add_argument('--epsilon-min-pairs', type=int, default=100,
                    help='Minimum usable gHet pairs; fewer -> fall back to --epsilon-fixed (default 100)')
    sc.add_argument('--epsilon-max-pair-discordance', type=float, default=0.3,
                    help='Pairs with a higher minor-combination fraction are excluded from the estimate (default 0.3)')
    sc.add_argument('--artefact-fraction', type=float, default=0.5,
                    help='Fraction of the mutated haplotype\'s copies carrying an artefact (default 0.5, as LiRA)')
    sc.add_argument('--legacy-scoring', action='store_true',
                    help='Walker 2.2.0 scoring: base qualities as counts, probabilities 1e-3/0.5/0.9, uninformative '
                         'gHets in the mean (numerically stable); for comparisons only')
    p.add_argument('-v', '--version', action='version', version='v' + __version__)
    args = p.parse_args(argv)
    args.bam = [x for group in args.bam for x in group]
    args.format = sorted({x for group in (args.format or [['vcf']]) for x in group})
    if args.epsilon != 'auto':
        try:
            args.epsilon = float(args.epsilon)
        except ValueError:
            p.error("--epsilon must be 'auto' or a number")
        if not 0 < args.epsilon < 0.5:
            p.error('--epsilon must be between 0 and 0.5')
    if not 0 < args.artefact_fraction < 1:
        p.error('--artefact-fraction must be between 0 and 1')
    if not 0 < args.epsilon_fixed < 0.5:
        p.error('--epsilon-fixed must be between 0 and 0.5')
    if args.threads < 1 or args.bin_size < 1 or args.epsilon_stride < 1:
        p.error('--threads, --bin-size and --epsilon-stride must be positive')
    return args


# ---------------------------------------------------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------------------------------------------------
def log10_sum_exp(values):
    m = max(values)
    return m + math.log10(sum(10.0 ** (v - m) for v in values))


def phred_not_fp(lp_cis, lp_trans, lp_fp):
    """Phred-scaled posterior probability (equal priors) that the data are not explained by M_fp."""
    ws = -10.0 * (lp_fp - log10_sum_exp((lp_cis, lp_trans, lp_fp)))
    return ws if ws > 0 else 0.0


def _discordance_loglik(conc, disc, eps, w=0.0, q=None):
    """log10 P(conc concordant, disc discordant fragments) when a fragment is discordant at eps on a clean locus and
    at q on a noisy locus, the locus being noisy with probability w (w = 0: plain binomial; coefficient left out)."""
    clean = conc * math.log10(1.0 - eps) + disc * math.log10(eps)
    if not w or q is None:
        return clean
    noisy = conc * math.log10(1.0 - q) + disc * math.log10(q)
    return log10_sum_exp((math.log10(1.0 - w) + clean, math.log10(w) + noisy))


def ws_haplotype(a0, r0, a1, r1, eps, phi=0.5, w=0.0, q=None):
    """
    Walker 3 score of one haplotype block (or one gHet, its two alleles = the two haplotypes) from the fragments per
    haplotype: a = somatic ALT, r = somatic REF. For each orientation (haplotype h mutated, the other not) two models
    with equal priors:
        true h     : ALT on h at 1 - eps, REF on h at eps
        artefact h : ALT on h at phi (the fraction of h's copies carrying the artefact), REF at 1 - phi
    and in both the other haplotype carries ALT at eps only. The other haplotype's fragments are therefore equally
    likely under both models of an orientation and carry no evidence (as in LiRA, where only the mutated haplotype's
    reads count: composite coverage = its ALT reads, discordant = its REF reads).
    Noise mixture (w > 0): a fragment is discordant at eps on a clean locus and at q on a noisy locus (PTA chimeras,
    locally disturbed amplification), the locus being noisy with probability w; applied to the true model of h and to
    the other haplotype (so that it still cancels).
    Only orientations whose mutated haplotype carries at least one ALT fragment are scored: the candidate was called
    from ALT reads, so "mutation on the haplotype without ALT, every ALT fragment an error" is not an explanation
    (scoring it lifted weak evidence towards WS 3 and made WS non-monotonic in the ALT count). With ALT fragments on
    both haplotypes both orientations are scored. No ALT fragment at all: WS 0.
    WS = -10 log10 P(artefact | data).
    """
    l_phi, l_nphi = math.log10(phi), math.log10(1.0 - phi)
    lt, lf = [], []
    for am, rm, ao, ro in ((a0, r0, a1, r1), (a1, r1, a0, r0)):
        if am <= 0:
            continue
        other = _discordance_loglik(ro, ao, eps, w, q)
        lt.append(_discordance_loglik(am, rm, eps, w, q) + other)
        lf.append(am * l_phi + rm * l_nphi + other)
    if not lt:
        return 0.0
    ws = -10.0 * (log10_sum_exp(lf) - log10_sum_exp(lt + lf))
    return ws if ws > 0 else 0.0


def mutated_haplotype(a0, r0, a1, r1):
    """(ALT, REF) on the haplotype carrying the variant (more ALT; tie: fewer REF) and (ALT, REF) on the other."""
    if (a1, -r1) > (a0, -r0):
        return (a1, r1), (a0, r0)
    return (a0, r0), (a1, r1)


def ws_legacy(w_cis, w_trans):
    """Walker 2.x score of one gHet (base-quality weights; the binomial coefficient cancels and is left out)."""
    p_cis, p_fp, p_trans = LEGACY_PROBS
    lp_cis = w_trans * math.log10(p_cis) + w_cis * math.log10(1 - p_cis)
    lp_fp = w_trans * math.log10(p_fp) + w_cis * math.log10(1 - p_fp)
    lp_trans = w_trans * math.log10(p_trans) + w_cis * math.log10(1 - p_trans)
    return phred_not_fp(lp_cis, lp_trans, lp_fp)


def wilson_interval(k, n, z=1.96):
    if n == 0:
        return (float('nan'), float('nan'))
    phat = k / n
    denom = 1 + z * z / n
    centre = (phat + z * z / (2 * n)) / denom
    half = z * math.sqrt(phat * (1 - phat) / n + z * z / (4 * n * n)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


# ---------------------------------------------------------------------------------------------------------------------
# Reads and alleles
# ---------------------------------------------------------------------------------------------------------------------
def is_het(gt):
    if gt is None:
        return False
    alleles = [a for a in gt if a is not None]
    return len(alleles) >= 2 and len(set(alleles)) > 1


def read_ok(read, cfg):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail or read.is_duplicate:
        return False
    if read.mapping_quality < cfg['min_mapq']:
        return False
    if read.is_paired and not cfg['include_improper_pairs']:
        if not read.is_proper_pair or read.mate_is_unmapped or read.reference_id != read.next_reference_id:
            return False
    return True


class ReadView:
    """A read with a lazily built reference->query position map."""
    __slots__ = ('read', 'start', 'end', '_qmap')

    def __init__(self, read):
        self.read = read
        self.start = read.reference_start
        self.end = read.reference_end
        self._qmap = None

    def covers(self, pos0):
        return self.start <= pos0 < self.end

    def qpos(self, pos0):
        if self._qmap is None:
            self._qmap = {r: q for q, r in self.read.get_aligned_pairs(matches_only=True)}
        return self._qmap.get(pos0)

    def base(self, pos0, min_bq):
        """(base, base quality) at a reference position, or None (not aligned there / low quality)."""
        q = self.qpos(pos0)
        seq = self.read.query_sequence
        if q is None or seq is None:
            return None
        quals = self.read.query_qualities
        bq = quals[q] if quals is not None else 0
        if bq < min_bq:
            return None
        return seq[q], bq

    def indel_after(self, pos0, min_bq):
        """
        (indel length, base quality) for the event directly after reference position pos0: >0 insertion, <0 deletion,
        0 none; None when the read does not align pos0, the base quality is low, or the read ends / is clipped at pos0
        (the event after pos0 cannot be seen).
        """
        rpos = self.start
        qpos = 0
        ops = self.read.cigartuples
        quals = self.read.query_qualities
        for i, (op, length) in enumerate(ops):
            if op in CIGAR_MATCH:
                if rpos <= pos0 < rpos + length:
                    q = qpos + (pos0 - rpos)
                    bq = quals[q] if quals is not None else 0
                    if bq < min_bq:
                        return None
                    if pos0 < rpos + length - 1:
                        return 0, bq
                    if i + 1 >= len(ops):
                        return None
                    nop, nlen = ops[i + 1]
                    if nop == CIGAR_INS:
                        return nlen, bq
                    if nop == CIGAR_DEL:
                        return -nlen, bq
                    if nop in (CIGAR_SOFTCLIP, CIGAR_HARDCLIP, CIGAR_REFSKIP):
                        return None
                    return 0, bq
                rpos += length
                qpos += length
            elif op in (CIGAR_INS, CIGAR_SOFTCLIP):
                qpos += length
            elif op in (CIGAR_DEL, CIGAR_REFSKIP):
                if rpos <= pos0 < rpos + length:
                    return None
                rpos += length
        return None


def combine(observations, other):
    """Combine the observations of both mates of a fragment: one class if they agree, otherwise 'other'."""
    classes = {c for c, _ in observations}
    bq = max(q for _, q in observations)
    if len(classes) == 1:
        return observations[0][0], bq
    return other, bq


def somatic_class(view, var, min_bq):
    if var['is_snv']:
        b = view.base(var['pos0'], min_bq)
        if b is None:
            return None
        base, bq = b
        if base == var['ref']:
            return S_REF, bq
        if base == var['alt']:
            return S_ALT, bq
        return S_OTHER, bq
    b = view.indel_after(var['pos0'], min_bq)
    if b is None:
        return None
    length, bq = b
    if length == 0:
        return S_REF, bq
    if length == var['indel_len']:
        return S_ALT, bq
    return S_OTHER, bq


def ghet_class(view, ghet, min_bq):
    b = view.base(ghet[0], min_bq)
    if b is None:
        return None
    base, bq = b
    if base == ghet[1]:
        return G_REF, bq
    if base == ghet[2]:
        return G_ALT, bq
    return G_OTHER, bq


# ---------------------------------------------------------------------------------------------------------------------
# Data access (one set of open files per worker process)
# ---------------------------------------------------------------------------------------------------------------------
def worker_init(cfg):
    global CFG, STATE
    CFG = cfg
    STATE = {
        'bams': {cell: [pysam.AlignmentFile(path, 'rb') for path in paths] for cell, paths in cfg['cell_bams'].items()},
        'germline': pysam.VariantFile(cfg['germline']),
        'somatic': pysam.VariantFile(cfg['somatic']),
        'phased': [],
    }


def fetch_fragments(cell, chrom, start0, end0):
    """Reads overlapping [start0, end0) that pass the filters, grouped by read name: {qname: [ReadView, ...]}."""
    frags = collections.defaultdict(list)
    for bam in STATE['bams'][cell]:
        try:
            it = bam.fetch(chrom, max(0, start0), max(1, end0))
        except ValueError:
            continue
        for read in it:
            if read_ok(read, CFG):
                frags[read.query_name].append(ReadView(read))
    return frags


class GhetIndex:
    """Germline het SNVs of one sample in a region: sorted positions (0-based) and (pos0, ref, alt) tuples."""

    def __init__(self, sample, chrom, start0, end0):
        self.pos = []
        self.items = []
        try:
            it = STATE['germline'].fetch(chrom, max(0, start0), min(end0, MAX_POS))
        except ValueError:
            return
        for rec in it:
            if rec.alts is None or len(rec.alts) != 1 or len(rec.ref) != 1 or len(rec.alts[0]) != 1:
                continue
            if not is_het(rec.samples[sample]['GT']):
                continue
            pos0 = rec.pos - 1
            if self.pos and pos0 == self.pos[-1]:
                continue
            self.pos.append(pos0)
            self.items.append((pos0, rec.ref.upper(), rec.alts[0].upper()))

    def between(self, lo, hi):
        """gHets with lo <= pos0 < hi."""
        return self.items[bisect.bisect_left(self.pos, lo):bisect.bisect_left(self.pos, hi)]

    def nearest_distance(self, pos0, exclude):
        i = bisect.bisect_left(self.pos, pos0)
        best = None
        for j in range(max(0, i - 2), min(len(self.pos), i + 3)):
            if self.pos[j] in exclude:
                continue
            d = abs(self.pos[j] - pos0)
            best = d if best is None or d < best else best
        # look further if the neighbours were all excluded
        if best is None:
            for j in range(len(self.pos)):
                if self.pos[j] not in exclude:
                    d = abs(self.pos[j] - pos0)
                    best = d if best is None or d < best else best
        return best


def phased_genotypes(cell, chrom, start0, end0):
    """
    {pos0: (gt tuple, ref, alt)}: phased biallelic SNV genotypes from the optional phased VCF(s), of the gHet sample
    (e.g. the normal; its genotypes are the most reliable) or, if that sample is not in a file, of the cell.
    """
    out = {}
    for vf in STATE['phased']:
        sample = ghet_sample_of(cell) if ghet_sample_of(cell) in vf.header.samples else cell
        if sample not in vf.header.samples:
            continue
        try:
            it = vf.fetch(chrom, max(0, start0), min(end0, MAX_POS))
        except ValueError:
            continue
        for rec in it:
            if rec.alts is None or len(rec.alts) != 1 or len(rec.ref) != 1 or len(rec.alts[0]) != 1:
                continue
            call = rec.samples[sample]
            gt = call['GT']
            if not call.phased or not is_het(gt):
                continue
            out[rec.pos - 1] = (tuple(gt), rec.ref.upper(), rec.alts[0].upper())
    return out


def ghet_sample_of(cell):
    return CFG['ghet_sample'] or cell


# ---------------------------------------------------------------------------------------------------------------------
# Pass 1: background discordance epsilon per cell from gHet pairs
# ---------------------------------------------------------------------------------------------------------------------
def epsilon_bin(task):
    chrom, bin_start, bin_end = task
    w = CFG['max_insert']
    min_bq = CFG['min_bq']
    out = {}
    for cell in CFG['cells']:
        ghets = GhetIndex(ghet_sample_of(cell), chrom, bin_start - 1 - w, bin_end + w + 1)
        in_bin = [g for g in ghets.items if bin_start - 1 <= g[0] <= bin_end - 1]
        sampled = in_bin[::CFG['epsilon_stride']]
        pairs = {}
        for g1 in sampled:
            frags = fetch_fragments(cell, chrom, g1[0] - w, g1[0] + w + 1)
            for views in frags.values():
                obs1 = []
                carriers = []
                for v in views:
                    if v.covers(g1[0]):
                        o = ghet_class(v, g1, min_bq)
                        if o is not None:
                            obs1.append(o)
                            carriers.append(v)
                if not obs1:
                    continue
                a1, _ = combine(obs1, G_OTHER)
                if a1 == G_OTHER:
                    continue
                pool = views if CFG['mate_linkage'] else carriers
                hi = max(v.end for v in pool)
                for g2 in ghets.between(g1[0] + 1, hi):
                    obs2 = [o for o in (ghet_class(v, g2, min_bq) for v in pool if v.covers(g2[0])) if o is not None]
                    if not obs2:
                        continue
                    a2, _ = combine(obs2, G_OTHER)
                    if a2 == G_OTHER:
                        continue
                    key = (g1[0], g2[0])
                    if key not in pairs:
                        pairs[key] = {'RR': 0, 'RA': 0, 'AR': 0, 'AA': 0}
                    pairs[key][a1 + a2] += 1
        phase = phased_genotypes(cell, chrom, bin_start - 1 - w, bin_end + w + 1) if STATE['phased'] else {}
        alleles = {g[0]: (g[1], g[2]) for g in ghets.items}
        rows = []
        for (p1, p2), c in sorted(pairs.items()):
            shapeit = None
            if p1 in phase and p2 in phase and phase[p1][1:] == alleles.get(p1) and phase[p2][1:] == alleles.get(p2):
                # ALT alleles on the same haplotype (0|1 + 0|1 or 1|0 + 1|0) -> diagonal (RR/AA) expected
                shapeit = 'diag' if phase[p1][0] == phase[p2][0] else 'anti'
            rows.append((chrom, p1 + 1, p2 + 1, c['RR'], c['RA'], c['AR'], c['AA'], shapeit))
        out[cell] = rows
    return out


def classify_pair(row, cfg):
    """Return (status, total, minor, majority) for one gHet pair row."""
    _, _, _, rr, ra, ar, aa, _ = row
    total = rr + ra + ar + aa
    diag, anti = rr + aa, ra + ar
    majority = 'diag' if diag >= anti else 'anti'
    minor = min(diag, anti)
    if total < cfg['epsilon_min_fragments']:
        return 'few_fragments', total, minor, majority
    maj_cells = (rr, aa) if majority == 'diag' else (ra, ar)
    if min(maj_cells) == 0:
        return 'one_haplotype', total, minor, majority
    if minor / total > cfg['epsilon_max_pair_discordance']:
        return 'high_discordance', total, minor, majority
    return 'usable', total, minor, majority


def estimate_epsilon(rows, cfg):
    stats = collections.Counter()
    k = n = raw_k = raw_n = 0
    phase_agree = phase_n = 0
    for row in rows:
        status, total, minor, majority = classify_pair(row, cfg)
        stats[status] += 1
        if status in ('usable', 'high_discordance'):
            raw_k += minor
            raw_n += total
        if status == 'usable':
            k += minor
            n += total
            if row[7] is not None:
                phase_n += 1
                phase_agree += int(row[7] == majority)
    res = {
        'pairs_total': len(rows), 'pairs_usable': stats['usable'], 'pairs_few_fragments': stats['few_fragments'],
        'pairs_one_haplotype': stats['one_haplotype'], 'pairs_high_discordance': stats['high_discordance'],
        'minor_fragments': k, 'pair_fragments': n,
        'raw_discordance': raw_k / raw_n if raw_n else float('nan'),
        'phase_pairs_compared': phase_n,
        'phase_agreement': phase_agree / phase_n if phase_n else float('nan'),
    }
    lo, hi = wilson_interval(k, n)
    res['ci_low'], res['ci_high'] = lo, hi
    res['estimate'] = (k + 0.5) / (n + 1) if n else float('nan')
    if cfg['epsilon'] != 'auto':
        res['epsilon'], res['status'] = cfg['epsilon'], 'fixed (--epsilon)'
    elif stats['usable'] < cfg['epsilon_min_pairs']:
        res['epsilon'], res['status'] = cfg['epsilon_fixed'], 'fallback (%d usable pairs < %d)' % (
            stats['usable'], cfg['epsilon_min_pairs'])
    else:
        res['epsilon'] = min(max(res['estimate'], cfg['epsilon_min']), cfg['epsilon_max'])
        res['status'] = 'estimated'
    return res


# ---------------------------------------------------------------------------------------------------------------------
# Pass 2: score the somatic candidates
# ---------------------------------------------------------------------------------------------------------------------
def score_variant(var, cell, ghets, eps):
    """Score one candidate in one cell with the cell's epsilon. Returns the result dict written to the txt/VCF."""
    w = CFG['max_insert']
    min_bq = CFG['min_bq']
    pos0 = var['pos0']
    span = set(range(pos0, pos0 + len(var['ref'])))
    candidates = [g for g in ghets.between(pos0 - w, pos0 + w + 1) if g[0] not in span]
    nearest = ghets.nearest_distance(pos0, span)
    result = {'nearest_ghet': nearest, 'ghets_in_window': len(candidates)}
    per_ghet = collections.OrderedDict()
    frag_ghets, frag_ghets_same_read = {}, {}   # qname -> gHets with an informative observation (on the carrier)
    units = []          # gHet alleles per fragment (per read without mate linkage), for read-backed phase / gHet QC
    evidence = []       # (qname, somatic class, {gpos: gHet class}) per fragment covering the candidate
    if candidates:
        cand_pos = [g[0] for g in candidates]
        frags = fetch_fragments(cell, var['chrom'], pos0 - w, pos0 + w + 1)
        for qname, views in frags.items():
            obs_by_view = {}
            for v in views:
                lo_i, hi_i = bisect.bisect_left(cand_pos, v.start), bisect.bisect_left(cand_pos, v.end)
                obs_by_view[id(v)] = {g[0]: o for g, o in ((g, ghet_class(v, g, min_bq))
                                                         for g in candidates[lo_i:hi_i]) if o is not None}

            def alleles_of(pool):
                merged = collections.defaultdict(list)
                for v in pool:
                    for gpos, o in obs_by_view[id(v)].items():
                        merged[gpos].append(o)
                return {gpos: combine(obs, G_OTHER) for gpos, obs in merged.items()}

            for unit in ([views] if CFG['mate_linkage'] else [[v] for v in views]):
                al = {g: a for g, (a, _) in alleles_of(unit).items() if a != G_OTHER}
                if len(al) >= 2:
                    units.append(al)
            som = []
            for v in views:
                if v.covers(pos0):
                    o = somatic_class(v, var, min_bq)
                    if o is not None:
                        som.append((v, o))
            if not som:
                continue
            s_cls, s_bq = combine([o for _, o in som], S_OTHER)
            carriers = [v for v, _ in som]
            pool = views if CFG['mate_linkage'] else carriers
            carrier_obs = alleles_of(carriers)
            pool_obs = alleles_of(pool)
            evidence.append((qname, s_cls, {g: a for g, (a, _) in pool_obs.items()}))
            for gpos, (g_cls, g_bq) in pool_obs.items():
                if gpos not in per_ghet:
                    per_ghet[gpos] = {'n_cis': 0, 'n_trans': 0, 'n_other': 0, 'w_cis': 0, 'w_trans': 0, 'w_other': 0,
                                      'Rr': 0, 'Ra': 0, 'Ar': 0, 'Aa': 0}
                c = per_ghet[gpos]
                weight = g_bq + s_bq
                if s_cls == S_OTHER or g_cls == G_OTHER:
                    c['n_other'] += 1
                    c['w_other'] += weight
                    continue
                c[g_cls + s_cls] += 1
                if (g_cls == G_REF) == (s_cls == S_REF):
                    c['n_cis'] += 1
                    c['w_cis'] += weight
                else:
                    c['n_trans'] += 1
                    c['w_trans'] += weight
                frag_ghets.setdefault(qname, set()).add(gpos)
                if gpos in carrier_obs:
                    frag_ghets_same_read.setdefault(qname, set()).add(gpos)

    phi = CFG['artefact_fraction']
    eps_fixed = CFG['epsilon_fixed']
    scores, scores_fixed = [], []
    n_cis = n_trans = n_other = g_alt = g_ref = 0
    details = []
    for gpos0, c in per_ghet.items():
        n_cis += c['n_cis']
        n_trans += c['n_trans']
        n_other += c['n_other']
        # the gHet's REF allele = haplotype 0, its ALT allele = haplotype 1
        informative = c['Ra'] + c['Aa'] > 0
        if informative:
            (ma, mr), _ = mutated_haplotype(c['Ra'], c['Rr'], c['Aa'], c['Ar'])
            g_alt += ma
            g_ref += mr
        if CFG['legacy_scoring']:
            s = ws_legacy(c['w_cis'], c['w_trans'])
            scores.append(s)
            scores_fixed.append(s)
        elif informative:
            s = ws_haplotype(c['Ra'], c['Rr'], c['Aa'], c['Ar'], eps, phi)
            scores.append(s)
            scores_fixed.append(ws_haplotype(c['Ra'], c['Rr'], c['Aa'], c['Ar'], eps_fixed, phi))
        else:
            s = None
        details.append('%d:Ra%d,Rr%d,Aa%d,Ar%d,o%d:%s' % (gpos0 + 1, c['Ra'], c['Rr'], c['Aa'], c['Ar'], c['n_other'],
                                                        '.' if s is None else '%.4g' % s))
    inf_frags, same_read_frags = set(frag_ghets), set(frag_ghets_same_read)
    result.update({
        'WS': statistics.mean(scores) if scores else None,
        'WS_fixed': statistics.mean(scores_fixed) if scores_fixed else None,
        'WS_min': min(scores) if scores else None,
        'ghets_linked': len(per_ghet),
        'ghets_informative': sum(1 for c in per_ghet.values() if c['Ra'] + c['Aa'] > 0),
        'fragments': len(inf_frags), 'same_read_fragments': len(same_read_frags),
        'mate_only_fragments': len(inf_frags - same_read_frags),
        'n_cis': n_cis, 'n_trans': n_trans, 'n_other': n_other, 'mut_hap_alt': g_alt, 'mut_hap_ref': g_ref,
        'discordant_fraction': g_ref / (g_alt + g_ref) if g_alt + g_ref else None,
        'details': ';'.join(details) if details else '.',
    })
    return result


def score_bin(task):
    chrom, bin_start, bin_end = task
    w = CFG['max_insert']
    ghet_cache = {}
    results = []
    for rec in iter_bin_records(STATE['somatic'], chrom, bin_start, bin_end):
        var = variant_info(rec)
        per_cell = {}
        for cell in CFG['cells']:
            call = rec.samples[cell]
            if var['kind'] is None or not is_het(call['GT']):
                continue
            gs = ghet_sample_of(cell)
            if gs not in ghet_cache:
                ghet_cache[gs] = GhetIndex(gs, chrom, bin_start - 1 - 2 * w, bin_end + 2 * w + 1)
            res = score_variant(var, cell, ghet_cache[gs], CFG['epsilon_by_cell'][cell])
            res['kind'] = var['kind']
            res['vaf'] = None
            if 'AD' in rec.format:
                ad = call['AD']
                if ad is not None and len(ad) > 1 and None not in ad[:2] and sum(a for a in ad if a) > 0:
                    res['vaf'] = ad[1] / sum(a for a in ad if a)
            per_cell[cell] = res
        results.append(((rec.pos, rec.ref, rec.alts), per_cell))
    return results


# ---------------------------------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------------------------------
def variant_info(rec):
    ref = rec.ref.upper()
    alt = rec.alts[0].upper() if rec.alts else None
    info = {'chrom': rec.chrom, 'pos': rec.pos, 'pos0': rec.pos - 1, 'ref': ref, 'alt': alt}
    if alt is None or alt.startswith('<') or '*' in alt or '[' in alt or ']' in alt:
        info['kind'] = None
        return info
    info['is_snv'] = len(ref) == 1 and len(alt) == 1
    if info['is_snv']:
        info['kind'] = 'SNV'
    elif len(ref) == len(alt):
        info['kind'] = None          # MNV: not scored
    else:
        info['kind'] = 'indel'
        info['indel_len'] = len(alt) - len(ref)
    return info


def iter_bin_records(vf, chrom, bin_start, bin_end):
    """Records with bin_start <= POS <= bin_end (1-based), each record in exactly one bin."""
    try:
        it = vf.fetch(chrom, bin_start - 1, bin_end)
    except ValueError:
        return
    for rec in it:
        if bin_start <= rec.pos <= bin_end:
            yield rec


def make_bins(contigs, lengths, bin_size):
    bins = []
    for contig in contigs:
        length = lengths.get(contig) or MAX_POS
        start = 1
        while start <= length:
            end = min(start + bin_size - 1, length)
            bins.append((contig, start, end))
            start = end + 1
        if bins and bins[-1][0] == contig:
            bins[-1] = (contig, bins[-1][1], MAX_POS)   # keep records beyond the declared contig length
    return bins


def run_tasks(func, tasks, cfg, threads):
    if threads == 1 or len(tasks) <= 1:
        worker_init(cfg)
        for t in tasks:
            yield func(t)
        return
    ctx = mp.get_context('fork') if 'fork' in mp.get_all_start_methods() and sys.platform != 'darwin' \
        else mp.get_context('spawn')
    with ctx.Pool(processes=min(threads, len(tasks)), initializer=worker_init, initargs=(cfg,)) as pool:
        for r in pool.imap(func, tasks, chunksize=1):
            yield r


def bam_samples(paths):
    out = collections.OrderedDict()
    for path in paths:
        with pysam.AlignmentFile(path, 'rb') as bam:
            rgs = bam.header.to_dict().get('RG', [])
            names = sorted({rg['SM'] for rg in rgs if 'SM' in rg})
            if not names:
                sys.exit('walker: no read group with an SM tag in %s' % path)
            if len(names) > 1:
                sys.exit('walker: more than one SM tag in %s (%s)' % (path, ', '.join(names)))
            out.setdefault(names[0], []).append(os.path.abspath(path))
    return out


def contig_order(vcf_path, header):
    with pysam.TabixFile(vcf_path) as tbx:
        present = list(tbx.contigs)
    order = {c: i for i, c in enumerate(header.contigs)}
    return sorted(present, key=lambda c: (order.get(c, len(order)), present.index(c)))


def fmt(x, digits=6):
    if x is None:
        return 'NA'
    if isinstance(x, float):
        if math.isnan(x):
            return 'NA'
        return '%.*g' % (digits, x)
    return str(x)


# ---------------------------------------------------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------------------------------------------------
TXT_COLUMNS = ['sample', 'chrom', 'pos', 'ref', 'alt', 'type', 'WS', 'WS_min', 'WS_fixed_epsilon', 'ghets_in_window',
               'ghets_linked', 'ghets_informative', 'fragments', 'same_read_fragments', 'mate_only_fragments', 'n_cis',
               'n_trans', 'n_other', 'mut_hap_alt', 'mut_hap_ref', 'discordant_fraction', 'nearest_ghet_bp', 'vaf',
               'ghets']


def add_header_lines(header, cfg, eps_res):
    header.add_line('##walkerVersion=%s' % __version__)
    header.add_line('##walkerCommand=%s' % ' '.join(cfg['argv']))
    for cell in cfg['cells']:
        e = eps_res[cell]
        header.add_line('##walkerEpsilon=<Sample=%s,Epsilon=%s,Status="%s",UsablePairs=%d>' % (
            cell, fmt(e['epsilon']), e['status'], e['pairs_usable']))
    defs = [
        ('WS', '1', 'Float', 'Walker score: phred-scaled probability that the linked reads are not explained by an '
                             'artefact on half of the haplotype\'s copies (mean over informative gHets; corrected '
                             'Walker 3.0.0)'),
        ('WSN', '1', 'Integer', 'Walker: number of informative gHets'),
        ('WSF', '1', 'Integer', 'Walker: number of informative fragments (read pairs)'),
        ('WSD', '1', 'Float', 'Walker: discordant fraction (REF fragments on the mutated haplotype / all fragments on '
                              'it)'),
    ]
    for fid, num, typ, desc in defs:
        if fid not in header.formats:
            header.formats.add(fid, num, typ, desc)


def write_outputs(cfg, bins, eps_res, pair_rows):
    prefix, formats = cfg['output'], cfg['formats']
    vf_in = pysam.VariantFile(cfg['somatic'])
    add_header_lines(vf_in.header, cfg, eps_res)
    vcf_out = pysam.VariantFile(prefix + '.walker.vcf', 'w', header=vf_in.header) if 'vcf' in formats else None
    bed_out = open(prefix + '.walker.bed', 'w', encoding='utf-8') if 'bed' in formats else None
    txt_out = open(prefix + '.walker.txt', 'w', encoding='utf-8') if 'txt' in formats else None
    if txt_out:
        txt_out.write('\t'.join(TXT_COLUMNS) + '\n')
    rows = collections.defaultdict(list)
    n_in = n_out = 0
    for (chrom, bs, be), results in zip(bins, run_tasks(score_bin, bins, dict(cfg), cfg['threads'])):
        records = list(iter_bin_records(vf_in, chrom, bs, be))
        if len(records) != len(results):
            sys.exit('walker: internal error, record count mismatch in %s:%d-%d' % (chrom, bs, be))
        for rec, (key, per_cell) in zip(records, results):
            if key != (rec.pos, rec.ref, rec.alts):
                sys.exit('walker: internal error, record order mismatch at %s:%d' % (chrom, rec.pos))
            n_in += 1
            for cell, res in per_cell.items():
                rows[cell].append(res)
                alt = rec.alts[0] if rec.alts else '.'
                if res['WS'] is not None:
                    if vcf_out:
                        call = rec.samples[cell]
                        call['WS'] = round(res['WS'], 4)
                        call['WSN'] = res['ghets_informative']
                        call['WSF'] = res['fragments']
                        if res['discordant_fraction'] is not None:
                            call['WSD'] = round(res['discordant_fraction'], 4)
                    if bed_out:
                        bed_out.write('%s\t%d\t%d\t%s\t%s\n' % (chrom, rec.pos - 1, rec.pos, cell, fmt(res['WS'])))
                if txt_out:
                    txt_out.write('\t'.join([cell, chrom, str(rec.pos), rec.ref, alt, res['kind']] + [
                        fmt(res[k]) for k in ('WS', 'WS_min', 'WS_fixed', 'ghets_in_window', 'ghets_linked',
                                              'ghets_informative', 'fragments', 'same_read_fragments',
                                              'mate_only_fragments', 'n_cis', 'n_trans', 'n_other', 'mut_hap_alt',
                                              'mut_hap_ref', 'discordant_fraction', 'nearest_ghet', 'vaf')]
                        + [res['details']]) + '\n')
            if vcf_out:
                vcf_out.write(rec)
                n_out += 1
    total = sum(1 for _ in pysam.VariantFile(cfg['somatic']))
    if n_in != total or (vcf_out and n_out != total):
        sys.exit('walker: internal error, %d input records but %d processed / %d written' % (total, n_in, n_out))
    for f in (vcf_out, bed_out, txt_out):
        if f:
            f.close()
    if 'txt' in formats:
        with open(prefix + '.walker.pairs.txt', 'w', encoding='utf-8') as out:
            out.write('sample\tchrom\tpos1\tpos2\tRR\tRA\tAR\tAA\tstatus\n')
            for cell in cfg['cells']:
                for row in pair_rows[cell]:
                    out.write('\t'.join([cell] + [fmt(x) for x in row[:7]] + [classify_pair(row, cfg)[0]]) + '\n')
    return rows, total


def write_qc_tsv(cfg, eps_res, rows):
    """epsilon and the WS classes (PTATO thresholds: supported >= 10, contradicted < 1) per cell and variant type."""
    with open(cfg['output'] + '.walker.qc.tsv', 'w', encoding='utf-8') as out:
        out.write('sample\tmetric\tvalue\n')
        for cell in cfg['cells']:
            e = eps_res[cell]
            m = collections.OrderedDict([('walker_version', __version__), ('epsilon', e['epsilon']),
                                         ('epsilon_status', e['status']), ('epsilon_estimate', e['estimate']),
                                         ('epsilon_ci_low', e['ci_low']), ('epsilon_ci_high', e['ci_high']),
                                         ('ghet_pairs_total', e['pairs_total']), ('ghet_pairs_usable', e['pairs_usable'])])
            for kind in ('all', 'SNV', 'indel'):
                sel = [r for r in rows[cell] if kind == 'all' or r['kind'] == kind]
                ws = [r['WS'] for r in sel if r['WS'] is not None]
                m['%s_eligible' % kind] = len(sel)
                m['%s_scored' % kind] = len(ws)
                m['%s_contradicted' % kind] = sum(1 for x in ws if x < 1)
                m['%s_intermediate' % kind] = sum(1 for x in ws if 1 <= x < 10)
                m['%s_supported' % kind] = sum(1 for x in ws if x >= 10)
            for k, v in m.items():
                out.write('%s\t%s\t%s\n' % (cell, k, fmt(v)))


# ---------------------------------------------------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------------------------------------------------
def main(argv=None):
    args = parse_args(argv)
    sm = bam_samples(args.bam)
    somatic = pysam.VariantFile(args.somatic)
    germline = pysam.VariantFile(args.germline)
    vcf_samples = list(somatic.header.samples)
    if args.sample:
        for s in args.sample:
            if s not in vcf_samples:
                sys.exit('walker: sample %s is not in %s' % (s, args.somatic))
            if s not in sm:
                sys.exit('walker: no BAM with SM %s' % s)
        cells = list(args.sample)
    else:
        cells = [s for s in vcf_samples if s in sm]
    if not cells:
        sys.exit('walker: no somatic VCF sample has a BAM (SM tags: %s)' % ', '.join(sm))
    for cell in cells:
        gs = args.ghet_sample or cell
        if gs not in germline.header.samples:
            sys.exit('walker: sample %s is not in the germline VCF %s' % (gs, args.germline))
    with pysam.AlignmentFile(sm[cells[0]][0], 'rb') as bam:
        bam_contigs = set(bam.references)
    som_contigs = contig_order(args.somatic, somatic.header)
    missing = [c for c in som_contigs if c not in bam_contigs]
    if missing:
        sys.stderr.write('walker: warning: somatic contigs not in the BAM (check chromosome naming): %s\n'
                         % ', '.join(missing[:10]))
    lengths = {c: somatic.header.contigs[c].length for c in somatic.header.contigs}
    for c in germline.header.contigs:
        lengths.setdefault(c, germline.header.contigs[c].length)
    cfg = {
        'argv': ['walker.py'] + (argv if argv is not None else sys.argv[1:]),
        'germline': os.path.abspath(args.germline), 'somatic': os.path.abspath(args.somatic),
        'output': args.output, 'formats': args.format, 'threads': args.threads, 'cells': cells,
        'cell_bams': {c: sm[c] for c in cells}, 'ghet_sample': args.ghet_sample, 'phased_vcfs': [],
        'min_mapq': args.min_mapq, 'min_bq': args.min_bq, 'max_insert': args.max_insert,
        'mate_linkage': not args.no_mate_linkage, 'include_improper_pairs': args.include_improper_pairs,
        'legacy_scoring': args.legacy_scoring, 'artefact_fraction': args.artefact_fraction,
        'epsilon': args.epsilon, 'epsilon_fixed': args.epsilon_fixed, 'epsilon_min': args.epsilon_min,
        'epsilon_max': args.epsilon_max, 'epsilon_stride': args.epsilon_stride,
        'epsilon_min_fragments': args.epsilon_min_fragments, 'epsilon_min_pairs': args.epsilon_min_pairs,
        'epsilon_max_pair_discordance': args.epsilon_max_pair_discordance,
    }
    # Pass 1: gHet pairs -> epsilon per cell
    germ_contigs = [c for c in contig_order(args.germline, germline.header) if c in bam_contigs]
    pair_rows = {cell: [] for cell in cells}
    for res in run_tasks(epsilon_bin, make_bins(germ_contigs, lengths, args.bin_size), cfg, args.threads):
        for cell, rows in res.items():
            pair_rows[cell].extend(rows)
    eps_res = {cell: estimate_epsilon(pair_rows[cell], cfg) for cell in cells}
    cfg['epsilon_by_cell'] = {cell: eps_res[cell]['epsilon'] for cell in cells}
    for cell in cells:
        e = eps_res[cell]
        sys.stderr.write('walker: %s epsilon %s (%s; %d usable gHet pairs)\n'
                         % (cell, fmt(e['epsilon'], 4), e['status'], e['pairs_usable']))
    # Pass 2: score and write
    rows, total = write_outputs(cfg, make_bins(som_contigs, lengths, args.bin_size), eps_res, pair_rows)
    write_qc_tsv(cfg, eps_res, rows)
    sys.stderr.write('walker: %d records written\n' % total)
    return 0


if __name__ == '__main__':
    sys.exit(main())
