#!/usr/bin/env python3
"""
Walker 3.0.0 (corrected Walker 2.x) tests (unittest, no extra packages beyond pysam).

    python3 -m unittest discover -s tests -v

The fixture tests build synthetic data with tests/make_fixtures.py (needs samtools, bgzip, tabix).
The comparison with Walker 2.2.0 runs only when the PyVCF API ('vcf' module, e.g. PyVCF3) is importable.
"""

import importlib.util
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
WALKER = os.path.join(ROOT, 'walker.py')
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import walker  # noqa: E402
import make_fixtures  # noqa: E402

HAVE_MPL = importlib.util.find_spec('matplotlib') is not None
HAVE_PYVCF = importlib.util.find_spec('vcf') is not None
HAVE_TOOLS = all(shutil.which(t) for t in ('samtools', 'bgzip', 'tabix'))
TEST_OPTS = ['--bin-size', '5000', '--epsilon-stride', '1', '--epsilon-min-pairs', '20']


def read_txt(path):
    with open(path) as f:
        header = f.readline().rstrip('\n').split('\t')
        rows = [dict(zip(header, line.rstrip('\n').split('\t'))) for line in f]
    return {int(r['pos']): r for r in rows}


def read_vcf(path, sample='CELL'):
    """{pos: {format field: value}} plus the list of record positions."""
    out, positions = {}, []
    with open(path) as f:
        for line in f:
            if line.startswith('##'):
                continue
            fields = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                col = fields.index(sample)
                continue
            pos = int(fields[1])
            positions.append(pos)
            out[pos] = dict(zip(fields[8].split(':'), fields[col].split(':')))
    return out, positions


def read_qc(path):
    with open(path) as f:
        f.readline()
        return {m: v for _, m, v in (line.rstrip('\n').split('\t') for line in f)}


def ws_of(fields):
    v = fields.get('WS', '.')
    return None if v in ('.', '', None) else float(v)


class TestScoring(unittest.TestCase):
    def test_symmetric(self):
        # swapping the haplotype labels does not change the score
        for a, r, oa, orf in ((1, 0, 0, 3), (5, 0, 0, 5), (9, 2, 1, 7)):
            self.assertAlmostEqual(walker.ws_haplotype(a, r, oa, orf, 0.01), walker.ws_haplotype(oa, orf, a, r, 0.01))

    def test_scale(self):
        # 5 ALT fragments on the mutated haplotype, no REF there: WS ~15
        e = 1e-3
        p_fp = 0.5 ** 5 / ((1 - e) ** 5 + 0.5 ** 5)      # one orientation: the haplotype with the ALT fragments
        self.assertAlmostEqual(walker.ws_haplotype(5, 0, 0, 0, e), -10 * math.log10(p_fp), places=6)
        self.assertAlmostEqual(walker.ws_haplotype(5, 0, 0, 0, e), 15.16, places=2)
        self.assertGreater(walker.ws_haplotype(30, 0, 0, 0, 0.01), walker.ws_haplotype(10, 0, 0, 0, 0.01))
        self.assertLess(walker.ws_haplotype(3, 3, 0, 6, 0.01), 1)

    def test_other_haplotype_carries_no_evidence(self):
        # REF fragments of the non-mutated haplotype hardly change the score (they cancel between the models);
        # the 2.x / symmetric model counted them as support: 2 ALT + 8 other-haplotype REF gave WS ~30
        for e in (0.001, 0.01):
            self.assertAlmostEqual(walker.ws_haplotype(2, 0, 0, 0, e), walker.ws_haplotype(2, 0, 0, 8, e), places=2)
        self.assertLess(walker.ws_haplotype(2, 0, 0, 8, 0.01), 7)

    def test_epsilon_effect(self):
        # one REF fragment among 10 on the mutated haplotype is more plausible for a true variant at higher background
        self.assertGreater(walker.ws_haplotype(9, 1, 0, 5, 0.05), walker.ws_haplotype(9, 1, 0, 5, 0.001))

    def test_artefact_fraction(self):
        # a lower assumed artefact fraction makes ALT-only evidence more convincing
        self.assertGreater(walker.ws_haplotype(4, 0, 0, 4, 0.01, phi=0.25), walker.ws_haplotype(4, 0, 0, 4, 0.01))

    def test_orientation_monotonic(self):
        # only the haplotype with ALT fragments can be the mutated one: more ALT never lowers the score
        # (scoring "mutation on the other haplotype, all ALT fragments errors" lifted 1 ALT + 2 REF above 3 ALT + 2 REF)
        for e in (0.001, 0.0045, 0.0445):
            for r in (0, 1, 2, 3):
                ws = [walker.ws_haplotype(a, r, 0, 0, e) for a in range(1, 31)]
                self.assertTrue(all(y >= x - 1e-9 for x, y in zip(ws, ws[1:])), (e, r))
        self.assertEqual(walker.ws_haplotype(0, 3, 0, 5, 0.01), 0.0)
        self.assertLess(walker.ws_haplotype(1, 2, 0, 0, 0.0445), 0.5)
        # ALT on both haplotypes: both orientations scored, still symmetric
        self.assertAlmostEqual(walker.ws_haplotype(6, 0, 2, 4, 0.01), walker.ws_haplotype(2, 4, 6, 0, 0.01))







    def test_legacy_no_underflow(self):
        # Walker 2.2.0 returned 0 here (all three likelihoods underflow to 0.0)
        self.assertAlmostEqual(walker.ws_legacy(0, 7400), 18890.2, places=0)
        self.assertAlmostEqual(walker.ws_legacy(0, 0), 10 * math.log10(3), places=6)
        self.assertAlmostEqual(walker.ws_legacy(666, 74), 6.0, places=1)




    def test_bins_cover_every_position_once(self):
        bins = walker.make_bins(['1'], {'1': 12000}, 5000)
        self.assertEqual(bins[0], ('1', 1, 5000))
        self.assertEqual(bins[1], ('1', 5001, 10000))
        self.assertEqual(bins[-1][2], walker.MAX_POS)


@unittest.skipUnless(HAVE_TOOLS, 'samtools/bgzip/tabix not found')
class TestFixtures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix='walker_test_')
        cls.fx = os.path.join(cls.tmp, 'fixtures')
        make_fixtures.main(cls.fx)
        with open(os.path.join(cls.fx, 'expected.json')) as f:
            cls.exp = json.load(f)
        cls.runs = {}

    @classmethod
    def tearDownClass(cls):
        if not os.environ.get('WALKER_KEEP_TEST'):
            shutil.rmtree(cls.tmp)

    def run_walker(self, name, *extra, formats=('vcf', 'bed', 'txt'), threads=2):
        if name in self.runs:
            return self.runs[name]
        out = os.path.join(self.tmp, name)
        os.makedirs(out, exist_ok=True)
        cmd = [sys.executable, WALKER, '-g', os.path.join(self.fx, 'germline.vcf.gz'),
               '-s', os.path.join(self.fx, 'somatic.vcf.gz'), '-b', os.path.join(self.fx, 'cell.bam'),
               '-o', os.path.join(out, 'CELL'), '-t', str(threads)] + TEST_OPTS + list(extra)
        for f in formats:
            cmd += ['-f', f]
        p = subprocess.run(cmd, cwd=out, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        prefix = os.path.join(out, 'CELL')
        self.runs[name] = prefix
        return prefix

    def row(self, txt, name):
        return txt[self.exp[name]['pos']]

    def test_default_counts(self):
        txt = read_txt(self.run_walker('default') + '.walker.txt')
        for name, e in self.exp.items():
            if name in ('epsilon', 'profiles'):
                continue
            r = self.row(txt, name)
            for key in ('n_cis', 'n_trans', 'n_other', 'fragments', 'mate_only_fragments', 'same_read_fragments',
                        'ghets_linked', 'ghets_in_window'):
                if key in e:
                    self.assertEqual(int(r[key]), e[key], '%s %s' % (name, key))
            if e.get('scored') is False:
                self.assertEqual(r['WS'], 'NA', name)

    def test_symmetry_on_reads(self):
        txt = read_txt(self.run_walker('default') + '.walker.txt')
        self.assertAlmostEqual(float(self.row(txt, 'S1')['WS']), float(self.row(txt, 'S2')['WS']), places=6)
        self.assertGreaterEqual(float(self.row(txt, 'S1')['WS']), 15)
        self.assertLess(float(self.row(txt, 'S3')['WS']), 1)

    def test_epsilon_estimate(self):
        qc = read_qc(self.run_walker('default') + '.walker.qc.tsv')
        e = self.exp['epsilon']
        self.assertEqual(qc['epsilon_status'], 'estimated')
        self.assertEqual(int(qc['ghet_pairs_usable']), e['pairs_usable'])
        self.assertAlmostEqual(float(qc['epsilon_estimate']), e['estimate'], places=5)
        self.assertAlmostEqual(float(qc['epsilon']), e['estimate'], places=5)

    def test_every_record_once(self):
        prefix = self.run_walker('default')
        _, positions = read_vcf(prefix + '.walker.vcf')
        expected = sorted(int(line.split('\t')[1]) for line in subprocess.run(
            ['bgzip', '-dc', os.path.join(self.fx, 'somatic.vcf.gz')], capture_output=True, text=True,
            check=True).stdout.splitlines() if not line.startswith('#'))
        self.assertEqual(positions, expected)
        self.assertIn(45001, positions)
        self.assertIn(49998, positions)

    def test_vcf_matches_txt(self):
        prefix = self.run_walker('default')
        vcf, _ = read_vcf(prefix + '.walker.vcf')
        txt = read_txt(prefix + '.walker.txt')
        for pos, r in txt.items():
            ws = ws_of(vcf[pos])
            if r['WS'] == 'NA':
                self.assertIsNone(ws)
            else:
                self.assertAlmostEqual(ws, float(r['WS']), delta=1e-3 * max(1, abs(ws)))

    def test_no_mate_linkage(self):
        txt = read_txt(self.run_walker('nomate', '--no-mate-linkage') + '.walker.txt')
        self.assertEqual(self.row(txt, 'S4')['WS'], 'NA')
        self.assertEqual(int(self.row(txt, 'S1')['n_cis']), 12)

    def test_mapq0(self):
        txt = read_txt(self.run_walker('mapq0', '--min-mapq', '0') + '.walker.txt')
        r = self.row(txt, 'S12')
        self.assertEqual(int(r['n_trans']), self.exp['S12']['mapq0_n_trans'])
        self.assertEqual(int(r['n_cis']), self.exp['S12']['mapq0_n_cis'])

    def test_threads_identical(self):
        a = self.run_walker('default')
        b = self.run_walker('single', threads=1)
        for ext in ('.walker.txt', '.walker.bed', '.walker.qc.tsv'):
            with open(a + ext) as fa, open(b + ext) as fb:
                self.assertEqual(fa.read(), fb.read(), ext)
        def body(path):
            with open(path) as f:
                return [line for line in f if not line.startswith('##walkerCommand')]
        self.assertEqual(body(a + '.walker.vcf'), body(b + '.walker.vcf'))

    def test_fixed_epsilon(self):
        qc = read_qc(self.run_walker('fixed', '--epsilon', '0.001') + '.walker.qc.tsv')
        self.assertEqual(float(qc['epsilon']), 0.001)
        self.assertTrue(qc['epsilon_status'].startswith('fixed'))






    def eps(self, name):
        return float(read_qc(self.run_walker(name) + '.walker.qc.tsv')['epsilon'])




    def test_ghet_sample_normal(self):
        txt = read_txt(self.run_walker('normal', '--ghet-sample', 'NORMAL') + '.walker.txt')
        r = self.row(txt, 'S16')
        self.assertEqual(int(r['n_cis']), self.exp['S16']['normal_n_cis'])
        self.assertNotEqual(r['WS'], 'NA')



    @unittest.skipUnless(HAVE_PYVCF, "Walker 2.2.0 needs the PyVCF API ('vcf' module, e.g. PyVCF3)")
    def test_legacy_matches_2_2_0(self):
        """With all switches set to 2.x behaviour, 3.0.0 reproduces 2.2.0 where 2.2.0 had no bug."""
        prefix3 = self.run_walker('legacy', '--legacy-scoring', '--no-mate-linkage', '--min-mapq', '0', '--min-bq',
                                  '0', '--include-improper-pairs', '--bin-size', '10000000')
        old = os.path.join(self.tmp, 'v2_2_0')
        os.makedirs(old, exist_ok=True)
        src = subprocess.run(['git', '-C', ROOT, 'show', 'v2.2.0:walker.py'], capture_output=True, text=True,
                             check=True).stdout
        # Harness changes only: unused imports removed (matplotlib/pandas/sklearn/numpy are not used by 2.2.0), fork start
        # method (2.2.0 passes open readers to its processes), dbNSFP header fix-up skipped and the WS header
        # entry given PyVCF3's extra type_code field (below)
        keep = []
        for line in src.splitlines():
            if line.startswith(('import matplotlib', 'matplotlib.use', 'import pandas', 'import numpy',
                                'from sklearn', 'from matplotlib')):
                continue
            keep.append(line)
        # PyVCF3's _Info has an extra field; the dbNSFP header fix-up is irrelevant for the fixtures
        keep = [l.replace('def fix_vcf_header( vcf_reader ):', 'def fix_vcf_header( vcf_reader ):\n    return vcf_reader')
                for l in keep]
        keep = [l.replace("pyvcf.parser._Format('WS',None,'Float','Walker score')",
                          "pyvcf.parser._Format('WS',None,'Float','Walker score',pyvcf.parser._encode_type('Float'))")
                for l in keep]
        script = '\n'.join(keep).replace('if __name__ == "__main__":\n',
                                         'if __name__ == "__main__":\n    mp.set_start_method("fork", force=True)\n')
        path = os.path.join(old, 'walker_2_2_0.py')
        with open(path, 'w') as f:
            f.write(script)
        p = subprocess.run([sys.executable, path, '-g', os.path.join(self.fx, 'germline.vcf.gz'),
                            '-s', os.path.join(self.fx, 'somatic.vcf.gz'), '-b', os.path.join(self.fx, 'cell.bam'),
                            '-o', 'CELL', '-t', '2', '-f', 'vcf'], cwd=old, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        v2, _ = read_vcf(os.path.join(old, 'CELL.walker.vcf'))
        v3, _ = read_vcf(prefix3 + '.walker.vcf')
        # S5 (overlapping mates), S6 (supplementary), S7/S8 (indel branches) differ by design
        for name in ('S1', 'S2', 'S3', 'S4', 'S10', 'S12'):
            pos = self.exp[name]['pos']
            a, b = ws_of(v2[pos]), ws_of(v3[pos])
            if a is None or b is None:
                self.assertEqual(a, b, name)
            else:
                self.assertAlmostEqual(a, b, delta=1e-3 * max(1.0, abs(a)), msg=name)


if __name__ == '__main__':
    unittest.main()
