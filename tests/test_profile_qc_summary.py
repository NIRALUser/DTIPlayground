"""qc-profiles: qc_summary.csv / qc_summary_tracts.csv, the QC in numbers."""
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from dtiplayground.dmri.fiberprofile.analysis import profile_qc

ARC = [-1.0, 0.0, 1.0]
TRACTS = ['T1', 'T2', 'T3']

OK = 'sub-1_ses-1_a'          # every profile kept
PARTIAL = 'sub-1_ses-2_a'     # one profile outlier (T1)
REG = 'sub-2_ses-1_a'         # failed the registration QC (by subject_session)
PREP = 'sub-3_ses-1_a'        # failed the preprocessing QC
ALL_OUT = 'sub-4_ses-1_a'     # T1, T2 only, both outliers
EMPTY = 'sub-5_ses-1_a'       # a column without any value: no data
MOST = 'sub-6_ses-1_a'        # T1, T2 outliers, T3 left: most tracts missing
UNCHECKED = 'sub-7_ses-1_a'   # T1 only, never compared with the prior


def _tables(d):
    full = [0.4, 0.5, 0.4]
    data = {
        'T1': {OK: full, PARTIAL: full, REG: full, PREP: full, ALL_OUT: full, EMPTY: [np.nan] * 3, MOST: full,
               UNCHECKED: full},
        'T2': {OK: full, PARTIAL: full, REG: full, PREP: full, ALL_OUT: full, EMPTY: [np.nan] * 3, MOST: full},
        'T3': {OK: full, PARTIAL: full, REG: full, PREP: full, EMPTY: [np.nan] * 3, MOST: full},
    }
    paths = []
    for tract, values in data.items():
        for metric in ('fa', 'md'):
            path = Path(d, tract, f'{tract}_{metric}.csv')
            path.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(values, index=ARC).rename_axis('Arc_Length').to_csv(path)
            paths.append(str(path))
    return sorted(paths)


def _groups():
    rows = []

    def add(scan, tract, value=False, shape=False):
        rows.append({'tract': tract, 'subject_session': scan, 'age': 12.0, 'bin': '10-60m',
                     'joint_frac_inside': 0.5 if value else 0.95, 'frac_valid': 1.0,
                     'shape_r': 0.2 if shape else 0.9, 'is_value_outlier': value, 'is_shape_outlier': shape,
                     'is_outlier': value or shape})
    for t in TRACTS:
        add(OK, t)
        add(PARTIAL, t, value=(t == 'T1'))
    add(ALL_OUT, 'T1', shape=True)
    add(ALL_OUT, 'T2', value=True)
    add(MOST, 'T1', value=True)
    add(MOST, 'T2', value=True, shape=True)
    add(MOST, 'T3')
    return pd.DataFrame(rows)


class TestQCSummary(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.inputs = _tables(self.tmp.name)
        rows, trows = profile_qc.qc_summary(self.inputs, reg_ss={'sub-2_ses-1'}, prep_failed={PREP},
                                            groups=_groups(), most_missing={MOST: (2, 3)}, profile_qc=True)
        self.rows = {r['item'].strip(): r for r in rows}
        self.tracts = {r['tract']: r for r in trows}

    def n(self, item):
        return self.rows[item]['n_scans']

    def test_scans_with_data(self):
        self.assertEqual(self.n('scans with profile data'), 7)  # not the empty column
        self.assertEqual(self.rows['scans with profile data']['n_subjects'], 6)  # sub-1 has two sessions

    def test_every_scan_is_in_exactly_one_outcome(self):
        self.assertEqual(self.n('fully removed'), 4)
        self.assertEqual(self.n('partially removed'), 1)
        self.assertEqual(self.n('no failing profile'), 2)
        self.assertEqual(self.n('fully removed') + self.n('partially removed') + self.n('no failing profile'),
                         self.n('scans with profile data'))

    def test_the_reasons_of_the_full_removals(self):
        for item in ('fully removed: registration', 'fully removed: preprocessing',
                     'fully removed: all profiles outliers', 'fully removed: most tracts missing'):
            self.assertEqual(self.n(item), 1, item)
        self.assertNotIn('fully removed: no age', self.rows)  # no scan was removed for it

    def test_the_unchecked_and_complete_scans(self):
        self.assertEqual(self.n('kept with profiles not checked'), 1)  # UNCHECKED
        self.assertEqual(self.n('all tracts present'), 5)  # OK, PARTIAL, REG, PREP, MOST
        self.assertEqual(self.n('all tracts present after the QC'), 1)  # OK
        # profiles with data: 3+3+3+3+2+3+1 = 18; kept: OK 3, PARTIAL 2, UNCHECKED 1
        self.assertEqual(self.n('profiles (scan x tract) kept'), 6)
        self.assertEqual(self.rows['profiles (scan x tract) kept']['percent_of_scans'], round(100 * 6 / 18, 1))

    def test_per_tract(self):
        t1 = self.tracts['T1']
        self.assertEqual(t1['n_scans_with_profile'], 7)
        self.assertEqual(t1['n_scans_removed'], 4)
        self.assertEqual(t1['n_profile_outliers'], 1)  # PARTIAL (the others are removed altogether)
        self.assertEqual(t1['n_value_outliers'], 1)
        self.assertEqual(t1['n_shape_outliers'], 0)
        self.assertEqual(t1['n_scans_passing'], 2)  # OK, UNCHECKED
        self.assertEqual(t1['n_not_checked'], 1)
        self.assertEqual(t1['n_subjects_passing'], 2)
        self.assertEqual(t1['percent_passing'], round(100 * 2 / 7, 1))
        t3 = self.tracts['T3']
        self.assertEqual((t3['n_scans_with_profile'], t3['n_scans_passing'], t3['n_subjects_passing']), (5, 2, 1))
        self.assertEqual(t3['percent_passing_of_all_scans'], round(100 * 2 / 7, 1))

    def test_the_files(self):
        rows, trows = profile_qc.qc_summary(self.inputs, groups=None)
        path, tpath = profile_qc.write_qc_summary(os.path.join(self.tmp.name, 'stats'), rows, trows)
        s = pd.read_csv(path)
        t = pd.read_csv(tpath)
        self.assertEqual(list(s.columns), ['item', 'n_scans', 'n_subjects', 'percent_of_scans', 'description'])
        self.assertEqual(sorted(t['tract']), TRACTS)
        # without the profile QC every scan with data passes
        nf = s.set_index(s['item'].str.strip()).loc['no failing profile']
        self.assertEqual(nf['n_scans'], 7)
        self.assertIn('no profile QC', nf['description'])
        self.assertNotIn('kept with profiles not checked', set(s['item'].str.strip()))


class TestCohortReport(unittest.TestCase):
    """qc_summary_cohort.md / .html: the input and passing cohort by age bin and batch."""

    def setUp(self):
        from dtiplayground.dmri.common.age_table import bids_key
        from dtiplayground.dmri.fiberprofile.analysis.batches import BatchAssigner
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.inputs = _tables(self.tmp.name)
        # ages (months): sub-1 ses-1 6, ses-2 30; sub-2..4 6; sub-6 30; sub-7 none
        ages = {(bids_key('sub-1'), bids_key('ses-1')): 6.0, (bids_key('sub-1'), bids_key('ses-2')): 30.0,
                (bids_key('sub-2'), None): 6.0, (bids_key('sub-3'), None): 6.0, (bids_key('sub-4'), None): 6.0,
                (bids_key('sub-6'), None): 30.0}
        profile_qc.set_age_source(ages)
        batches = {(bids_key(f'sub-{i}'), None): ('A' if i <= 3 else 'B') for i in range(1, 8)}
        old = profile_qc._BATCH
        profile_qc._BATCH = BatchAssigner(batches)
        self.addCleanup(setattr, profile_qc, '_BATCH', old)
        self.addCleanup(profile_qc.set_age_source)
        self.outcomes = profile_qc.scan_outcomes(self.inputs, reg_ss={'sub-2_ses-1'}, prep_failed={PREP},
                                                 groups=_groups(), most_missing={MOST: (2, 3)})
        self.bins = profile_qc.parse_bins('0-11,12-60')
        self.tables = profile_qc.qc_cohort_tables(self.outcomes, self.bins, batches=True)

    def test_by_age(self):
        t = self.tables['by_age']
        self.assertEqual(list(t.index), ['0-11m', '12-60m', 'no age', 'all'])
        # 0-11m: OK, REG, PREP, ALL_OUT -> OK passes; 12-60m: PARTIAL, MOST -> PARTIAL passes; no age: UNCHECKED
        self.assertEqual(t.loc['0-11m', 'input scans'], 4)
        self.assertEqual(t.loc['0-11m', 'passing scans'], 1)
        self.assertEqual(t.loc['0-11m', 'removed: registration'], 1)
        self.assertEqual(t.loc['12-60m', 'partially removed'], 1)
        self.assertEqual(t.loc['12-60m', 'removed: most tracts missing'], 1)
        self.assertEqual(t.loc['no age', 'passing scans'], 1)
        self.assertEqual(t.loc['all', 'input scans'], 7)
        self.assertEqual(t.loc['all', 'passing scans'], 3)
        self.assertEqual(t.loc['all', 'passing subjects'], 2)  # sub-1 (two sessions), sub-7
        self.assertEqual(t.loc['all', '% passing'], round(100 * 3 / 7, 1))
        self.assertEqual(t.loc['all', '% profiles kept'], round(100 * 6 / 18, 1))
        self.assertEqual(sum(t.loc[g, 'input scans'] for g in ('0-11m', '12-60m', 'no age')), 7)

    def test_by_batch(self):
        t = self.tables['by_batch']
        self.assertEqual(list(t.index), ['A', 'B', 'all'])
        self.assertEqual((t.loc['A', 'input scans'], t.loc['A', 'passing scans']), (4, 2))  # sub-1 x2, sub-2, sub-3
        self.assertEqual((t.loc['B', 'input scans'], t.loc['B', 'passing scans']), (3, 1))  # sub-4, sub-6, sub-7
        self.assertEqual(t.loc['A', 'passing age'], '18.0 [6.0, 30.0]')
        self.assertEqual(t.loc['B', 'passing age'], '')  # UNCHECKED has no age
        x = self.tables['age_by_batch']
        self.assertEqual(x.loc['0-11m', 'A'], '1 / 3')
        self.assertEqual(x.loc['12-60m', 'B'], '0 / 1')
        self.assertEqual(x.loc['all', 'all'], '3 / 7')

    def test_per_tract(self):
        t = self.tables['tract_by_age']
        self.assertEqual(t.loc['T1', 'all'], '2 / 7')  # OK, UNCHECKED (PARTIAL is a T1 outlier)
        self.assertEqual(t.loc['T1', '12-60m'], '0 / 2')
        self.assertEqual(t.loc['T2', '12-60m'], '1 / 2')
        self.assertEqual(t.loc['T3', 'no age'], '')  # UNCHECKED has no T3 profile

    def test_without_batches_and_the_files(self):
        tables = profile_qc.qc_cohort_tables(self.outcomes, self.bins, batches=False)
        self.assertIsNone(tables['by_batch'])
        out = os.path.join(self.tmp.name, 'stats')
        md, html = profile_qc.write_qc_cohort_report(out, tables, [('profiles', 'P|x')])
        text = Path(md).read_text()
        self.assertIn('## Input and passing cohort by age bin', text)
        self.assertIn('No batches', text)
        self.assertIn('| 0-11m |', text)
        self.assertIn('P|x', text)
        h = Path(html).read_text()
        self.assertTrue(h.startswith('<!DOCTYPE html>'))
        self.assertIn('<tr class="total"><th>all</th>', h)
        self.assertEqual(h.count('<table>'), 2)  # by age, per tract
        md2, _ = profile_qc.write_qc_cohort_report(out, self.tables)
        self.assertEqual(Path(md2).read_text().count('\n## '), 4)


if __name__ == '__main__':
    unittest.main()
