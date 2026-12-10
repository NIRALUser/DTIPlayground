"""dmrifiberprofile qc-registration --build-normative --batch-correct: a reference cohort acquired with two sequences
(dir79, 12 scans, and dir42, 8 scans with an FA 0.04 lower and diffusivities 15% higher; one session holds both), the
batch of each scan from a table with a row per sequence (told apart by the acq in the scan name). The corrected model
is that of the reference sequence: its mean maps and mean tensor those of a model of dir79 scans alone."""
import json
import os
import tempfile
import unittest

import nibabel as nib
import nrrd
import numpy as np
import pandas as pd

from dtiplayground.dmri.fiberprofile.analysis import registration_qc as rq

N = 20


def _make(root):
    rng = np.random.default_rng(1)
    x, y, z = np.meshgrid(*[np.arange(N) - N / 2 + 0.5] * 3, indexing='ij')
    brain = np.sqrt(x ** 2 + y ** 2 + z ** 2) < 8
    fa0 = np.where(brain, 0.4 + 0.2 * np.sin(x / 2.5) * np.cos(y / 3.0), 0).clip(0, 0.95)
    md0 = np.where(brain, 0.0010 + 0.0002 * np.cos(x / 3.0), 0)
    aff = np.diag([2.0, 2.0, 2.0, 1.0])
    os.makedirs(os.path.join(root, 'Atlas'))
    nib.save(nib.Nifti1Image(fa0.astype(np.float32), aff), os.path.join(root, 'Atlas', 'Atlas_FA.nii.gz'))
    nib.save(nib.Nifti1Image(md0.astype(np.float32), aff), os.path.join(root, 'Atlas', 'Atlas_MD.nii.gz'))
    header = {'type': 'float', 'dimension': 4, 'space': 'left-posterior-superior',
              'kinds': ['3D-symmetric-matrix', 'domain', 'domain', 'domain'],
              'space directions': [[np.nan] * 3, [2.0, 0, 0], [0, 2.0, 0], [0, 0, 2.0]],
              'space origin': [0.0, 0.0, 0.0], 'measurement frame': [[1, 0, 0], [0, 1, 0], [0, 0, 1]]}

    def scan(root_dir, sub, acq, fa_add=0.0, md_mul=1.0):
        fa = np.where(brain, fa0 + 0.02 * rng.standard_normal(fa0.shape) + fa_add, 0).clip(0, 0.99)
        md = np.where(brain, md0 * (1 + 0.03 * rng.standard_normal(md0.shape)) * md_mul, 0)
        d = os.path.join(root_dir, sub, 'ses-012m')
        os.makedirs(d, exist_ok=True)
        name = f'{sub}_ses-012m_acq-{acq}_dwi'
        for m, v in (('FA', fa), ('MD', md)):
            nib.save(nib.Nifti1Image(v.astype(np.float32), aff), os.path.join(d, f'{name}_Registered_{m}.nii.gz'))
        t = np.zeros((6, N, N, N), np.float32)  # diagonal tensors of mean diffusivity md
        t[0], t[3], t[5] = 1.5 * md, 0.75 * md, 0.75 * md
        t[:, ~brain] = 0
        nrrd.write(os.path.join(d, f'{name}_DTI_Registered.nrrd'), t, header)

    rows = []
    for i in range(12):
        scan(os.path.join(root, 'Reference'), f'sub-{i:02d}', 'dir79')
        scan(os.path.join(root, 'ReferenceA'), f'sub-{i:02d}', 'dir79')  # the same cohort, dir79 only
        rows.append((f'sub-{i:02d}', 'dir79', 'seqA'))
    for i in range(8):
        sub = 'sub-00' if i == 0 else f'sub-{20 + i:02d}'  # sub-00 holds both sequences
        scan(os.path.join(root, 'Reference'), sub, 'dir42', fa_add=-0.04, md_mul=1.15)
        rows.append((sub, 'dir42', 'seqB'))
    with open(os.path.join(root, 'scans.tsv'), 'w') as fh:
        fh.write('participant_id\tsession_id\tage\tacq\tsequence\n')
        for sub, acq, seq in rows:
            fh.write(f'{sub}\tses-012m\t12\t{acq}\t{seq}\n')
    return brain


def _mean(folder, metric):
    return np.asanyarray(nib.load(os.path.join(folder, '10-60m', f'{metric}_mean.nii.gz')).dataobj)


class TestNormativeBatchCorrection(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = cls.tmp.name
        cls.brain = _make(cls.root)
        cls.table = os.path.join(cls.root, 'scans.tsv')
        cls.common = ['--atlas-dir', os.path.join(cls.root, 'Atlas'), '--scalar-metrics', 'FA,MD', '--no-csf-check',
                      '--build-normative', '--age-csv', cls.table]

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def _build(self, name, reference='Reference', *options):
        out = os.path.join(self.root, name)
        self.assertEqual(rq.main(self.common + ['--reference-dir', os.path.join(self.root, reference),
                                                '--normative-dir', out] + list(options)), 0)
        return out

    def test_corrected_model_is_that_of_the_reference_sequence(self):
        only_a = self._build('normA', 'ReferenceA')
        raw = self._build('normRaw', 'Reference', '--batch-column', 'sequence')
        fixed = self._build('normFixed', 'Reference', '--batch-column', 'sequence', '--batch-correct')
        b = self.brain
        for m, tol in (('FA', 0.005), ('MD', 0.000006)):
            a = _mean(only_a, m)[b]
            self.assertLess(abs(np.median(_mean(fixed, m)[b] - a)), tol, m)
            self.assertGreater(abs(np.median(_mean(raw, m)[b] - a)), 3 * tol, m)
        ## the std is not inflated by the sequence offset
        self.assertLess(np.median(np.asanyarray(nib.load(os.path.join(fixed, '10-60m', 'FA_std.nii.gz')).dataobj)[b]),
                        0.8 * np.median(np.asanyarray(nib.load(os.path.join(raw, '10-60m', 'FA_std.nii.gz')).dataobj)[b]))
        ## the mean tensor is scaled by the MD shift
        ta, tf = nrrd.read(os.path.join(only_a, '10-60m', 'DTI_mean.nrrd'))[0], \
            nrrd.read(os.path.join(fixed, '10-60m', 'DTI_mean.nrrd'))[0]
        self.assertAlmostEqual(float(np.median(tf[0][b] / ta[0][b])), 1.0, delta=0.01)
        shifts = pd.read_csv(os.path.join(fixed, 'batch_shifts.csv')).set_index('metric')
        self.assertEqual(set(shifts['batch']), {'seqB'})
        self.assertAlmostEqual(shifts.loc['FA', 'shift'], -0.04, delta=0.005)
        self.assertAlmostEqual(shifts.loc['MD', 'shift'], 1.15, delta=0.01)
        self.assertAlmostEqual(shifts.loc['RD', 'shift'], 1.15, delta=0.01)  # computed from the tensors
        self.assertEqual(sorted(shifts.index), ['AD', 'FA', 'MD', 'RD'])
        self.assertEqual(set(shifts['n_scans']), {8})
        self.assertEqual(set(shifts['n_reference']), {12})
        manifest = json.load(open(os.path.join(fixed, 'manifest.json')))['batch_correction']
        self.assertEqual(manifest['reference_batch'], 'seqA')
        self.assertEqual(manifest['batches'], {'seqA': 12, 'seqB': 8})
        self.assertNotIn('batch_correction', json.load(open(os.path.join(raw, 'manifest.json'))))
        self.assertFalse(os.path.exists(os.path.join(raw, 'batch_shifts.csv')))

    def test_reference_batch_option(self):
        out = self._build('normB', 'Reference', '--batch-column', 'sequence', '--batch-correct',
                          '--reference-batch', 'seqB')
        shifts = pd.read_csv(os.path.join(out, 'batch_shifts.csv')).set_index('metric')
        self.assertEqual(set(shifts['batch']), {'seqA'})
        self.assertAlmostEqual(shifts.loc['FA', 'shift'], 0.04, delta=0.005)
        self.assertAlmostEqual(shifts.loc['MD', 'shift'], 1 / 1.15, delta=0.01)
        ## too few scans of seqB in the bin: no shift, so the maps are averaged as they are
        out = self._build('normFew', 'Reference', '--batch-column', 'sequence', '--batch-correct',
                          '--batch-min-scans', '9')
        self.assertEqual(len(pd.read_csv(os.path.join(out, 'batch_shifts.csv'))), 0)

    def test_option_errors(self):
        ref = ['--reference-dir', os.path.join(self.root, 'Reference'), '--normative-dir', os.path.join(self.root, 'x')]
        for options in (['--batch-correct'],                                              # no batches
                        ['--batch-column', 'sequence', '--reference-batch', 'seqA'],      # no --batch-correct
                        ['--batch-column', 'sequence', '--batch-correct', '--reference-batch', 'seqC']):
            with self.subTest(options=options), self.assertRaises(SystemExit):
                rq.main(self.common + ref + options)

    def test_qc_against_the_corrected_model(self):
        """QC of the dir42 scans with --batch-correct against the model of dir79: their shift is the offset."""
        fixed = self._build('normQC', 'Reference', '--batch-column', 'sequence', '--batch-correct')
        out = os.path.join(self.root, 'qc')
        argv = ['--data-dir', os.path.join(self.root, 'Reference'), '--atlas-dir', os.path.join(self.root, 'Atlas'),
                '--normative-dir', fixed, '--scalar-metrics', 'FA,MD', '--no-csf-check', '--out-dir', out,
                '--age-csv', self.table, '--batch-column', 'sequence', '--batch-correct']
        self.assertEqual(rq.main(argv), 0)
        s = pd.read_csv(os.path.join(out, 'batch_shifts.csv')).set_index(['batch', 'metric'])['shift']
        self.assertAlmostEqual(s[('seqB', 'FA')], -0.04, delta=0.006)
        self.assertAlmostEqual(s[('seqA', 'FA')], 0.0, delta=0.006)
        with self.assertRaises(SystemExit):  # --reference-batch is for --build-normative
            rq.main(argv + ['--reference-batch', 'seqA'])


if __name__ == '__main__':
    unittest.main()
