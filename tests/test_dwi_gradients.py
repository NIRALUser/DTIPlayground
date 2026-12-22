"""Gradients of a DWI when it is loaded: infinite or NaN ones stop with a message naming the file and the volumes, and
the .bvec layouts (a row per component or per volume), which can't be told apart by their shape with 3 volumes."""
import tempfile
import unittest
from pathlib import Path

import nibabel as nib
import nrrd
import numpy as np

from dtiplayground.dmri.common.dwi import DWI


def write_nrrd(path, gradients, bvalue='0.0'):
    header = {'type': 'short', 'dimension': 4, 'space': 'left-posterior-superior',
              'kinds': ['space', 'space', 'space', 'list'],
              'space directions': np.vstack([np.eye(3), [np.nan] * 3]), 'space origin': np.zeros(3),
              'measurement frame': np.eye(3), 'modality': 'DWMRI', 'DWMRI_b-value': bvalue}
    for i, g in enumerate(gradients):
        header['DWMRI_gradient_{:04d}'.format(i)] = g
    nrrd.write(str(path), np.ones((3, 3, 3, len(gradients)), dtype=np.int16), header)
    return str(path)


def write_nifti(folder, bvals, x_row):
    n = len(bvals.split())
    nib.save(nib.Nifti1Image(np.ones((3, 3, 3, n), dtype=np.int16), np.eye(4)), str(folder / 'scan.nii.gz'))
    (folder / 'scan.bval').write_text(bvals + '\n')
    zeros = ' '.join(['0'] * n)
    (folder / 'scan.bvec').write_text('\n'.join([x_row, zeros, zeros]) + '\n')
    return str(folder / 'scan.nii.gz')


class FiniteGradientsTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)

    def test_nrrd_gradient_not_finite(self):
        for gradient in ('inf -inf -inf', 'nan nan nan'):
            path = write_nrrd(self.folder / 'merged.nrrd', ['0 0 0', gradient, '0 0 0'])
            with self.assertRaisesRegex(ValueError, 'merged.nrrd: infinite or undefined.* 1 of 3 volumes.*volume 1: gradient'):
                DWI(path)

    def test_nrrd_bvalue_not_finite(self):
        with self.assertRaisesRegex(ValueError, '2 of 2 volumes'):
            DWI(write_nrrd(self.folder / 'a.nrrd', ['0 0 0', '1 0 0'], 'inf'))

    def test_nrrd_finite(self):
        grads = DWI(write_nrrd(self.folder / 'a.nrrd', ['0 0 0', '1 0 0'], '1000')).getGradients()
        self.assertEqual([g['b_value'] for g in grads], [0, 1000])

    def test_nifti_not_finite(self):
        for bvals, x_row in (('0 inf 1000 1000', '0 1 1 1'), ('0 1000 1000 1000', '0 nan 1 1')):
            with self.assertRaisesRegex(ValueError, 'scan.nii.gz: infinite or undefined.* 1 of 4 volumes.*volume 1: gradient'):
                DWI(write_nifti(self.folder, bvals, x_row))

    def test_nifti_b0_only(self):
        grads = DWI(write_nifti(self.folder, '0 0 0 0', '0 0 0 0')).getGradients()
        self.assertTrue(all(g['baseline'] and g['gradient'] == [0, 0, 0] for g in grads))

    def test_bvec_layouts(self):
        for bvals, x_row, expected in (('0 0 1000', '0 0 1', [0, 0, 1]), ('0 1000 1000 0', '0 1 1 0', [0, 1, 1, 0]),
                                       ('0 1000', '0 1', [0, 1])):
            path = write_nifti(self.folder, bvals, x_row)
            for _ in range(2): # as FSL writes it, then as writeImage does
                image = DWI(path)
                grads = image.getGradients()
                self.assertEqual([g['b_value'] for g in grads], [float(b) for b in bvals.split()])
                np.testing.assert_allclose(np.abs([g['unit_gradient'] for g in grads]), [[e, 0, 0] for e in expected], atol=1e-6)
                path = str(self.folder / 'written.nii.gz')
                image.writeImage(path)


if __name__ == '__main__':
    unittest.main()
