import tempfile
import unittest
from pathlib import Path
from unittest import mock

import nibabel as nib
import nrrd
import numpy as np

from dtiplayground.dmri.common import dwi
from dtiplayground.dmri.common import pipeline as pipeline_module

BVALS = np.array([0, 1000, 1000, 1000])
BVECS = np.vstack([np.zeros(3), np.eye(3)])


class TestIntensityRange(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.values = np.random.default_rng(0).integers(100, 30000, size=(6, 5, 4, 4))

    def nifti(self, name, stored, slope=None):
        image = nib.Nifti1Image(stored, np.diag([-2.0, 2.0, 2.0, 1.0]))
        if slope:
            image.header.set_slope_inter(slope, 0)
        nib.save(image, str(self.dir.joinpath(name + '.nii.gz')))
        np.savetxt(self.dir.joinpath(name + '.bval'), BVALS[None], fmt='%d')
        np.savetxt(self.dir.joinpath(name + '.bvec'), BVECS.T, fmt='%g')
        return str(self.dir.joinpath(name + '.nii.gz'))

    def nrrd(self, name, stored):
        header = {'space': 'left-posterior-superior', 'kinds': ['space', 'space', 'space', 'list'], 'endian': 'little',
                  'space directions': np.vstack([2.0 * np.eye(3), np.full(3, np.nan)]), 'space origin': np.zeros(3),
                  'modality': 'DWMRI', 'DWMRI_b-value': '1000'}
        header.update({'DWMRI_gradient_{:04d}'.format(i): ' '.join(map(str, v)) for i, v in enumerate(BVECS)})
        nrrd.write(str(self.dir.joinpath(name + '.nrrd')), stored, header)
        return str(self.dir.joinpath(name + '.nrrd'))

    def check(self, path, expected, divisor):
        """The loaded values and those written by the pipeline are the expected ones over the divisor."""
        image = dwi.DWI(path)
        self.assertEqual(image.information['intensity_divisor'], divisor)
        np.testing.assert_allclose(image.images, expected / divisor, atol=0.51)
        for out in ('out.nii.gz', 'out.nrrd'):
            dwi.DWI(path).writeImage(str(self.dir.joinpath(out)))
            np.testing.assert_allclose(dwi.DWI(str(self.dir.joinpath(out))).images, expected / divisor, atol=1.01)

    def test_values_in_range_are_not_changed(self):
        v = self.values.astype(np.int16)
        v[0, 0, 0] = [32767, -32767, 0, 1]
        self.check(self.nifti('a', v), v, 1)
        self.check(self.nrrd('a', v), v, 1)

    def test_nifti_scale_factor(self):
        v = self.values.astype(np.int16)
        v[0, 0, 0, 0] = 30000
        self.check(self.nifti('a', v, slope=1287.655), v * 1287.655, 2048) # 3.9e7 / 2048 = 18862
        self.check(self.nifti('b', (v // 200).astype(np.uint8), slope=3.0), (v // 200) * 3.0, 1) # up to 450: not an uint8

    def test_types_larger_than_the_written_one(self):
        v = self.values * 2
        v[0, 0, 0, 0] = 60000
        for dtype in (np.uint16, np.int32, np.float32):
            self.check(self.nifti('a', v.astype(dtype)), v, 2)
            self.check(self.nrrd('a', v.astype(dtype)), v, 2)

    def test_few_voxels_out_of_range_are_clamped(self):
        self.values = np.random.default_rng(0).integers(100, 30000, size=(20, 20, 10, 4)) # 4000 voxels: up to 2 are clamped
        v = self.values
        v[3, 4, 5, 0], v[3, 4, 6, 0], v[1, 1, 1, 2] = 40000, 65535, 32768
        for dtype in (np.uint16, np.int32, np.float32):
            self.check(self.nifti('a', v.astype(dtype)), np.minimum(v, 32767), 1)
            self.check(self.nrrd('a', v.astype(dtype)), np.minimum(v, 32767), 1)
        v[3, 4, 7, 0] = 40000 # 3 in one volume: the scan is divided
        self.check(self.nifti('a', v.astype(np.uint16)), v, 4 if v.max() > 65534 else 2)

    def test_scans_processed_together_get_one_divisor(self):
        small, large = self.values.astype(np.uint16), (self.values * 2).astype(np.uint16)
        large[0, 0, 0, 0] = 60000
        pipeline = pipeline_module.Pipeline.__new__(pipeline_module.Pipeline) # without the configuration
        pipeline.images, pipeline.result_history = [], {}
        with mock.patch.object(pipeline_module, 'logger', dwi.common.logger.write, create=True):
            pipeline.loadImages([self.nifti('ap', small), self.nrrd('pa', large)])
        ap, pa = pipeline.images
        self.assertEqual([i.information['intensity_divisor'] for i in (ap, pa)], [2, 2])
        np.testing.assert_allclose(ap.images, small / 2.0)
        np.testing.assert_allclose(pa.images, large / 2.0, atol=0.51)


if __name__ == '__main__':
    unittest.main()
