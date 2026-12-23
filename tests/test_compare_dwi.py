import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.ndimage import gaussian_filter, shift

from dtiplayground.dmri.preprocessing import compare_dwi

ROOT = Path(__file__).resolve().parent.parent
SHAPE = (36, 36, 20)


def _phantom(n_dirs=24, n_b0=2, noise=10.0, seed=0):
    """Ellipsoid 'brain' with a smooth tensor field on a dark background; bvecs in the voxel frame."""
    rng = np.random.default_rng(5) # the anatomy and the gradients are the same for every seed
    dirs = rng.normal(size=(n_dirs, 3))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    bvecs = np.vstack([np.zeros((n_b0, 3)), dirs])
    bvals = np.r_[np.zeros(n_b0), np.full(n_dirs, 1000.0)]
    grid = np.stack(np.meshgrid(*[np.linspace(-1, 1, s) for s in SHAPE], indexing='ij'))
    brain = (grid ** 2).sum(axis=0) < 0.7
    smooth = lambda sigma: (lambda f: f / np.abs(f).max())(gaussian_filter(rng.normal(size=SHAPE), sigma))
    s0 = np.where(brain, 1000 + 400 * smooth(1.5), 20)
    e = np.stack([smooth(3) for _ in range(3)], axis=-1)
    e /= np.linalg.norm(e, axis=-1, keepdims=True)
    adc = 0.4e-3 + 1.2e-3 * (e @ bvecs.T) ** 2
    data = s0[..., None] * np.exp(-bvals * adc)
    rng = np.random.default_rng(seed)
    return np.abs(data + rng.normal(scale=noise, size=data.shape)).astype(np.float32), bvals, bvecs


def _write(folder, name, data, bvals, bvecs, zoom=2.0, scale=None):
    path = Path(folder).joinpath(name + '.nii.gz')
    image = nib.Nifti1Image(data, np.diag([-zoom, zoom, zoom, 1.0])) # negative determinant: bvecs = voxel frame
    if scale:
        image = nib.Nifti1Image(np.round(data / scale).astype(np.int16), image.affine)
        image.header.set_slope_inter(scale, 0)
    nib.save(image, str(path))
    np.savetxt(Path(folder).joinpath(name + '.bval'), bvals[None], fmt='%g')
    np.savetxt(Path(folder).joinpath(name + '.bvec'), bvecs.T, fmt='%.6f')
    return str(path)


class TestCompareDWI(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name
        self.data, self.bvals, self.bvecs = _phantom()
        self.a = _write(self.dir, 'a', self.data, self.bvals, self.bvecs)

    def other(self, data=None, keep=None, **kwargs):
        keep = np.arange(len(self.bvals)) if keep is None else keep
        data = self.data if data is None else data
        return _write(self.dir, 'b', data[..., keep], self.bvals[keep], self.bvecs[keep], **kwargs)

    def compare(self, a, b):
        return compare_dwi.compare(a, b, n_bootstrap=100)

    def test_same_quality(self):
        result, rows = self.compare(self.a, self.other(_phantom(seed=1)[0]))
        self.assertEqual(result['better'], 'similar')
        self.assertLess(abs(result['score']), compare_dwi.TIE)
        self.assertEqual(len(rows), len(self.bvals))
        self.assertEqual(result['warnings'], [])

    def test_noise_and_swapped_scans(self):
        b = self.other(_phantom(noise=30.0, seed=1)[0])
        ab, _ = self.compare(self.a, b)
        ba, _ = self.compare(b, self.a)
        self.assertEqual((ab['better'], ba['better']), ('a', 'b'))
        self.assertEqual((ab['image_ranking'], ba['image_ranking']), (['a.nii.gz', 'b.nii.gz'],) * 2)
        self.assertAlmostEqual(ab['score'], -ba['score'], places=2)
        for metric in ('ndc', 'residual', 'noise'):
            self.assertGreater(ab['metrics'][metric]['score'], 0, metric)

    def test_intensity_gain_and_scale_factor_do_not_matter(self):
        ## the scaled values (up to 1e6) don't fit the stored int16
        result, _ = self.compare(self.a, self.other(self.data * 1000.0, scale=50.0))
        self.assertLess(abs(result['score']), 1.0)

    def test_nrrd(self):
        from dtiplayground.dmri.common.dwi import DWI
        path = self.dir + '/a.nrrd'
        DWI(self.a).writeImage(path, dest_type='nrrd', dtype='short')
        result, _ = self.compare(self.a, path)
        self.assertEqual(result['matched_volumes'], len(self.bvals))
        self.assertLess(abs(result['score']), 1.0)

    def test_masks(self):
        from dtiplayground.dmri.common.dwi import DWI
        mask = compare_dwi.load_scan(self.a)['mask']
        path = self.dir + '/mask.nii.gz'
        nib.save(nib.Nifti1Image(mask.astype(np.uint8), np.diag([-2.0, 2.0, 2.0, 1.0])), path)
        DWI(path).writeImage(self.dir + '/mask.nrrd', dest_type='nrrd')
        result, _ = compare_dwi.compare(self.a, self.a, masks=[path, self.dir + '/mask.nrrd'], n_bootstrap=20)
        self.assertEqual((result['score'], result['mask_ml'][0]), (0.0, result['mask_ml'][1]))

    def test_dropout(self):
        data = self.data.copy()
        for v in (5, 9, 13, 17):
            data[:, :, 10, v] *= 0.3
        result, rows = self.compare(self.a, self.other(data))
        self.assertEqual(result['better'], 'a')
        self.assertTrue(all(rows[v]['bad_slices_b'] > rows[v]['bad_slices_a'] for v in (5, 9, 13, 17)))

    def test_incomplete_scan(self):
        result, _ = self.compare(self.a, self.other(keep=np.arange(18)))
        self.assertEqual((result['better'], result['matched_volumes']), ('a', 18))
        self.assertGreater(result['metrics']['usable']['score'], 10)
        self.assertTrue(any('matched volumes' in w for w in result['warnings']))

    def test_reordered_volumes_are_matched(self):
        order = np.random.default_rng(2).permutation(len(self.bvals))
        result, rows = self.compare(self.a, self.other(keep=order))
        self.assertEqual(result['matched_volumes'], len(order))
        self.assertEqual([order[r['volume_b']] for r in rows if r['bval']], [r['volume_a'] for r in rows if r['bval']])

    def test_motion(self):
        data, rng = self.data.copy(), np.random.default_rng(3)
        for v in range(2, data.shape[3]):
            data[..., v] = shift(data[..., v], rng.normal(size=3) * 0.5, order=1, mode='nearest')
        result, _ = self.compare(self.a, self.other(data))
        self.assertEqual(result['better'], 'a')
        self.assertGreater(result['metrics']['motion']['b'], result['metrics']['motion']['a'] + 0.5)

    def test_displacement_in_mm(self):
        data, _, _ = _phantom(noise=0.0)
        scan = compare_dwi.load_scan(self.a)
        still = gaussian_filter(data[..., :1], (1, 1, 1, 0))
        moved = shift(still, (0.3, 0, 0, 0), order=3, mode='nearest') # 0.3 voxels of 2 mm
        d = compare_dwi.volume_displacement(moved, still, scan['mask'], scan['spacing'])
        self.assertAlmostEqual(d[0], 0.6, delta=0.06)

    def scan(self, name, data=None, keep=None, **kwargs):
        keep = np.arange(len(self.bvals)) if keep is None else keep
        data = self.data if data is None else data
        return _write(self.dir, name, data[..., keep], self.bvals[keep], self.bvecs[keep], **kwargs)

    def test_four_scans_are_ranked(self):
        paths = [self.scan(name, _phantom(noise=noise, seed=i)[0])
                 for i, (name, noise) in enumerate((('s30', 30.0), ('s10', 10.0), ('s45', 45.0), ('s20', 20.0)))]
        result, rows = compare_dwi.compare(*paths, n_bootstrap=100)
        self.assertEqual((result['ranking'], result['best']), (['B', 'D', 'A', 'C'], 'B'))
        self.assertEqual([s['rank'] for s in result['scans']], [3, 1, 4, 2])
        names = ['s10.nii.gz', 's20.nii.gz', 's30.nii.gz', 's45.nii.gz']
        self.assertEqual(result['image_ranking'], names)
        self.assertEqual([line.split()[-1] for line in compare_dwi.format_result(result)[-4:]], names)
        self.assertEqual(len(result['comparisons']), 6)
        self.assertEqual((len(rows), result['warnings']), (len(self.bvals), []))
        self.assertIn('noise_d', rows[0])
        self.assertIn('B has the highest image quality', compare_dwi.format_result(result))
        score = {tuple(c['scans']): c['score'] for c in result['comparisons']}
        self.assertAlmostEqual(score['A', 'C'], score['A', 'B'] + score['B', 'C'], delta=0.03) # they add up
        other, _ = compare_dwi.compare(*paths[::-1], n_bootstrap=100)
        self.assertEqual(other['ranking'], ['C', 'A', 'D', 'B']) # the same files
        two, _ = self.compare(paths[0], paths[2]) # the same volumes: the score of the pair is that of two scans
        self.assertAlmostEqual(two['score'], score['A', 'C'], places=2)

    def test_no_overwrite_adds_files(self):
        out = Path(self.dir).joinpath('results')
        write = lambda n, **kwargs: compare_dwi.write_result(out, {'n': n}, [{'volume_a': n}], **kwargs).name
        names = [write(n, overwrite=False) for n in (1, 2, 3)]
        self.assertEqual(names, ['dwi_comparison.json', 'dwi_comparison_2.json', 'dwi_comparison_3.json'])
        self.assertEqual([json.loads(out.joinpath(name).read_text())['n'] for name in names], [1, 2, 3])
        self.assertEqual(out.joinpath('dwi_comparison_volumes_3.tsv').read_text().split(), ['volume_a', '3'])
        out.joinpath('dwi_comparison_2.json').unlink() # a number isn't used again: the order stays that of the runs
        self.assertEqual(write(4, overwrite=False), 'dwi_comparison_4.json')
        self.assertEqual(write(5), 'dwi_comparison.json') # the default overwrites
        self.assertEqual(json.loads(out.joinpath('dwi_comparison.json').read_text())['n'], 5)
        self.assertEqual(len(list(out.iterdir())), 7)

    def test_image_names(self):
        self.assertEqual(compare_dwi.image_names(['/x/a.nrrd', '/y/b.nrrd']), ['a.nrrd', 'b.nrrd'])
        self.assertEqual(compare_dwi.image_names(['/x/dwi.nrrd', '/y/dwi.nrrd']), ['/x/dwi.nrrd', '/y/dwi.nrrd'])

    def test_three_scans_without_a_clear_best(self):
        paths = [self.scan('n30', _phantom(noise=30.0, seed=1)[0]), self.a, self.scan('same', _phantom(seed=2)[0])]
        result, _ = compare_dwi.compare(*paths, n_bootstrap=100)
        self.assertIsNone(result['best'])
        self.assertEqual((set(result['ranking'][:2]), result['ranking'][2]), ({'B', 'C'}, 'A'))
        self.assertEqual(result['similar_to_first'], result['ranking'][1:2])
        self.assertTrue(any(line.startswith('No clear best scan') for line in compare_dwi.format_result(result)))

    def test_three_scans_with_a_short_one(self):
        order = np.random.default_rng(2).permutation(len(self.bvals))
        result, rows = compare_dwi.compare(self.a, self.scan('order', keep=order), self.scan('short', keep=np.arange(18)), n_bootstrap=50)
        self.assertEqual((result['matched_volumes'], result['ranking'][2]), (18, 'C'))
        self.assertTrue(any('18 volumes are in all the scans (A 26, B 26, C 18)' in w for w in result['warnings']))
        self.assertTrue(all(order[r['volume_b']] == r['volume_a'] == r['volume_c'] for r in rows if r['bval']))

    def test_different_b0_volumes_left(self):
        ## A has the b=0 volumes 0 and 1; B lost one and has it at position 1, C at position 0: they are interchangeable
        n = len(self.bvals)
        b, c = np.r_[2, 0, 3:n], np.r_[0, 2:n]
        result, rows = compare_dwi.compare(self.a, self.scan('b1', keep=b), self.scan('c0', keep=c), n_bootstrap=20)
        self.assertEqual(sum(r['bval'] == 0 for r in rows), 1)
        self.assertEqual(result['matched_volumes'], n - 1)

    def test_number_of_scans_and_masks(self):
        for paths in ([self.a], [self.a] * 5):
            with self.assertRaisesRegex(compare_dwi.CompareError, 'takes 2 to 4'):
                compare_dwi.compare(*paths)
        with self.assertRaisesRegex(compare_dwi.CompareError, 'one per scan'):
            compare_dwi.compare(self.a, self.a, self.a, masks=['m1', 'm2'])
        with self.assertRaisesRegex(compare_dwi.CompareError, 'A and C: The voxel sizes'):
            compare_dwi.compare(self.a, self.a, self.scan('zoom', zoom=2.5))

    def test_other_sequence_is_refused(self):
        with self.assertRaisesRegex(compare_dwi.CompareError, 'voxel sizes'):
            self.compare(self.a, self.other(zoom=2.5))
        b = _write(self.dir, 'c', self.data, self.bvals * 2, self.bvecs)
        with self.assertRaisesRegex(compare_dwi.CompareError, 'not the same sequence'):
            self.compare(self.a, b)
        with self.assertRaisesRegex(compare_dwi.CompareError, 'File not found'):
            self.compare(self.a, self.dir + '/missing.nii.gz')

    def test_command(self):
        command = [sys.executable, str(ROOT.joinpath('bin', 'dmriprep.py')), 'compare-dwi', self.a]
        out = Path(self.dir).joinpath('out')
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [str(ROOT), os.environ.get('PYTHONPATH')])))
        run = subprocess.run(command + [self.other(_phantom(noise=30.0, seed=1)[0]), '-o', str(out)],
                             capture_output=True, text=True, env=env)  # this source tree, not an installed copy
        self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
        self.assertIn('A has the higher image quality', run.stdout + run.stderr)
        self.assertEqual(json.loads(out.joinpath('dwi_comparison.json').read_text())['better'], 'a')
        self.assertEqual(len(out.joinpath('dwi_comparison_volumes.tsv').read_text().splitlines()), len(self.bvals) + 1)
        run = subprocess.run(command + [self.a, self.a, '-o', str(out), '--no-overwrite'], capture_output=True, text=True, env=env)
        self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
        self.assertIn('Ranking: ', run.stdout + run.stderr)
        self.assertEqual(json.loads(out.joinpath('dwi_comparison.json').read_text())['better'], 'a') # still the first one
        self.assertEqual(len(json.loads(out.joinpath('dwi_comparison_2.json').read_text())['scans']), 3)
        run = subprocess.run(command + [self.dir + '/missing.nii.gz'], capture_output=True, text=True, env=env)
        self.assertEqual(run.returncode, 1)
        self.assertNotIn('Traceback', run.stdout + run.stderr)


if __name__ == '__main__':
    unittest.main()
