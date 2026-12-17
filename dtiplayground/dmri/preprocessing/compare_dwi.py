#   Comparison of the image quality of two raw DWI scans of one session (dmriprep compare-dwi)
#
#   Both scans have the same subject, scanner and sequence, so every volume of one scan has its counterpart (b-value and
#   gradient direction) in the other one. The metrics are computed on these matched volumes, with no reference to a
#   cohort, and each one becomes a log ratio of the two scans:
#
#   ndc        : 1 - neighboring DWI correlation (noise, motion, artifacts; all shells)
#   residual   : misfit of a robust tensor fit relative to the b=0 signal (the same, at b <= 1600)
#   noise      : high frequency noise relative to the b=0 signal (1/SNR)
#   motion     : displacement of the volumes from the signal predicted by the tensor fit (mm)
#   usable     : 1 / sqrt(volumes without a bad slice), over all the volumes of the scan (dropouts, incomplete scans)
#
#   The score is 100 x (the mean log ratio of the first four, the error per volume, + the log ratio of 'usable'), since
#   the error of an estimate goes with the error per volume / sqrt(volumes): about the percentage by which the errors of
#   one scan are lower than those of the other one. Positive: the first scan is better. Swapping the scans only changes
#   its sign.

import csv
import json
from pathlib import Path

import numpy as np

from dtiplayground.dmri.preprocessing import qc_metrics

METRICS = {'ndc': 'neighboring DWI correlation', 'residual': 'tensor fit residual (% of b=0)', 'noise': 'SNR (b=0)',
           'motion': 'motion (mm)', 'usable': 'volumes without bad slice'}
MOTION_FLOOR = 0.5 # mm, added to both scans: differences far below a voxel matter little, eddy corrects them
TIE = 5.0 # |score| below this is no relevant difference
MAX_ANGLE = 10.0 # degrees between the gradient directions of matched volumes
FIT_MAX_BVALUE = 1600 # shells of the tensor fit, as DTI_Estimate
MIN_FIT_DOF = 5 # volumes more than the 7 parameters of the fit
SIDECAR_KEYS = ('PhaseEncodingDirection', 'EchoTime', 'RepetitionTime', 'FlipAngle', 'MultibandAccelerationFactor',
                'ParallelReductionFactorInPlane', 'PartialFourier', 'ReceiveCoilName', 'MagneticFieldStrength')


class CompareError(ValueError):
    """The scans can't be compared (message for the user)."""


### input

def load_scan(path, mask_path=None, b0_threshold=50):
    """Data, gradients (voxel axes) and brain mask of a DWI (NRRD, or NIfTI with .bval/.bvec)."""
    from dtiplayground.dmri.common.dwi import DWI
    path = Path(path)
    if not path.is_file():
        raise CompareError("File not found: {}".format(path))
    name = path.name.lower()
    if not name.endswith(('.nrrd', '.nhdr', '.nii', '.nii.gz')):
        raise CompareError("Not a NRRD or NIfTI file: {}".format(path))
    try:
        image = DWI(str(path), filetype='nifti' if '.nii' in name else 'nrrd')
    except FileNotFoundError as e:
        raise CompareError("{}: gradient file not found ({})".format(path, e.filename))
    data, gradients = image.images, image.gradients
    if data.ndim != 4 or len(gradients) != data.shape[3]:
        raise CompareError("{}: not a DWI ({} gradients, image size {})".format(path, len(gradients), data.shape))
    data = np.nan_to_num(data.astype(np.float32, order='C')) # NIfTI data is in Fortran order: slices take 10x longer
    bvals = np.array([g['b_value'] for g in gradients], dtype=float)
    scan = {'path': str(path), 'data': data, 'bvals': bvals,
            'bvecs': np.array([g['nifti_gradient'] for g in gradients], dtype=float),
            'spacing': qc_metrics.voxel_spacing(image.information), 'sidecar': _sidecar(path)}
    if scan['spacing'] is None:
        raise CompareError("{}: no voxel size in the header".format(path))
    if not (bvals <= b0_threshold).any():
        raise CompareError("{}: no b=0 volume (b <= {:g})".format(path, b0_threshold))
    scan['mask'] = (_read_mask(mask_path, data.shape[:3]) if mask_path
                    else _brain_mask(data[..., bvals <= b0_threshold].mean(axis=3)))
    if scan['mask'].sum() < 100:
        raise CompareError("{}: the brain mask is empty, give one with --masks".format(path))
    return scan


def _sidecar(path):
    base = path.name
    for extension in ('.gz', '.nii', '.nrrd', '.nhdr'):
        if base.lower().endswith(extension):
            base = base[:-len(extension)]
    try:
        return json.loads(path.with_name(base + '.json').read_text())
    except (OSError, ValueError):
        return {}


def _brain_mask(b0):
    from dipy.segment.mask import median_otsu
    _, mask = median_otsu(b0, median_radius=2, numpass=2)
    return np.asarray(mask) > 0


def _read_mask(path, shape):
    if not Path(path).is_file():
        raise CompareError("File not found: {}".format(path))
    from dtiplayground.dmri.common.dwi import DWI
    mask = np.squeeze(DWI(str(path)).images)
    if mask.shape != tuple(shape):
        raise CompareError("{}: the mask size {} is not the image size {}".format(path, mask.shape, tuple(shape)))
    return mask > 0


### matched volumes

def match_volumes(a, b, b0_threshold=50, b_range=50):
    """Pairs (volume of a, volume of b) with the same b-value and gradient direction: the same position in the scan when
    it fits, otherwise the closest direction that is left. The b=0 volumes are paired in the order of the scan."""
    b0 = a['bvals'][:, None] <= b0_threshold, b['bvals'][None, :] <= b0_threshold
    cosine = np.abs(a['bvecs'] @ b['bvecs'].T)
    allowed = (b0[0] & b0[1]) | (~b0[0] & ~b0[1] & (np.abs(a['bvals'][:, None] - b['bvals'][None, :]) <= b_range)
                                & (cosine >= np.cos(np.radians(MAX_ANGLE))))
    pairs = {i: i for i in range(min(allowed.shape)) if allowed[i, i]}
    free_b = set(range(allowed.shape[1])) - set(pairs.values())
    for i in range(allowed.shape[0]):
        candidates = [j for j in sorted(free_b) if allowed[i, j]] if i not in pairs else []
        if candidates:
            pairs[i] = candidates[0] if b0[0][i, 0] else max(candidates, key=lambda j: cosine[i, j])
            free_b.remove(pairs[i])
    return np.array(sorted(pairs.items()), dtype=int).reshape(-1, 2)


def check_same_sequence(a, b, pairs, b0_threshold=50):
    """Warnings about differences between the scans; CompareError when they are not the same sequence."""
    if not np.allclose(a['spacing'], b['spacing'], rtol=0.02):
        raise CompareError("The voxel sizes differ ({} and {} mm): not the same sequence".format(
            *(' x '.join('{:.2f}'.format(v) for v in s['spacing']) for s in (a, b))))
    na, nb = len(a['bvals']), len(b['bvals'])
    if len(pairs) < 0.5 * min(na, nb) or not (a['bvals'][pairs[:, 0]] > b0_threshold).any():
        raise CompareError("Only {} volumes of the scans ({} and {} volumes) have the same b-value and gradient "
                           "direction: not the same sequence".format(len(pairs), na, nb))
    warnings = []
    if a['data'].shape[:3] != b['data'].shape[:3]:
        warnings.append("the image sizes differ: {} and {}".format(a['data'].shape[:3], b['data'].shape[:3]))
    if len(pairs) < max(na, nb):
        warnings.append("{} matched volumes, the scans have {} and {}: the metrics use the matched ones, 'usable' "
                        "counts all".format(len(pairs), na, nb))
    for key in SIDECAR_KEYS:
        va, vb = a['sidecar'].get(key), b['sidecar'].get(key)
        if va is None or vb is None:
            continue
        numbers = isinstance(va, (int, float)) and isinstance(vb, (int, float))
        if not (np.isclose(va, vb, rtol=0.01) if numbers else va == vb):
            warnings.append("{} differs: {} and {}".format(key, va, vb))
    ma, mb = (s['mask'].sum() for s in (a, b))
    if max(ma, mb) > 1.15 * min(ma, mb):
        warnings.append("the brain masks differ by {:.0f}% in volume, check them or give masks with --masks".format(
            100.0 * (max(ma, mb) / min(ma, mb) - 1)))
    return warnings


### metrics of one scan

def robust_tensor_prediction(y, bvals, bvecs, iterations=4, chunk=20000):
    """Signal (voxels, volumes) predicted by a tensor fit (with S0) that gives outliers little weight, so that a corrupted
    slice raises the residual of its own volume and not those of the others. The b=0 volumes keep their weight: there can
    be only one, and without it a single shell doesn't determine S0."""
    b = np.asarray(bvals, dtype=float)[:, None] / 1000.0
    x, yy, z = np.asarray(bvecs, dtype=float).T[:, :, None]
    design = np.hstack([np.ones_like(b), -b * x * x, -b * yy * yy, -b * z * z,
                        -2 * b * x * yy, -2 * b * x * z, -2 * b * yy * z])
    products = design[:, :, None] * design[:, None, :]
    ridge = 1e-6 * np.eye(7)
    diffusion = np.asarray(bvals) > 0
    out = np.empty(y.shape, dtype=np.float32)
    for start in range(0, len(y), chunk):
        s = y[start:start + chunk].astype(np.float64)
        scale = np.maximum(s.mean(axis=1, keepdims=True), 1e-6)
        s = np.maximum(s / scale, 0.01)
        logs = np.log(s)
        w = s ** 2
        for _ in range(iterations):
            w /= w.max(axis=1, keepdims=True)
            left = np.tensordot(w, products, axes=(1, 0)) + ridge
            beta = np.linalg.solve(left, ((w * logs) @ design)[..., None])[..., 0]
            p = np.exp(np.clip(beta @ design.T, -10.0, 3.0))
            r = s - p
            sigma = 1.4826 * np.median(np.abs(r), axis=1, keepdims=True) + 1e-3
            w = p ** 2 / np.where(diffusion, 1.0 + (r / (3.0 * sigma)) ** 2, 1.0) ** 2 # Geman-McClure
        out[start:start + chunk] = p * scale
    return out


def volume_displacement(observed, predicted, mask, spacing):
    """Mean displacement (mm) of each volume from its prediction by a rigid motion, linearized (one Gauss-Newton step):
    observed - predicted = -gradient(predicted) . (t + w x r) + intensity scale and offset."""
    from scipy.ndimage import binary_erosion
    inside = binary_erosion(mask, iterations=2)
    if inside.sum() < 100:
        inside = mask
    r = (np.stack(np.nonzero(inside), axis=1) * spacing).astype(np.float64)
    r -= r.mean(axis=0)
    out = np.empty(observed.shape[3])
    for v in range(observed.shape[3]):
        p = predicted[..., v]
        g = np.stack([d[inside] for d in np.gradient(p, *spacing)], axis=1).astype(np.float64)
        pi = p[inside].astype(np.float64)
        a = np.hstack([-g, -np.cross(r, g), pi[:, None], np.ones((len(pi), 1))]) # g . (w x r) = w . (r x g)
        x = np.linalg.lstsq(a.T @ a, a.T @ (observed[..., v][inside] - pi), rcond=None)[0]
        out[v] = np.linalg.norm(x[:3] + np.cross(x[3:6], r), axis=1).mean()
    return out


def noise_sigma(volumes, mask):
    """Noise standard deviation of each volume: the scaled MAD in the mask of an in-plane Laplacian difference, which
    removes everything that varies linearly (Immerkaer 1996)."""
    from scipy.ndimage import convolve1d
    out = np.empty(volumes.shape[3])
    for v in range(volumes.shape[3]):
        d = convolve1d(convolve1d(volumes[..., v], [1, -2, 1], axis=0), [1, -2, 1], axis=1)[mask]
        out[v] = 1.4826 * np.median(np.abs(d - np.median(d))) / 6.0
    return out


def scan_metrics(scan, volumes, b0_threshold=50):
    """Per volume values of the matched *volumes* (NaN where a metric doesn't apply) and the bad slices of all."""
    data, bvals, bvecs, mask = scan['data'][..., volumes], scan['bvals'][volumes], scan['bvecs'][volumes], scan['mask']
    n = len(volumes)
    s0 = float(data[..., bvals <= b0_threshold].mean(axis=3)[mask].mean())
    rows, _ = qc_metrics.neighboring_correlation(data, bvals, bvecs, mask, b0_threshold=b0_threshold)
    out = {'ndc': np.array([np.nan if r['ndc'] is None else 1.0 - r['ndc'] for r in rows]),
           'noise': noise_sigma(data, mask) / s0, 'residual': np.full(n, np.nan), 'motion': np.full(n, np.nan)}
    fit, _, _ = qc_metrics.select_shells(bvals, FIT_MAX_BVALUE)
    if fit.sum() >= 7 + MIN_FIT_DOF:
        y = data[mask][:, fit]
        p = robust_tensor_prediction(y, np.where(bvals[fit] <= b0_threshold, 0.0, bvals[fit]), bvecs[fit])
        out['residual'][fit] = np.sqrt(((y - p) ** 2).mean(axis=0)) / s0
        predicted = np.zeros(mask.shape + (int(fit.sum()),), dtype=np.float32)
        predicted[mask] = p
        out['motion'][fit] = volume_displacement(data[..., fit], predicted, mask, scan['spacing'])
    _, bad, _ = qc_metrics.bad_slices(scan['data'], scan['bvals'], mask=mask, b0_threshold=b0_threshold)
    out['bad_slices'] = bad.sum(axis=0)
    return out


### comparison

def _errors(m, volumes, index):
    """Error of a scan per metric (lower is better) for the matched volumes *index*."""
    with np.errstate(invalid='ignore'):
        out = {k: np.nan if np.isnan(m[k]).all() else float(np.nanmean(m[k][index])) for k in ('ndc', 'residual', 'noise', 'motion')}
    ## the volumes without a counterpart count as they are, the matched ones as resampled
    good = m['bad_slices'] == 0
    usable = good.sum() - good[volumes].sum() + good[volumes][index].sum()
    out['usable'] = 1.0 / np.sqrt(max(usable, 1))
    return out


def _log_ratios(ea, eb):
    floor = {'motion': MOTION_FLOOR}
    return {k: float(np.log((eb[k] + floor.get(k, 1e-9)) / (ea[k] + floor.get(k, 1e-9)))) for k in METRICS}


def _score(ratios):
    """Score (log ratio) from the log ratios of the metrics, see the top of the file."""
    return float(np.mean([v for k, v in ratios.items() if k != 'usable' and np.isfinite(v)]) + ratios['usable'])


def compare_metrics(ma, mb, pairs, shell_ids, n_bootstrap=1000, seed=0):
    """Log ratios of the errors (positive: a is better) and the score, with 95% intervals from resampling the matched
    volume pairs within their shell."""
    rng = np.random.default_rng(seed)
    groups = [np.nonzero(shell_ids == s)[0] for s in np.unique(shell_ids)]

    def ratios(index):
        return _log_ratios(_errors(ma, pairs[:, 0], index), _errors(mb, pairs[:, 1], index))

    everything = np.arange(len(pairs))
    point = ratios(everything)
    used = [k for k in METRICS if np.isfinite(point[k])]
    samples, scores = [], []
    for _ in range(n_bootstrap):
        r = ratios(np.concatenate([rng.choice(g, len(g)) for g in groups]))
        samples.append([r[k] for k in used])
        scores.append(100.0 * _score(r))
    samples = 100.0 * np.array(samples)
    ci = lambda x: [round(float(v), 2) for v in np.nanpercentile(x, [2.5, 97.5])]
    metrics = {k: {'score': round(100.0 * point[k], 2), 'ci95': ci(samples[:, i])} for i, k in enumerate(used)}
    return round(100.0 * _score(point), 2), ci(scores), metrics


def compare(path_a, path_b, masks=None, b0_threshold=50, n_bootstrap=1000, log=None):
    """Compare two DWI scans of one session; returns (result, rows of the matched volumes)."""
    log = log or (lambda m: None)
    scans = []
    for i, path in enumerate((path_a, path_b)):
        log("Loading {}".format(path))
        scans.append(load_scan(path, masks[i] if masks else None, b0_threshold))
    a, b = scans
    pairs = match_volumes(a, b, b0_threshold)
    warnings = check_same_sequence(a, b, pairs, b0_threshold)
    metrics = []
    for i, scan in enumerate(scans):
        log("Computing the metrics of {}".format(scan['path']))
        metrics.append(scan_metrics(scan, pairs[:, i], b0_threshold))
    bvals = a['bvals'][pairs[:, 0]]
    shell_ids = np.array(qc_metrics.shell_of(bvals, qc_metrics.shells(bvals, b0_threshold), b0_threshold))
    score, interval, per_metric = compare_metrics(metrics[0], metrics[1], pairs, shell_ids, n_bootstrap)
    decided = abs(score) >= TIE and interval[0] * interval[1] > 0
    everything = np.arange(len(pairs))
    errors = [_errors(m, pairs[:, i], everything) for i, m in enumerate(metrics)]
    for k, row in per_metric.items():
        row['a'], row['b'] = (_display(k, e[k], m) for e, m in zip(errors, metrics))
    if 'residual' not in per_metric:
        warnings.append("too few volumes for a tensor fit: no residual and motion")
    result = {'a': a['path'], 'b': b['path'], 'better': ('a' if score > 0 else 'b') if decided else 'similar',
              'score': score, 'score_ci95': interval, 'metrics': per_metric, 'matched_volumes': len(pairs),
              'volumes': [len(a['bvals']), len(b['bvals'])],
              'bad_slices': [int(m['bad_slices'].sum()) for m in metrics],
              'mask_ml': [round(float(s['mask'].sum() * np.prod(s['spacing']) / 1000.0), 1) for s in scans],
              'warnings': warnings}
    rows = []
    for n, (i, j) in enumerate(pairs):
        row = {'volume_a': int(i), 'volume_b': int(j), 'bval': int(shell_ids[n])}
        for k in ('ndc', 'residual', 'noise', 'motion'):
            for s, m in zip('ab', metrics):
                name, value = ('ndc', 1.0 - m[k][n]) if k == 'ndc' else (k, m[k][n])
                row['{}_{}'.format(name, s)] = qc_metrics._round(value, 5)
        row['bad_slices_a'], row['bad_slices_b'] = int(metrics[0]['bad_slices'][i]), int(metrics[1]['bad_slices'][j])
        rows.append(row)
    return result, rows


def _display(metric, error, m):
    """The value of a metric in its usual unit."""
    if metric == 'usable':
        return int((m['bad_slices'] == 0).sum())
    return round({'ndc': 1.0 - error, 'residual': 100.0 * error, 'noise': 1.0 / max(error, 1e-9)}.get(metric, error), 4)


def format_result(result):
    """Lines of text for the terminal."""
    out = ["A: {}".format(result['a']), "B: {}".format(result['b'])]
    out += ["WARNING: {}".format(w) for w in result['warnings']]
    out.append("{:<32}{:>10}{:>10}{:>9}   {}".format('', 'A', 'B', 'score', '95% interval'))
    for k, r in result['metrics'].items():
        out.append("{:<32}{:>10.4g}{:>10.4g}{:>+9.1f}   [{:+.1f}, {:+.1f}]".format(METRICS[k], r['a'], r['b'], r['score'], *r['ci95']))
    out.append("{:<52}{:>+9.1f}   [{:+.1f}, {:+.1f}]".format('QUALITY SCORE (> 0: A is better)', result['score'], *result['score_ci95']))
    if result['better'] == 'similar':
        out.append("Similar quality: the score is below {:g} or its interval includes 0".format(TIE))
    else:
        out.append("{} has the higher image quality".format(result['better'].upper()))
    return out


def write_result(out_dir, result, rows):
    """dwi_comparison.json and the matched volumes, dwi_comparison_volumes.tsv."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_dir.joinpath('dwi_comparison.json').write_text(json.dumps(result, indent=2) + '\n')
    qc_metrics.write_tsv(out_dir.joinpath('dwi_comparison_volumes.tsv'), rows)
    return out_dir
