#   Comparison of the image quality of two to four raw DWI scans of one session (dmriprep compare-dwi)
#
#   The scans have the same subject, scanner and sequence, so every volume of one scan has its counterpart (b-value and
#   gradient direction) in the others. The metrics are computed on these matched volumes, with no reference to a
#   cohort, and each one becomes a log ratio of two scans:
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
#
#   With more than two scans, the metrics of all of them are computed on the volumes that every scan has. The scores of
#   the pairs are then differences of one number per scan, so they add up (A - C = A - B + B - C) and give one ranking.
#   A scan is the best one only if it is better than each of the others by more than TIE, with an interval without 0.

import json
import re
from itertools import combinations
from pathlib import Path

import numpy as np

from dtiplayground.dmri.preprocessing import qc_metrics

METRICS = {'ndc': 'neighboring DWI correlation', 'residual': 'tensor fit residual (% of b=0)', 'noise': 'SNR (b=0)',
           'motion': 'motion (mm)', 'usable': 'volumes without bad slice'}
MOTION_FLOOR = 0.5 # mm, added to both scans: differences far below a voxel matter little, eddy corrects them
LABELS = 'ABCD' # of the scans, in the order given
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


def match_scans(scans, b0_threshold=50):
    """(volumes that all the scans have, as an array (volumes, scans); pairs of the first scan with each of the others)."""
    pairs = [match_volumes(scans[0], s, b0_threshold) for s in scans[1:]]
    others = [dict(p.tolist()) for p in pairs]
    matched = [[i] + [o[i] for o in others] for i in range(len(scans[0]['bvals'])) if all(i in o for o in others)]
    ## the b=0 volumes are interchangeable: those paired with different ones of the first scan still have a counterpart
    left = [[v for v in np.nonzero(s['bvals'] <= b0_threshold)[0].tolist() if v not in {m[k] for m in matched}]
            for k, s in enumerate(scans)]
    matched += [list(m) for m in zip(*left)]
    return np.array(sorted(matched), dtype=int).reshape(-1, len(scans)), pairs


def check_scans(scans, matched, pairs, b0_threshold=50):
    """Warnings about differences between the scans; CompareError when they are not the same sequence."""
    warnings = []
    for k, scan in enumerate(scans[1:], 1):
        prefix = '' if len(scans) == 2 else "{} and {}: ".format(LABELS[0], LABELS[k])
        try:
            warnings += [prefix + w for w in check_same_sequence(scans[0], scan, pairs[k - 1], b0_threshold)]
        except CompareError as e:
            raise CompareError(prefix + str(e))
    counts = [len(s['bvals']) for s in scans]
    if len(scans) > 2:
        text = ', '.join('{} {}'.format(l, n) for l, n in zip(LABELS, counts))
        if len(matched) < 0.5 * min(counts) or not (scans[0]['bvals'][matched[:, 0]] > b0_threshold).any():
            raise CompareError("Only {} volumes are in all the scans ({}): compare them in pairs".format(len(matched), text))
        if len(matched) < max(counts):
            warnings.append("{} volumes are in all the scans ({}): the metrics use these, 'usable' counts all".format(
                len(matched), text))
        short = [l for l, n in zip(LABELS, counts) if n < 0.5 * max(counts)]
        if short:
            warnings.append("{} limits the comparison of the other scans to a few volumes: compare them again without "
                            "it".format(' and '.join(short)))
    elif len(matched) < max(counts):
        warnings.append("{} matched volumes, the scans have {} and {}: the metrics use the matched ones, 'usable' "
                        "counts all".format(len(matched), *counts))
    sizes = [s['mask'].sum() for s in scans]
    if max(sizes) > 1.15 * min(sizes):
        warnings.append("the brain masks differ by {:.0f}% in volume{}, check them or give masks with --masks".format(
            100.0 * (max(sizes) / min(sizes) - 1), '' if len(scans) == 2 else ' ({} is the largest, {} the smallest)'.format(
                LABELS[int(np.argmax(sizes))], LABELS[int(np.argmin(sizes))])))
    return warnings


def check_same_sequence(a, b, pairs, b0_threshold=50):
    """Warnings about differences between two scans; CompareError when they are not the same sequence."""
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
    for key in SIDECAR_KEYS:
        va, vb = a['sidecar'].get(key), b['sidecar'].get(key)
        if va is None or vb is None:
            continue
        numbers = isinstance(va, (int, float)) and isinstance(vb, (int, float))
        if not (np.isclose(va, vb, rtol=0.01) if numbers else va == vb):
            warnings.append("{} differs: {} and {}".format(key, va, vb))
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


def compare_metrics(metrics, matched, shell_ids, n_bootstrap=1000, seed=0):
    """{(i, j): (score, 95% interval, {metric: score and interval})} of every pair of scans, positive when scan i is
    better. The intervals come from resampling the matched volumes within their shell, the same ones in all the scans."""
    rng = np.random.default_rng(seed)
    groups = [np.nonzero(shell_ids == s)[0] for s in np.unique(shell_ids)]
    pairs = list(combinations(range(len(metrics)), 2))

    def ratios(index):
        errors = [_errors(m, matched[:, k], index) for k, m in enumerate(metrics)]
        return [_log_ratios(errors[i], errors[j]) for i, j in pairs]

    points = ratios(np.arange(len(matched)))
    samples = [ratios(np.concatenate([rng.choice(g, len(g)) for g in groups])) for _ in range(n_bootstrap)]
    ci = lambda x: [round(float(v), 2) for v in np.nanpercentile(x, [2.5, 97.5])]
    out = {}
    for n, pair in enumerate(pairs):
        point, resampled = points[n], [r[n] for r in samples]
        out[pair] = (round(100.0 * _score(point), 2), ci([100.0 * _score(r) for r in resampled]),
                     {k: {'score': round(100.0 * point[k], 2), 'ci95': ci([100.0 * r[k] for r in resampled])}
                      for k in METRICS if np.isfinite(point[k])})
    return out


def _decided(score, interval):
    return abs(score) >= TIE and interval[0] * interval[1] > 0


def rank_scans(comparisons, n):
    """(scans from the best to the worst, scans of similar quality as the first one of these) from compare_metrics."""
    ranking = sorted(range(n), key=lambda i: -comparisons[(0, i)][0] if i else 0.0, reverse=True)
    best = ranking[0]
    return ranking, [i for i in ranking[1:] if not _decided(*comparisons[(min(i, best), max(i, best))][:2])]


def image_names(paths):
    """File names of the images, or their paths when two of them (in different folders) have the same name."""
    names = [Path(p).name for p in paths]
    return names if len(set(names)) == len(names) else [str(p) for p in paths]


def compare(*paths, masks=None, b0_threshold=50, n_bootstrap=1000, log=None):
    """Compare two to four DWI scans of one session; returns (result, rows of the matched volumes)."""
    log = log or (lambda m: None)
    if not 2 <= len(paths) <= len(LABELS):
        raise CompareError("{} scan(s) given: compare-dwi takes 2 to {}".format(len(paths), len(LABELS)))
    if masks and len(masks) != len(paths):
        raise CompareError("{} mask(s) for {} scans: --masks needs one per scan, in the same order".format(len(masks), len(paths)))
    scans = []
    for i, path in enumerate(paths):
        log("Loading {}".format(path))
        scans.append(load_scan(path, masks[i] if masks else None, b0_threshold))
    labels = LABELS[:len(scans)]
    matched, pairs = match_scans(scans, b0_threshold)
    warnings = check_scans(scans, matched, pairs, b0_threshold)
    metrics = []
    for i, scan in enumerate(scans):
        log("Computing the metrics of {}".format(scan['path']))
        metrics.append(scan_metrics(scan, matched[:, i], b0_threshold))
    bvals = scans[0]['bvals'][matched[:, 0]]
    shell_ids = np.array(qc_metrics.shell_of(bvals, qc_metrics.shells(bvals, b0_threshold), b0_threshold))
    comparisons = compare_metrics(metrics, matched, shell_ids, n_bootstrap)
    ranking, similar = rank_scans(comparisons, len(scans))
    everything = np.arange(len(matched))
    errors = [_errors(m, matched[:, i], everything) for i, m in enumerate(metrics)]
    used = comparisons[(0, 1)][2]
    values = [{k: _display(k, e[k], m) for k in used} for e, m in zip(errors, metrics)]
    if 'residual' not in used:
        warnings.append("too few volumes for a tensor fit: no residual and motion")
    volumes = [len(s['bvals']) for s in scans]
    bad_slices = [int(m['bad_slices'].sum()) for m in metrics]
    mask_ml = [round(float(s['mask'].sum() * np.prod(s['spacing']) / 1000.0), 1) for s in scans]
    result = {}
    if len(scans) == 2: ## the keys of the comparison of two scans (since 0.9.27)
        score, interval, per_metric = comparisons[(0, 1)]
        result = {'a': scans[0]['path'], 'b': scans[1]['path'],
                  'better': ('a' if score > 0 else 'b') if _decided(score, interval) else 'similar',
                  'score': score, 'score_ci95': interval,
                  'metrics': {k: dict(row, a=values[0][k], b=values[1][k]) for k, row in per_metric.items()},
                  'volumes': volumes, 'bad_slices': bad_slices, 'mask_ml': mask_ml}
    result.update({
        'scans': [{'label': labels[i], 'path': s['path'], 'rank': ranking.index(i) + 1, 'volumes': volumes[i],
                   'bad_slices': bad_slices[i], 'mask_ml': mask_ml[i], 'values': values[i]} for i, s in enumerate(scans)],
        'ranking': [labels[i] for i in ranking], 'image_ranking': image_names([scans[i]['path'] for i in ranking]),
        'best': None if similar else labels[ranking[0]],
        'similar_to_first': [labels[i] for i in similar],
        'comparisons': [{'scans': [labels[i], labels[j]], 'score': score, 'score_ci95': interval,
                         'better': labels[i if score > 0 else j] if _decided(score, interval) else 'similar',
                         'metrics': per_metric} for (i, j), (score, interval, per_metric) in comparisons.items()],
        'matched_volumes': len(matched), 'warnings': warnings})
    rows = []
    for n, volume in enumerate(matched):
        row = {'volume_{}'.format(l.lower()): int(v) for l, v in zip(labels, volume)}
        row['bval'] = int(shell_ids[n])
        for k in ('ndc', 'residual', 'noise', 'motion'):
            for l, m in zip(labels, metrics):
                row['{}_{}'.format(k, l.lower())] = qc_metrics._round(1.0 - m[k][n] if k == 'ndc' else m[k][n], 5)
        for l, m, v in zip(labels, metrics, volume):
            row['bad_slices_{}'.format(l.lower())] = int(m['bad_slices'][v])
        rows.append(row)
    return result, rows


def _display(metric, error, m):
    """The value of a metric in its usual unit."""
    if metric == 'usable':
        return int((m['bad_slices'] == 0).sum())
    return round({'ndc': 1.0 - error, 'residual': 100.0 * error, 'noise': 1.0 / max(error, 1e-9)}.get(metric, error), 4)


def format_result(result):
    """Lines of text for the terminal."""
    if len(result['scans']) > 2:
        return _format_ranking(result)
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
    return out + _format_image_ranking(result)


def _format_ranking(result):
    scans, first = result['scans'], result['ranking'][0]
    out = ["{}: {}".format(s['label'], s['path']) for s in scans]
    out += ["WARNING: {}".format(w) for w in result['warnings']]
    out.append("{:<32}".format('') + ''.join('{:>10}'.format(s['label']) for s in scans))
    for k in scans[0]['values']:
        out.append("{:<32}".format(METRICS[k]) + ''.join('{:>10.4g}'.format(s['values'][k]) for s in scans))
    to_first = {first: 0.0}
    for c in result['comparisons']:
        if first in c['scans']:
            other = c['scans'][1 - c['scans'].index(first)]
            to_first[other] = c['score'] if other == c['scans'][0] else -c['score']
    out.append("{:<32}".format('QUALITY SCORE relative to {}'.format(first)) + ''.join('{:>+10.1f}'.format(to_first[s['label']]) for s in scans))
    out.append("Pairs (score > 0: the first one is better)")
    for c in result['comparisons']:
        out.append("  {} - {}{:>+9.1f}   {:<18}{}".format(*c['scans'], c['score'], '[{:+.1f}, {:+.1f}]'.format(*c['score_ci95']),
                   'similar' if c['better'] == 'similar' else c['better'] + ' is better'))
    if result['best']:
        out.append("{} has the highest image quality".format(first))
    else:
        out.append("No clear best scan: {} has the highest score, but {} similar quality (score below {:g} or interval with 0)".format(
            first, ' and '.join(result['similar_to_first']) + (' has' if len(result['similar_to_first']) == 1 else ' have'), TIE))
    return out + _format_image_ranking(result)


def _format_image_ranking(result):
    return ["Ranking: {}".format(', '.join(result['ranking']))] + [
        "  {}. {}  {}".format(n, label, name) for n, (label, name) in enumerate(zip(result['ranking'], result['image_ranking']), 1)]


def write_result(out_dir, result, rows, overwrite=True):
    """Writes dwi_comparison.json and the matched volumes, dwi_comparison_volumes.tsv; returns the path of the first one.
    Without *overwrite*, the files of earlier comparisons are kept and both names get the next number (_2, _3, ...)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    text = json.dumps(result, indent=2) + '\n'
    suffix = '' if overwrite else _next_suffix(out_dir)
    while True:
        path = out_dir.joinpath('dwi_comparison{}.json'.format(suffix))
        try:
            with open(path, 'w' if overwrite else 'x') as f:
                f.write(text)
            break
        except FileExistsError: # written by another comparison in the meantime
            suffix = _next_suffix(out_dir)
    qc_metrics.write_tsv(out_dir.joinpath('dwi_comparison_volumes{}.tsv'.format(suffix)), rows)
    return path


def _next_suffix(out_dir):
    """'' in a folder without comparisons, otherwise _<n> with the number after the highest one."""
    names = [re.fullmatch(r'dwi_comparison(?:_volumes)?(?:_(\d+))?\.(?:json|tsv)', p.name) for p in out_dir.iterdir()]
    numbers = [int(m.group(1) or 1) for m in names if m]
    return '_{}'.format(max(numbers) + 1) if numbers else ''
