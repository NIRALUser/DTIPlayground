"""Recalibration of the predictive SDs and SD-based blends from the cell dumps (additional technical review).

Units: deviations from the age-bin norm (z = (y - mean) / sd of the age bin). Per hidden cell: truth t, local base b
(PPCA + SIREN within 4 mm, PPCA beyond) with SD s_b (the PPCA posterior SD, calibrated per measure on whole profiles),
transformer g with SD s_g (calibrated per measure on its holdout), learned blend weight w (weight table cross-fitted by
subject, as dump_analysis.py). Bands: the 10 distance bands of the weight table (0-0.5 ... >20 mm, missing family).

SD variants of the learned blend:
  published     sqrt((1-w) s_b^2 + w s_g^2)                  (mixture variance without the between-component term)
  recal         published x kappa_mb                          (kappa per measure x band, cross-fitted by subject)
  transferred   published x kappa_mb fitted once on all development cells (bcp) and applied unchanged to the
                untouched test (e1) and HBCD (e3): transfer of the development factors
  convex        sqrt((1-w)^2 s_b'^2 + w^2 s_g'^2 + 2 w (1-w) rho s_b' s_g'), with s_b' = kappa^b_mb s_b and
                s_g' = kappa^g_mb s_g recalibrated per measure x band and rho_mb the correlation of the standardized
                errors of b and g (all cross-fitted by subject): the error variance of the convex combination
and the component SDs alone: local (s_b, s_b'), transformer (s_g, s_g').
Blends from the recalibrated SDs: precision (w = s_b'^-2 / (s_b'^-2 + s_g'^-2)) and correlated precision (the
variance-minimizing weight of two correlated estimators, clipped to [0, 1]); scored like the paper (dump_analysis.scores)
and per scan.
Cross-fitting: 5 folds by subject (the folds of dump_analysis.crossfit_w).

Writes cache/recal_<ds>_calib.csv (variant, seed, pattern, metric, band, load class: n, sum z^2, n |z| <= 1.96),
cache/recal_<ds>_results.csv (blend setting, seed, scores) and cache/recal_<ds>_scans.csv (per-scan scores).
Load class: for the real-mask pattern of e1/e3, the share of the scan's locations hidden (realmask.py passes);
otherwise "-". CPU, about 10 minutes per dataset.

usage: recalibration.py [bcp] [e1] [e3]
"""
import os
import sys

import numpy as np
import pandas as pd

import common as C
import dump_analysis as D

BAND = D.BAND
SHARE = [(0, 0.05, "<5"), (0.05, 0.1, "5-10"), (0.1, 0.25, "10-25"), (0.25, 0.5, "25-50"), (0.5, 1.01, ">50")]


def folds_of(df, folds=5):
    subs = df.scan.map(C.subject_of)
    u = np.random.default_rng(0).permutation(subs.unique())
    return subs.map({s: i % folds for i, s in enumerate(u)}).to_numpy()


def crossfit(key, values, fold, fn):
    """Per key (measure x band): fn(training values) applied to the test fold; values is a dict of arrays."""
    out = np.full(len(key), np.nan)
    for k in np.unique(fold):
        te, tr = fold == k, fold != k
        tab = {}
        kt = key[tr]
        for kk in np.unique(kt):
            sel = np.flatnonzero(tr)[kt == kk]
            tab[kk] = fn({n: v[sel] for n, v in values.items()})
        out[te] = [tab.get(kk, np.nan) for kk in key[te]]
    return out


def kappa(v):
    z = v["e"] / v["s"]
    z = z[np.isfinite(z)]
    return float(np.sqrt(np.mean(z ** 2))) if len(z) > 20 else 1.0


def rho(v):
    a, b = v["a"], v["b"]
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 20 else 0.0


def load_dataset(name):
    spec = D.DATASETS[name]
    parts = []
    for seed, d, _, _ in spec["seeds"]:
        A = D.load(d)
        if A is None:
            continue
        A = D.split_local(A)
        A["seed"] = seed
        A["scan"] = A.scan + "#{}".format(seed)
        parts.append(A)
    return pd.concat(parts, ignore_index=True)


def main(names):
    for name in names:
        X = load_dataset(name)
        print(name, len(X), "cells", flush=True)
        sd, m0 = X.sd.to_numpy(), X["mean"].to_numpy()
        t = (X.truth.to_numpy() - m0) / sd
        b, g = (X.base.to_numpy() - m0) / sd, (X.model_pred.to_numpy() - m0) / sd
        sb, sg = X.base_sd.to_numpy() / sd, X.model_sd.to_numpy() / sd
        w = D.crossfit_w(X)
        w = np.where(np.isfinite(w), w, 0.5)
        ok = np.isfinite(b) & np.isfinite(g)
        bnd = D.band(X)
        key = X.metric.to_numpy() * 10 + bnd
        fold = folds_of(X)
        # component recalibration per measure x band
        kb = crossfit(key, {"e": b - t, "s": sb}, fold, kappa)
        kg = crossfit(key, {"e": g - t, "s": sg}, fold, kappa)
        sb2, sg2 = sb * kb, sg * kg
        r = crossfit(key, {"a": (b - t) / sb2, "b": (g - t) / sg2}, fold, rho)
        r = np.where(np.isfinite(r), r, 0.0)
        blend = np.where(ok, (1 - w) * b + w * g, np.where(np.isfinite(b), b, g))
        s_pub = np.where(ok, np.sqrt((1 - w) * sb ** 2 + w * sg ** 2), np.where(np.isfinite(sb), sb, sg))
        kp = crossfit(key, {"e": blend - t, "s": s_pub}, fold, kappa)
        s_rec = s_pub * kp
        # transfer: factors fitted once on all development cells (bcp), applied unchanged to the other datasets
        kfile = "{}/recal_kappa_dev.csv".format(C.CACHE)
        if name == "bcp":
            kt = {}
            for kk in np.unique(key):
                kt[kk] = kappa({"e": (blend - t)[key == kk], "s": s_pub[key == kk]})
            pd.DataFrame({"key": list(kt), "kappa": list(kt.values())}).to_csv(kfile, index=False)
        s_tr = None
        if name != "bcp" and os.path.isfile(kfile):
            kt = pd.read_csv(kfile).set_index("key").kappa.to_dict()
            s_tr = s_pub * np.array([kt.get(kk, 1.0) for kk in key])
        s_cvx = np.where(ok, np.sqrt(np.clip((1 - w) ** 2 * sb2 ** 2 + w ** 2 * sg2 ** 2
                                             + 2 * w * (1 - w) * r * sb2 * sg2, 1e-12, None)), s_rec)
        # SD-based blends
        wp = np.where(ok, sb2 ** -2 / (sb2 ** -2 + sg2 ** -2), 0.0)
        wc = np.where(ok, np.clip((sb2 ** 2 - r * sb2 * sg2) / np.clip(sb2 ** 2 + sg2 ** 2 - 2 * r * sb2 * sg2, 1e-9,
                                                                         None), 0, 1), 0.0)
        wp0 = np.where(ok, sb ** -2 / (sb ** -2 + sg ** -2), 0.0)
        wf = np.where(X.near, 0.25, 0.75)
        preds = {"learned table": blend, "fixed 0.25/0.75": np.where(ok, (1 - wf) * b + wf * g, blend),
                 "precision (published SDs)": np.where(ok, (1 - wp0) * b + wp0 * g, blend),
                 "precision (recalibrated SDs)": np.where(ok, (1 - wp) * b + wp * g, blend),
                 "correlated precision (recalibrated)": np.where(ok, (1 - wc) * b + wc * g, blend),
                 "PPCA + SIREN": b, "transformer": np.where(np.isfinite(g), g, b)}
        res, scs = [], []
        for lab, p in preds.items():
            y = m0 + sd * p
            for seed in sorted(X.seed.unique()):
                sel = (X.seed == seed).to_numpy()
                res.append(dict(setting=lab, seed=seed, **D.scores(X[sel], y[sel])))
                s = D.scan_scores(X[sel], y[sel])
                s["scan"] = s.scan.str.replace(r"#\d+$", "", regex=True)
                scs.append(s.assign(setting=lab, seed=seed))
        pre = "{}/recal_{}_".format(C.CACHE, name)
        pd.DataFrame(res).to_csv(pre + "results.csv", index=False)
        pd.concat(scs, ignore_index=True).to_csv(pre + "scans.csv", index=False)
        # load class of the real-mask passes
        load = np.full(len(X), "-", dtype=object)
        pf = "{}/realmask_{}_passes.csv".format(C.CACHE, name)
        if os.path.isfile(pf):
            P = pd.read_csv(pf)
            cls = pd.cut(P.share_hidden, [lo for lo, _, _ in SHARE] + [SHARE[-1][1]], right=False,
                         labels=[s for _, _, s in SHARE]).astype(str)
            m = dict(zip(zip(P.scan, P.k), cls))
            rm = (X.pattern == "real mask").to_numpy()
            load[rm] = [m.get(key_, "-") for key_ in zip(X.scan[rm], X.k[rm])]
        variants = {"published": (blend, s_pub), "recal": (blend, s_rec), "convex": (blend, s_cvx),
                    **({"transferred": (blend, s_tr)} if s_tr is not None else {}),
                    "local, published": (b, sb), "local, recal": (b, sb2),
                    "transformer, published": (g, sg), "transformer, recal": (g, sg2)}
        cal = []
        for lab, (p, s) in variants.items():
            z = (p - t) / s
            okz = np.isfinite(z)
            df = pd.DataFrame({"seed": X.seed, "pattern": X.pattern, "metric": X.metric, "band": bnd, "load": load,
                               "z2": np.where(okz, z, 0) ** 2, "within": (np.abs(z) <= 1.96) & okz, "n": okz})
            a = df.groupby(["seed", "pattern", "metric", "band", "load"]).agg(
                n=("n", "sum"), z2=("z2", "sum"), within=("within", "sum")).reset_index()
            cal.append(a.assign(variant=lab))
        pd.concat(cal, ignore_index=True).to_csv(pre + "calib.csv", index=False)
        print(name, "done", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or ["bcp", "e1", "e3"])
