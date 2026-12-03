"""v17 runs (cutoff sweep, training-seed variance; additional technical review). Processes the runs that have finished.

Runs (testProfiles/ImputeValidation/v17, cell dumps dump_<run>):
  T_s{s}_t{t}   transformer (192x6, patch 8, 400 epochs) + PPCA with kNN and SIREN on the residuals at EVERY distance
                (--max-distance 0); development seed s (0-2), training seed t (0-2). The dumps hold the PPCA prediction
                alone (pop) next to the local prediction (base), so any SIREN cutoff c is rebuilt offline:
                b_c = local where dist <= c, PPCA beyond (c = 0: PPCA alone).
  U_s{s}_t{t}   graph U-Net (L4 h128 x1, hybrid, 60 epochs) + PPCA + SIREN within 4 mm.
  UE1_s{s}_t0   the U-Net on the untouched subjects (seeds 3-5), paired with the transformer of v16/dump_E1_s{s}.

Analyses
  (E2) cutoff sweep c in {0, 2, 3, 4, 6, inf} mm for SIREN (and kNN at 4 mm and inf): scores of b_c alone, of the
       fixed blend (0.25 within c, 0.75 beyond) and of the learned table refitted for each c (cross-fitted by subject,
       bands by distance only, so that the weight curves of different cutoffs are comparable); weight curves (table fitted
       on all cells of the run); error by distance bin for PPCA alone, b_4, the transformer and the learned blend.
  (E3) per-scan scores per run for the transformer and the U-Net alone and in blends; contrasts with training-seed
       variance: per development seed the spread over training seeds, and a nested bootstrap (subjects resampled,
       training seeds resampled within each development seed).
  reproduction: the transformer of T_s{s}_t0 against v15/R3 (same development seed, same settings).
Caches: cache/v17_<kind>.csv; macros (prefix mr) and tables tables/mr_cutoff.tex, mr_trainvar.tex via macros().

usage: v17_analysis.py            process every finished run not yet in the caches
       v17_analysis.py --redo     reprocess all finished runs
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

import common as C
import dump_analysis as D

V17 = C.ROOT + "/v17"
CUTS = [0.0, 2.0, 3.0, 4.0, 6.0, np.inf]
CUT_LABEL = {0.0: "PPCA alone", 2.0: "2 mm", 3.0: "3 mm", 4.0: "4 mm", 6.0: "6 mm", np.inf: "none"}
EDGES = [0, 0.5, 1, 2, 3, 4, 6, 10, 20, np.inf]
BANDS = ["0-0.5", "0.5-1", "1-2", "2-3", "3-4", "4-6", "6-10", "10-20", ">20", "family"]
TF_TAG, GU_TAG = "patch8 d192 L6", "graph-unet"


def finished(run):
    log = "{}/{}.log".format(V17, run)
    return os.path.isfile(log) and "Wrote the validation" in open(log).read() and os.path.isdir(
        "{}/dump_{}".format(V17, run))


def load(d, tag):
    rows = []
    for f in sorted(glob.glob(d + "/*.npz")):
        z = np.load(f)
        if tag not in str(z["model"]):
            continue
        keys = ["position", "metric", "pattern", "truth", "mean", "sd", "dist", "base", "near", "base_sd",
                "model_pred", "model_sd"] + (["pop"] if "pop" in z.files else [])
        rows.append(pd.DataFrame({k: z[k] for k in keys}).assign(
            scan=str(z["scan"]), age_bin=str(z["age_bin"]), local=str(z["local"]), call=os.path.basename(f)))
    if not rows:
        return None
    X = pd.concat(rows, ignore_index=True)
    X["age_bin"] = X.age_bin.str.replace("^BCP ", "", regex=True)
    X["k"] = X.groupby(["scan", "local"]).call.transform(lambda c: pd.factorize(c)[0])
    locs = X.local.unique()
    sir = [l for l in locs if "siren" in l]
    knn = [l for l in locs if "knn" in l]
    key = ["scan", "k", "position", "metric"]
    A = X[X.local == (sir[0] if sir else locs[0])].drop(columns=["local"]).reset_index(drop=True)
    if knn and sir:
        B = X[X.local == knn[0]][key + ["base"]].rename(columns={"base": "base_knn"})
        A = A.merge(B, on=key, how="left")
    return A


def dband(X):
    d = X.dist.to_numpy()
    fam = ~np.isfinite(d) | (X.pattern == "whole measure").to_numpy()
    return np.where(fam, 9, np.clip(np.searchsorted(EDGES, np.where(np.isfinite(d), d, 0), side="right") - 1, 0, 8))


def fit_w(t, b, g, key, cw):
    ok = np.isfinite(b) & np.isfinite(g) & np.isfinite(t)
    num = pd.Series(cw[ok] * ((t - b) * (g - b))[ok]).groupby(key[ok]).sum()
    den = pd.Series(cw[ok] * ((g - b) ** 2)[ok]).groupby(key[ok]).sum()
    return (num / den.clip(lower=1e-9)).clip(0, 1)


def crossfit(X, t, b, g, key, cw, folds=5):
    subs = X.scan.map(C.subject_of)
    u = np.random.default_rng(0).permutation(subs.unique())
    fold = subs.map({s: i % folds for i, s in enumerate(u)}).to_numpy()
    w = np.full(len(X), 0.5)
    for k in range(folds):
        te = fold == k
        tab = fit_w(t[~te], b[~te], g[~te], key[~te], cw[~te]).to_dict()
        w[te] = [tab.get(kk, 0.5) for kk in key[te]]
    return w


def mix(b, g, w):
    ok = np.isfinite(b) & np.isfinite(g)
    return np.where(ok, (1 - w) * b + w * g, np.where(np.isfinite(b), b, g))


def per_scan(X, y, **tags):
    s = D.scan_scores(X, y)
    return s.assign(**tags)


def process_T(run, s, t):
    X = load("{}/dump_{}".format(V17, run), TF_TAG)
    if X is None or "pop" not in X:
        return None
    sd, m0 = X.sd.to_numpy(), X["mean"].to_numpy()
    tz = (X.truth.to_numpy() - m0) / sd
    pop = (X["pop"].to_numpy() - m0) / sd
    sir = (X.base.to_numpy() - m0) / sd
    knn = (X.base_knn.to_numpy() - m0) / sd if "base_knn" in X else None
    g = (X.model_pred.to_numpy() - m0) / sd
    d = X.dist.to_numpy()
    bnd = dband(X)
    key = X.metric.to_numpy() * 10 + bnd
    cw = D.cell_weight(X)
    res, wc, dist_rows, sc = [], [], [], []
    tags = dict(run=run, s=s, t=t)
    locals_ = [("siren", sir)] + ([("knn", knn)] if knn is not None else [])
    for lname, loc in locals_:
        for c in CUTS:
            if lname == "knn" and c not in (0.0, 4.0, np.inf):
                continue
            within = np.isfinite(d) & (d <= c) & np.isfinite(loc)
            b = np.where(within, loc, pop)
            w_cf = crossfit(X, tz, b, g, key, cw)
            w_fx = np.where(within, 0.25, 0.75)
            preds = {"local": b, "fixed": mix(b, g, w_fx), "learned": mix(b, g, w_cf)}
            for st, p in preds.items():
                y = m0 + sd * p
                res.append(dict(tags, local=lname, cut=c, setting=st, **D.scores(X, y)))
                if c == 4.0 and lname == "siren" or (c == 0.0 and lname == "siren" and st == "local"):
                    sc.append(per_scan(X, y, setting="{} {} c{}".format(lname, st, c), **tags))
            tab = fit_w(tz, b, g, key, cw)
            for kk, wv in tab.items():
                wc.append(dict(tags, local=lname, cut=c, metric=C.METRICS[kk // 10], band=BANDS[kk % 10], weight=wv))
            if lname == "siren" and c in (0.0, 4.0, np.inf):
                for st, p in [("local", b), ("learned", preds["learned"])] + ([("transformer", g)] if c == 0.0 else []):
                    lab = {"local": CUT_LABEL[c] if c else "PPCA alone"}.get(st, st)
                    e2 = (m0 + sd * p - X.truth.to_numpy()) ** 2
                    r2 = (m0 - X.truth.to_numpy()) ** 2
                    dbin = np.where(np.isfinite(d), np.clip(np.searchsorted(D.DIST_EDGES, d, side="right") - 1, 0, 7), -1)
                    a = pd.DataFrame({"pattern": X.pattern, "metric": X.metric, "dbin": dbin, "e2": e2, "r2": r2}
                                     ).groupby(["pattern", "metric", "dbin"]).agg(e2=("e2", "sum"), r2=("r2", "sum"),
                                                                                  n=("e2", "size")).reset_index()
                    dist_rows.append(a.assign(setting=st if st == "transformer" else
                                              ("PPCA alone" if (st == "local" and c == 0.0) else
                                               "{} (cut {})".format(st, CUT_LABEL[c])), **tags))
    y = m0 + sd * g
    res.append(dict(tags, local="-", cut=np.nan, setting="transformer", **D.scores(X, y)))
    sc.append(per_scan(X, y, setting="transformer", **tags))
    return (pd.DataFrame(res), pd.DataFrame(wc), pd.concat(dist_rows, ignore_index=True),
            pd.concat(sc, ignore_index=True))


def process_U(run, s, t):
    X = load("{}/dump_{}".format(V17, run), GU_TAG)
    if X is None:
        return None
    sd, m0 = X.sd.to_numpy(), X["mean"].to_numpy()
    tz = (X.truth.to_numpy() - m0) / sd
    b = (X.base.to_numpy() - m0) / sd
    g = (X.model_pred.to_numpy() - m0) / sd
    key = X.metric.to_numpy() * 10 + dband(X)
    cw = D.cell_weight(X)
    near = X.near.to_numpy()
    tags = dict(run=run, s=s, t=t)
    preds = {"unet": g, "unet fixed": mix(b, g, np.where(near, 0.25, 0.75)),
             "unet learned": mix(b, g, crossfit(X, tz, b, g, key, cw)), "siren local c4.0": b}
    res, sc = [], []
    for st, p in preds.items():
        y = m0 + sd * p
        res.append(dict(tags, local="siren", cut=4.0, setting=st, **D.scores(X, y)))
        sc.append(per_scan(X, y, setting=st, **tags))
    return pd.DataFrame(res), pd.concat(sc, ignore_index=True)


def process_UE1(run, s):
    """U-Net on the untouched subjects, paired with the transformer of v16/dump_E1_s{s} on the same cells."""
    U = load("{}/dump_{}".format(V17, run), GU_TAG)
    T = D.load(C.ROOT + "/v16/dump_E1_s{}".format(s))
    if U is None or T is None:
        return None
    T = D.split_local(T)
    key = ["scan", "k", "position", "metric"]
    M = U.merge(T[key + ["truth", "model_pred", "base"]].rename(
        columns={"truth": "truth_t", "model_pred": "tf", "base": "base_t"}), on=key, how="inner")
    match = len(M) / len(U)
    M = M[np.isclose(M.truth, M.truth_t)]
    sd, m0 = M.sd.to_numpy(), M["mean"].to_numpy()
    tz = (M.truth.to_numpy() - m0) / sd
    b = (M.base.to_numpy() - m0) / sd
    g = (M.model_pred.to_numpy() - m0) / sd
    tf = (M.tf.to_numpy() - m0) / sd
    key2 = M.metric.to_numpy() * 10 + dband(M)
    cw = D.cell_weight(M)
    near = M.near.to_numpy()
    tags = dict(run=run, s=s, t=0)
    preds = {"unet": g, "transformer": tf, "unet fixed": mix(b, g, np.where(near, 0.25, 0.75)),
             "transformer fixed": mix(b, tf, np.where(near, 0.25, 0.75)),
             "unet learned": mix(b, g, crossfit(M, tz, b, g, key2, cw)),
             "transformer learned": mix(b, tf, crossfit(M, tz, b, tf, key2, cw)), "siren local c4.0": b}
    res, sc = [], []
    for st, p in preds.items():
        y = m0 + sd * p
        res.append(dict(tags, local="siren", cut=4.0, setting=st, match=match, **D.scores(M, y)))
        sc.append(per_scan(M, y, setting=st, **tags))
    return pd.DataFrame(res), pd.concat(sc, ignore_index=True)


def append(name, df, run):
    f = "{}/v17_{}.csv".format(C.CACHE, name)
    if os.path.isfile(f):
        old = pd.read_csv(f)
        old = old[old.run != run]
        df = pd.concat([old, df], ignore_index=True)
    df.to_csv(f, index=False)


def done_runs():
    f = "{}/v17_results.csv".format(C.CACHE)
    return set(pd.read_csv(f).run) if os.path.isfile(f) else set()


def run_all(redo=False):
    have = set() if redo else done_runs()
    for path in sorted(glob.glob(V17 + "/*.log")):
        run = os.path.basename(path)[:-4]
        m = re.match(r"(T|U|UE1)_s(\d)_t(\d)$", run)
        if not m or run in have or not finished(run):
            continue
        kind, s, t = m.group(1), int(m.group(2)), int(m.group(3))
        print("processing", run, flush=True)
        if kind == "T":
            out = process_T(run, s, t)
            if out is None:
                continue
            res, wc, dist, sc = out
            append("wcurve", wc, run)
            append("distance", dist, run)
        elif kind == "U":
            out = process_U(run, s, t)
            if out is None:
                continue
            res, sc = out
        else:
            out = process_UE1(run, s)
            if out is None:
                continue
            res, sc = out
        append("scans", sc, run)
        append("results", res, run)  # last: marks the run as done


# ------------------------------------------------------------------------------------------------------------------
def nested(L, n_boot=2000, seed=0):
    """L: rows s, t, scan, dl (log ratio). Geometric mean ratio, the spread over training seeds (mean over s of the SD
    over t of the per-run ratio) and a nested bootstrap CI (subjects resampled; training seeds resampled within s)."""
    L = L.copy()
    L["subj"] = L.scan.map(C.subject_of)
    per_run = L.groupby(["s", "t"]).dl.mean()
    spread = per_run.groupby(level="s").std(ddof=1).mean() if per_run.groupby(level="s").size().max() > 1 else np.nan
    subj = L.subj.unique()
    sidx = {u: i for i, u in enumerate(subj)}
    L["si"] = L.subj.map(sidx)
    rng = np.random.default_rng(seed)
    ts = {s: sorted(L[L.s == s].t.unique()) for s in L.s.unique()}
    sums = L.groupby(["s", "t", "si"]).dl.agg(["sum", "size"]).reset_index()
    boots = np.empty(n_boot)
    for i in range(n_boot):
        ks = np.bincount(rng.integers(0, len(subj), len(subj)), minlength=len(subj))
        num = den = 0.0
        for s, tl in ts.items():
            kt = pd.Series(rng.choice(tl, len(tl))).value_counts()
            x = sums[(sums.s == s)]
            wt = x.t.map(kt).fillna(0).to_numpy() * ks[x.si.to_numpy()]
            num += (wt * x["sum"]).sum()
            den += (wt * x["size"]).sum()
        boots[i] = num / den if den else np.nan
    lo, hi = np.exp(np.nanpercentile(boots, [2.5, 97.5]))
    return dict(ratio=np.exp(L.dl.mean()), lo=lo, hi=hi, spread=np.exp(spread) if np.isfinite(spread) else np.nan,
                runs=len(per_run), per_run=np.exp(per_run))


def contrast(S, a, b, group, kinds=None):
    """per-scan log ratio b / a within each (s, t); a and b may come from different runs (T and U) of one (s, t)."""
    x = S[S.group == group]
    A = x[x.setting == a][["s", "t", "scan", "r"]]
    B = x[x.setting == b][["s", "t", "scan", "r"]]
    j = A.merge(B, on=["s", "t", "scan"], suffixes=("_a", "_b"))
    j["dl"] = np.log(j.r_b) - np.log(j.r_a)
    return j


def macros():
    out = []

    def mac(name, value):
        out.append(C.macro("mr" + name, value))

    def f3(x):
        return "--" if x is None or not np.isfinite(x) else "{:.3f}".format(x)
    f = "{}/v17_results.csv".format(C.CACHE)
    if not os.path.isfile(f):
        return out
    R = pd.read_csv(f)
    S = pd.read_csv("{}/v17_scans.csv".format(C.CACHE))
    T = R[R.run.str.startswith("T_")]
    mac("VSeventeenTRuns", str(T.run.nunique()))
    mac("VSeventeenURuns", str(R[R.run.str.startswith("U_")].run.nunique()))
    mac("VSeventeenUEOneRuns", str(R[R.run.str.startswith("UE1_")].run.nunique()))
    # reproduction against v15/R3
    if len(T):
        ref = pd.read_csv("{}/dump_bcp_results.csv".format(C.CACHE))
        ref = ref[ref.setting == "transformer"].set_index("seed").overall
        x = T[(T.setting == "transformer") & (T.t == 0)].set_index("s").overall
        common = [s for s in x.index if s in ref.index]
        if common:
            mac("ReproDiff", "{:.3f}".format(np.max(np.abs(x[common] - ref[common]))))
            mac("ReproSeeds", str(len(common)))
    # (E2) cutoff sweep table: mean over runs
    if len(T):
        lines = [r"\begin{tabular}{llcccccc}", r"\toprule",
                 r"Local step & Cutoff & Four patterns & Gap & End & Whole & Region & Learned blend \\", r"\midrule"]
        for lname, lab in (("siren", "SIREN"), ("knn", "$k$NN")):
            for c in CUTS:
                x = T[(T.local == lname) & (T.cut == c)]
                if not len(x):
                    continue
                a = x[x.setting == "local"].mean(numeric_only=True)
                bl = x[x.setting == "learned"].mean(numeric_only=True)
                name = "PPCA alone" if c == 0 else lab
                lines.append(r"{} & {} & {} & {} & {} & {} & {} & {} \\".format(
                    name, "--" if c == 0 else CUT_LABEL[c], f3(a.overall), f3(a.gap), f3(a["end gap"]),
                    f3(a["whole profile"]), f3(a.region), f3(bl.overall)))
                tg = ("Knn" if lname == "knn" else "Sir") + {0.0: "Zero", 2.0: "Two", 3.0: "Three", 4.0: "Four",
                                                              6.0: "Six", np.inf: "Inf"}[c]
                for col, ct in (("overall", "All"), ("gap", "Gap"), ("end gap", "End"), ("whole profile", "Whole"),
                                ("region", "Region")):
                    mac("Cut" + tg + "Local" + ct, f3(a[col]))
                    mac("Cut" + tg + "Blend" + ct, f3(bl[col]))
                mac("Cut" + tg + "Fixed", f3(x[x.setting == "fixed"].overall.mean()))
            lines.append(r"\addlinespace[2pt]")
        lines = lines[:-1] + [r"\bottomrule", r"\end{tabular}"]
        C.write_tex("mr_cutoff.tex", "\n".join(lines) + "\n")
        mac("TfAll", f3(T[T.setting == "transformer"].overall.mean()))
        # error by distance bin: PPCA alone vs SIREN without cutoff (where is the local step better than PPCA?)
        Dd = pd.read_csv("{}/v17_distance.csv".format(C.CACHE))

        def dist_r(setting, pats, dbin):
            d = Dd[(Dd.setting == setting) & Dd.pattern.isin(pats) & (Dd.dbin == dbin)]
            a = d.groupby("metric")[["e2", "r2"]].sum()
            return np.sqrt(a.e2 / a.r2).mean() if len(a) else np.nan
        for pats, pt in ((C.PATS, ""), (["gap"], "Gap"), (["end gap"], "End"), (["whole profile"], "Whole"),
                         (["region"], "Region")):
            for dbin, bt in ((0, "A"), (1, "B"), (2, "C")):
                mac("Dist" + pt + "Ppca" + bt, f3(dist_r("PPCA alone", pats, dbin)))
                mac("Dist" + pt + "Sir" + bt, f3(dist_r("local (cut none)", pats, dbin)))
                mac("Dist" + pt + "Tf" + bt, f3(dist_r("transformer", pats, dbin)))
        # weight curves: crossover band per cutoff (first band with mean weight >= 0.5)
        W = pd.read_csv("{}/v17_wcurve.csv".format(C.CACHE))
        for c in CUTS:
            x = W[(W.local == "siren") & (W.cut == c)].groupby("band").weight.mean().reindex(BANDS)
            if x.notna().any():
                cross = next((bnd for bnd, v in x.items() if v >= 0.5), "none")
                for bnd, bt in (("0-0.5", "A"), ("1-2", "C"), ("2-3", "D"), ("3-4", "E"), ("4-6", "F"),
                                ("10-20", "H"), ("family", "J")):
                    mac("W" + {0.0: "Zero", 2.0: "Two", 3.0: "Three", 4.0: "Four", 6.0: "Six", np.inf: "Inf"}[c] + bt,
                        "{:.2f}".format(x[bnd]) if np.isfinite(x[bnd]) else "--")
                tg = {0.0: "Zero", 2.0: "Two", 3.0: "Three", 4.0: "Four", 6.0: "Six", np.inf: "Inf"}[c]
                mac("Cross" + tg, cross)
    # (E3) training-seed variance
    if len(S):
        rows = [("Transformer vs U-Net, alone", "unet", "transformer", "4pat", "TfVsUnet"),
                ("Transformer vs U-Net, alone, whole profiles", "unet", "transformer", "whole profile", "TfVsUnetWhole"),
                ("Transformer vs U-Net, fixed blends", "unet fixed", "siren fixed c4.0", "4pat", "TfVsUnetFixed"),
                ("Transformer vs U-Net, learned blends", "unet learned", "siren learned c4.0", "4pat", "TfVsUnetLearned"),
                ("Learned vs fixed weights (transformer)", "siren fixed c4.0", "siren learned c4.0", "4pat",
                 "LearnedVsFixed"),
                ("Learned blend vs PPCA + SIREN", "siren local c4.0", "siren learned c4.0", "4pat", "BlendVsDef"),
                ("Learned blend vs transformer alone", "transformer", "siren learned c4.0", "4pat", "BlendVsTf"),
                ("PPCA + SIREN (4 mm) vs PPCA alone", "siren local c0.0", "siren local c4.0", "4pat", "SirVsPpca")]
        SD = S[S.run.str.match(r"^(T|U)_")]
        # the U-Net's local base is PPCA + SIREN within 4 mm, equal to the T runs' b_4: use the T runs' setting names
        lines = [r"\begin{tabular}{lcccc}", r"\toprule",
                 r"Contrast (B vs A) & Ratio & 95\% CI (nested) & Training-seed spread & Runs \\", r"\midrule"]
        for lab, a, b, grp, tg in rows:
            L = contrast(SD, a, b, grp)
            if not len(L):
                continue
            r = nested(L)
            lines.append(r"{} & {} & {:.3f}--{:.3f} & $\times${:.3f} & {} \\".format(
                lab, f3(r["ratio"]), r["lo"], r["hi"], r["spread"], r["runs"]))
            mac("TV" + tg, f3(r["ratio"]))
            mac("TV" + tg + "Ci", "{:.3f}--{:.3f}".format(r["lo"], r["hi"]))
            mac("TV" + tg + "Spread", "{:.3f}".format(r["spread"]) if np.isfinite(r["spread"]) else "--")
            mac("TV" + tg + "Runs", str(r["runs"]))
            mac("TV" + tg + "Min", f3(r["per_run"].min()))
            mac("TV" + tg + "Max", f3(r["per_run"].max()))
        lines += [r"\bottomrule", r"\end{tabular}"]
        C.write_tex("mr_trainvar.tex", "\n".join(lines) + "\n")
        U = R[R.run.str.startswith("U_")]
        for st, tg in (("unet", "Unet"), ("unet fixed", "UnetFixed"), ("unet learned", "UnetLearned")):
            if len(U[U.setting == st]):
                mac("U" + tg + "All", f3(U[U.setting == st].overall.mean()))
                mac("U" + tg + "Whole", f3(U[U.setting == st]["whole profile"].mean()))
        if len(T):
            mac("TTfWhole", f3(T[T.setting == "transformer"]["whole profile"].mean()))
        # untouched test
        E = R[R.run.str.startswith("UE1_")]
        if len(E):
            SE = S[S.run.str.startswith("UE1_")]
            mac("UEOneMatch", "{:.3f}".format(E.match.min()))
            for a, b, grp, tg in [("unet", "transformer", "4pat", "TfVsUnet"),
                                  ("unet", "transformer", "whole profile", "TfVsUnetWhole"),
                                  ("unet learned", "transformer learned", "4pat", "LearnedTfVsUnet")]:
                x = SE[SE.group == grp]
                r = C.paired(x[x.setting == a][["scan", "s", "r"]].rename(columns={"s": "seed"}),
                             x[x.setting == b][["scan", "s", "r"]].rename(columns={"s": "seed"}))
                mac("UEOne" + tg, f3(r["ratio"]))
                mac("UEOne" + tg + "Ci", "{:.3f}--{:.3f}".format(r["blo"], r["bhi"]))
            for st, tg in (("unet", "Unet"), ("transformer", "Tf"), ("unet learned", "UnetLearned"),
                           ("transformer learned", "TfLearned")):
                mac("UEOne" + tg + "All", f3(E[E.setting == st].overall.mean()))
                mac("UEOne" + tg + "Whole", f3(E[E.setting == st]["whole profile"].mean()))
                if "real mask" in E:
                    mac("UEOne" + tg + "Real", f3(E[E.setting == st]["real mask"].mean()))
    return out


if __name__ == "__main__":
    run_all("--redo" in sys.argv)
