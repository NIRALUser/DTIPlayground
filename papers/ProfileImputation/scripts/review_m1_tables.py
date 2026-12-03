"""Analyses added after an additional technical review (macros prefix "mr", tables
tables/mr_*.tex).

  (E1)  paired per-scan ratios of the blends against the transformer alone (the strongest single model on HBCD), on
        the development set (bcp), the untouched test (e1) and HBCD (e3), per pattern group (cell dumps)
  (E5)  scores relative to the leave-subject-out kernel age norm; absolute RMSE in native units per age bin (FA, MD,
        NDI); the development-to-test drop (development without the 0-3 month bin; relative to the kernel norm)
  (E4)  calibration per distance band and per load class before and after recalibration, and the SD-based blends
        (cache/recal_*.csv from recalibration.py)
"""
import os

import numpy as np
import pandas as pd

import common as C

TEX = []
NAMES = {"bcp": "Dev", "e1": "Test", "e3": "Hbcd"}
DS_LABEL = {"bcp": "BCP development", "e1": "BCP untouched test", "e3": "HBCD"}


def mac(name, value):
    TEX.append(C.macro("mr" + name, value))


def f3(x):
    return "--" if x is None or not np.isfinite(x) else "{:.3f}".format(x)


def scans(ds):
    return pd.read_csv("{}/dump_{}_scans.csv".format(C.CACHE, ds))


def pair(S, a, b, group):
    x = S[S.group == group]
    return C.paired(x[x.setting == a][["scan", "seed", "r"]], x[x.setting == b][["scan", "seed", "r"]])


def vs_transformer():
    lines = [r"\begin{tabular}{llccccc}", r"\toprule",
             r"Cohort & Blend weights & Four patterns & Whole profile & Region & Real mask & Family \\", r"\midrule"]
    groups = [("4pat", "All"), ("whole profile", "Whole"), ("region", "Region"), ("real mask", "Real"),
              ("whole measure", "Fam")]
    for ds in ("bcp", "e1", "e3"):
        S = scans(ds)
        rows = [("table (cross-fitted)", "refit (cross-fitted)", "Refit")]
        if ds != "bcp":
            rows.append(("table (shipped)", "BCP (transferred)", "Bcp"))
        for k, (setting, lab, tag) in enumerate(rows):
            cells = []
            for g, gt in groups:
                if g not in S.group.unique():
                    cells.append("--")
                    continue
                r = pair(S, "transformer", setting, g)
                cells.append("{} [{:.3f}, {:.3f}]".format(f3(r["ratio"]), r["blo"], r["bhi"]))
                mac(NAMES[ds] + tag + "VsTf" + gt, f3(r["ratio"]))
                mac(NAMES[ds] + tag + "VsTf" + gt + "Ci", "{:.3f}--{:.3f}".format(r["blo"], r["bhi"]))
            lines.append(r"{} & {} & {} \\".format(DS_LABEL[ds] if k == 0 else "", lab, " & ".join(cells)))
    lines += [r"\bottomrule", r"\end{tabular}"]
    C.write_tex("mr_vs_transformer.tex", "\n".join(lines) + "\n")


def kernel_and_absolute():
    settings = [("age-bin mean", "Age-bin mean"), ("kernel norm", "Kernel norm"), ("PPCA + SIREN", "PPCA + SIREN"),
                ("PPCA + kNN", "PPCA + $k$NN"), ("transformer", "Transformer"),
                ("table (cross-fitted)", "Learned blend (cross-fitted)")]
    lines = [r"\begin{tabular}{lcccccc}", r"\toprule",
             r" & \multicolumn{2}{c}{BCP development} & \multicolumn{2}{c}{BCP untouched test} & "
             r"\multicolumn{2}{c}{HBCD} \\", r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}",
             r"Setting & Four patterns & Whole & Four patterns & Whole & Four patterns & Whole \\", r"\midrule"]
    R = {ds: pd.read_csv("{}/dump_{}_results.csv".format(C.CACHE, ds)).groupby("setting").mean(numeric_only=True)
         for ds in ("bcp", "e1", "e3")}
    tag = {"age-bin mean": "Mean", "kernel norm": "Kernel", "PPCA + SIREN": "Def", "PPCA + kNN": "Knn",
           "transformer": "Tf", "table (cross-fitted)": "Blend"}
    for st, lab in settings:
        cells = []
        for ds in ("bcp", "e1", "e3"):
            r = R[ds]
            for col in ("overall_k", "whole profile_k"):
                v = r.loc[st, col] if st in r.index else np.nan
                cells.append(f3(v))
                mac("K" + NAMES[ds] + tag[st] + ("All" if col == "overall_k" else "Whole"), f3(v))
        lines.append(lab + " & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    C.write_tex("mr_kernel.tex", "\n".join(lines) + "\n")
    # absolute RMSE (native units), four patterns, per age bin
    scale = {0: ("FA", 1.0, ""), 1: ("MD", 1e3, r"$\times10^{-3}$\,mm$^2$/s"), 4: ("NDI", 1.0, "")}
    st_abs = [("age-bin mean", "Age-bin mean"), ("PPCA + SIREN", "PPCA + SIREN"), ("transformer", "Transformer"),
              ("table (cross-fitted)", "Learned blend")]
    lines = [r"\begin{tabular}{llccccc}", r"\toprule",
             r"Measure & Setting & Dev 0--3 mo & Dev 4--9 mo & Dev 10--60 mo & Test 4--60 mo & HBCD 0--3 mo \\",
             r"\midrule"]
    cells = {ds: pd.read_csv("{}/dump_{}_cells.csv".format(C.CACHE, ds)) for ds in ("bcp", "e1", "e3")}

    def rmse(ds, st, metric, bins):
        d = cells[ds]
        d = d[(d.setting == st) & d.pattern.isin(C.PATS) & (d.metric == metric) & d.age_bin.isin(bins)]
        return np.sqrt(d.e2.sum() / d.n.sum()) if d.n.sum() else np.nan
    for mi, (mname, sc, unit) in scale.items():
        for k, (st, lab) in enumerate(st_abs):
            v = [rmse("bcp", st, mi, ["0-3m"]), rmse("bcp", st, mi, ["4-9m"]), rmse("bcp", st, mi, ["10-60m"]),
                 rmse("e1", st, mi, ["4-9m", "10-60m"]), rmse("e3", st, mi, ["0-3m"])]
            lines.append(r"{} & {} & {} \\".format(mname + (" (" + unit + ")" if unit else "") if k == 0 else "", lab,
                                                    " & ".join("{:.4f}".format(sc * x) for x in v)))
            for j, x in enumerate(v):
                mac("Abs" + mname + tag[st] + "ABCDE"[j], "{:.4f}".format(sc * x))
        lines.append(r"\addlinespace[2pt]")
    lines = lines[:-1] + [r"\bottomrule", r"\end{tabular}"]
    C.write_tex("mr_absolute.tex", "\n".join(lines) + "\n")
    # development-to-test drop: scores of the four patterns without the 0-3 month bin
    def score(ds, st, bins, ref="r2"):
        d = cells[ds]
        d = d[(d.setting == st) & d.pattern.isin(C.PATS) & d.age_bin.isin(bins)]
        a = d.groupby(["seed", "pattern", "metric", "age_bin"])[["e2", "r2", "k2"]].sum()
        r = np.sqrt(a.e2 / a[ref])
        return r.groupby(level=["seed", "pattern"]).mean().groupby(level="seed").mean().mean()
    for st in ("PPCA + SIREN", "table (cross-fitted)", "transformer", "PPCA + kNN"):
        t = tag[st]
        mac("Drop" + t + "DevAll", f3(score("bcp", st, C.BINS)))
        mac("Drop" + t + "DevNoA", f3(score("bcp", st, ["4-9m", "10-60m"])))
        mac("Drop" + t + "TestAll", f3(score("e1", st, C.BINS)))
        mac("Drop" + t + "TestNoA", f3(score("e1", st, ["4-9m", "10-60m"])))
        mac("Drop" + t + "DevNoAK", f3(score("bcp", st, ["4-9m", "10-60m"], "k2")))
        mac("Drop" + t + "TestNoAK", f3(score("e1", st, ["4-9m", "10-60m"], "k2")))
    # share of E1 cells in the 0-3 month bin
    d = cells["e1"]
    d = d[(d.setting == "age-bin mean") & d.pattern.isin(C.PATS)]
    mac("TestShareA", "{:.1f}".format(100 * d.n[d.age_bin == "0-3m"].sum() / d.n.sum()))
    sc1 = scans("e1")
    sc1 = sc1[(sc1.setting == "age-bin mean") & (sc1.group == "4pat")]
    ages = pd.read_csv(C.CACHE + "/desc_ages_BCP.csv").set_index("scan").age
    young = sc1.assign(age=sc1.scan.map(ages))
    mac("TestScansA", str(int((young.age < 3.5).sum())))
    mac("TestPairs", str(len(sc1)))


def recalibration():
    have = [ds for ds in ("bcp", "e1", "e3") if os.path.isfile("{}/recal_{}_calib.csv".format(C.CACHE, ds))]
    if not have:
        return
    BANDS = ["0-0.5", "0.5-1", "1-2", "2-3", "3-4", "4-6", "6-10", "10-20", ">20", "none"]
    variants = [("published", "Blend, published SD"), ("recal", "Blend, recalibrated (cross-fitted within cohort)"),
                ("transferred", "Blend, development factors transferred"),
                ("convex", "Blend, convex-combination SD"), ("local, published", "Local (PPCA SD)"),
                ("local, recal", "Local, recalibrated")]
    lines = [r"\begin{tabular}{ll" + "c" * len(BANDS) + "}", r"\toprule",
             "Cohort & SD & " + " & ".join(b.replace("none", "family").replace(">", "$>$") for b in BANDS) + r" \\",
             r"\midrule"]
    for i, ds in enumerate(have):
        K = pd.read_csv("{}/recal_{}_calib.csv".format(C.CACHE, ds))
        for k, (v, lab) in enumerate(variants):
            if not (K.variant == v).any():
                continue
            x = K[K.variant == v].groupby("band")[["n", "z2", "within"]].sum()
            cells = []
            for bi, bname in enumerate(BANDS):
                if bi in x.index and x.loc[bi, "n"] > 0:
                    rms, cov = np.sqrt(x.loc[bi, "z2"] / x.loc[bi, "n"]), 100 * x.loc[bi, "within"] / x.loc[bi, "n"]
                    cells.append("{:.2f}/{:.0f}".format(rms, cov))
                else:
                    cells.append("--")
            lines.append(r"{} & {} & {} \\".format(DS_LABEL[ds] if k == 0 else "", lab, " & ".join(cells)))
            # summary: range of coverage over bands, overall
            xs = x[x.n > 0]
            cov = 100 * xs.within / xs.n
            rms = np.sqrt(xs.z2 / xs.n)
            tg = NAMES[ds] + {"published": "Pub", "recal": "Rec", "convex": "Cvx", "local, published": "LocPub",
                              "local, recal": "LocRec", "transferred": "Tr"}[v]
            # per pattern (gaps, end gaps, real masks): recalibration is per band, not per pattern
            xp = K[K.variant == v].groupby("pattern")[["n", "z2", "within"]].sum()
            for pt, pn in (("gap", "Gap"), ("end gap", "End"), ("real mask", "Real"), ("whole profile", "Whole")):
                if pt in xp.index and xp.loc[pt, "n"] > 0:
                    mac("Cal" + tg + pn + "Rms", "{:.2f}".format(np.sqrt(xp.loc[pt, "z2"] / xp.loc[pt, "n"])))
                    mac("Cal" + tg + pn + "Cov", "{:.0f}".format(100 * xp.loc[pt, "within"] / xp.loc[pt, "n"]))
            # nearest band
            if 0 in xs.index:
                mac("Cal" + tg + "NearRms", "{:.2f}".format(np.sqrt(xs.loc[0, "z2"] / xs.loc[0, "n"])))
                mac("Cal" + tg + "NearCov", "{:.1f}".format(100 * xs.loc[0, "within"] / xs.loc[0, "n"]))
            mac("Cal" + tg + "CovMin", "{:.0f}".format(cov.min()) if v != "transferred" else "{:.1f}".format(cov.min()))
            mac("Cal" + tg + "CovMax", "{:.0f}".format(cov.max()) if v != "transferred" else "{:.1f}".format(cov.max()))
            mac("Cal" + tg + "RmsMin", "{:.2f}".format(rms.min()))
            mac("Cal" + tg + "RmsMax", "{:.2f}".format(rms.max()))
            mac("Cal" + tg + "Cov", "{:.0f}".format(100 * xs.within.sum() / xs.n.sum()))
            mac("Cal" + tg + "Rms", "{:.2f}".format(np.sqrt(xs.z2.sum() / xs.n.sum())))
        if i < len(have) - 1:
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    C.write_tex("mr_calib_band.tex", "\n".join(lines) + "\n")
    # by load class of the real masks
    lines = [r"\begin{tabular}{llccccc}", r"\toprule",
             r"Cohort & SD & $<$5\% & 5--10\% & 10--25\% & 25--50\% & $>$50\% \\", r"\midrule"]
    loads = ["<5", "5-10", "10-25", "25-50", ">50"]
    for ds in [d for d in have if d != "bcp"]:
        K = pd.read_csv("{}/recal_{}_calib.csv".format(C.CACHE, ds))
        K = K[K.pattern == "real mask"]
        for k, (v, lab) in enumerate([x for x in variants if x[0] in ("published", "recal", "transferred", "convex")]):
            if not (K.variant == v).any():
                continue
            x = K[K.variant == v].groupby("load")[["n", "z2", "within"]].sum()
            cells = []
            for j, l in enumerate(loads):
                if l in x.index and x.loc[l, "n"] > 0:
                    rms, cov = np.sqrt(x.loc[l, "z2"] / x.loc[l, "n"]), 100 * x.loc[l, "within"] / x.loc[l, "n"]
                    cells.append("{:.2f}/{:.0f}".format(rms, cov))
                    mac("Load" + NAMES[ds] + {"published": "Pub", "recal": "Rec", "convex": "Cvx", "transferred": "Tr"}[v] + "ABCDE"[j],
                        "{:.2f}/{:.0f}\\%".format(rms, cov))
                else:
                    cells.append("--")
            lines.append(r"{} & {} & {} \\".format(DS_LABEL[ds] if k == 0 else "", lab, " & ".join(cells)))
    lines += [r"\bottomrule", r"\end{tabular}"]
    C.write_tex("mr_calib_load.tex", "\n".join(lines) + "\n")
    # SD-based blends
    lines = [r"\begin{tabular}{lcccccc}", r"\toprule",
             r" & \multicolumn{2}{c}{BCP development} & \multicolumn{2}{c}{BCP untouched test} & "
             r"\multicolumn{2}{c}{HBCD} \\", r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}",
             r"Blend rule & Four patterns & vs learned & Four patterns & vs learned & Four patterns & vs learned \\",
             r"\midrule"]
    rules = [("learned table", "Learned table (cross-fitted)", "Learned"), ("fixed 0.25/0.75", "Fixed 0.25/0.75", "Fixed"),
             ("precision (published SDs)", "Precision, published SDs", "PrecPub"),
             ("precision (recalibrated SDs)", "Precision, recalibrated SDs", "PrecRec"),
             ("correlated precision (recalibrated)", "Correlated precision, recalibrated", "PrecCorr")]
    for st, lab, tg in rules:
        cells = []
        for ds in ("bcp", "e1", "e3"):
            if ds not in have:
                cells += ["--", "--"]
                continue
            R = pd.read_csv("{}/recal_{}_results.csv".format(C.CACHE, ds)).groupby("setting").mean(numeric_only=True)
            S = pd.read_csv("{}/recal_{}_scans.csv".format(C.CACHE, ds))
            S = S[S.group == "4pat"]
            v = R.loc[st, "overall"]
            cells.append(f3(v))
            mac("Rule" + NAMES[ds] + tg, f3(v))
            if st == "learned table":
                cells.append("1")
                continue
            r = C.paired(S[S.setting == "learned table"][["scan", "seed", "r"]], S[S.setting == st][["scan", "seed", "r"]])
            cells.append("{} [{:.3f}, {:.3f}]".format(f3(r["ratio"]), r["blo"], r["bhi"]))
            mac("Rule" + NAMES[ds] + tg + "Vs", f3(r["ratio"]))
            mac("Rule" + NAMES[ds] + tg + "VsCi", "{:.3f}--{:.3f}".format(r["blo"], r["bhi"]))
        lines.append(lab + " & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    C.write_tex("mr_rules.tex", "\n".join(lines) + "\n")


def model_cost():
    """Parameter counts (the saved default transformer; the U-Net built with the validated configuration) and the
    median training time per fold (BCP, development runs: v15/R3 transformer 400 epochs, v12/S U-Net 60 epochs)."""
    import glob
    import re
    import sys
    import torch
    sys.path.insert(0, C.REPO)
    from dtiplayground.dmri.fiberprofile.analysis import graph_unet as G
    d = torch.load(C.ROOT + "/v15/impute_default_transformer.pt", map_location="cpu", weights_only=False)
    n_tf = sum(v.numel() for v in d["state"].values() if torch.is_tensor(v))
    n_gu = sum(p.numel() for p in G.build_network(4 * 7 + 4, 7, 4, hidden=128, convs=1).parameters())
    mac("ParamsTf", "{:.2f}".format(n_tf / 1e6))
    mac("ParamsUnet", "{:.2f}".format(n_gu / 1e6))
    ts = []
    for f in glob.glob(C.ROOT + "/v15/R3*.log"):
        ts += [int(x) for x in re.findall(r"patch8 d192 L6.*? of 400,.*?\((\d+) s\)", open(f).read())]
    gs = []
    for f in glob.glob(C.ROOT + "/v12/S*.log"):
        gs += [int(x) for x in re.findall(r"graph-unet L4 h128 x1: .*? of 60,.*?\((\d+) s\)", open(f).read())]
    mac("TimeTf", "{:.0f}".format(np.median(ts) / 60) if ts else "--")
    mac("TimeUnet", "{:.0f}".format(np.median(gs) / 60) if gs else "--")
    mac("TimeTfN", str(len(ts)))
    mac("TimeUnetN", str(len(gs)))


def main():
    TEX.append("% generated by scripts/review_m1_tables.py\n")
    model_cost()
    vs_transformer()
    kernel_and_absolute()
    recalibration()
    if os.path.isfile(os.path.join(os.path.dirname(os.path.abspath(__file__)), "v17_analysis.py")):
        import v17_analysis
        TEX.extend(v17_analysis.macros())
    C.write_tex("macros_mr.tex", "".join(TEX))


if __name__ == "__main__":
    main()
