#
#   fiberprofile/analysis/profile_qc.py  (from FiberProfileAnalysis/profile_stat_QC.py)
#   dmrifiberprofile qc-profiles
#
#!/usr/bin/env python3
"""
Compute age-binned statistics (mean, std, percentiles) for along-tract metric
tables and render per-tract QC plots.

The profiles root may hold either layout, and both are read as they are:

  * gathered (``dmrifiberprofile gather``)  ``<tract>/<tract>_<metric>.csv``
  * the output of a run (EXTRACT_Profile)   ``00_EXTRACT_Profile/<metric>/<tract>_<metric>.csv``

so ``gather`` is not needed to QC the profiles of a run. In the second the
folder is the metric and the file name carries the tract, the other way round
from the first; the metrics are named as ``gather`` writes them (fa, md, ad, rd
in lower case), so the same ``--prior-stats-dir`` fits both. A root holding both
(gathered tables written inside the run folder) uses the gathered ones. Tables
of EXTRACT_Profile with ``resultCaseColumnwise`` false (one row per case) are
transposed on reading.

For every table, the columns (``<subject>_<session>_<prefix>`` identifiers) are
grouped into age bins. The age of a profile is the row of its scan in
``--age-csv`` (a participants/sessions table, as ``qc-registration --age-csv``;
``--age-column`` and ``--age-units`` describe its age column), else
``--age-regex`` on the column name (``ses-<months>m`` by default), else
``--age-fallback`` -- the same order as ``qc-registration`` and the DTI_Register
module of dmriprep. A profile with none of them takes part in no age bin, and they are counted at the end of the
run; ``--exclude-no-age`` removes them from the cleaned profiles and lists them
in ``excluded_cases.csv`` (reason ``no age``), since they are not QC'd. Ages are
fractional months; a bin ``lo-hi`` holds the ages from lo up to hi+1 months, and
the output tables give them in ``--age-units`` (column ``age_<units>``).  For each bin, the per-arc-length
mean, standard deviation, subject count and percentiles across subjects are
computed (ignoring missing values) and written to a companion CSV:

    <tract>/<tract>_<metric>_agebinstats.csv

with ``Arc_Length`` as rows and ``<bin>_mean`` / ``<bin>_std`` / ``<bin>_N`` /
``<bin>_p<q>`` as columns.

Two QC figures per tract are written under ``StatPlots/``:
  * ``<tract>_meanstd.png``     -- mean +/- std bands per age bin
  * ``<tract>_percentiles.png`` -- 25/50/75 percentile bands per age bin
each with one subplot per metric.

Default age bins (inclusive, months): 0-3, 4-9, 10-60.  The **oldest** bin is
open-ended, so subjects older than its upper bound (e.g. > 60 months) are folded
into it.

Locations sampled outside the brain: a metric that cannot be 0 in tissue (FA,
MD, RD, AD, NDI, ODI, ...) is 0 where the fibers of that case left the brain
mask and the maps were read as background. That is a property of the location,
so it is read as missing on EVERY metric of that tract and case, including the
ones in which 0 is a valid measurement (``--zero-valid-metrics``, by default
FWF, the free water fraction). ``--keep-outside-brain`` keeps the zeros. With
``--clean-dir`` those cells are written empty, so the cleaned tables hold what
the QC used rather than the zeros it ignored.

Diffusivities out of the range of tissue: in white and gray matter, no diffusivity (MD, RD, AD and their free water
corrected FWMD, FWRD, FWAD) can exceed that of free water at body temperature, 3.0e-3 mm^2/s at 37 C (CSF; about
3.2e-3 at the 38-39 C of a macaque). Tissue values are well below it: adult white matter MD 0.7e-3, AD up to 1.8e-3;
neonatal white matter MD up to about 1.8e-3, AD 2.2e-3; lesions (edema, fluid) come close to free water. A value well
above it is a failed fit (e.g. of the free water model) and is read as missing, that value only
(``--max-diffusivity``, in mm^2/s, by default 3.6e-3: 20% above free water, so that lesions and noise are kept; a
table in 10^-3 mm^2/s, a median above 0.05, is compared with it in those units). ``--min-diffusivity`` drops values
below a lower limit the same way (off by default). The dropped values are listed in ``out_of_range.csv`` of
``--stats-dir``, one row per profile, and with ``--clean-dir`` they are written empty.

A profile with less than ``--min-valid-frac`` of its positions left (missing, or
outside the brain) is flagged as an outlier: too little of it is there to judge.
Without it a profile that is missing everywhere would pass, since every
comparison with it is undefined. The check counts the values that are there, not
the comparisons that succeeded: where the prior has no envelope (an age bin with
a single subject has no std) nothing is comparable, which says nothing about the
profile.

With ``--registration-qc`` (a registration-QC folder or ``registration_qc.csv``),
every subject-session flagged there as a registration failure is removed from
ALL tracts/metrics up front -- before any stats, profile QC, or cleaning.
Likewise ``--prep-qc`` (the reformatted DWI preprocessing-QC CSV) removes
individual scans whose excluded gradients exceed ``--prep-excluded-frac`` of the
original, or whose ``rms_larger_than_2`` exceeds ``--prep-rms2-frac`` of the
remaining gradients.

Optionally, with ``--prior-stats-dir`` pointing at a folder of previously
computed stats (e.g. ``ProfileQCStats``, in either layout: they sit next to the
tables they were computed from), profiles are QC'd against the
age-appropriate prior reference to flag likely failed processing.  Because all
of a tract's metrics come from the same tract data, the decision is made once
per **(subject-session, tract)** and applied to every metric of that tract
(the prior is taken at the arc lengths of the profiles: the same up to rounding,
or interpolated; a run where no profile can be compared with it stops):

  (1) **value / magnitude outlier** -- the in-envelope / valid position counts
      are pooled across the contributing metrics into one joint fraction
      (envelope = ``mean ± k·std`` or a ``p_lo..p_hi`` percentile band); flagged
      when the joint fraction drops below ``--value-min-inside``.
      ``--outlier-exclude-metrics`` (default ``FWF``) drops metrics from this
      computation -- e.g. FWF is a CSF-contamination metric rarely analysed --
      while the resulting decision is still applied to them.  ``--envelope-batch-
      correct`` first removes a technical location offset between the testing and
      normative populations (robust median shift per (metric, age-bin); additive
      for FA-like metrics, multiplicative for diffusivities) so a batch effect
      does not masquerade as value outliers; with ``--batch-column`` (a site or
      scanner column of the age table or ``--batch-csv``) or ``--batch-regex``,
      one shift per batch, for a testing population of several batches.  It does
      not touch the shape QC.
  (2) **shape / anatomy outlier** -- based on the ``--shape-metric`` (FA) profile
      only, since flat metrics carry little shape information: the Pearson
      correlation with the prior bin **mean** (or ``--corr-reference median``)
      below ``--corr-min`` (or a robust per-(tract,bin) ``Q1-k·IQR`` fence).

Outputs, in the ``-o`` folder (default: the working directory): the tables of
the QC go to ``--stats-dir`` (default ``Profiles_Stats``): ``summary_mean_all.csv`` / ``summary_median_all.csv`` (whole-tract mean and median
of every metric per (tract, dataset), before the profile outliers are removed),
``profile_qc_<reference>.csv`` (every profile compared with the prior: per-metric
detail, and the outlier decision of its (subject-session, tract)) and
``excluded_cases.csv`` (registration, preprocessing, no age and profile exclusions, one
row each), ``qc_summary.csv`` (the scans with profile data, fully removed (by reason),
partially removed and without a failing profile), ``qc_summary_tracts.csv`` (the
scans passing, removed and flagged per tract) and ``qc_summary_cohort.md`` / ``.html`` (the input and the passing
cohort by age bin and batch).  The plots of all the data go to ``--plots-dir``/Plots, with one
box+violin figure per (metric, age-bin).  With ``--clean-dir``, the flagged
profiles are removed from ALL metric tables of their tract and cleaned profiles
are written there; ``--stats-dir`` then also gets ``summary_mean.csv`` /
``summary_median.csv`` and ``profile_qc_<reference>_clean.csv`` of the cleaned
data, and ``--clean-plots-dir``/Plots its plots.

Usage
-----
    dmrifiberprofile qc-profiles --profiles-dir Profiles --plots-dir StatPlots
    dmrifiberprofile qc-profiles --profiles-dir Profiles --prior-stats-dir ProfileQCStats --clean-dir Profiles_Clean -o ProfileQC
    dmrifiberprofile qc-profiles --profiles-dir <run output>/00_EXTRACT_Profile --plots-dir StatPlots
"""

from __future__ import annotations

import argparse
import glob
import logging
import math
import os
import re
import sys
import warnings

import numpy as np
import pandas as pd

from dtiplayground.dmri.common.age_table import (AGE_UNIT_TO_MONTHS, age_fallback_months, age_from_table, in_age_bin,
                                                 load_age_table, months_to)
from dtiplayground.dmri.fiberprofile.analysis.batches import (BatchAssigner, add_batch_arguments, batch_assigner,
                                                             log_batches)
from dtiplayground.dmri.fiberprofile.analysis.gather import normalize_metric

log = logging.getLogger("profile_qc")

AGE_RE = re.compile(r"ses-(\d+)m")
OUTPUT_SUFFIX = "_agebinstats.csv"
PERCENTILES = [1, 5, 25, 50, 75, 95, 99]
CASE_COLUMN = "case_id" # EXTRACT_Profile with resultCaseColumnwise false: one row per case, arc lengths as columns
# Metrics in which 0 is a valid measurement, so a 0 there does not mean the position was sampled outside the brain.
ZERO_VALID_METRICS = {"FWF"}
# Locations sampled outside the brain, per tract (see find_outside_brain / set_outside_brain).
_OUTSIDE_BRAIN = {}
# Diffusivities (--max-diffusivity, --min-diffusivity): the metrics, by their letters in upper case
DIFFUSIVITY_METRICS = ("MD", "RD", "AD", "FWMD", "FWRD", "FWAD")
# Free water at 37 C is 3.0e-3 mm^2/s: no diffusivity in white or gray matter is larger; 20% above it, so that the
# values of lesions (edema, fluid) and their noise are kept
MAX_DIFFUSIVITY = 3.6e-3
# A diffusivity table with a larger median is in 10^-3 mm^2/s (um^2/ms) rather than mm^2/s
DIFFUSIVITY_UNIT_MEDIAN = 0.05
# Values out of the range of their metric, per (tract, metric) (see find_out_of_range / set_out_of_range).
_OUT_OF_RANGE = {}
# {prior stats folder: {(tract, metric): path}}, see prior_stats_index
_PRIOR_INDEX = {}
# How the prior stats were put on the arc lengths of each profile table: {table path: (how, n positions outside the
# prior)}, how in exact / rounding / interpolated / none, see prior_on_grid
_PRIOR_GRID = {}
# Arc lengths that differ by less than this fraction of the prior's spacing are the same position
ARC_TOLERANCE = 0.01
# Ages of the cohort: the table of --age-csv and the pattern read from the column names, see set_age_source
_AGE_TABLE = {}
_AGE_RE = AGE_RE
# Age in months of the scans that neither the table nor the pattern gives one (--age-fallback), None: no age
_AGE_FALLBACK = None
# Batch of each profile column (--batch-column / --batch-regex), see batch_of
_BATCH = BatchAssigner()
# Scans a batch needs in an age bin for its own envelope batch shift (--batch-min-scans)
_BATCH_MIN_SCANS = 5
# Unit of the ages in the output tables (--age-units); the ages are in months everywhere else
_AGE_UNITS = "months"
# Where the age of each column came from, for the summary at the end of the run
_AGE_SOURCE = {"table": set(), "pattern": set(), "fallback": set(), "none": set()}
# Preferred metric ordering for the plot subplot grid; others appended.
METRIC_ORDER = ["fa", "md", "rd", "ad", "NDI", "ODI", "FWF"]
# The four DTI metrics shown in the excluded-profiles review figures.
DIFFUSION_METRICS = ["fa", "md", "rd", "ad"]
# Colour-blind-friendly colours, one per age bin (extended if more bins).
BIN_COLORS = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860"]


def tract_and_metric(path):
    """(tract, metric) of a profile table, in either layout:

      gathered (``dmrifiberprofile gather``)   ``<tract>/<tract>_<metric>.csv``
      run output (EXTRACT_Profile)             ``00_EXTRACT_Profile/<metric>/<tract>_<metric>.csv``

    The folder is the tract in the first and the metric in the second, so the file name decides which one it is.
    Tract names contain underscores (AC_olfactory, Arc_FT_L), which is why the folder is taken off the name as a
    prefix or a suffix instead of splitting it. The metric is normalized the way ``gather`` writes it (fa, md, ad, rd
    in lower case), so the prior stats of a gathered normative set are found for either layout.
    """
    folder = os.path.basename(os.path.dirname(path))
    name = os.path.basename(path)[: -len(".csv")]
    if folder and name.startswith(folder + "_"):
        return folder, normalize_metric(name[len(folder) + 1:])
    if folder and name.endswith("_" + folder):
        return name[: -len(folder) - 1], normalize_metric(folder)
    return folder, normalize_metric(name.rsplit("_", 1)[-1])


def is_run_output_table(path):
    """The table is a per property one of EXTRACT_Profile (``<metric>/<tract>_<metric>.csv``), not a gathered one."""
    folder = os.path.basename(os.path.dirname(path))
    name = os.path.basename(path)[: -len(".csv")]
    return bool(folder) and not name.startswith(folder + "_") and name.endswith("_" + folder)


def select_inputs(profiles_dir):
    """The profile tables under *profiles_dir*, in either layout (see tract_and_metric). A folder holding both the
    EXTRACT_Profile output of a run and gathered tables (e.g. the gathered ones written into the run folder) offers
    the same profiles twice: the gathered table is used and the other one left out."""
    files = sorted(f for f in glob.glob(os.path.join(profiles_dir, "**", "*.csv"), recursive=True)
                   if not f.endswith(OUTPUT_SUFFIX))
    gathered = {tract_and_metric(f): f for f in files if not is_run_output_table(f)}
    inputs = list(gathered.values())
    duplicates = 0
    for f in files:
        if not is_run_output_table(f):
            continue
        if tract_and_metric(f) in gathered:
            duplicates += 1
        else:
            inputs.append(f)
    if duplicates:
        log.info("%d table(s) of the EXTRACT_Profile output are also there as gathered tables; the gathered ones "
                 "are used", duplicates)
    return sorted(inputs)


def parse_bins(spec: str):
    """Parse "lo-hi,lo-hi,..." into sorted [(lo, hi, label), ...].

    The highest bin is made open-ended (hi -> +inf) so older subjects fall
    into it, while its label keeps the user-specified upper bound.
    """
    bins = []
    for token in spec.split(","):
        token = token.strip()
        if not token:
            continue
        lo, hi = (int(x) for x in token.split("-"))
        bins.append([lo, hi, f"{lo}-{hi}m"])
    bins.sort(key=lambda b: b[0])
    if bins:
        bins[-1][1] = math.inf  # oldest bin catches everything above its lower edge
    return [tuple(b) for b in bins]


def set_age_source(table=None, regex=None, fallback=None):
    """The ages of the profiles: a table of the cohort ({(subject, session): months}, see
    dtiplayground.dmri.common.age_table), the pattern read from the column names when the table has no row for a
    scan, and the age in months (*fallback*, None: none) of the scans that neither gives one. Returns the number of
    entries of the table."""
    global _AGE_TABLE, _AGE_RE, _AGE_FALLBACK
    _AGE_TABLE = dict(table or {})
    _AGE_RE = re.compile(regex) if regex else AGE_RE
    _AGE_FALLBACK = None if fallback is None else float(fallback)
    for seen in _AGE_SOURCE.values():
        seen.clear()
    return len(_AGE_TABLE)


def age_of(column: str, record=True):
    """Age in months (float) of a profile column (``<subject>_<session>_<prefix>``): its row in the age table, else
    the pattern on the column name, else the fallback age. None when none gives one, and that column takes part in no
    age bin. *record*: count where the age came from, for the summary of the run."""
    if _AGE_TABLE:
        tokens = column.split("_")
        age = age_from_table(tokens[0], tokens[1] if len(tokens) > 1 else None, _AGE_TABLE)
        if age is not None:
            if record:
                _AGE_SOURCE["table"].add(column)
            return float(age)
    m = _AGE_RE.search(column)
    age = None
    if m:
        try:
            age = float(m.group(1))
        except (ValueError, IndexError):
            age = None
    source = "pattern"
    if age is None:
        age, source = _AGE_FALLBACK, ("none" if _AGE_FALLBACK is None else "fallback")
    if record:
        _AGE_SOURCE[source].add(column)
    return age


def batch_of(column):
    """The batch of a profile column (``<subject>_<session>_<prefix>``): its row in the batch table, else the
    --batch-regex on the column name; '' without one."""
    tokens = column.split("_")
    return _BATCH(tokens[0], tokens[1] if len(tokens) > 1 else None, column)


def age_column():
    """Name of the age column of the output tables: the age in --age-units."""
    return f"age_{_AGE_UNITS}"


def report_ages(df):
    """*df* with its 'age' column (months) in the unit of the output tables, as age_<units>."""
    if "age" not in df.columns:
        return df
    out = df.copy()
    out["age"] = pd.to_numeric(out["age"], errors="coerce") / AGE_UNIT_TO_MONTHS[_AGE_UNITS]
    return out.rename(columns={"age": age_column()})


def bin_columns(columns, bins):
    """Map bin label -> list of columns whose age falls in that bin."""
    grouped = {label: [] for _, _, label in bins}
    for col in columns:
        age = age_of(col)
        if age is None:
            log.debug("no age in column '%s'; skipping", col)
            continue
        for lo, hi, label in bins:
            if in_age_bin(age, lo, hi):
                grouped[label].append(col)
                break
    return grouped


def process_table(df: pd.DataFrame, bins, ddof: int) -> pd.DataFrame:
    """Binned mean/std/N/percentiles for one metric table (arc x subjects)."""
    grouped = bin_columns(df.columns, bins)
    out = pd.DataFrame(index=df.index)
    for _, _, label in bins:
        cols = grouped[label]
        sub = df[cols]  # arc-length x subjects (possibly empty)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            out[f"{label}_mean"] = sub.mean(axis=1, skipna=True) if cols else np.nan
            out[f"{label}_std"] = sub.std(axis=1, skipna=True, ddof=ddof) if cols else np.nan
            out[f"{label}_N"] = sub.notna().sum(axis=1).astype(int) if cols else 0
            for q in PERCENTILES:
                if cols:
                    out[f"{label}_p{q}"] = np.nanpercentile(sub.to_numpy(dtype=float), q, axis=1)
                else:
                    out[f"{label}_p{q}"] = np.nan
        log.debug("  %s: %d subjects", label, len(cols))
    out.index.name = "Arc_Length"
    return out


def ordered_metrics(metrics):
    known = [m for m in METRIC_ORDER if m in metrics]
    extra = sorted(m for m in metrics if m not in METRIC_ORDER)
    return known + extra


def _plot_grid(tract, stats, bins, kind, out_path, dpi):
    """Render one figure (kind='meanstd' or 'percentiles') with a subplot per metric."""
    import matplotlib.pyplot as plt

    metrics = ordered_metrics(stats.keys())
    n = len(metrics)
    ncols = min(4, n)
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3.8, nrows * 3.0), squeeze=False)
    axes = axes.ravel()

    for ax, metric in zip(axes, metrics):
        df = stats[metric]
        x = df.index.to_numpy(dtype=float)
        for bi, (_, _, label) in enumerate(bins):
            color = BIN_COLORS[bi % len(BIN_COLORS)]
            nmax = int(df[f"{label}_N"].max()) if f"{label}_N" in df else 0
            leg = f"{label} (n≤{nmax})"
            if kind == "meanstd":
                mean = df[f"{label}_mean"].to_numpy(dtype=float)
                std = df[f"{label}_std"].to_numpy(dtype=float)
                ax.plot(x, mean, color=color, lw=1.6, label=leg)
                ax.fill_between(x, mean - std, mean + std, color=color, alpha=0.18, linewidth=0)
            else:  # percentiles 25/50/75
                p25 = df[f"{label}_p25"].to_numpy(dtype=float)
                p50 = df[f"{label}_p50"].to_numpy(dtype=float)
                p75 = df[f"{label}_p75"].to_numpy(dtype=float)
                ax.plot(x, p50, color=color, lw=1.6, label=leg)
                ax.fill_between(x, p25, p75, color=color, alpha=0.18, linewidth=0)
                ax.plot(x, p25, color=color, lw=0.7, ls="--")
                ax.plot(x, p75, color=color, lw=0.7, ls="--")
        ax.set_title(metric, fontsize=10)
        ax.set_xlabel("Arc length", fontsize=8)
        ax.set_ylabel(metric, fontsize=8)
        ax.tick_params(labelsize=7)
        ax.margins(x=0)

    for ax in axes[n:]:  # hide unused cells
        ax.set_visible(False)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(bins), fontsize=9, frameon=False)
    title = "mean ± std" if kind == "meanstd" else "25/50/75 percentiles"
    fig.suptitle(f"{tract} — {title} by age bin", fontsize=12)
    fig.tight_layout(rect=(0, 0.05, 1, 0.96))
    fig.savefig(out_path, dpi=dpi)
    plt.close(fig)


def subject_session_of(column):
    """The <subject>_<session> key of a profile column (drops the prefix)."""
    toks = column.split("_")
    return f"{toks[0]}_{toks[1]}" if len(toks) >= 2 else column


def load_registration_failures(path):
    """Load the set of <subject>_<session> ids flagged by registration QC.

    *path* may be the registration-QC folder (containing ``registration_qc.csv``)
    or the CSV itself.
    """
    csv = os.path.join(path, "registration_qc.csv") if os.path.isdir(path) else path
    if not os.path.isfile(csv):
        raise FileNotFoundError(f"registration QC table not found: {csv}")
    df = pd.read_csv(csv)
    if "is_outlier" not in df.columns:
        raise ValueError(f"{csv} has no 'is_outlier' column")
    id_col = "id" if "id" in df.columns else df.columns[0]
    return set(df.loc[df["is_outlier"].astype(bool), id_col].astype(str))


def load_prep_failures(path, excluded_frac, rms2_frac):
    """Full identifiers failing preprocessing QC (reformatted DWIQC report).

    A scan fails if excluded gradients exceed *excluded_frac* of the original
    gradients, OR rms_larger_than_2 exceeds *rms2_frac* of the remaining
    gradients.  The report may list ``original_number_of_gradients`` and/or
    ``remaining_number_of_gradients``; a missing one is derived (original =
    remaining + excluded).  QC_Report before 0.7.12 wrote the remaining count as
    ``original_number_of_gradients``.  Returns a set of
    ``sub-<sub>_ses-<ses>_<prefix>`` identifiers.
    """
    csv = path
    if os.path.isdir(path):
        cand = [os.path.join(path, n) for n in ("DWIQC_report_reformatted.csv", "DWIQC_report.csv")]
        csv = next((c for c in cand if os.path.isfile(c)), cand[0])
    if not os.path.isfile(csv):
        raise FileNotFoundError(f"preprocessing QC table not found: {csv}")
    df = pd.read_csv(csv, dtype={"sub": str, "ses": str, "prefix": str})

    # The report lists either the original or the remaining gradient count;
    # the missing one is derived as original = remaining + excluded.
    has_orig = "original_number_of_gradients" in df.columns
    has_rem = "remaining_number_of_gradients" in df.columns
    if not (has_orig or has_rem):
        raise ValueError(f"{csv} needs 'original_number_of_gradients' or 'remaining_number_of_gradients'")
    need = {"sub", "ses", "prefix", "number_of_excluded_gradients", "rms_larger_than_2"}
    missing = need - set(df.columns)
    if missing:
        raise ValueError(f"{csv} missing columns {sorted(missing)} (run prep_qc_reformat.py first?)")

    failed = set()
    for _, r in df.iterrows():
        exc = float(r["number_of_excluded_gradients"])
        rms2 = float(r["rms_larger_than_2"])
        if has_rem:  # remaining reported (with the original since 0.7.12)
            remaining = float(r["remaining_number_of_gradients"])
            orig = float(r["original_number_of_gradients"]) if has_orig else remaining + exc
        else:
            orig = float(r["original_number_of_gradients"])
            remaining = orig - exc
        fail_exc = orig > 0 and exc > excluded_frac * orig
        fail_rms = remaining > 0 and rms2 > rms2_frac * remaining
        if fail_exc or fail_rms:
            failed.add(f"sub-{r['sub']}_ses-{r['ses']}_{r['prefix']}")
    return failed


def read_profile_table(path):
    """A profile CSV as arc lengths x cases. A table of EXTRACT_Profile with ``resultCaseColumnwise`` false holds them
    the other way round (first column ``case_id``, arc lengths as column names) and is transposed."""
    df = pd.read_csv(path, index_col=0)
    if str(df.index.name).strip() == CASE_COLUMN:
        df = df.transpose()
        df.index = pd.to_numeric(df.index, errors="coerce")
        df.index.name = "Arc_Length"
    return df


def find_outside_brain(inputs, zero_valid_metrics=ZERO_VALID_METRICS):
    """{tract: (arc lengths x cases) boolean table} of the profile locations that were sampled outside the brain.

    A metric that cannot be zero in tissue (FA, MD, RD, AD, NDI, ODI, ...) is zero at a position when the fibers
    there fell outside the brain mask and the maps were read as background. That is a property of the location, not
    of the metric, so the position is dropped from every metric of that tract and case, including the ones where
    zero is a valid measurement (*zero_valid_metrics*, by default the free water fraction). Values that are not
    positive count, so a negative diffusivity is dropped as well.
    """
    outside = {}
    for path in inputs:
        tract, metric = tract_and_metric(path)
        if metric in zero_valid_metrics:
            continue
        try:
            df = read_profile_table(path)
        except Exception as e:
            log.warning("could not read %s: %s", path, e)
            continue
        with np.errstate(invalid="ignore"):
            bad = df.le(0)
        if not bad.to_numpy().any():
            continue
        if tract in outside:
            outside[tract] = outside[tract].reindex(
                index=outside[tract].index.union(bad.index),
                columns=outside[tract].columns.union(bad.columns), fill_value=False)
            aligned = bad.reindex(index=outside[tract].index, columns=outside[tract].columns, fill_value=False)
            outside[tract] = outside[tract] | aligned
        else:
            outside[tract] = bad
    return outside


def is_diffusivity(metric):
    """Whether *metric* is a diffusivity (DIFFUSIVITY_METRICS)."""
    return re.sub(r"[^A-Z]", "", str(metric).upper()) in DIFFUSIVITY_METRICS


def find_out_of_range(inputs, max_value=MAX_DIFFUSIVITY, min_value=0.0):
    """The diffusivities out of *min_value*..*max_value* (mm^2/s; a table with a median above
    DIFFUSIVITY_UNIT_MEDIAN is in 10^-3 mm^2/s and compared in those units). Returns ({(tract, metric): (arc lengths x
    cases) boolean table}, a DataFrame with one row per profile with such values: its count, share, extremes and
    arc lengths)."""
    masks, rows = {}, []
    for path in inputs:
        tract, metric = tract_and_metric(path)
        if not is_diffusivity(metric):
            continue
        try:
            df = read_profile_table(path)
        except Exception as e:
            log.warning("could not read %s: %s", path, e)
            continue
        values = df.apply(pd.to_numeric, errors="coerce")
        positive = values.to_numpy()[values.to_numpy() > 0]
        unit = 1e-3 if positive.size and np.median(positive) > DIFFUSIVITY_UNIT_MEDIAN else 1.0
        hi = max_value / unit if max_value and max_value > 0 else np.inf
        lo = min_value / unit if min_value and min_value > 0 else -np.inf
        with np.errstate(invalid="ignore"):
            bad = (values > hi) | ((values < lo) & (values > 0))  # values <= 0: outside the brain (find_outside_brain)
        if not bad.to_numpy().any():
            continue
        masks[(tract, metric)] = bad
        for case in bad.columns[bad.to_numpy().any(axis=0)]:
            col, b = values[case], bad[case].to_numpy()
            arcs = bad.index[b]
            rows.append({"tract": tract, "metric": metric, "case": case, "subject_session": subject_session_of(case),
                         "n_values": int(col.notna().sum()), "n_out_of_range": int(b.sum()),
                         "share": round(float(b.sum() / max(col.notna().sum(), 1)), 4),
                         "max_value": float(col.max()) * unit, "min_value": float(col[col > 0].min()) * unit,
                         "arc_from": float(min(arcs)), "arc_to": float(max(arcs))})
    columns = ["tract", "metric", "case", "subject_session", "n_values", "n_out_of_range", "share", "max_value",
               "min_value", "arc_from", "arc_to"]
    return masks, pd.DataFrame(rows, columns=columns)


def set_out_of_range(masks):
    """Register the values out of range; every table read afterwards has them as missing."""
    global _OUT_OF_RANGE
    _OUT_OF_RANGE = dict(masks or {})
    return sum(int(m.to_numpy().sum()) for m in _OUT_OF_RANGE.values())


def set_outside_brain(outside):
    """Register the locations sampled outside the brain; every table read afterwards has them as missing."""
    global _OUTSIDE_BRAIN
    _OUTSIDE_BRAIN = dict(outside or {})
    return sum(int(m.to_numpy().sum()) for m in _OUTSIDE_BRAIN.values())


def load_profile_table(path, exclude_ids=None, exclude_full=None):
    """Read a profile CSV, dropping excluded columns.

    *exclude_ids* drops by ``<subject>_<session>`` (any prefix; registration QC);
    *exclude_full* drops by exact ``<subject>_<session>_<prefix>`` identifier
    (a specific scan; preprocessing QC).

    The locations registered by ``set_outside_brain`` (sampled outside the brain, found on the other metrics of the
    same tract) and the values registered by ``set_out_of_range`` are read as missing, so they take part in nothing
    that follows.
    """
    df = read_profile_table(path)
    tract, metric = tract_and_metric(path)
    for mask in (_OUTSIDE_BRAIN.get(tract), _OUT_OF_RANGE.get((tract, metric))):
        if mask is not None:
            aligned = mask.reindex(index=df.index, columns=df.columns, fill_value=False).fillna(False)
            df = df.mask(aligned.to_numpy(dtype=bool))
    if exclude_ids or exclude_full:
        drop = [c for c in df.columns
                if (exclude_ids and subject_session_of(c) in exclude_ids)
                or (exclude_full and c in exclude_full)]
        if drop:
            df = df.drop(columns=drop)
    return df


def write_metric_summaries(inputs, exclude_ids, out_dir, exclude_full=None, suffix=""):
    """Per-(tract, dataset) whole-tract summary of every metric.

    Writes ``summary_mean<suffix>.csv`` and ``summary_median<suffix>.csv`` under *out_dir*: each
    row is a (tract, dataset) pair, each metric column holds the mean (resp.
    median) of that profile along the tract's arc-length.
    """
    from collections import defaultdict

    means, medians, metrics_seen = defaultdict(dict), defaultdict(dict), set()
    for f in inputs:
        tract, metric = tract_and_metric(f)
        df = load_profile_table(f, exclude_ids, exclude_full)
        metrics_seen.add(metric)
        col_mean = df.mean(axis=0, skipna=True)
        col_median = df.median(axis=0, skipna=True)
        for dataset in df.columns:
            means[(tract, dataset)][metric] = col_mean[dataset]
            medians[(tract, dataset)][metric] = col_median[dataset]

    metric_cols = [m for m in METRIC_ORDER if m in metrics_seen] + sorted(metrics_seen - set(METRIC_ORDER))

    def to_frame(store):
        rows = []
        for (tract, dataset), vals in sorted(store.items()):
            toks = dataset.split("_")
            sub = toks[0] if len(toks) > 0 else ""
            ses = toks[1] if len(toks) > 1 else ""
            row = {"tract": tract, "dataset": dataset,
                   "sub": sub[len("sub-"):] if sub.startswith("sub-") else sub,
                   "ses": ses[len("ses-"):] if ses.startswith("ses-") else ses,
                   "prefix": "_".join(toks[2:]), age_column(): months_to(age_of(dataset, record=False), _AGE_UNITS)}
            row.update(vals)
            rows.append(row)
        return pd.DataFrame(rows).reindex(columns=["tract", "dataset", "sub", "ses", "prefix", age_column()] + metric_cols)

    os.makedirs(out_dir, exist_ok=True)
    to_frame(means).to_csv(os.path.join(out_dir, f"summary_mean{suffix}.csv"), index=False)
    to_frame(medians).to_csv(os.path.join(out_dir, f"summary_median{suffix}.csv"), index=False)
    return len(means)


def write_excluded_cases(reg_failed, prep_failed, groups, out_dir, filename="excluded_cases.csv", no_age=(),
                         most_missing=None):
    """List every excluded case, one row each (registration, preprocessing,
    no age, profile and most tracts missing on separate rows), with sub/ses (prefixes stripped),
    prefix, tract, reason."""
    def strip(tok, pre):
        return tok[len(pre):] if tok.startswith(pre) else tok

    rows = []
    for ident in sorted(reg_failed):
        t = ident.split("_")
        rows.append({"sub": strip(t[0], "sub-"), "ses": strip(t[1], "ses-") if len(t) > 1 else "",
                     "prefix": "_".join(t[2:]), age_column(): months_to(age_of(ident, record=False), _AGE_UNITS), "tract": "", "reason": "registration"})
    for ident in sorted(prep_failed):
        t = ident.split("_")
        rows.append({"sub": strip(t[0], "sub-"), "ses": strip(t[1], "ses-") if len(t) > 1 else "",
                     "prefix": "_".join(t[2:]), age_column(): months_to(age_of(ident, record=False), _AGE_UNITS), "tract": "", "reason": "preprocessing"})
    for ident in sorted(no_age):
        t = ident.split("_")
        rows.append({"sub": strip(t[0], "sub-"), "ses": strip(t[1], "ses-") if len(t) > 1 else "",
                     "prefix": "_".join(t[2:]), age_column(): months_to(age_of(ident, record=False), _AGE_UNITS), "tract": "", "reason": "no age"})
    if groups is not None:
        for _, g in groups[groups["is_outlier"]].sort_values(["tract", "subject_session"]).iterrows():
            t = str(g["subject_session"]).split("_")
            rows.append({"sub": strip(t[0], "sub-"), "ses": strip(t[1], "ses-") if len(t) > 1 else "",
                         "prefix": "_".join(t[2:]), age_column(): months_to(g["age"], _AGE_UNITS), "tract": g["tract"], "reason": "profile"})
    for ident, (missing, total) in sorted((most_missing or {}).items()):
        t = ident.split("_")
        rows.append({"sub": strip(t[0], "sub-"), "ses": strip(t[1], "ses-") if len(t) > 1 else "",
                     "prefix": "_".join(t[2:]), age_column(): months_to(age_of(ident, record=False), _AGE_UNITS),
                     "tract": "", "reason": "{} of {} tracts missing".format(missing, total)})

    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, filename)
    pd.DataFrame(rows, columns=["sub", "ses", "prefix", age_column(), "tract", "reason"]).to_csv(path, index=False)
    return path, len(rows)


def scan_tracts_with_data(inputs):
    """{scan: {tracts}} of the scans with values in some table of the tract (before any exclusion; a profile column
    that is empty in every metric of the tract does not count)."""
    from collections import defaultdict
    have = defaultdict(set)
    for path in inputs:
        tract = tract_and_metric(path)[0]
        try:
            df = read_profile_table(path).apply(pd.to_numeric, errors="coerce")
        except Exception as e:
            log.warning("could not read %s: %s", path, e)
            continue
        for case in df.columns[df.notna().to_numpy().any(axis=0)]:
            have[str(case)].add(tract)
    return dict(have)


def _subject_of(scan):
    return str(scan).split("_")[0]


REMOVAL_REASONS = ("registration", "preprocessing", "no age", "all profiles outliers", "most tracts missing")


def scan_outcomes(inputs, reg_ss=(), reg_full=(), prep_failed=(), no_age=(), groups=None, most_missing=None):
    """The outcome of the QC for each scan with profile data: a dict with ``have`` ({scan: tracts with data}),
    ``status`` ({scan: 'fully removed' | 'partially removed' | 'no failing profile'}), ``reason`` ({scan: one of
    REMOVAL_REASONS or None}), ``outliers`` ({scan: tracts that are profile outliers}), ``checked`` ({(scan, tract):
    its row of *groups*}), ``value_out`` / ``shape_out`` ({tract: scans}) and ``tracts`` (all tracts)."""
    have = scan_tracts_with_data(inputs)
    tracts = sorted({tract_and_metric(p)[0] for p in inputs})
    reg_ss, reg_full, prep_failed, no_age = set(reg_ss), set(reg_full), set(prep_failed), set(no_age)
    most_missing = dict(most_missing or {})
    outliers, value_out, shape_out, checked = {}, {}, {}, {}
    if groups is not None and len(groups):
        for _, g in groups.iterrows():
            key = (str(g["subject_session"]), g["tract"])
            checked[key] = g
            if bool(g["is_outlier"]):
                outliers.setdefault(key[0], set()).add(key[1])
            if bool(g["is_value_outlier"]):
                value_out.setdefault(key[1], set()).add(key[0])
            if bool(g["is_shape_outlier"]):
                shape_out.setdefault(key[1], set()).add(key[0])

    def removal_reason(scan):
        if scan in reg_full or subject_session_of(scan) in reg_ss:
            return "registration"
        if scan in prep_failed:
            return "preprocessing"
        if scan in no_age:
            return "no age"
        if have[scan] <= outliers.get(scan, set()):
            return "all profiles outliers"
        if scan in most_missing:
            return "most tracts missing"
        return None

    status, reason = {}, {}
    for scan in have:
        reason[scan] = removal_reason(scan)
        if reason[scan]:
            status[scan] = "fully removed"
        elif outliers.get(scan, set()) & have[scan]:
            status[scan] = "partially removed"
        else:
            status[scan] = "no failing profile"
    return {"have": have, "status": status, "reason": reason, "outliers": outliers, "checked": checked,
            "value_out": value_out, "shape_out": shape_out, "tracts": tracts}


def qc_summary(inputs, reg_ss=(), reg_full=(), prep_failed=(), no_age=(), groups=None, most_missing=None,
               profile_qc=False, outcomes=None):
    """The QC in numbers: (overall rows, per tract rows) for ``qc_summary.csv`` and ``qc_summary_tracts.csv``.

    A scan is a profile column (``<subject>_<session>_<prefix>``). Each scan with profile data is in exactly one of:
    *fully removed* (no profile left: registration, preprocessing, no age with --exclude-no-age, every profile a
    profile outlier, or most tracts missing), *partially removed* (some of its profiles are profile outliers) or
    *no failing profile*. The subject counts are the distinct subjects of those scans (a subject with several
    sessions can be in more than one row). *outcomes*: those of scan_outcomes, computed when not given.
    """
    o = outcomes or scan_outcomes(inputs, reg_ss, reg_full, prep_failed, no_age, groups, most_missing)
    have, status, reason, outliers, checked = o["have"], o["status"], o["reason"], o["outliers"], o["checked"]
    value_out, shape_out, tracts = o["value_out"], o["shape_out"], o["tracts"]
    kept = [s for s in have if status[s] != "fully removed"]
    unchecked = [s for s in kept if any((s, t) not in checked for t in have[s])] if profile_qc else []

    n_scans = len(have)

    def row(item, scans, description):
        scans = list(scans)
        return {"item": item, "n_scans": len(scans), "n_subjects": len({_subject_of(s) for s in scans}),
                "percent_of_scans": round(100.0 * len(scans) / n_scans, 1) if n_scans else np.nan,
                "description": description}

    def with_status(st):
        return [s for s in have if status[s] == st]

    rows = [
        row("scans with profile data", have, "scans (profile columns) with values in at least one tract"),
        row("fully removed", with_status("fully removed"), "no profile of the scan is left"),
    ]
    for r in REMOVAL_REASONS:
        scans = [s for s in have if reason[s] == r]
        if scans:
            rows.append(row("fully removed: " + r, scans, {
                "registration": "failed the registration QC (--registration-qc)",
                "preprocessing": "failed the preprocessing QC (--prep-qc)",
                "no age": "no age (--exclude-no-age)",
                "all profiles outliers": "every profile of the scan is a profile outlier",
                "most tracts missing": "more than --max-missing-tracts of the tracts absent or outliers"}[r]))
    rows += [
        row("partially removed", with_status("partially removed"),
            "some profiles of the scan are profile outliers, the others are kept"),
        row("no failing profile", with_status("no failing profile"),
            "every profile of the scan is kept" + ("" if profile_qc else " (no profile QC: no --prior-stats-dir)")),
    ]
    if profile_qc:
        rows.append(row("kept with profiles not checked", unchecked,
                        "kept scans with a profile not compared with the prior (no age, no age bin or no prior "
                        "values for it): kept unchecked"))
    rows.append(row("all tracts present", [s for s in have if len(have[s]) == len(tracts)],
                    f"scans with a profile in every one of the {len(tracts)} tracts before the QC"))
    left = {s: have[s] - outliers.get(s, set()) for s in kept}
    rows.append(row("all tracts present after the QC", [s for s in kept if len(left[s]) == len(tracts)],
                    "kept scans with a profile left in every tract"))
    n_prof = sum(len(v) for v in have.values())
    n_prof_left = sum(len(v) for v in left.values())
    rows.append({"item": "profiles (scan x tract) kept", "n_scans": n_prof_left, "n_subjects": np.nan,
                 "percent_of_scans": round(100.0 * n_prof_left / n_prof, 1) if n_prof else np.nan,
                 "description": f"{n_prof_left} of the {n_prof} profiles with data are left (n_scans: profiles; "
                                "percent: of the profiles with data)"})

    trows = []
    for t in tracts:
        with_t = [s for s in have if t in have[s]]
        removed = [s for s in with_t if status[s] == "fully removed"]
        prof_out = [s for s in with_t if status[s] != "fully removed" and t in outliers.get(s, set())]
        passing = [s for s in with_t if status[s] != "fully removed" and t not in outliers.get(s, set())]
        g = [checked[(s, t)] for s in with_t if (s, t) in checked]
        r_vals = [x["shape_r"] for x in g if pd.notna(x.get("shape_r"))]
        f_vals = [x["joint_frac_inside"] for x in g if pd.notna(x.get("joint_frac_inside"))]
        trows.append({
            "tract": t, "n_scans_with_profile": len(with_t), "n_scans_removed": len(removed),
            "n_profile_outliers": len(prof_out),
            "n_value_outliers": len([s for s in prof_out if s in value_out.get(t, ())]),
            "n_shape_outliers": len([s for s in prof_out if s in shape_out.get(t, ())]),
            "n_not_checked": len([s for s in passing if (s, t) not in checked]) if profile_qc else 0,
            "n_scans_passing": len(passing), "n_subjects_passing": len({_subject_of(s) for s in passing}),
            "percent_passing": round(100.0 * len(passing) / len(with_t), 1) if with_t else np.nan,
            "percent_passing_of_all_scans": round(100.0 * len(passing) / n_scans, 1) if n_scans else np.nan,
            "median_shape_r": round(float(np.median(r_vals)), 4) if r_vals else np.nan,
            "median_joint_frac_inside": round(float(np.median(f_vals)), 4) if f_vals else np.nan})
    return rows, trows


def write_qc_summary(out_dir, rows, trows):
    """``qc_summary.csv`` and ``qc_summary_tracts.csv`` under *out_dir*; returns their paths."""
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "qc_summary.csv")
    tpath = os.path.join(out_dir, "qc_summary_tracts.csv")
    pd.DataFrame(rows, columns=["item", "n_scans", "n_subjects", "percent_of_scans", "description"]).to_csv(
        path, index=False)
    pd.DataFrame(trows, columns=["tract", "n_scans_with_profile", "n_scans_removed", "n_profile_outliers",
                                 "n_value_outliers", "n_shape_outliers", "n_not_checked", "n_scans_passing",
                                 "n_subjects_passing", "percent_passing", "percent_passing_of_all_scans",
                                 "median_shape_r", "median_joint_frac_inside"]).to_csv(tpath, index=False)
    return path, tpath


NO_AGE_GROUP = "no age"
OUTSIDE_BINS_GROUP = "outside the age bins"
NO_BATCH_GROUP = "(no batch)"


def _age_group(age, bins):
    if age is None:
        return NO_AGE_GROUP
    return bin_label_for_age(age, bins) or OUTSIDE_BINS_GROUP


def _age_range(ages):
    """'median [min, max]' of the ages (months) in --age-units (2 decimals in years, else 1), '' without any."""
    ages = [months_to(a, _AGE_UNITS) for a in ages if a is not None]
    if not ages:
        return ""
    fmt = ("{:.2f}" if _AGE_UNITS == "years" else "{:.1f}").format
    return "{} [{}, {}]".format(fmt(float(np.median(ages))), fmt(min(ages)), fmt(max(ages)))


def qc_cohort_tables(outcomes, bins, batches=False):
    """The input and the passing cohort by age bin and by batch, for ``qc_summary_cohort.md`` / ``.html``.

    *outcomes*: of scan_outcomes; *bins*: of parse_bins; *batches*: whether the scans have batches (--batch-column /
    --batch-regex). A scan *passes* when it is not fully removed (some of its profiles are left). Returns a dict of
    DataFrames: ``by_age``, ``by_batch`` (None without batches), ``age_by_batch`` (None without batches) and
    ``tract_by_age`` (per tract and age bin, the scans passing of those with a profile of the tract).
    """
    have, status, reason, outliers = outcomes["have"], outcomes["status"], outcomes["reason"], outcomes["outliers"]
    scans = sorted(have)
    age = {s: age_of(s, record=False) for s in scans}
    group = {s: _age_group(age[s], bins) for s in scans}
    batch = {s: (batch_of(s) or NO_BATCH_GROUP) for s in scans} if batches else {}
    passing = {s for s in scans if status[s] != "fully removed"}
    reasons = [r for r in REMOVAL_REASONS if any(reason[s] == r for s in scans)]

    age_order = [lbl for _, _, lbl in bins] + [OUTSIDE_BINS_GROUP, NO_AGE_GROUP]
    age_groups = [g for g in age_order if any(group[s] == g for s in scans)]
    batch_groups = sorted(set(batch.values()), key=lambda b: (b == NO_BATCH_GROUP, b)) if batches else []

    def n_sub(sel):
        return len({_subject_of(s) for s in sel})

    def pct(a, b):
        return round(100.0 * a / b, 1) if b else np.nan

    def row(label, sel, with_ages=True):
        sel = list(sel)
        kept = [s for s in sel if s in passing]
        r = {"input scans": len(sel), "input subjects": n_sub(sel)}
        if with_ages:
            r["input age"] = _age_range(age[s] for s in sel)
        r["fully removed"] = len(sel) - len(kept)
        for why in reasons:
            r["removed: " + why] = sum(1 for s in sel if reason[s] == why)
        r["partially removed"] = sum(1 for s in kept if status[s] == "partially removed")
        r["no failing profile"] = sum(1 for s in kept if status[s] == "no failing profile")
        r["passing scans"] = len(kept)
        r["passing subjects"] = n_sub(kept)
        if with_ages:
            r["passing age"] = _age_range(age[s] for s in kept)
        r["% passing"] = pct(len(kept), len(sel))
        n_prof = sum(len(have[s]) for s in sel)
        r["% profiles kept"] = pct(sum(len(have[s] - outliers.get(s, set())) for s in kept), n_prof)
        return label, r

    def frame(index_name, items):
        rows = dict(items)
        return pd.DataFrame.from_dict(rows, orient="index").rename_axis(index_name)

    by_age = frame("age bin", [row(g, [s for s in scans if group[s] == g], with_ages=False) for g in age_groups]
                   + [row("all", scans, with_ages=False)])
    out = {"by_age": by_age, "by_batch": None, "age_by_batch": None}
    if batches:
        out["by_batch"] = frame("batch", [row(b, [s for s in scans if batch[s] == b]) for b in batch_groups]
                                + [row("all", scans)])
        cross = {}
        for g in age_groups + ["all"]:
            cross[g] = {}
            for b in batch_groups + ["all"]:
                sel = [s for s in scans if (g == "all" or group[s] == g) and (b == "all" or batch[s] == b)]
                cross[g][b] = "{} / {}".format(sum(1 for s in sel if s in passing), len(sel)) if sel else ""
        out["age_by_batch"] = pd.DataFrame.from_dict(cross, orient="index").rename_axis("age bin")

    tract_rows = {}
    for t in outcomes["tracts"]:
        tract_rows[t] = {}
        for g in age_groups + ["all"]:
            with_t = [s for s in scans if t in have[s] and (g == "all" or group[s] == g)]
            ok = sum(1 for s in with_t if s in passing and t not in outliers.get(s, set()))
            tract_rows[t][g] = "{} / {}".format(ok, len(with_t)) if with_t else ""
    out["tract_by_age"] = pd.DataFrame.from_dict(tract_rows, orient="index", columns=age_groups + ["all"]) \
        .rename_axis("tract")
    return out


_COHORT_NOTES = [
    "A scan is a profile column (`<subject>_<session>_<prefix>`) with values in at least one tract. "
    "It *passes* when some of its profiles are left after the QC: *partially removed* (some profiles are outliers) "
    "or *no failing profile*. *Fully removed* scans have no profile left; the reason columns split them.",
    "Subjects are counted once per row; a subject with sessions in several age bins counts in each of them.",
    "Ages are given as median [min, max] in {units}. The age bins are those of `--bins` (months; the oldest is "
    "open-ended).",
    "In the tables of cells `a / b`: `a` scans pass of the `b` input scans (per tract: profiles of the tract left, "
    "of the scans with a profile of the tract).",
]

_COHORT_SECTIONS = [
    ("by_age", "Input and passing cohort by age bin"),
    ("by_batch", "Input and passing cohort by batch"),
    ("age_by_batch", "Passing / input scans by age bin and batch"),
    ("tract_by_age", "Passing / input scans per tract and age bin"),
]


def _md_cell(v):
    if isinstance(v, float):
        return "" if np.isnan(v) else ("{:g}".format(v))
    return str(v).replace("|", "\\|")


def _md_table(df):
    cols = [df.index.name or ""] + [str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] + ["---:"] * len(df.columns)) + "|"]
    for idx, r in df.iterrows():
        lines.append("| " + " | ".join([_md_cell(idx)] + [_md_cell(v) for v in r]) + " |")
    return "\n".join(lines)


def write_qc_cohort_report(out_dir, tables, context=None, basename="qc_summary_cohort"):
    """``qc_summary_cohort.md`` and ``qc_summary_cohort.html`` under *out_dir* from the tables of qc_cohort_tables;
    *context*: [(label, value)] listed at the top (the run's inputs and settings). Returns the two paths."""
    import html as _html
    os.makedirs(out_dir, exist_ok=True)
    title = "Profile QC: input and passing cohort by age and batch"
    notes = [n.format(units=_AGE_UNITS) for n in _COHORT_NOTES]
    sections = [(heading, tables[key]) for key, heading in _COHORT_SECTIONS if tables.get(key) is not None]
    if tables.get("by_batch") is None:
        sections.insert(1, ("Input and passing cohort by batch",
                            "No batches: give `--batch-column` or `--batch-regex` to split the cohort by batch."))

    md = ["# " + title, ""]
    for label, value in context or []:
        md.append("- **{}**: {}".format(label, value))
    md += [""] + ["- " + n for n in notes] + [""]
    for heading, body in sections:
        md += ["## " + heading, "", body if isinstance(body, str) else _md_table(body), ""]
    md_path = os.path.join(out_dir, basename + ".md")
    with open(md_path, "w") as f:
        f.write("\n".join(md))

    def inline(text):  # the `code` and *emphasis* of the notes
        text = _html.escape(text)
        text = re.sub(r"`([^`]*)`", r"<code>\1</code>", text)
        return re.sub(r"\*([^*]+)\*", r"<em>\1</em>", text)

    def html_cell(v, header=False):
        tag = "th" if header else "td"
        return "<{0}>{1}</{0}>".format(tag, _html.escape(_md_cell(v)))

    def html_table(df):
        head = "<tr>" + html_cell(df.index.name or "", True) + "".join(html_cell(c, True) for c in df.columns) \
            + "</tr>"
        body = []
        for idx, r in df.iterrows():
            cls = ' class="total"' if idx == "all" else ""
            body.append("<tr{}>".format(cls) + html_cell(idx, True) + "".join(html_cell(v) for v in r) + "</tr>")
        return "<table><thead>{}</thead><tbody>{}</tbody></table>".format(head, "".join(body))

    style = ("body{font-family:sans-serif;margin:2em;color:#222}table{border-collapse:collapse;margin:0.5em 0 2em}"
             "th,td{border:1px solid #ccc;padding:3px 8px;text-align:right;white-space:nowrap}"
             "thead th{background:#eee;position:sticky;top:0}thead th:first-child,tbody th{text-align:left}"
             "tbody th{font-weight:normal}"
             "tr.total{font-weight:bold;background:#f6f6f6}tr.total th{font-weight:bold}"
             "code{background:#f2f2f2;padding:0 3px}")
    parts = ["<!DOCTYPE html>", '<html><head><meta charset="utf-8"><title>{}</title><style>{}</style></head><body>'
             .format(_html.escape(title), style), "<h1>{}</h1>".format(_html.escape(title))]
    if context:
        parts.append("<ul>" + "".join("<li><b>{}</b>: {}</li>".format(_html.escape(str(k)), _html.escape(str(v)))
                                      for k, v in context) + "</ul>")
    parts.append("<ul>" + "".join("<li>{}</li>".format(inline(n)) for n in notes) + "</ul>")
    for heading, body in sections:
        parts.append("<h2>{}</h2>".format(_html.escape(heading)))
        parts.append("<p>{}</p>".format(inline(body)) if isinstance(body, str) else html_table(body))
    parts.append("</body></html>")
    html_path = os.path.join(out_dir, basename + ".html")
    with open(html_path, "w") as f:
        f.write("\n".join(parts) + "\n")
    return md_path, html_path


def write_agebin_stats(inputs, bins, ddof, plots_dir=None, dpi=130, exclude_ids=None, exclude_full=None):
    """Write ``<...>_agebinstats.csv`` next to each table; optional per-tract plots.

    Returns (n_csv, n_plots).
    """
    by_tract: dict = {}
    for f in inputs:
        by_tract.setdefault(tract_and_metric(f)[0], []).append(f)
    if plots_dir:
        os.makedirs(plots_dir, exist_ok=True)

    n_csv = n_plots = 0
    for tract, files in sorted(by_tract.items()):
        stats = {}
        for csv_path in sorted(files):
            metric = tract_and_metric(csv_path)[1]
            out = process_table(load_profile_table(csv_path, exclude_ids, exclude_full), bins, ddof)
            out.to_csv(csv_path[: -len(".csv")] + OUTPUT_SUFFIX)
            stats[metric] = out
            n_csv += 1
        if plots_dir and stats:
            _plot_grid(tract, stats, bins, "meanstd",
                       os.path.join(plots_dir, f"{tract}_meanstd.png"), dpi)
            _plot_grid(tract, stats, bins, "percentiles",
                       os.path.join(plots_dir, f"{tract}_percentiles.png"), dpi)
            n_plots += 2
    return n_csv, n_plots


def bin_label_for_age(age, bins):
    """Return the bin label an age falls into, or None (also for a profile without an age)."""
    if age is None:
        return None
    for lo, hi, label in bins:
        if in_age_bin(age, lo, hi):
            return label
    return None


def prior_stats_index(prior_dir):
    """{(tract, metric): path} of the age bin stats under *prior_dir*, whichever layout they are in: they are written
    next to the tables they were computed from, so a normative set gathered first has them per tract and one computed
    straight from a run has them per metric. The names are read with tract_and_metric, which also puts the metric in
    the spelling used here (the run output writes FA, gather fa)."""
    index = _PRIOR_INDEX.get(prior_dir)
    if index is None:
        index = {}
        for path in sorted(glob.glob(os.path.join(prior_dir, "**", "*" + OUTPUT_SUFFIX), recursive=True)):
            index.setdefault(tract_and_metric(path[: -len(OUTPUT_SUFFIX)] + ".csv"), path)
        _PRIOR_INDEX[prior_dir] = index
        log.debug("%d prior stats table(s) under %s", len(index), prior_dir)
    return index


def find_prior_stats(prior_dir, tract, metric):
    """Locate the prior stats CSV for a (tract, metric); support nested/flat."""
    found = prior_stats_index(prior_dir).get((tract, metric))
    if found is not None:
        return found
    candidates = [
        os.path.join(prior_dir, tract, f"{tract}_{metric}{OUTPUT_SUFFIX}"),
        os.path.join(prior_dir, f"{tract}_{metric}{OUTPUT_SUFFIX}"),
        os.path.join(prior_dir, tract, f"{tract}_{metric}.csv"),
    ]
    return next((c for c in candidates if os.path.isfile(c)), None)


def pearson_columns(M: np.ndarray, ref: np.ndarray) -> np.ndarray:
    """Per-column Pearson r of each column of M (n x k) against ref (n,).

    Uses pairwise-complete masking (NaN in either side dropped per column);
    columns with < 3 valid points or zero variance return NaN.
    """
    R = np.broadcast_to(ref[:, None], M.shape)
    mask = np.isfinite(M) & np.isfinite(R)
    n = mask.sum(axis=0).astype(float)
    Mm = np.where(mask, M, 0.0)
    Rm = np.where(mask, R, 0.0)
    sx, sy = Mm.sum(0), Rm.sum(0)
    sxx, syy, sxy = (Mm * Mm).sum(0), (Rm * Rm).sum(0), (Mm * Rm).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        cov = sxy - sx * sy / n
        vx = sxx - sx * sx / n
        vy = syy - sy * sy / n
        r = cov / np.sqrt(vx * vy)
    r = np.where((n >= 3) & (vx > 0) & (vy > 0), r, np.nan)
    return r


def prior_on_grid(prior, index):
    """The prior stats at the arc lengths *index* of a profile table, and how they were matched: 'exact' (same arc
    lengths), 'rounding' (each arc length within ARC_TOLERANCE of the prior's spacing of one of the prior), or
    'interpolated' (linearly between the two neighbouring arc lengths of the prior: another sampling of the tract);
    'none' when no arc length of the table is within the prior's range. Arc lengths outside the prior's range get no
    prior. Returns (prior on the grid, how, number of arc lengths outside the prior)."""
    x = pd.to_numeric(pd.Series(prior.index), errors="coerce").to_numpy(dtype=float)
    xi = pd.to_numeric(pd.Series(index), errors="coerce").to_numpy(dtype=float)
    if len(xi) and np.isin(xi, x).all() and not prior.index.duplicated().any():
        return prior.reindex(index), "exact", 0
    keep = np.isfinite(x)
    order = np.argsort(x[keep])
    x = x[keep][order]
    values = prior.to_numpy(dtype=float)[keep][order]
    out = np.full((len(xi), values.shape[1]), np.nan)
    if len(x) == 0 or len(xi) == 0:
        return pd.DataFrame(out, index=index, columns=prior.columns), "none", len(xi)
    tol = ARC_TOLERANCE * (float(np.median(np.diff(x))) if len(x) > 1 else 1.0)
    j = np.clip(np.searchsorted(x, xi), 1, max(len(x) - 1, 1))
    lo, hi = j - 1, np.minimum(j, len(x) - 1)
    nearest = np.where(np.abs(xi - x[lo]) <= np.abs(xi - x[hi]), lo, hi)
    snapped = np.isfinite(xi) & (np.abs(xi - x[nearest]) <= tol)
    inside = np.isfinite(xi) & (xi >= x[0] - tol) & (xi <= x[-1] + tol)
    between = inside & ~snapped
    out[snapped] = values[nearest[snapped]]
    if between.any():
        with np.errstate(invalid="ignore", divide="ignore"):
            w = ((xi - x[lo]) / (x[hi] - x[lo]))[between][:, None]
        out[between] = (1 - w) * values[lo[between]] + w * values[hi[between]]  # NaN where a neighbour is NaN
    how = "none" if not inside.any() else "interpolated" if between.any() else "rounding"
    return pd.DataFrame(out, index=index, columns=prior.columns), how, int((~inside).sum())


def read_prior(prior_path, df, table_path=None):
    """The prior stats of *prior_path* on the arc lengths of the profile table *df* (see prior_on_grid); how they were
    matched is recorded for the run summary under *table_path*."""
    prior, how, n_outside = prior_on_grid(pd.read_csv(prior_path, index_col=0), df.index)
    if table_path is not None:
        _PRIOR_GRID[table_path] = (how, n_outside)
    return prior


def report_prior_grid(inputs):
    """Logs how the arc lengths of the profile tables were matched with the prior's. Returns the tables that share no
    arc length with the prior."""
    by_how = {}
    for path in inputs:
        if path in _PRIOR_GRID:
            by_how.setdefault(_PRIOR_GRID[path][0], []).append(path)
    names = lambda paths: ", ".join(os.path.basename(p) for p in paths[:5]) + (" ..." if len(paths) > 5 else "")
    if by_how.get("rounding"):
        log.info("%d table(s) have the arc lengths of the prior up to rounding (within %g of its spacing): %s",
                 len(by_how["rounding"]), ARC_TOLERANCE, names(by_how["rounding"]))
    if by_how.get("interpolated"):
        log.warning("%d table(s) are sampled at other arc lengths than the prior: the prior is interpolated at their "
                    "arc lengths: %s", len(by_how["interpolated"]), names(by_how["interpolated"]))
    outside = [p for p in inputs if p in _PRIOR_GRID and _PRIOR_GRID[p][0] != "none" and _PRIOR_GRID[p][1]]
    if outside:
        log.warning("%d table(s) have arc lengths beyond the range of the prior, not compared there: %s",
                    len(outside), names(outside))
    if by_how.get("none"):
        log.warning("%d table(s) have no arc length within the range of the prior and are not compared with it: %s",
                    len(by_how["none"]), names(by_how["none"]))
    return by_how.get("none", [])


def envelope_bounds(prior, label, cfg):
    """Per-arc-length (lo, hi) envelope from the prior stats, or None if absent.

    cfg['method'] == 'std'       -> mean +/- nsd * std
    cfg['method'] == 'percentile'-> [p<lo> .. p<hi>]
    """
    if cfg["method"] == "std":
        mk, sk = f"{label}_mean", f"{label}_std"
        if mk not in prior.columns or sk not in prior.columns:
            return None
        mean = prior[mk].to_numpy(dtype=float)
        std = prior[sk].to_numpy(dtype=float)
        return mean - cfg["nsd"] * std, mean + cfg["nsd"] * std
    lk, hk = f"{label}_p{cfg['pct_lo']}", f"{label}_p{cfg['pct_hi']}"
    if lk not in prior.columns or hk not in prior.columns:
        return None
    return prior[lk].to_numpy(dtype=float), prior[hk].to_numpy(dtype=float)


def fraction_inside(M: np.ndarray, lo: np.ndarray, hi: np.ndarray):
    """Per-column (frac_inside, n_valid, n_inside) for positions within [lo, hi]."""
    Lo, Hi = lo[:, None], hi[:, None]
    valid = np.isfinite(M) & np.isfinite(Lo) & np.isfinite(Hi)
    inside = valid & (M >= Lo) & (M <= Hi)
    n_valid = valid.sum(axis=0)
    n_inside = inside.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(n_valid > 0, n_inside / n_valid, np.nan)
    return frac, n_valid.astype(int), n_inside.astype(int)


def estimate_batch_shifts(inputs, prior_dir, bins, mult_metrics, exclude_ids=None, exclude_full=None,
                          min_scans=None):
    """Robust batch shift of the testing population vs the normative reference.

    For each (batch, metric, age-bin), pools across tracts the per-profile **median**
    residual to the normative centre (median/p50) and takes the median over
    profiles -- additive (``value - ref``) for FA-like metrics, multiplicative
    (``value / ref``) for diffusivities in *mult_metrics*.  The batch of a profile
    is ``batch_of`` its column ('' for all without --batch-column/--batch-regex);
    a batch with fewer than *min_scans* scans in a bin gets the shift of the whole
    testing population there.  Returns ``{(batch, metric, bin): (kind, value,
    n_profiles, n_scans, source)}`` with kind in {"add", "mul"} and source in
    {"batch", "cohort"}; the population shifts are under the batch ``"*"``.
    This corrects a technical location offset between populations for the
    envelope (value) QC only; the shape QC is shift/scale invariant.
    """
    from collections import defaultdict

    min_scans = _BATCH_MIN_SCANS if min_scans is None else min_scans
    per, scans = defaultdict(list), defaultdict(set)
    for csv_path in inputs:
        tract, metric = tract_and_metric(csv_path)
        prior_path = find_prior_stats(prior_dir, tract, metric)
        if prior_path is None:
            continue
        df = load_profile_table(csv_path, exclude_ids, exclude_full)
        prior = read_prior(prior_path, df, csv_path)
        col_ages = {c: age_of(c) for c in df.columns}
        mult = metric in mult_metrics
        for lo, hi, label in bins:
            ref_key = f"{label}_p50" if f"{label}_p50" in prior.columns else f"{label}_mean"
            if ref_key not in prior.columns:
                continue
            ref = prior[ref_key].to_numpy(dtype=float)[:, None]
            cols = [c for c, a in col_ages.items() if in_age_bin(a, lo, hi)]
            if not cols:
                continue
            M = df[cols].to_numpy(dtype=float)
            with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                if mult:
                    resid = np.where(np.isfinite(M) & np.isfinite(ref) & (ref > 0), M / ref, np.nan)
                else:
                    resid = np.where(np.isfinite(M) & np.isfinite(ref), M - ref, np.nan)
                prof_med = np.nanmedian(resid, axis=0)  # one robust residual per profile column
            for c, r in zip(cols, prof_med):
                if np.isfinite(r):
                    for batch in (batch_of(c), "*"):
                        per[(batch, metric, label)].append(float(r))
                        scans[(batch, metric, label)].add(subject_session_of(c))

    shifts = {}
    for (batch, metric, label), vals in per.items():
        kind = "mul" if metric in mult_metrics else "add"
        n_scans = len(scans[(batch, metric, label)])
        if batch == "*" or n_scans >= min_scans or not _BATCH.active:  # without batches, the population is one
            shifts[(batch, metric, label)] = (kind, float(np.median(vals)), len(vals), n_scans,
                                              "cohort" if batch == "*" else "batch")
    for (batch, metric, label), vals in per.items():
        if (batch, metric, label) not in shifts:
            kind, val = shifts[("*", metric, label)][:2]
            shifts[(batch, metric, label)] = (kind, val, len(vals), len(scans[(batch, metric, label)]), "cohort")
    return shifts


def _apply_batch_shift(M, metric, label, batch_shifts, columns=None):
    """Bring testing values into the normative frame for the envelope check: each column (the profile *columns*)
    by the shift of its batch, all by the population shift without *columns*."""
    if not batch_shifts:
        return M
    batches = [batch_of(c) for c in columns] if columns is not None else ["*"] * M.shape[1]
    out = np.array(M, dtype=float, copy=True)
    for j, b in enumerate(batches):
        entry = batch_shifts.get((b, metric, label)) or batch_shifts.get(("*", metric, label))
        if entry is None:
            continue
        kind, val = entry[0], entry[1]
        if kind == "mul":
            if val != 0.0:
                out[:, j] = out[:, j] / val
        else:
            out[:, j] = out[:, j] - val
    return out


def compute_profile_qc(inputs, prior_dir, bins, corr_reference, envelope_cfg, exclude_ids=None,
                       exclude_full=None, batch_shifts=None):
    """Per-profile QC vs the age-appropriate prior reference.

    Returns a long-form DataFrame: tract, metric, subject_session, age, bin,
    r (Pearson vs prior mean/median -> shape), frac_inside (fraction of
    positions within the value envelope -> absolute values), n_valid.
    """
    ref_col = "mean" if corr_reference == "mean" else "p50"
    rows = []
    n_missing_prior = 0
    for csv_path in inputs:
        tract, metric = tract_and_metric(csv_path)
        prior_path = find_prior_stats(prior_dir, tract, metric)
        if prior_path is None:
            n_missing_prior += 1
            log.debug("no prior stats for (%s, %s); skipping", tract, metric)
            continue
        df = load_profile_table(csv_path, exclude_ids, exclude_full)
        prior = read_prior(prior_path, df, csv_path)

        col_ages = {c: age_of(c) for c in df.columns}
        for lo, hi, label in bins:
            ref_key = f"{label}_{ref_col}"
            if ref_key not in prior.columns:
                log.debug("prior %s lacks column '%s'; skipping bin", prior_path, ref_key)
                continue
            ref_vec = prior[ref_key].to_numpy(dtype=float)
            env = envelope_bounds(prior, label, envelope_cfg)
            cols = [c for c, a in col_ages.items() if in_age_bin(a, lo, hi)]
            if not cols:
                continue
            M = df[cols].to_numpy(dtype=float)
            ## how much of the profile is there at all: independent of the envelope, which is undefined where the
            ## prior has no std (a bin with one subject) and would otherwise look like missing data
            present = np.isfinite(M).sum(axis=0)
            r = pearson_columns(M, ref_vec)  # shape: shift/scale invariant, uses raw M
            if env is not None:
                M_env = _apply_batch_shift(M, metric, label, batch_shifts, cols)
                frac, nval, nin = fraction_inside(M_env, env[0], env[1])
            else:
                frac = np.full(len(cols), np.nan)
                nval = np.zeros(len(cols), dtype=int)
                nin = np.zeros(len(cols), dtype=int)
            n_positions = int(len(df.index)) # the arc length grid: how many positions the profile could have
            for i, c in enumerate(cols):
                rows.append((tract, metric, c, col_ages[c], label, r[i], frac[i], int(nval[i]), int(nin[i]),
                             int(present[i]), n_positions))
    if n_missing_prior:
        log.warning("%d (tract,metric) tables had no matching prior stats", n_missing_prior)
    return pd.DataFrame(
        rows,
        columns=["tract", "metric", "subject_session", "age", "bin", "r", "frac_inside", "n_valid", "n_inside",
                 "n_present", "n_positions"],
    )


def detect_group_outliers(qc, value_min_inside, shape_method, corr_min, corr_iqr_k,
                          shape_metric, exclude_metrics=(), min_valid_frac=0.75):
    """Decide outliers per (tract, subject_session) -- jointly over metrics.

    Because all of a tract's metrics are extracted from the same tract data, the
    decision is made once per (tract, subject_session) and applies to every
    metric of that tract:

    (1) value: pool the in-envelope / valid counts over the CONTRIBUTING metrics
        (all metrics except *exclude_metrics*, e.g. FWF) into one joint
        fraction; flag if it is below *value_min_inside*.
    (2) shape: use only the *shape_metric* (FA) correlation, since flat metrics
        carry little shape information; flag by a fixed threshold or a robust
        per-(tract,bin) Q1 - k*IQR fence.

    Excluded metrics do not influence the decision, but the resulting flags
    still cover them (the caller applies the group decision to every metric).
    Returns a per-group DataFrame with the joint measures and flags.
    """
    exclude = set(exclude_metrics)

    # canonical set of groups (independent of exclusions)
    groups = qc.groupby(["tract", "subject_session"], as_index=False).agg(
        age=("age", "first"), bin=("bin", "first"))

    # (1) joint value fraction pooled over contributing metrics only
    val_src = qc[~qc["metric"].isin(exclude)]
    vagg = val_src.groupby(["tract", "subject_session"], as_index=False).agg(
        n_inside=("n_inside", "sum"), n_valid=("n_valid", "sum"), n_present=("n_present", "sum"),
        n_positions=("n_positions", "sum"))
    groups = groups.merge(vagg, on=["tract", "subject_session"], how="left")
    cols = ["n_inside", "n_valid", "n_present", "n_positions"]
    groups[cols] = groups[cols].fillna(0)
    groups["joint_frac_inside"] = np.where(
        groups["n_valid"] > 0, groups["n_inside"] / groups["n_valid"], np.nan)
    ## how much of the profile is there at all: missing values, and the locations dropped because the fibers were
    ## sampled outside the brain. Too little of it and the profile is an outlier rather than a clean one -- without
    ## this a profile that is missing everywhere passes, since every comparison with it is undefined. It counts the
    ## values, not the comparisons: where the prior has no envelope (a bin with one subject) nothing is comparable,
    ## which says nothing about the profile.
    groups["frac_valid"] = np.where(
        groups["n_positions"] > 0, groups["n_present"] / groups["n_positions"], np.nan)
    too_empty = (groups["frac_valid"] < min_valid_frac).fillna(True) if min_valid_frac > 0 else False
    groups["is_value_outlier"] = (groups["joint_frac_inside"] < value_min_inside).fillna(False) | too_empty

    # (2) shape from the chosen metric (FA) only
    fa = qc[qc["metric"] == shape_metric][["tract", "subject_session", "bin", "r"]].copy()
    fa = fa.rename(columns={"r": "shape_r"})
    if shape_method == "iqr":
        grp = fa.groupby(["tract", "bin"])["shape_r"]
        q1 = grp.transform(lambda s: s.quantile(0.25))
        q3 = grp.transform(lambda s: s.quantile(0.75))
        fa["is_shape_outlier"] = (fa["shape_r"] < (q1 - corr_iqr_k * (q3 - q1))).fillna(False)
    else:
        fa["is_shape_outlier"] = (fa["shape_r"] < corr_min).fillna(False)

    groups = groups.merge(fa[["tract", "subject_session", "shape_r", "is_shape_outlier"]],
                          on=["tract", "subject_session"], how="left")
    groups["is_shape_outlier"] = groups["is_shape_outlier"].fillna(False)
    groups["is_outlier"] = groups["is_value_outlier"] | groups["is_shape_outlier"]
    return groups


def _arc_value(text):
    """The arc length a field holds, or None. The tables are written with one decimal representation per grid, so the
    value parsed here is the one pandas parsed when the locations outside the brain were found."""
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def _outside_lookup(mask):
    """{case: {arc lengths}} of the locations to blank, from a mask of find_outside_brain."""
    lookup = {}
    if mask is None:
        return lookup
    for column in mask.columns:
        marked = mask.index[mask[column].to_numpy(dtype=bool)]
        if len(marked):
            lookup[str(column)] = set(marked.tolist())
    return lookup


def table_cases(path):
    """The case identifiers of a profile CSV (its columns, or the rows of a ``case_id`` table), without reading the
    values."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split(",")
    if header and header[0].strip() == CASE_COLUMN:
        return [str(c) for c in pd.read_csv(path, usecols=[0]).iloc[:, 0]]
    return [c.strip() for c in header[1:]]


def scans_missing_most_tracts(inputs, outliers_by_tract, exclude_ids=(), exclude_full=(), max_share=0.5):
    """{scan: (tracts missing, tracts)} of the scans for which more than *max_share* of the tracts have no profile
    left (absent from every table of the tract, or a profile outlier there), but some do: without any, there is
    nothing left to remove. Excluded scans (*exclude_ids* by subject_session, *exclude_full* by identifier) are not
    counted."""
    from collections import defaultdict
    present = defaultdict(set)
    tracts = set()
    for path in inputs:
        tract = tract_and_metric(path)[0]
        tracts.add(tract)
        for case in table_cases(path):
            if case in exclude_full or subject_session_of(case) in exclude_ids:
                continue
            present[case].add(tract)
    out = {}
    for case, have in present.items():
        kept = {t for t in have if case not in outliers_by_tract.get(t, ())}
        missing = len(tracts) - len(kept)
        if kept and missing / len(tracts) > max_share:  # without any profile left, there is nothing to remove
            out[case] = (missing, len(tracts))
    return out


def write_without_columns(in_path, out_path, drop_names, drop_subject_sessions=()):
    """Copy a profile CSV dropping the given identifier columns (by exact name or
    by subject_session); retained cells are preserved byte-for-byte.

    A table holding one row per case (first column ``case_id``, EXTRACT_Profile with ``resultCaseColumnwise`` false)
    has those rows dropped instead.

    The cells at the locations sampled outside the brain (``set_outside_brain``) and of the values out of range
    (``set_out_of_range``) are written empty, so the cleaned tables hold what the QC used rather than the values it
    ignored. Returns the number of cells blanked.
    """
    dss = set(drop_subject_sessions)
    lines = open(in_path).read().splitlines()
    header = lines[0].split(",")
    tract, metric = tract_and_metric(in_path)
    outside = _outside_lookup(_OUTSIDE_BRAIN.get(tract))
    for case, arcs in _outside_lookup(_OUT_OF_RANGE.get((tract, metric))).items():
        outside[case] = outside.get(case, set()) | arcs
    blanked = 0

    def dropped(name):
        return name in drop_names or subject_session_of(name) in dss

    def is_outside(case, arc):
        return arc is not None and arc in outside.get(case, ())

    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    if header and header[0].strip() == CASE_COLUMN:
        arcs = [_arc_value(h) for h in header[1:]] # one arc length per column
        with open(out_path, "w") as fh:
            fh.write(lines[0] + "\n")
            for line in lines[1:]:
                parts = line.split(",")
                if dropped(parts[0]):
                    continue
                for i, arc in enumerate(arcs, start=1):
                    if i < len(parts) and is_outside(parts[0], arc):
                        parts[i] = ""
                        blanked += 1
                fh.write(",".join(parts) + "\n")
        return blanked
    keep = [i for i, name in enumerate(header) if i == 0 or not dropped(name)]
    with open(out_path, "w") as fh:
        fh.write(",".join(header[i] for i in keep) + "\n")
        for line in lines[1:]:
            parts = line.split(",")
            arc = _arc_value(parts[0]) # the row is one arc length
            row = []
            for i in keep:
                value = parts[i] if i < len(parts) else ""
                if i and is_outside(header[i], arc):
                    value = ""
                    blanked += 1
                row.append(value)
            fh.write(",".join(row) + "\n")
    return blanked


def plot_excluded_profiles(inputs, prior_dir, bins, envelope_cfg, prof_outliers_by_tract,
                           reg_ss, full_excl, batch_shifts, out_dir, dpi):
    """Per tract: FA/MD/RD/AD subplots of the normative mean+envelope (per age bin)
    with every excluded profile overlaid (colour = bin, solid = profile-QC
    outlier, dashed = registration/preprocessing exclusion)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    by_tract = {}
    for f in inputs:
        tract, metric = tract_and_metric(f)
        by_tract.setdefault(tract, {})[metric] = f

    os.makedirs(out_dir, exist_ok=True)
    written = 0
    for tract, mpaths in sorted(by_tract.items()):
        avail = [m for m in DIFFUSION_METRICS if m in mpaths]
        if not avail:
            continue
        cols0 = load_profile_table(mpaths[avail[0]]).columns
        prof_set = prof_outliers_by_tract.get(tract, set())
        excl = [c for c in cols0
                if c in prof_set or subject_session_of(c) in reg_ss or c in full_excl]
        if not excl:
            continue

        n_metrics, n_bins = len(DIFFUSION_METRICS), len(bins)
        fig, axes = plt.subplots(n_metrics, n_bins, figsize=(4.0 * n_bins, 2.8 * n_metrics),
                                 squeeze=False, sharex=True, sharey="row")
        for r, metric in enumerate(DIFFUSION_METRICS):
            if metric not in mpaths:
                for c in range(n_bins):
                    axes[r][c].set_visible(False)
                continue
            df = load_profile_table(mpaths[metric])
            x = df.index.to_numpy(dtype=float)
            prior_path = find_prior_stats(prior_dir, tract, metric)
            prior = read_prior(prior_path, df) if prior_path else None
            for c, (_, _, label) in enumerate(bins):
                ax = axes[r][c]
                color = BIN_COLORS[c % len(BIN_COLORS)]
                if prior is not None and f"{label}_mean" in prior.columns:
                    ax.plot(x, prior[f"{label}_mean"].to_numpy(dtype=float), color=color, lw=1.4, zorder=3)
                    env = envelope_bounds(prior, label, envelope_cfg)
                    if env is not None:
                        ax.fill_between(x, env[0], env[1], color=color, alpha=0.13, linewidth=0, zorder=1)
                n_cell = 0
                for col in excl:
                    if col not in df.columns or bin_label_for_age(age_of(col), bins) != label:
                        continue
                    v = df[col].to_numpy(dtype=float)
                    v = _apply_batch_shift(v[:, None], metric, label, batch_shifts, [col])[:, 0]
                    ax.plot(x, v, color=color, lw=0.7, alpha=0.75,
                            ls="-" if col in prof_set else "--", zorder=2)
                    n_cell += 1
                if n_cell:
                    ax.text(0.02, 0.96, f"n={n_cell}", transform=ax.transAxes, va="top", fontsize=7, color="#333")
                if r == 0:
                    ax.set_title(label, fontsize=11)
                if c == 0:
                    ax.set_ylabel(metric, fontsize=10)
                if r == n_metrics - 1:
                    ax.set_xlabel("Arc length", fontsize=8)
                ax.tick_params(labelsize=7)
                ax.margins(x=0)

        handles = [Line2D([0], [0], color="#444444", lw=1, ls="-", label="profile-QC outlier"),
                   Line2D([0], [0], color="#444444", lw=1, ls="--", label="reg/prep excluded")]
        fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8, frameon=False)
        corr = " (batch-corrected)" if batch_shifts else ""
        fig.suptitle(f"{tract} — {len(excl)} excluded profiles vs normative mean ± envelope "
                     f"(rows: metric, cols: age bin){corr}", fontsize=12)
        fig.tight_layout(rect=(0, 0.04, 1, 0.96))
        fig.savefig(os.path.join(out_dir, f"{tract}_excluded_profiles.png"), dpi=dpi)
        plt.close(fig)
        written += 1
    return written


def _corr_violin_figure(sub_df, title, out_path, reference, dpi):
    """One large box+violin figure of per-tract correlation for a data subset."""
    import matplotlib.pyplot as plt

    tracts = sorted(sub_df["tract"].unique())
    data, labels, excluded = [], [], []
    for t in tracts:
        vals = sub_df.loc[sub_df["tract"] == t, "r"].to_numpy(dtype=float)
        vals = vals[np.isfinite(vals)]
        if vals.size >= 2:
            data.append(vals)
            labels.append(t)
        else:
            excluded.append(t)
    if excluded:
        log.debug("%s: %d tracts excluded (too few values)", title, len(excluded))
    if not data:
        return False

    pos = np.arange(1, len(data) + 1)
    fig, ax = plt.subplots(figsize=(max(14.0, 0.42 * len(data)), 8.0))
    vp = ax.violinplot(data, positions=pos, showextrema=False, widths=0.85)
    for body in vp["bodies"]:
        body.set_facecolor("#4C72B0")
        body.set_alpha(0.35)
        body.set_edgecolor("#33528a")
    ax.boxplot(
        data, positions=pos, widths=0.28, showfliers=False, patch_artist=True,
        medianprops=dict(color="#C44E52", linewidth=1.4),
        boxprops=dict(facecolor="white", alpha=0.9, edgecolor="#333333"),
        whiskerprops=dict(color="#333333"), capprops=dict(color="#333333"),
    )
    ax.set_xticks(pos)
    ax.set_xticklabels(labels, rotation=90, fontsize=7)
    ax.set_ylabel(f"Pearson r  (profile vs prior {reference})", fontsize=11)
    ax.set_xlabel("Tract", fontsize=11)
    ax.set_title(title, fontsize=13)
    ax.axhline(1.0, color="#999999", lw=0.6, ls=":")
    ax.set_ylim(0.0, 1.0)
    ax.grid(axis="y", alpha=0.25)
    ax.margins(x=0.005)
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    fig.savefig(out_path, dpi=dpi)
    plt.close(fig)
    return True


def plot_correlations_by_metric_bin(corr_df, out_dir, reference, dpi, bins):
    """One large per-tract box+violin figure for each (metric, age-bin)."""
    metrics = ordered_metrics(corr_df["metric"].unique())
    written = 0
    for metric in metrics:
        for _, _, label in bins:
            sub = corr_df[(corr_df["metric"] == metric) & (corr_df["bin"] == label)]
            n_valid = int(sub["r"].notna().sum())
            if n_valid == 0:
                continue
            n_tracts = sub.loc[sub["r"].notna(), "tract"].nunique()
            title = (f"{metric} — {label}: per-tract profile↔prior-{reference} correlation "
                     f"({n_valid} profiles, {n_tracts} tracts)")
            out_path = os.path.join(out_dir, f"correlation_qc_{reference}_{metric}_{label}.png")
            if _corr_violin_figure(sub, title, out_path, reference, dpi):
                written += 1
    return written


def configure_parser(p):
    p.add_argument("--profiles-dir", default="Profiles",
                   help="Root with the profile tables: gathered (<tract>/<tract>_<metric>.csv) or the "
                        "EXTRACT_Profile output of a run (<metric>/<tract>_<metric>.csv)")
    p.add_argument("-o", "--out-dir", default=None,
                   help="Output folder: --plots-dir, --stats-dir, --clean-dir and --clean-plots-dir are folders in "
                        "it unless they are absolute paths (default: the working directory)")
    p.add_argument("--plots-dir", default="StatPlots", help="Output folder for the QC plots of all the data")
    p.add_argument("--stats-dir", default="Profiles_Stats",
                   help="Output folder for the tables of the QC: whole-tract summaries (summary_mean/median.csv: "
                        "cleaned data, *_all.csv: before the profile outliers are removed), profile QC, outliers, "
                        "excluded cases, QC summary (qc_summary.csv, qc_summary_tracts.csv, qc_summary_cohort.md/.html) (default: Profiles_Stats)")
    p.add_argument("--keep-outside-brain", action="store_true",
                   help="Keep the profile locations that a metric reports as 0 (fibers sampled outside the brain "
                        "mask); by default they are read as missing on every metric of that tract and case")
    p.add_argument("--min-valid-frac", type=float, default=0.75,
                   help="A profile with a smaller fraction of usable positions (missing, or sampled outside the "
                        "brain) is an outlier: too little of it is left to judge (0 disables; default: %(default)s)")
    p.add_argument("--zero-valid-metrics", default=",".join(sorted(ZERO_VALID_METRICS)),
                   help="Metrics in which 0 is a valid measurement, so it does not mark the location as outside "
                        "the brain (default: %(default)s)")
    p.add_argument("--max-diffusivity", type=float, default=MAX_DIFFUSIVITY, metavar="MM2_S",
                   help="Diffusivities (md, rd, ad, FWMD, FWRD, FWAD) above this are read as missing, that value only: "
                        "no diffusivity of white or gray matter exceeds that of free water at body temperature, "
                        "3.0e-3 at 37 C; the default is 20%% above it, so that lesions (edema, fluid) are kept "
                        "(mm^2/s; a table in 10^-3 mm^2/s is compared in those units; 0 disables; default: "
                        "%(default)g)")
    p.add_argument("--min-diffusivity", type=float, default=0.0, metavar="MM2_S",
                   help="Diffusivities below this (but above 0, which is outside the brain) are read as missing as "
                        "well (mm^2/s; default: 0, off)")
    p.add_argument("--bins", default="0-3,4-9,10-60", help="Age bins in months, inclusive; oldest is open-ended")
    p.add_argument("--age-csv", default=None,
                   help="CSV/TSV with per-subject (and optionally per-session) ages, for cohorts whose session "
                        "names don't carry the age (as 'qc-registration --age-csv'); the column names give the "
                        "subject and session of each profile")
    p.add_argument("--age-column", default=None, metavar="NAME",
                   help="Name of the --age-csv column holding the age (default: auto-detect)")
    p.add_argument("--age-subject-column", default=None, metavar="NAME",
                   help="Name of the --age-csv column holding the subject id (default: auto-detect participant_id, subject_id, subject, id, candid, ...)")
    p.add_argument("--age-session-column", default=None, metavar="NAME",
                   help="Name of the --age-csv column holding the session / visit (default: auto-detect session_id, session, visit, visit_label, ...)")
    p.add_argument("--age-units", default="months", choices=sorted(AGE_UNIT_TO_MONTHS),
                   help="Units of the --age-csv age column, and of the ages in the output tables (the age_<units> "
                        "column of the summaries, excluded_cases, outliers and profile_qc tables; default: months)")
    p.add_argument("--age-regex", default=AGE_RE.pattern,
                   help="Pattern for the age in a column name (group 1, months), used when the table has no row "
                        "for that scan (default: %(default)s)")
    p.add_argument("--age-fallback", type=float, default=None, metavar="AGE",
                   help="Age (in --age-units) of the profiles that neither --age-csv nor the column name gives one; "
                        "they are listed in the log (default: none, those profiles are in no age bin)")
    p.add_argument("--exclude-no-age", action="store_true",
                   help="Exclude the profiles without an age (no row in --age-csv and no age in the column name): "
                        "they are in no age bin, so not QC'd against the prior; they are removed from the summaries "
                        "and the cleaned profiles and listed in excluded_cases.csv (reason 'no age'). Without it "
                        "they are kept, unchecked")
    p.add_argument("--ddof", type=int, default=1, help="Delta d.o.f. for std (1=sample, 0=population; default: 1)")
    p.add_argument("--dpi", type=int, default=130, help="Plot resolution (default: 130)")
    p.add_argument("--no-plots", action="store_true", help="Only write CSVs, skip plots")
    p.add_argument("--prior-stats-dir", default=None,
                   help="Folder of prior computed stats (e.g. ProfileQCStats); enables profile-to-prior "
                        "correlation QC")
    p.add_argument("--registration-qc", default=None,
                   help="Registration-QC folder (or registration_qc.csv). Subject-sessions flagged there are "
                        "removed from ALL tracts/metrics before any stats or profile QC")
    p.add_argument("--prep-qc", default=None,
                   help="Reformatted preprocessing-QC CSV (or its folder). Scans failing motion/artifact "
                        "thresholds are removed (by full sub_ses_prefix identifier) before any computation")
    p.add_argument("--prep-excluded-frac", type=float, default=0.20,
                   help="Fail a scan if excluded gradients > this fraction of the original (default: 0.20)")
    p.add_argument("--prep-rms2-frac", type=float, default=0.20,
                   help="Fail a scan if rms_larger_than_2 > this fraction of remaining gradients (default: 0.20)")
    p.add_argument("--corr-reference", default="mean", choices=["mean", "median"],
                   help="Prior reference to correlate each profile against (default: mean)")
    # (1) value / absolute-magnitude outliers
    p.add_argument("--value-envelope", default="std", choices=["std", "percentile"],
                   help="Reference envelope for value outliers: mean+/-k*std, or a percentile band (default: std)")
    p.add_argument("--value-nsd", type=float, default=3.0,
                   help="k for the mean +/- k*std envelope (default: 3)")
    p.add_argument("--value-pct-lo", type=int, default=5,
                   help="Lower percentile for the percentile envelope (default: 5)")
    p.add_argument("--value-pct-hi", type=int, default=95,
                   help="Upper percentile for the percentile envelope (default: 95)")
    p.add_argument("--value-min-inside", type=float, default=0.9,
                   help="A profile is a value outlier if the fraction of positions inside the envelope "
                        "is below this (default: 0.9)")
    p.add_argument("--envelope-batch-correct", action="store_true",
                   help="Correct a batch shift (testing vs normative) before the value/envelope QC: a robust "
                        "median shift per (batch, metric, age-bin), additive for FA-like metrics and multiplicative "
                        "for diffusivities. The testing population is one batch unless --batch-column or "
                        "--batch-regex gives several. Does NOT affect the shape/correlation QC")
    p.add_argument("--batch-mult-metrics", default="md,rd,ad",
                   help="Metrics corrected multiplicatively (others additively) under --envelope-batch-correct "
                        "(default: md,rd,ad)")
    add_batch_arguments(p, "the profile column name (<subject>_<session>_<prefix>)")
    # (2) shape / anatomy outliers (correlation to reference profile)
    p.add_argument("--shape-outlier-method", default="threshold", choices=["threshold", "iqr"],
                   help="Flag shape outliers by a fixed correlation threshold, or a robust per-group "
                        "Q1-k*IQR fence (default: threshold)")
    p.add_argument("--corr-min", type=float, default=0.5,
                   help="Shape outlier if correlation r < this (threshold method; default: 0.5)")
    p.add_argument("--corr-iqr-k", type=float, default=1.5,
                   help="Shape outlier if r < Q1 - k*IQR within each (tract,bin) (iqr method; default: 1.5)")
    p.add_argument("--shape-metric", default="fa",
                   help="Metric whose correlation drives the shape QC (default: fa)")
    p.add_argument("--outlier-exclude-metrics", default="FWF",
                   help="Comma-separated metrics excluded from the (value) outlier computation but still "
                        "having the decision applied to them (default: FWF; '' to use all)")
    p.add_argument("--clean-dir", default=None,
                   help="If given, drop outlier (subject-session, tract) profiles from ALL of that tract's "
                        "metric tables and write cleaned profiles to this folder")
    p.add_argument("--max-missing-tracts", type=float, default=0.5,
                   help="With --clean-dir: a scan missing a larger share of the tracts after the profile QC (absent from "
                        "a tract's tables, or a profile outlier there) is removed from every table; 1: no limit "
                        "(default: 0.5)")
    p.add_argument("--clean-plots-dir", default="StatsPlots_Clean",
                   help="Folder for the plots of the cleaned data (default: StatsPlots_Clean)")
    p.add_argument("-v", "--verbose", action="store_true", help="Verbose logging")
    return p


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    configure_parser(p)
    args = p.parse_args(argv)
    return run_args(args, p)


OUTPUT_DIR_OPTIONS = ("plots_dir", "stats_dir", "clean_dir", "clean_plots_dir")


def resolve_output_dirs(args):
    """With --out-dir, the output folders that are not absolute paths are folders in it."""
    if not args.out_dir:
        return
    for name in OUTPUT_DIR_OPTIONS:
        value = getattr(args, name)
        if value and not os.path.isabs(value):
            setattr(args, name, os.path.join(args.out_dir, value))


def run_args(args, p) -> int:
    from dtiplayground.dmri.fiberprofile.analysis import setup_logging
    setup_logging(args.verbose)

    if not os.path.isdir(args.profiles_dir):
        p.error(f"profiles dir not found: {args.profiles_dir}")
    resolve_output_dirs(args)

    if not args.no_plots:
        import matplotlib
        matplotlib.use("Agg")

    bins = parse_bins(args.bins)
    log.info("Age bins (months; lo-hi holds the ages from lo up to hi+1, oldest open-ended): %s",
             [lbl for _, _, lbl in bins])

    for opt in ("age_column", "age_subject_column", "age_session_column"):
        if getattr(args, opt) and not args.age_csv:
            p.error("--{} only applies to --age-csv".format(opt.replace("_", "-")))
    age_table = None
    if args.age_csv:
        try:
            age_table = load_age_table(args.age_csv, args.age_units, args.age_column,
                                       args.age_subject_column, args.age_session_column)
        except (OSError, ValueError) as exc:
            p.error(f"--age-csv: {exc}")
    try:
        fallback = age_fallback_months(args.age_fallback, args.age_units)
    except ValueError as exc:
        p.error(f"--age-fallback: {exc}")
    set_age_source(age_table, args.age_regex, fallback)
    global _AGE_UNITS, _BATCH, _BATCH_MIN_SCANS
    _AGE_UNITS = args.age_units
    _BATCH = batch_assigner(args, p)
    _BATCH_MIN_SCANS = args.batch_min_scans
    if _BATCH.active and not args.envelope_batch_correct:
        log.warning("--batch-column/--batch-regex only matter for --envelope-batch-correct, which isn't given: the "
                    "envelope QC is not batch corrected")

    inputs = select_inputs(args.profiles_dir)
    log.info("Found %d metric tables under %s", len(inputs), args.profiles_dir)
    if inputs and all(is_run_output_table(f) for f in inputs):
        log.info("These are the per property tables of an EXTRACT_Profile run (the tract is the file name, the "
                 "folder the metric)")

    # locations where the fibers left the brain mask: 0 in a metric that cannot be 0 in tissue
    if args.keep_outside_brain:
        set_outside_brain({})
    else:
        zero_valid = {m.strip() for m in args.zero_valid_metrics.split(",") if m.strip()}
        outside = find_outside_brain(inputs, zero_valid)
        n_cells = set_outside_brain(outside)
        if n_cells:
            profiles = sum(int((m.to_numpy().sum(axis=0) > 0).sum()) for m in outside.values())
            emptied = sum(int((m.to_numpy().all(axis=0)).sum()) for m in outside.values())
            log.info("Sampled outside the brain (0 in %s): %d location(s) of %d profile(s) in %d tract(s) are read "
                     "as missing on every metric%s", "/".join(sorted({m for m in (tract_and_metric(f)[1] for f in inputs)
                                                                      if m not in zero_valid})) or "-",
                     n_cells, profiles, len(outside),
                     "; %d profile(s) keep no location at all" % emptied if emptied else "")

    # diffusivities out of the range of tissue: failed fits, read as missing (that value only)
    masks, out_of_range = find_out_of_range(inputs, args.max_diffusivity, args.min_diffusivity)
    n_values = set_out_of_range(masks)
    os.makedirs(args.stats_dir, exist_ok=True)
    oor_csv = os.path.join(args.stats_dir, "out_of_range.csv")
    if n_values:
        out_of_range.sort_values(["n_out_of_range", "case"], ascending=[False, True]).to_csv(oor_csv, index=False)
        by_metric = out_of_range.groupby("metric").agg(values=("n_out_of_range", "sum"), scans=("case", "nunique"))
        log.info("Diffusivities out of range (%s mm^2/s): %d value(s) read as missing (%s); listed in %s",
                 "{:g}-{:g}".format(args.min_diffusivity, args.max_diffusivity) if args.min_diffusivity > 0
                 else "above {:g}".format(args.max_diffusivity), n_values, ", ".join(
                     "{} {} in {} scan(s)".format(m, r.values, r.scans) for m, r in by_metric.iterrows()), oor_csv)
    elif os.path.isfile(oor_csv):
        os.remove(oor_csv)  # of an earlier run

    # Scans that failed upstream QC are removed up front.
    reg_failed = set()
    if args.registration_qc:
        reg_failed = load_registration_failures(args.registration_qc)
        log.info("Registration QC: removing %d failed case(s) before all computations: %s",
                 len(reg_failed), ", ".join(sorted(reg_failed)) if reg_failed else "(none)")
    # registration ids may be session-level (sub_ses) or per-scan (sub_ses_prefix)
    reg_ss = {i for i in reg_failed if len(i.split("_")) <= 2}       # drop all prefixes of the session
    reg_full = {i for i in reg_failed if len(i.split("_")) > 2}      # drop the specific scan
    prep_failed = set()
    if args.prep_qc:
        prep_failed = load_prep_failures(args.prep_qc, args.prep_excluded_frac, args.prep_rms2_frac)
        log.info("Preprocessing QC: removing %d failed scan(s) (excluded>%.0f%% of orig OR rms>2>%.0f%% of "
                 "remaining)", len(prep_failed), 100 * args.prep_excluded_frac, 100 * args.prep_rms2_frac)
    full_excl = prep_failed | reg_full  # exclusions matched by exact sub_ses_prefix identifier

    plots_root = args.plots_dir
    plots_sub = None if args.no_plots else os.path.join(plots_root, "Plots")
    stats_root = args.stats_dir
    n_csv, n_plots = write_agebin_stats(inputs, bins, args.ddof, plots_sub, args.dpi,
                                        exclude_ids=reg_ss, exclude_full=full_excl)
    log.info("Wrote %d age-bin stats CSVs and %d plots%s.",
             n_csv, n_plots, "" if args.no_plots else f" under {plots_sub}/")
    n_table, n_pattern, n_fallback, n_none = (len(_AGE_SOURCE[k]) for k in ("table", "pattern", "fallback", "none"))
    log.info("Ages of %d profile(s): %d from %s, %d from the column names (%s)%s%s",
             n_table + n_pattern + n_fallback + n_none, n_table, args.age_csv or "a table", n_pattern, args.age_regex,
             f", {n_fallback} with the fallback age {args.age_fallback:g} {args.age_units}" if n_fallback else "",
             f", {n_none} without an age (left out of every age bin)" if n_none else "")
    if n_fallback:
        log.warning("Fallback age %g %s for %d profile(s) without an age: %s", args.age_fallback, args.age_units,
                    n_fallback, ", ".join(sorted(_AGE_SOURCE["fallback"])))
    if age_table and not n_table:
        log.warning("No profile matched a row of %s: check that its subject and session columns hold the ids of the "
                    "profile columns (<subject>_<session>_...)", args.age_csv)
    no_age = set(_AGE_SOURCE["none"]) if args.exclude_no_age else set()
    if n_none:
        log.warning("%d profile(s) have no age: %s%s; %s", n_none, ", ".join(sorted(_AGE_SOURCE["none"])[:5]),
                    " ..." if n_none > 5 else "",
                    "they are excluded (--exclude-no-age)" if no_age else
                    "they are not QC'd and are kept in the cleaned profiles (--exclude-no-age excludes them)")
    full_excl = full_excl | no_age

    # per-(tract, dataset) whole-tract metric summaries (mean, median), before the profile outliers are removed
    n_sum = write_metric_summaries(inputs, reg_ss, stats_root, exclude_full=full_excl, suffix="_all")
    log.info("Wrote metric summaries (mean, median) of all the profiles for %d (tract,dataset) rows under %s/ "
             "(summary_*_all.csv)", n_sum, stats_root)

    # --- optional: profile QC / outlier detection vs prior reference -------
    groups = None
    most_missing = {}
    if args.prior_stats_dir:
        if not os.path.isdir(args.prior_stats_dir):
            p.error(f"prior stats dir not found: {args.prior_stats_dir}")
        for pct in (args.value_pct_lo, args.value_pct_hi):
            if args.value_envelope == "percentile" and pct not in PERCENTILES:
                p.error(f"--value-pct-* must be one of {PERCENTILES}; got {pct}")

        env_cfg = {"method": args.value_envelope, "nsd": args.value_nsd,
                   "pct_lo": args.value_pct_lo, "pct_hi": args.value_pct_hi}
        env_desc = (f"mean±{args.value_nsd:g}·std" if args.value_envelope == "std"
                    else f"p{args.value_pct_lo}..p{args.value_pct_hi}")
        log.info("Profile QC vs prior '%s': shape=corr-to-%s, value-envelope=%s",
                 args.prior_stats_dir, args.corr_reference, env_desc)

        exclude_metrics = {m.strip() for m in args.outlier_exclude_metrics.split(",") if m.strip()}
        if exclude_metrics:
            log.info("Metrics excluded from outlier computation (decision still applied): %s",
                     sorted(exclude_metrics))

        batch_shifts = None
        if args.envelope_batch_correct:
            mult_metrics = {m.strip() for m in args.batch_mult_metrics.split(",") if m.strip()}
            batch_shifts = estimate_batch_shifts(inputs, args.prior_stats_dir, bins, mult_metrics,
                                                 exclude_ids=reg_ss, exclude_full=full_excl)
            if _BATCH.active:
                columns = set()
                for f in inputs:
                    columns |= set(pd.read_csv(f, nrows=0, index_col=0).columns)
                batches = [batch_of(c) for c in sorted(columns)]
                _BATCH.report()
                log_batches(batches, "profile column")
            log.info("Envelope batch correction (testing vs normative), robust median shift per (%smetric, bin):",
                     "batch, " if _BATCH.active else "")
            os.makedirs(stats_root, exist_ok=True)
            brows = []
            for (batch, metric, label), (kind, val, n, n_scans, source) in sorted(batch_shifts.items()):
                if batch == "*":
                    continue  # the population shift: the batch '' without batches, else of the batches that use it
                desc = f"{val:+.4g}" if kind == "add" else f"×{val:.4g}"
                log.info("  %s%-4s [%s]: %s %s (n=%d profiles, %d scans%s)",
                         f"{batch or '(none)':<10} " if _BATCH.active else "", metric, label, kind, desc, n, n_scans,
                         f"; fewer than --batch-min-scans {_BATCH_MIN_SCANS}: the population shift"
                         if source == "cohort" else "")
                brows.append({"batch": batch, "metric": metric, "bin": label, "kind": kind, "shift": val,
                              "n_profiles": n, "n_scans": n_scans, "source": source})
            if not brows:
                log.warning("  no batch shift could be estimated: no profile has values where the prior has some, "
                            "the envelope QC is not corrected")
            pd.DataFrame(brows, columns=["batch", "metric", "bin", "kind", "shift", "n_profiles", "n_scans",
                                         "source"]).to_csv(
                os.path.join(stats_root, f"batch_shifts_{args.corr_reference}.csv"), index=False)

        qc = compute_profile_qc(inputs, args.prior_stats_dir, bins, args.corr_reference, env_cfg,
                                exclude_ids=reg_ss, exclude_full=full_excl, batch_shifts=batch_shifts)
        no_grid = report_prior_grid(inputs)
        compared = qc["r"].notna() | qc["frac_inside"].notna()
        if not compared.any():
            log.error("No profile could be compared with the prior %s: %s. The profile QC (r, frac_inside) would flag "
                      "nothing; check that the prior stats were computed for the same tracts, age bins and arc "
                      "lengths", args.prior_stats_dir,
                      "the tables share no arc length with it" if no_grid else
                      "no profile table has prior stats" if qc.empty else
                      "no prior stats for the age bins of the profiles, or no values where the prior has some")
            return 1
        if not compared.all():
            missed = qc[~compared]
            log.warning("%d of %d profile(s) could not be compared with the prior (no prior values at their arc "
                        "lengths or for their age bin), they are not checked: r and frac_inside are empty in %s",
                        len(missed), len(qc), f"profile_qc_{args.corr_reference}.csv")
        groups = detect_group_outliers(qc, args.value_min_inside, args.shape_outlier_method,
                                       args.corr_min, args.corr_iqr_k, args.shape_metric, exclude_metrics,
                                       args.min_valid_frac)

        os.makedirs(stats_root, exist_ok=True)
        # every profile: per-metric detail (correlation, envelope fraction) + the decision of its (tract, scan)
        qc_out = qc.merge(
            groups[["tract", "subject_session", "joint_frac_inside", "frac_valid", "shape_r",
                    "is_value_outlier", "is_shape_outlier", "is_outlier"]].rename(
                columns={"frac_valid": "joint_frac_valid"}),
            on=["tract", "subject_session"], how="left",
        )
        qc_csv = os.path.join(stats_root, f"profile_qc_{args.corr_reference}.csv")
        report_ages(qc_out).to_csv(qc_csv, index=False)
        ## the decision was a table of its own before 0.8.15: a stale one would contradict this run
        old_csv = os.path.join(stats_root, f"outliers_{args.corr_reference}.csv")
        if os.path.isfile(old_csv):
            os.remove(old_csv)
            log.info("Removed %s of an earlier run (the decision is now in %s)", old_csv, qc_csv)

        ng = len(groups)
        nv = int(groups["is_value_outlier"].sum())
        ns = int(groups["is_shape_outlier"].sum())
        na = int(groups["is_outlier"].sum())
        shape_desc = (f"{args.shape_metric} r<{args.corr_min:g}" if args.shape_outlier_method == "threshold"
                      else f"{args.shape_metric} r<Q1-{args.corr_iqr_k:g}·IQR")
        log.info("(subject-session, tract) groups: %d", ng)
        log.info("  value outliers (joint <%.0f%% inside %s): %d (%.1f%%)",
                 100 * args.value_min_inside, env_desc, nv, 100 * nv / max(ng, 1))
        log.info("  shape outliers (%s): %d (%.1f%%)", shape_desc, ns, 100 * ns / max(ng, 1))
        log.info("  any outlier: %d (%.1f%%)", na, 100 * na / max(ng, 1))
        log.info("Wrote %s", qc_csv)

        if plots_sub and int(qc["r"].notna().sum()):
            n_fig = plot_correlations_by_metric_bin(qc, plots_sub, args.corr_reference, args.dpi, bins)
            log.info("Wrote %d correlation QC plots (one per metric x age-bin) under %s/",
                     n_fig, plots_sub)

        # subject_sessions flagged as profile outliers, per tract
        outliers_by_tract = {tract: set(ss) for tract, ss in
                             groups[groups["is_outlier"]].groupby("tract")["subject_session"]}

        # --- per-tract review figures: excluded profiles vs mean+envelope --
        if plots_sub:
            excl_dir = os.path.join(plots_sub, "excluded")
            n_excl = plot_excluded_profiles(inputs, args.prior_stats_dir, bins, env_cfg,
                                            outliers_by_tract, reg_ss, full_excl, batch_shifts,
                                            excl_dir, args.dpi)
            log.info("Wrote %d excluded-profile review plots under %s/", n_excl, excl_dir)

        # --- apply outliers -> cleaned profiles + recomputed stats ---------
        if args.clean_dir:
            ## a scan with most of its tracts gone (absent or outliers) is removed altogether: what is left of it is
            ## unrepresentative, and imputing it would give little more than the norm
            most_missing = scans_missing_most_tracts(inputs, outliers_by_tract, reg_ss, full_excl,
                                                     args.max_missing_tracts) if args.max_missing_tracts < 1 else {}
            if most_missing:
                log.info("Removing %d scan(s) missing more than %g of the tracts after the profile QC: %s",
                         len(most_missing), args.max_missing_tracts, ", ".join(
                             "{} ({} of {})".format(c, m, n) for c, (m, n) in sorted(most_missing.items())))
            n_dropped_cols = 0
            n_blanked = 0
            clean_tables = []
            for f in inputs:
                tract = tract_and_metric(f)[0]
                drop = outliers_by_tract.get(tract, set()) | full_excl | set(most_missing)
                rel = os.path.relpath(f, args.profiles_dir)
                clean_path = os.path.join(args.clean_dir, rel)
                n_blanked += write_without_columns(f, clean_path, drop, drop_subject_sessions=reg_ss)
                clean_tables.append(clean_path)
                n_dropped_cols += len(drop)
            log.info("Wrote cleaned profiles to %s/ (removed profile-QC outliers + %d registration-failed "
                     "subject-sessions + %d preprocessing-failed scans%s%s across %d tables%s)",
                     args.clean_dir, len(reg_failed), len(prep_failed),
                     " + %d scan(s) without an age" % len(no_age) if no_age else "",
                     " + %d scan(s) missing most tracts" % len(most_missing) if most_missing else "", len(inputs),
                     "; %d cell(s) sampled outside the brain or out of range written empty" % n_blanked
                     if n_blanked else "")

            # recompute age-bin stats (+ plots) on the cleaned data
            clean_root = args.clean_plots_dir
            clean_sub = None if args.no_plots else os.path.join(clean_root, "Plots")
            c_csv, c_plots = write_agebin_stats(clean_tables, bins, args.ddof, clean_sub, args.dpi)
            log.info("Recomputed %d age-bin stats CSVs on cleaned data under %s/%s", c_csv, args.clean_dir,
                     "" if clean_sub is None else f"; wrote {c_plots} plots under {clean_sub}/")

            # cleaned-data metric summaries (mean, median)
            write_metric_summaries(clean_tables, None, stats_root)
            log.info("Wrote cleaned-data metric summaries (mean, median) under %s/ (summary_*.csv)", stats_root)

            # cleaned-data correlation QC: profile_qc CSV always, plots when enabled
            qc_clean = compute_profile_qc(clean_tables, args.prior_stats_dir, bins, args.corr_reference, env_cfg,
                                          batch_shifts=batch_shifts)
            clean_qc_csv = os.path.join(stats_root, f"profile_qc_{args.corr_reference}_clean.csv")
            report_ages(qc_clean).to_csv(clean_qc_csv, index=False)
            log.info("Wrote cleaned-data %s", clean_qc_csv)
            if clean_sub and int(qc_clean["r"].notna().sum()):
                n_cfig = plot_correlations_by_metric_bin(qc_clean, clean_sub, args.corr_reference, args.dpi, bins)
                log.info("Wrote %d cleaned-data correlation QC plots under %s/", n_cfig, clean_sub)

    # --- log of excluded cases (registration + preprocessing + profile + most tracts missing) ----
    n_prof_out = int(groups["is_outlier"].sum()) if groups is not None else 0
    if reg_failed or prep_failed or no_age or n_prof_out or most_missing:
        exc_path, n_exc = write_excluded_cases(reg_failed, prep_failed, groups, stats_root, no_age=no_age,
                                               most_missing=most_missing)
        log.info("Wrote %d excluded-case rows (%d registration, %d preprocessing, %d no age, %d profile, %d most "
                 "tracts missing) to %s", n_exc, len(reg_failed), len(prep_failed), len(no_age), n_prof_out,
                 len(most_missing), exc_path)

    # --- the QC in numbers: scans kept, partially and fully removed, and per tract ----
    outcomes = scan_outcomes(inputs, reg_ss, reg_full, prep_failed, no_age, groups, most_missing)
    rows, trows = qc_summary(inputs, profile_qc=groups is not None, outcomes=outcomes)
    sum_path, tsum_path = write_qc_summary(stats_root, rows, trows)
    context = [("profiles", args.profiles_dir),
               ("prior statistics", args.prior_stats_dir or "none (no profile QC)"),
               ("age bins (months)", ", ".join(lbl for _, _, lbl in bins)),
               ("batches", "--batch-column {}".format(args.batch_column) if getattr(args, "batch_column", None)
                else "--batch-regex {}".format(args.batch_regex) if getattr(args, "batch_regex", None) else "none")]
    md_path, html_path = write_qc_cohort_report(stats_root, qc_cohort_tables(outcomes, bins, _BATCH.active), context)
    log.info("Input and passing cohort by age bin and batch: %s (%s)", md_path, os.path.basename(html_path))
    log.info("QC summary (%s, per tract in %s):", sum_path, tsum_path)
    for r in rows:
        log.info("  %-34s %5d %s%s", ("  " if ": " in r["item"] else "") + r["item"], r["n_scans"],
                 "profile(s)" if r["item"].startswith("profiles") else "scan(s)",
                 "" if pd.isna(r["n_subjects"]) else ", {} subject(s)".format(int(r["n_subjects"])))

    return 0


### dmrifiberprofile command

def add_parser(subparsers):
    p = subparsers.add_parser("qc-profiles", help="Age-binned profile statistics, QC plots and profile outlier QC", description=__doc__,
                              formatter_class=argparse.RawDescriptionHelpFormatter)
    configure_parser(p)
    p.set_defaults(func=lambda args: run_args(args, p))


if __name__ == "__main__":
    sys.exit(main())
