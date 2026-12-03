# Response to the round-3 review

We thank the reviewer for the independent re-computation. The two remaining points and the preamble cleanup are done.
Figure, table and section numbers are unchanged (43 pages).

1. **Principal finding 6 vs Fig. 6b and Table A23.**
   - **Computed from our caches.** `realmask_tables.py` now computes per-scan ratios against the age-bin mean from the
     per-pass sums, and they match your values. On HBCD passes hiding less than 5% of the scan (247 of 433):

     | Setting | Ratio to the age-bin mean | Better than the norm on |
     |---|---|---|
     | PPCA + SIREN | 0.901 [0.845, 0.966] | 63% of scans |
     | Transformer | 0.748 | 90% |
     | Released default | 0.760 | 82% |

     Over all in-scope passes, PPCA + SIREN is 0.861 [0.820, 0.902], better on 76% of scans; the transformer is better
     on 98%.
   - **New wording of finding 6.** The population model:
     - gained little on HBCD's real masks: 0.975 within the tool's scope, cell-weighted; per scan 0.861, better than the
       norm in only 76% of scans against 98% for the transformer;
     - was above the norm's cell-weighted error for the smallest masks (1.081), driven by a minority of poorly imputed
       scans;
     - was clearly worse than the norm when most of a scan was hidden.

     The finding closes with "for a large multi-site cohort the transformer is the safer choice".
   - **Section 4.7** gives the per-scan numbers for the smallest masks and for all in-scope passes, and the
     single-tract-donor value (1.201).
2. **The apparent U-shape in Section 4.7.** The text now gives the number of passes behind each class (86, 64 and 16).
   It states that these cell-weighted scores rest on few passes, are dominated by the same heavy tails, and should not
   be read as a U-shaped dependence on load.
3. **`\pending`.** The unused macro definition is removed from the preamble. The PDF compiles cleanly: no errors, no
   undefined references, no overfull lines.

4. **Versions and release (author input).**
   - Processing versions: model fitting used DTIPlayground 0.5.10; registration, profile extraction and QC used 0.9.0.
     Both are now in Section 3.1 and Appendix A.1.
   - Release: the new `--validate-*` options are in DTIPlayground 0.9.9 (PyPI `dtiplayground==0.9.9`, GitHub tag v0.9.9,
     Docker image `niraluser/dtiplayground:0.9.9`).
   - The paper scripts are in the repository under `papers/ProfileImputation`.

**Data availability (author input).**
- Only aggregate data are shared, for both cohorts. Participant-level profiles and per-scan results of neither cohort
  are redistributed.
- The aggregate dataset is on Zenodo: https://doi.org/10.5281/zenodo.24110365.
- Trained models are not shared, because they are derived from participant-level data. They can be retrained with the
  released code on data obtained under the cohorts' data use agreements.

**Author placeholders still open:**
- the Zenodo DOI of the software release;
- the NDA collection ID and the HBCD DUA;
- CRediT and competing interests.

---

## Addendum: analyses added after an additional technical review

An additional technical review asked for analyses that also concern this manuscript. They were added
here with the same scripts, so that the two papers stay consistent:

- `scripts/review_m1_tables.py`, `scripts/recalibration.py`, `scripts/v17_analysis.py`;
- new GPU runs in `ImputeValidation/v17`.

| Analysis | Where |
|---|---|
| Blends vs the transformer alone, per scan. On HBCD, transferred BCP weights do not beat the transformer for regions (1.011) or real masks (1.012); refitted weights do (0.939 overall). | Sec. 4.7, Table A24 |
| Development-to-test drop. It is mostly the equal weighting of age bins with one 0–3 month scan per draw. At 4–60 months: 0.586 vs 0.575 (kernel norm: 0.620 vs 0.607). | Sec. 4.5 |
| SD recalibration per measure × band (cross-fitted). Coverage 94–96% in every band on development, test and HBCD. The convex-combination SD needs no final scaling. The SD is slightly narrow for the smallest HBCD real masks. Precision weighting with recalibrated SDs is still worse than the learned table. | Sec. 4.9, Tables A25–A27 |
| Kernel-norm ratios and absolute RMSE for development, test and HBCD | Tables A28–A29 |
| Cutoff sweep of the local step, with weights refitted per cutoff. SIREN beats PPCA alone only within 2 mm. Alone, 2 mm is best for whole profiles and regions. In the blend the cutoff hardly matters, and the weights cross at 2–3 mm for every cutoff. | Sec. 4.1, Table A30, recommendation 3 |
| Training-seed variance (3 × 3 runs, nested bootstrap). The spread is ≤0.6%. Transformer/U-Net: 0.942 overall, 1.028 for whole profiles. On the untouched test, 0.951 and 1.041. | Sec. 4.11, Table A31 |

The bibliography entry of Dean et al. was also corrected (author suffix).
