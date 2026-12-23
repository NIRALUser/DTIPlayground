QC outputs and quality metrics of dmriprep
==========================================

This page describes the quality control outputs of ``dmriprep``. It covers why diffusion MRI needs quality metrics
and which dimensions of quality they measure, the report of a single scan, the metric tables that the modules write,
what each metric measures and how to read it, and the cohort table of a batch. It ends with how to use the metrics in a
group study, and how dmriprep compares with QSIPrep. For the options of each module, see :doc:`modules/index`.

.. contents::
   :local:
   :depth: 2

Overview
--------

Quality control in ``dmriprep`` has two parts:

- **Exclusion.** SLICE_Check and INTERLACE_Check find corrupted volumes and remove them from the image. SUSCEPTIBILITY_Correct
  and EDDYMOTION_Correct correct the image. The report lists the volumes that were excluded.
- **Measurement.** DWI_Denoise, GIBBS_Correct, EDDYMOTION_Correct, DTI_Estimate and QC_Report measure the image and write
  their numbers to tables. These modules never exclude a volume. They only report.

All the measurements end up in three places:

=====================================  =========================================================================
Where                                  What
=====================================  =========================================================================
``<base>_<NAME>.tsv`` (output folder)  One table per module: a one-row summary and, for some, a per volume table
``<base>_QC_report.csv`` / ``.pdf``    QC_Report: one row with all the summaries of the run, and the PDF report
``batch/qc_table.tsv`` / ``.html``     Cohort: one row per dataset, with values far from the cohort median marked
=====================================  =========================================================================

``<base>`` is the file name base of the output (for example ``sub-01_ses-1_dwi``, next to ``<base>_QCed.nii.gz``). Each
table is also kept in the folder of its module (``<base>/NN_<MODULE>/``) under a lowercase name, such as
``eddy_qc.tsv`` or ``fit.tsv``.

Why diffusion MRI needs quality metrics
---------------------------------------

Diffusion MRI is fragile for three reasons:

- **The contrast is a loss of signal.** Diffusion weighting lowers the signal, and at high b-values the signal comes
  close to the noise floor.
- **The sequence is sensitive to motion by design.** It encodes the microscopic displacement of water, so macroscopic
  head motion during the diffusion encoding is very damaging.
- **The scans are long and EPI based.** They have many volumes, and each one has EPI distortion and eddy currents. For
  example, the ABCD protocol has 96 directions on 4 shells (b = 500 to 3000) with 1.7 mm isotropic voxels.

Motion is the main problem, and it has two forms:

- **Motion within a volume.** It causes venetian blind (interleave) artifacts and signal loss in one or more slices.
  Depending on how strong it is, the damage can be corrected (eddy replaces outlier slices from a prediction), or the
  volume has to be rejected. This is the job of SLICE_Check and INTERLACE_Check. It is particularly serious when the
  reference volume is affected (for example the single-band reference, SBRef, of a multiband run), because the error
  then spreads to every volume aligned to it.
- **Motion between volumes.** It can be corrected by registration, and the quality of the result depends on how
  accurate the motion correction is.

Motion correction is often accurate (Cieslak et al. 2021), but large movements can still leave bias behind. What
matters is the quality of the data *after* processing, as shown by all the metrics and by the remaining artifacts,
not only the motion parameters. For the same reason, dmriprep measures the image QC on both the raw input and the
preprocessed image.

Other sources of artifacts leave their own signatures:

=====================================  ===================================================================
Source                                 Effect
=====================================  ===================================================================
Thermal noise                          random fluctuations hide the signal, worst at high b-values
Gibbs ringing                          oscillations near sharp tissue boundaries
B0/B1 inhomogeneity                    the intensity changes with the position relative to the head coil
Eddy currents                          distortion that changes with the gradient direction
Susceptibility / co-registration       distortion or alignment errors move the anatomy
Gradient nonlinearity                  the diffusion weighting and the geometry change across space
Vibration / resonance                  signal loss from table vibration (cannot be corrected)
Reconstruction errors                  errors in the image reconstruction
=====================================  ===================================================================

An artifact corrupts the signal, the model fit absorbs it, and the fitted measures (FA, MD, tract profiles,
connectomes) carry the bias into the statistics. For example, in 949 PNC participants motion still affected about 12%
of the connectome edges after QA and correction (Baum et al. 2018).

The five dimensions of quality
------------------------------

Image quality metrics (IQMs) measure different aspects of the data, and no single metric catches every failure.
Meisler et al. (2026) group the IQMs of QSIPrep into five dimensions. The table below shows where each dimension
appears in dmriprep:

.. list-table::
   :header-rows: 1
   :widths: 18 30 52

   * - Dimension
     - What it measures
     - dmriprep columns
   * - 1. Motion & registration
     - framewise displacement, rigid body motion
     - ``mean_fd``, ``max_fd``, ``max_translation``, ``max_rotation``, ``max_rel_translation``,
       ``max_rel_rotation`` (`Motion and eddy currents`_). These columns have the same names and definitions as in
       QSIPrep.
   * - 2. CNR & tSNR
     - CNR of each diffusion shell; temporal SNR of the b=0 volumes
     - ``cnr_b<shell>`` and ``snr_b0`` from the eddy CNR maps (`Motion and eddy currents`_). dmriprep reports the
       mean in the mask. QSIPrep also reports the median and the standard deviation. With MP-PCA denoising,
       ``snr_b0_mppca`` is a second SNR estimate based on the noise level.
   * - 3. Slice outliers
     - signal dropout and intensity differences between slices
     - ``outlier_slices_percent`` (eddy), ``raw_``/``qced_bad_slices`` (`Image QC`_), ``poor_fit_slices``
       (`Tensor fit`_), and the volumes removed by SLICE_Check and INTERLACE_Check
   * - 4. Fiber coherence
     - local continuity of the white matter orientations
     - ``raw_``/``qced_coherence`` and ``coherence_best_flip`` (`Image QC`_)
   * - 5. NDC & dMRI contrast
     - similarity of neighboring diffusion directions
     - ``raw_``/``qced_ndc`` and ``ndc_b<shell>`` (`Image QC`_). dmriprep does not compute the dMRI contrast (see
       below).

dmriprep also has a measure that QSIPrep does not have: the tensor fit residual (``fit_r2_*``, ``poor_fit_slices``).
It shows how well each volume agrees with the others.

Volume indexes
~~~~~~~~~~~~~~

The per volume tables have two indexes:

- ``volume``: the position of the volume in the image that the module worked on.
- ``original_index``: the index of the volume in the input of the pipeline.

The two indexes differ once a volume has been excluded. Use ``original_index`` to compare tables or to go back to the raw
scan. The plots of the report also place the volumes at their original index, so an excluded volume leaves a gap.

The per scan report (QC_Report)
-------------------------------

QC_Report is the last module of the default pipeline. With ``generatePDF`` (default on), it writes
``QC_report.pdf`` (and ``report.html`` / ``report.md`` in its folder). The report contains:

1. **The report of each module, in pipeline order.** Each module writes its own section: its settings, the volumes it
   excluded and its summary numbers. For example, EDDYMOTION_Correct writes the framewise displacement, the outlier
   slices, the SNR/CNR and the number of volumes whose RMS movement relative to the previous volume is above 1, 2 and
   3 mm.
2. **Total.** The number of volumes excluded or corrected out of the number of input volumes, and the percentage that
   was kept. The volumes of a baseline-only topup scan that are removed after eddy are not counted as excluded.
3. **Image QC (raw input / preprocessed).** The neighboring DWI correlation, the bad slices and the b-table fiber
   coherence index of the raw input and of the preprocessed image, side by side, with the plot
   ``IMAGE_QC_plot.png`` (see `Image QC`_). If a flipped b-vector axis would give a more coherent tensor field, this
   section shows a warning in bold.
4. **Excluded DWIs.** Three orthogonal middle slices of each excluded volume, from the image it was excluded from.
5. **QCed volume DWIs.** The same views of every volume of the preprocessed image, labelled with the original index.

The tensor fit carpet plot (``DTI_fit_carpet.png``) and the before/after images of denoising and Gibbs removal are
part of the reports of their modules, so they also appear in the PDF.

With ``generateCSV`` (default on), QC_Report writes ``QC_report.csv``. It has one row with these columns:

- ``image_name`` (or ``image_name_1`` and ``image_name_2`` for a pair)
- ``original_number_of_gradients``, ``remaining_number_of_gradients``, ``number_of_excluded_gradients`` and
  ``number_of_stripped_gradients``
- ``rms_larger_than_1``, ``rms_larger_than_2`` and ``rms_larger_than_3``, when EDDYMOTION_Correct ran: the number of
  volumes whose RMS movement relative to the previous volume is above 1, 2 or 3 mm
- the columns of every module summary described below (`Denoising and Gibbs removal`_, `Motion and eddy currents`_ and
  `Tensor fit`_)
- the ``raw_*`` and ``qced_*`` columns of `Image QC`_

Metrics by module
-----------------

Denoising and Gibbs removal
~~~~~~~~~~~~~~~~~~~~~~~~~~~

These modules are not in the default pipeline. They are measured in a rough brain mask (``median_otsu`` of the mean b=0
image).

``<base>_DENOISE_QC.tsv`` (DWI_Denoise)

=======================  ====================================================================================
Column                   Meaning
=======================  ====================================================================================
``denoise_method``       ``mppca`` or ``patch2self``
``removed_std_b0``       standard deviation of the removed signal (input - output) in the b=0 volumes
``removed_std_dwi``      the same in the diffusion weighted volumes
``noise_sigma``          MP-PCA: median noise level in the brain (same units as the image)
``snr_b0_mppca``         MP-PCA: median of mean b=0 / sigma in the brain
``noise_residual_rms``   Patch2Self: median RMS over the volumes of the removed signal
=======================  ====================================================================================

MP-PCA also writes the noise map ``<base>_DWI_noise_sigma.nii.gz``. Patch2Self writes the residual map
``<base>_DWI_noise_residual.nii.gz``.

*Reading it:* look at the noise maps as well as at the numbers. Ideally the removed signal is noise with no structure.
If anatomy is visible in the difference image of the report, the denoising removed signal. The SNR depends on the
scanner, the coil, the voxel size and the age of the subject, so compare it within one acquisition, not between
acquisitions.

``<base>_GIBBS_QC.tsv`` (GIBBS_Correct)

=================================  ==========================================================================
``gibbs_mean_abs_change_percent``  mean absolute change in the brain, in % of the mean intensity
=================================  ==========================================================================

*Reading it:* the change is usually small. A large change suggests that the data was interpolated or partial Fourier
was used before the correction. The method assumes raw, uninterpolated, full Fourier data. In that case, check the
before/after image.

Motion and eddy currents
~~~~~~~~~~~~~~~~~~~~~~~~

EDDYMOTION_Correct reads these values from the eddy outputs (``.eddy_parameters``, ``.eddy_movement_rms``,
``.eddy_outlier_map`` and ``.eddy_cnr_maps``).

``<base>_EDDY_motion.tsv``: one row per volume.

===========================================================  =====================================================
Column                                                       Meaning
===========================================================  =====================================================
``volume``, ``original_index``, ``bval``                     see `Volume indexes`_
``trans_x``, ``trans_y``, ``trans_z``                        translation relative to the first volume (mm)
``rot_x``, ``rot_y``, ``rot_z``                              rotation relative to the first volume (degrees)
``framewise_displacement``                                   FD (Power et al. 2012): sum of the absolute changes of
                                                             the 3 translations and of the 3 rotations (as arc
                                                             length on a 50 mm sphere) from the previous volume (mm)
``rms_relative_to_first``, ``rms_relative_to_previous``      eddy RMS voxel displacement (mm)
``outlier_slices``                                           slices of the volume that eddy replaced
                                                             (only with ``interpolateBadData`` / ``--repol``)
===========================================================  =====================================================

``<base>_EDDY_QC.tsv``: one-row summary.

==============================================  ===========================================================================
Column                                          Meaning
==============================================  ===========================================================================
``mean_fd``, ``max_fd``                         mean (from the second volume) and maximum framewise displacement (mm)
``max_translation``, ``max_rotation``           largest displacement from the first volume (mm, degrees)
``max_rel_translation``, ``max_rel_rotation``   largest change between consecutive volumes (mm, degrees)
``outlier_slices``, ``outlier_slices_percent``  slices that eddy replaced, in total and in % of all slices (with ``--repol``)
``snr_b0``                                      mean b=0 SNR inside the eddy mask
``cnr_b<shell>``                                mean CNR of each shell inside the eddy mask
==============================================  ===========================================================================

The SNR/CNR columns come from eddy ``--cnr_maps``, with one column per shell named by its mean b-value. If eddy grouped
the shells differently from dmriprep, the columns are named ``cnr_map0``, ``cnr_map1``, and so on.

*Reading it:*

- ``mean_fd`` is the best single number for overall motion. ``max_fd`` and ``max_rel_*`` point to sudden
  movements. A sudden movement during the acquisition of a volume often damages slices of that volume as well.
- ``max_translation`` and ``max_rotation`` measure the drift over the scan. Large drift with a low FD means slow
  movement, which eddy usually corrects well.
- ``outlier_slices_percent`` counts signal dropout from motion during the diffusion encoding. Some are common in
  children and infants. If the outliers are concentrated in a few volumes, those volumes are suspect (see the
  per volume table).
- **SNR and CNR** depend on the acquisition, the head size and the age, so compare them within one acquisition and age
  range. CNR is estimated separately for each shell. Higher b-values lower the diffusion signal, so the noise is
  relatively larger and a low CNR in the highest shell is expected. ``snr_b0`` is a temporal SNR: the mean over the
  b=0 volumes divided by their standard deviation in each voxel. It shows whether the reference volumes stay stable
  during the scan, so it is sensitive to motion and drift as well as to noise. Both depend strongly on the scanner: in
  ABCD the vendor explained 50% of the variance of the b=0 tSNR and 59 to 67% of the variance of the shell CNR
  (Meisler et al. 2026).
- The per volume table and the eddy outputs in ``NN_EDDYMOTION_Correct/`` can also be passed to FSL ``eddy_quad``.

Tensor fit
~~~~~~~~~~

DTI_Estimate measures how well a weighted least squares (WLS) tensor fit predicts each volume and each slice. The fit
uses only the baselines and the shells up to ``maxBValue`` (1600 by default). The signal of higher shells is not
mono-exponential and would look poorly fitted. The fit is computed in the brain mask of the pipeline. Voxels that have a
non-positive value in some volume, for example voxels set to 0 after eddy, are left out.

``<base>_DTI_fit.tsv``: one row per volume of the fit. It has ``volume``, ``original_index`` and ``bval``, plus:

======================  ==================================================================================
``fit_r2``              R² of the predicted signal: 1 - residual sum of squares / total sum of squares
``fit_corr``            Pearson correlation of the measured and the predicted signal
``poor_fit_slices``     slices whose R² is more than 4 scaled MADs below the median of the same slice
                        position over the volumes of the same shell
======================  ==================================================================================

``<base>_DTI_fit_QC.tsv``: ``fit_r2_mean``, ``fit_r2_min``, ``fit_corr_mean``, ``fit_corr_min``, ``poor_fit_slices``
(total) and ``fit_excluded_voxels_percent`` (the mask voxels left out of the fit).

``<base>_DTI_fit_carpet.png``: the R² of each slice (rows) in each volume (columns), with the poorly fitted slices
circled. A plot of ``fit_r2`` per volume, colored by shell, is shown above it.

*Reading it:* a volume that is damaged or misregistered is predicted badly from the other volumes. It appears as a dark
column in the carpet plot and a low ``fit_r2``. A slice dropout appears as an isolated circled cell. Interleaved
artifacts appear as a regular pattern of circled cells along a column. Unlike the correlation, R² also drops when a slice
loses intensity, so it detects dropouts. The b=0 volumes are fitted almost perfectly, so compare the volumes within a
shell. A high ``fit_excluded_voxels_percent`` means many mask voxels hold zeros or negative values: check the mask and
the eddy output.

Image QC
~~~~~~~~

QC_Report (option ``imageQC``, on by default) computes the same metrics on the **raw input** of the pipeline (prefix
``raw_``) and on the **preprocessed image** (prefix ``qced_``). This lets you check the effect of the preprocessing
directly. If a pipeline has two inputs, the raw stage uses the one with more volumes. The metrics are computed in the
brain mask of the pipeline when it fits the image, and otherwise in a ``median_otsu`` mask.

``<base>_IMAGE_QC.tsv``: one row. Each name below has a ``raw_`` and a ``qced_`` column.

=========================================  ==========================================================================
Column                                     Meaning
=========================================  ==========================================================================
``volumes``                                number of volumes
``ndc``                                    neighboring DWI correlation (as in DSI Studio): mean over the volumes of the
                                           correlation in the mask between a volume and the volume of the same shell
                                           with the closest gradient direction. b=0 volumes are compared with the
                                           closest b=0 volume in acquisition order.
``ndc_b0``, ``ndc_b<shell>``               the same, per shell
``bad_slices``, ``bad_slices_percent``     slices that look corrupted or show a signal dropout (see below), as a count
                                           and as % of the slices checked
``bad_slice_volumes``                      volumes with at least one bad slice
``coherence``                              fiber coherence index of the b-table as given (``bTableCheck``)
``coherence_best``                         the highest index over the b-table as given and with one axis flipped
``coherence_best_flip``                    the flip that gives it: ``none``, ``x``, ``y`` or ``z``
=========================================  ==========================================================================

``<base>_IMAGE_ndc.tsv`` has one row per volume and stage: ``stage``, ``volume``, ``original_index``, ``bval``,
``neighbor``, ``ndc`` and ``bad_slices``. ``<base>_IMAGE_QC_plot.png`` shows the NDC and the bad slice count of both
stages at the original volume index.

**Bad slices.** A slice is bad when one of the following is more than 3.5 scaled MADs below the same slice position in
the other volumes of the shell:

- its normalized correlation with the slice below it, which detects a corrupted slice, or
- its mean intensity relative to the median slice of the volume, which detects a signal dropout. The correlation does
  not change when a slice is only scaled down, so it cannot detect a dropout.

The first and last 10% of the slices are not checked. Bad slices are only counted here. Excluding volumes is the job of
SLICE_Check.

QSIPrep uses a different rule: a slice is poor when its difference from both adjacent slices is more than 2 times the
difference between those two neighbors (Meisler et al. 2026; the current QSIPrep documentation gives 2.5 times). The
dmriprep rule compares each slice with the same slice in the other volumes of the shell. As a result, it does not
depend on how much the anatomy changes from one slice to the next. The counts of the two tools are therefore not
interchangeable.

**Fiber coherence index** (Schilling et al. 2019). A tensor is fitted to the image. From each white matter voxel
(FA > 0.3), the index steps along the principal direction and measures how well the direction of the voxel it reaches
agrees with its own. A wrong sign in one axis of the b-vectors turns the directions across the curved tracts and lowers
the index. The index is also computed with each axis flipped. Flipping two axes gives the same tensors as flipping the
third, so these four cases cover all possible flips. Image artifacts and a poor tensor fit also break the local
continuity, so a low index for a b-table that is correct is also a sign of low quality. QSIPrep reports the coherence
index together with an *incoherence* index (the disagreement between neighboring directions). dmriprep reports only
the coherence index.

**dMRI contrast** (not computed by dmriprep). QSIPrep and DSI Studio also report a contrast: the NDC normalized by the
correlation with the most perpendicular volume of the shell. Neighboring directions should be alike and
perpendicular directions should differ. A good scan has a high NDC and a clear difference between the two, while
smoothing or heavy denoising raises both. In ABCD, the contrast depended much less on the scanner vendor than NDC. As a
quality covariate it captured the quality without removing the true age effects (Meisler et al. 2026).

*Reading it:*

- ``qced_ndc`` is a general quality number. It drops with motion, artifacts and noise, and it is higher for lower
  b-values and larger voxels. Compare it within an acquisition. It is usually higher than ``raw_ndc`` because
  preprocessing corrects motion and eddy currents (and denoising also smooths). If ``qced_ndc`` is lower than
  ``raw_ndc``, check the processing. NDC is closer to 1 for better data, but smoothing raises it, so a high NDC alone
  does not prove good data. It is also largely a scanner fingerprint: in ABCD the vendor explained 68% of the
  variance of the preprocessed NDC and 39% of the raw NDC, and within GE scanners the software version explained 50%
  (Meisler et al. 2026). Compare NDC between scans of the same scanner and protocol only.
- In the per volume plot, single volumes with a low NDC are suspect volumes. Look at them in the "QCed volume DWIs"
  section.
- ``qced_bad_slices`` should be at or near 0 after SLICE_Check and INTERLACE_Check. If some remain, damaged slices
  passed the exclusion step. Find them by ``original_index`` in ``IMAGE_ndc.tsv``.
- ``qced_coherence_best_flip`` other than ``none`` is a warning: the gradient directions probably have a wrong
  sign on that axis, often because of a conversion problem. Check the b-table before you use the tensors or run
  tractography. Compare ``coherence`` and ``coherence_best``. A clear difference is a strong sign of a wrong b-table. A
  small difference in a low quality or very young brain (low FA) is weaker evidence.

Other outputs
~~~~~~~~~~~~~

``stripped_volumes.txt`` (in ``NN_EDDYMOTION_Correct/``) holds the number of volumes of a baseline-only topup scan that
were removed after eddy (see the ``stripBaselineOnlyImage`` option of SUSCEPTIBILITY_Correct). These volumes are
not excluded volumes.

Comparing raw scans of a session
--------------------------------

When a DWI was acquired two to four times in a session (for example repeated because of motion), ``dmriprep compare-dwi``
tells which of the raw files has the higher image quality:

.. code-block:: bash

    $ dmriprep compare-dwi run-1_dwi.nii.gz run-2_dwi.nii.gz [run-3_dwi.nii.gz] [run-4_dwi.nii.gz] -o comparison

The inputs are NRRD files, or NIfTI files with their ``.bval`` and ``.bvec``. The scans must have the same subject,
session, scanner and sequence, and none may be preprocessed: denoising or interpolation lowers the noise of a scan
without making it the better acquisition. The volumes are matched by b-value and gradient direction. The command stops
when the voxel sizes or the gradients don't fit, and warns when the image sizes, the number of volumes, the brain mask
volumes or the acquisition parameters in the JSON sidecars differ.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Metric
     - Meaning
   * - neighboring DWI correlation
     - as in QC_Report, all shells; higher is better
   * - tensor fit residual
     - misfit of a robust tensor fit on the shells up to b = 1600, in % of the b=0 signal; lower is better
   * - SNR (b=0)
     - mean b=0 signal over the high frequency noise of the volumes; fine anatomy counts as noise, so it is lower than
       a real SNR and only meant for comparing the scans
   * - motion
     - mean displacement (mm) of the volumes from their tensor prediction; it includes the eddy current shifts, which are
       about the same in all the scans
   * - volumes without bad slice
     - bad slices as in QC_Report, over all the volumes of the scan, so that an incomplete scan counts too

The scans are called A, B, C and D in the order given, and the metrics are computed on the volumes that all of them have.
Every pair of scans gets a **quality score**: each metric becomes 100 x the log ratio of the errors of the two scans, and
the score is the mean of the first four (the error per volume) plus the last one (an estimate improves with the square
root of the number of volumes). The score of A and B reads as the approximate percentage by which the errors of A are
lower than those of B: positive when A is better, negative when B is better. Its 95% interval comes from resampling the
volumes, and a score below 5 in size, or an interval that includes 0, is reported as similar quality. The scores of the
pairs add up (A - C is A - B plus B - C), so they give one ranking of the scans. A scan is reported as the best one only
when it is better than each of the others; otherwise the scans of similar quality are reported.

The score ranks the scans of one session; it is not a pass/fail criterion and can't be compared across subjects or
sequences. The weights are a convention, so read the metrics along with the score. An incomplete scan reduces the volumes
used for all the scans, with a warning: when one of three or four scans has less than half of the volumes, it is better
to compare the others without it.

With ``-o``, the folder gets ``dwi_comparison.json`` (all the numbers and warnings) and ``dwi_comparison_volumes.tsv``
(the metrics of each matched volume). In the JSON file, ``ranking`` has the scans from the best to the worst as letters
and ``image_ranking`` as file names (paths, if two files have the same name). A new comparison in the same folder overwrites these files, unless
``--no-overwrite`` is given: its files then get the next number (``dwi_comparison_2.json`` and
``dwi_comparison_volumes_2.tsv``, and so on). ``--masks MASK_A MASK_B ...`` (one per scan, after the scans) replaces the automatic
brain masks (median Otsu), which is advisable for infants when the command warns about the masks.

The cohort QC table
-------------------

For a batch (``dmriprep bids ... group``, or ``dmriprep batch-report <output_dir>`` for any batch), dmriprep writes
``<output_dir>/batch/qc_table.tsv`` and ``qc_report.html``, with one row per dataset:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Column
     - Meaning
   * - ``id``, ``subject``, ``session``
     - the dataset
   * - ``state``, ``minutes``
     - processing state (done, failed, interrupted, pending or outdated) and run time
   * - ``input_volumes``, ``output_volumes``
     - volumes of the input image(s) and of ``<base>_QCed``
   * - ``stripped_volumes``
     - volumes of a baseline-only topup scan removed after eddy
   * - ``excluded_volumes``
     - input - stripped - output: the volumes removed by the QC
   * - ``mask_ml``
     - volume of the brain mask (BRAIN_Mask, otherwise the topup mask), in ml
   * - ``mean_fa``
     - mean FA in the mask (from ``<base>_DTI_FA``, otherwise from ``<base>_DTI``)
   * - ``noise_sigma``, ``snr_b0_mppca``, ``noise_residual_rms``
     - DWI_Denoise summary
   * - ``mean_fd``, ``max_fd``, ``max_translation``, ``max_rotation``, ``outlier_slices_percent``
     - EDDYMOTION_Correct summary
   * - ``snr_b0``, ``cnr_b<shell>``
     - eddy SNR/CNR; the shell is rounded to the nearest 10 so that the columns line up across datasets
   * - ``fit_r2_mean``, ``fit_r2_min``, ``poor_fit_slices``
     - DTI_Estimate summary
   * - ``raw_ndc``, ``qced_ndc``, ``raw_bad_slices``, ``qced_bad_slices``, ``qced_bad_slices_percent``, ``raw_coherence``, ``qced_coherence``, ``qced_coherence_best_flip``
     - image QC

A column is empty when the module did not run.

**Marked values.** In ``qc_report.html``, a value is shown in orange when it is more than 3 scaled MADs from the cohort
median on the bad side. At least 5 datasets with a value are needed.

=================================  =====================
Column                             Marked when
=================================  =====================
``excluded_volumes``               high or low
``mean_fd``                        high
``outlier_slices_percent``         high
``poor_fit_slices``                high
``qced_bad_slices``                high
``fit_r2_mean``                    low
``qced_ndc``                       low
=================================  =====================

The mask volume, FA, SNR and CNR are not marked, because they change with age and acquisition. Check them in a plot
against age, by acquisition. Failed or interrupted datasets are shown in red. Pending or outdated datasets are shown in
yellow. Each ``id`` links to the output folder of its dataset.

*A suggested review order for a cohort:*

1. Check ``state``, and the logs of failed datasets (``batch_log.txt`` and ``log.txt`` in their folders).
2. Check ``qced_coherence_best_flip``. A flip that appears in all datasets of one acquisition points to a
   systematic b-table problem. Fix it before you continue.
3. Look at the marked values. For each marked dataset, open its ``QC_report.pdf`` and the per volume tables
   (``EDDY_motion.tsv``, ``DTI_fit.tsv``, ``IMAGE_ndc.tsv``) to find the volumes or slices responsible.
4. Look at ``excluded_volumes`` against ``input_volumes``. A dataset that lost many volumes, or all the volumes of a
   shell or direction range, may no longer be usable for the planned analysis even if its other numbers look fine.
5. Check that the pipeline behaved as it should in a few reports: the susceptibility correction goes in the right
   direction, the denoising and Gibbs before/after images look right, and the brain mask covers the brain.
6. Plot ``mask_ml``, ``mean_fa``, ``snr_b0`` and ``qced_ndc`` against age for each acquisition, to find values that
   do not fit the trend.
7. Plot the metrics against the demographics and groups of the study, and test them for group differences (see
   `Quality in group studies`_).

Batch outputs are described in :doc:`DMRIPrep` (``bids`` / ``run-batch``). The quality control of the fiber profiles
and of the registration, which comes after dmriprep, is described in :doc:`DMRIFiberProfile`.

Quality in group studies
------------------------

Quality is a confounder. A condition can change the measured diffusion metric in two ways: through real white matter
differences, and through in-scanner behaviour. Hyperactivity, motor symptoms or anxiety increase motion and artifacts,
and these change the metric. Age, scanner and site also affect quality. If quality is not measured and modelled, this
non-biological path can create, inflate or mask a group effect.

**Who is at risk.** Quality often differs between the groups being compared:

- *Behavioural conditions* (ASD, ADHD): restlessness, anxiety and impulsivity predict motion. In ASD, group
  differences in motion caused group differences in anisotropy and diffusivity. The same happened between control
  groups that differed only in motion. Registration-based correction did not remove the effect (Yendiki et al. 2014).
  In 739 medication-naive youths of the HBN, motion fully mediated the association of hyperactivity with FA
  (Dziemian et al. 2022). Children with ADHD also moved more during dMRI, even after their ADHD had remitted, which
  makes motion more of a trait than a state.
- *Motor conditions* (cerebral palsy): involuntary movement and spasticity cause motion, and lesions disturb masking,
  registration and tractography.
- *Development*: younger children move more, so motion related to age can inflate or hide developmental effects.
- *Lesions* (TBI, stroke): the anatomy is atypical and motion is added on top, so default settings may fail.
- *Hardware × participant*: table vibration artifacts depend on the weight of the subject (Berl et al. 2015). This is
  a scanner artifact that can follow age in paediatric samples.

**Excluding scans is not neutral.** In autistic children, strict motion exclusion left a sample that was older and had
milder traits, so it described only part of the spectrum (Nebel et al. 2022, resting-state fMRI; the mechanism is the
same for dMRI). Exclude only the gross failures, keep the participants who moved and model their quality, treat the
excluded scans as missing data (reweighting or imputation), and report the exclusions by group. In dmriprep,
``excluded_volumes`` and ``state`` of the cohort table are the numbers to report.

**Strategies for bringing IQMs into the statistical model:**

=================================  ======================================  ===================================
Strategy                           What it does                            Watch out for
=================================  ======================================  ===================================
Report and test IQMs by group      shows whether quality differs with      always do this first
                                   the condition
Exclude gross failures             removes unusable data                   selection bias
Match groups on IQMs               balances quality                        lower N, generalisability
IQM as covariate (GLM / GAM)       adjusts for quality variance            over-adjustment; choice of IQM
Harmonise batch, then model        separates scanner from subject quality  IQMs differ by scanner
Missing data methods               reweights or imputes the exclusions     imputation / exclusion bias
Sensitivity analyses               alternative IQMs and thresholds         report all versions
=================================  ======================================  ===================================

**Choose quality covariates carefully.** If the condition, or age, causes the motion, adjusting for motion can
remove part of a real effect. In 24,000 ABCD scans, motion covariates absorbed part of the age effect on FA, and the
effect shrank by different amounts in different bundles, which also changed the order of the age effects between
bundles. The dMRI contrast captured quality without removing the age effects. Advanced microstructure measures were
more robust to quality than FA (Meisler et al. 2026). Because many IQMs mostly reflect the scanner (see `Image QC`_),
harmonise across scanners before you use them as covariates.

dmriprep and QSIPrep
--------------------

dmriprep and QSIPrep share much of their preprocessing and several of their metrics (motion, CNR, NDC, fiber
coherence). They differ in how they handle bad data:

.. list-table::
   :header-rows: 1
   :widths: 16 42 42

   * -
     - QSIPrep / QSIRecon
     - DTIPlayground (dmriprep)
   * - Bad DWIs
     - correct them: eddy replaces outlier slices, all volumes are kept and their quality is quantified
     - remove them: volumes with bad slices or strong motion within the volume are rejected by protocol (SLICE_Check,
       INTERLACE_Check), and the rejected volumes are listed in the report
   * - QC outputs
     - ``image_qc.tsv``: IQMs
     - ``QC_report.csv`` and the module tables: IQMs and rejected DWIs; cohort ``qc_table.tsv``
   * - Downstream
     - DTI, DKI, GQI, MAP-MRI, NODDI, tracts, connectome
     - DTI, DKI, NODDI, FW-DTI, atlas building, fiber tract profiles
   * - Best suited for
     - large multisite, multi-shell cohorts
     - interactive QC; data where large motion is expected

Take-home
---------

1. **Quality has many dimensions.** Motion, CNR/tSNR, slice outliers, fiber coherence and NDC/contrast each catch
   different failures. Look at all of them.
2. **Quality often differs between the groups you compare.** Test the IQMs by group before you interpret group
   effects.
3. **Choose quality covariates carefully.** Harmonise across scanners, model quality, and report sensitivity analyses.

Much of the material of this page comes from the talk *Quality Metrics in Diffusion MRI: Measuring and Modelling Data
Quality* (M. Styner, MRI Together), which uses many slides from S. Meisler.

References
----------

- Meisler SL, et al. *Neuron*, 2026. https://doi.org/10.1016/j.neuron.2026.09.021 (QSIPrep quality metrics in 24,000
  ABCD scans)
- Cieslak M, Cook PA, He X, et al. QSIPrep: an integrative platform for preprocessing and reconstructing diffusion MRI
  data. *Nature Methods* 18, 2021. Outputs: https://qsiprep.readthedocs.io/en/stable/outputs.html
- Bastiani M, Cottaar M, Fitzgibbon SP, et al. Automated quality control for within and between studies diffusion MRI
  data using a non-parametric framework for movement and distortion correction. *NeuroImage* 184, 2019 (eddy QC).
- Baum GL, Roalf DR, Cook PA, et al. The impact of in-scanner head motion on structural connectivity derived from
  diffusion MRI. *NeuroImage* 173, 2018.
- Yendiki A, Koldewyn K, Kakunoori S, Kanwisher N, Fischl B. Spurious group differences due to head motion in a
  diffusion MRI study. *NeuroImage* 88, 2014.
- Nebel MB, et al. Accounting for motion in resting-state fMRI: what part of the spectrum are we characterizing in
  autism spectrum disorder? *NeuroImage* 257, 2022.
- Dziemian S, et al. *Translational Psychiatry*, 2022 (motion mediates the association of hyperactivity with FA, HBN).
- Berl MM, et al. *Human Brain Mapping*, 2015 (table vibration artifacts in paediatric DWI).
- Dubos et al. *Proc. SPIE*, 2023 (DTIPlayground).

- Power JD, Barnes KA, Snyder AZ, Schlaggar BL, Petersen SE. Spurious but systematic correlations in functional
  connectivity MRI networks arise from subject motion. *NeuroImage* 59(3), 2012.
- Schilling KG, Yeh FC, Nath V, et al. A fiber coherence index for quality control of B-table orientation in diffusion
  MRI scans. *Magnetic Resonance Imaging* 58, 2019.
- Yeh FC, Zaydan IM, Suski VR, et al. Differential tractography as a track-based biomarker for neuronal injury.
  *NeuroImage* 202, 2019 (neighboring DWI correlation).
- Andersson JLR, Sotiropoulos SN. An integrated approach to correction for off-resonance effects and subject movement
  in diffusion MR imaging. *NeuroImage* 125, 2016 (eddy); Andersson JLR, et al. Incorporating outlier detection and
  replacement into a non-parametric framework for movement and distortion correction of diffusion MR images.
  *NeuroImage* 141, 2016 (``--repol``).
