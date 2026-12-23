# Change log

All notable changes to DTI Playground. The versions are those of `dtiplayground` on PyPI and of the
`niraluser/dtiplayground` Docker image; `dmriprep`, `dmrifiberprofile` and `dmriplayground` share them.

##### 2026-12-23 (v0.9.35)
- `dmriprep compare-dwi`: option `--no-overwrite` keeps the comparisons that are already in the output folder, the new files get the next number (`dwi_comparison_2.json` and `dwi_comparison_volumes_2.tsv`, ...). Without it, they are overwritten as before
- Web UI (DTIPlaygroundLab, `dmriplayground`): the Command Builder and the command reference have the option `--no-overwrite` of `dmriprep compare-dwi`

##### 2026-12-23 (v0.9.34)
- `dmriprep compare-dwi`: the file names of the images from the best to the worst, in the terminal output and as `image_ranking` in `dwi_comparison.json` (paths, if two files have the same name)

##### 2026-12-23 (v0.9.33)
- `dmriprep compare-dwi` takes 2 to 4 scans of a session. With 3 or 4, every pair gets a score with its interval and the scans are ranked; a scan is reported as the best one only when it is better than each of the others. The result of two scans is the same as before, and `dwi_comparison.json` has the additional keys `scans`, `ranking`, `best`, `similar_to_first` and `comparisons` for any number of scans. `--masks` takes one mask per scan and has to follow the scans on the command line
- Web UI (DTIPlaygroundLab, `dmriplayground`): the Command Builder and the command reference offer `dmriprep compare-dwi` with 2 to 4 scans
- Documentation: `compare-dwi` is on the main `dmriprep` page

##### 2026-12-22 (v0.9.32)
- `EDDYMOTION_Correct` without `SUSCEPTIBILITY_Correct`: the mask given to eddy is computed from the average of the baselines. Until now it came from the first volume only, which is diffusion weighted when the first baseline was excluded (or the scan doesn't start with one). Existing eddy outputs are kept with their mask: delete the `NN_EDDYMOTION_Correct` folder to recompute them

##### 2026-12-22 (v0.9.31)
- A DWI with infinite or undefined (NaN) diffusion gradients or b-values stops with a message that names the file and the volumes, instead of `ValueError: cannot convert float NaN to integer`
- A DWI with only a few voxels above the 16 bit integer range (32767; at most 0.05% of the voxels of any volume) keeps its intensity scale: these voxels are set to 32767, with a warning in the log. Until now the whole scan was divided by 2 (or a larger power of 2), so scans of a session converted one by one could end up on different scales. Scans with more such voxels are still divided
- Fixed: the FSL `.bvec` file (rows x, y, z) of a NIfTI DWI with exactly 3 volumes was read as one row per volume, which gave the volumes wrong or zero gradients (a diffusion weighted volume could become a B0). Such scans, and NRRDs converted from them, should be converted again
- Fixed: a NIfTI DWI with B0 volumes only got NaN gradients when loaded; they are now zero

##### 2026-12-21 (v0.9.30)
- Fixed: `MANUAL_Exclude` failed with `'float' object is not iterable` when a single volume was to be excluded (e.g. one volume selected in the Volume Selector of the web UI, or `gradientsToExclude: '5'` in a protocol). A single index is now excluded like a list of one; an index that is not a whole number (`2.5`) is an error

##### 2026-12-21 (v0.9.29)
- Web UI (DTIPlaygroundLab, `dmriplayground`):
  - Volume Selector: "Run DMRI Prep" without selected volumes asks for confirmation and saves an unchanged copy of the image (`IDENTITY_Process`) instead of a failing run. The output folder defaults to `VC` next to the loaded image, and the dialog and a caption under the button say what the run does
  - Command schemas regenerated from 0.9.28: the Command Builder and the command reference offer `dmriprep compare-dwi`
- `MANUAL_Exclude`: an empty `gradientsToExclude` string (e.g. `''`) excludes nothing instead of failing the run with `ValueError`; spaces and empty items (`3, 5,`) are ignored

##### 2026-12-18 (v0.9.28)
- `dmrifiberprofile qc-profiles`: `Profiles_Stats/qc_summary_cohort.md` and `qc_summary_cohort.html`, the input and the passing cohort by age and batch: per age bin and per batch (`--batch-column` / `--batch-regex`) the input scans and subjects, the scans removed (by reason) or partially removed, the passing scans and subjects with their ages and the share of the profiles kept; the passing / input scans by age bin and batch and per tract and age bin

##### 2026-12-17 (v0.9.27)
- `dmriprep compare-dwi A B`: which of two raw DWI scans of the same session (same subject, scanner and sequence) has the higher image quality. The volumes are matched by b-value and gradient direction and compared by the neighboring DWI correlation, tensor fit residual, SNR, motion and the number of volumes without a bad slice; the result is one score with a 95% interval (`-o`: also as JSON, with a table per volume)
- Fixed: DWIs with intensities above 32767 wrapped around to negative values, without a message. This concerned NIfTI files whose scale factor takes the values out of the stored integer type (when loading), and unsigned 16 bit, 32 bit and floating point DWIs (when writing the 16 bit images of the pipeline). Such a DWI is now divided by the smallest sufficient power of 2 when it is loaded (NIfTI and NRRD), with a warning in the log; scans processed together (e.g. opposite phase encodings) are divided by the same factor. The ratios between the volumes, hence the tensors, don't change

##### 2026-12-16 (v0.9.26)
- `dmrifiberprofile qc-profiles`: `Profiles_Stats/qc_summary.csv`, the QC in numbers: the scans with profile data, fully removed (with one row per reason: registration, preprocessing, no age, all profiles outliers, most tracts missing), partially removed (some profiles outliers) and without a failing profile, the kept scans with profiles that could not be checked against the prior, the scans with every tract before and after the QC, and the profiles kept, each with its number of distinct subjects; `qc_summary_tracts.csv`, per tract the scans with a profile, removed, profile outliers (value, shape), passing (scans and subjects) and the median shape correlation and envelope fraction. The run log lists the summary

##### 2026-12-14 (v0.9.25)
- `dmrifiberprofile qc-registration`: when the session name carries no age, `--age-regex` is also tried on the file name and the folder names of the scan, nearest folder first (`sub-01/ses-12m/dwi/sub-01_ses-V02_dwi_Registered_FA.nii.gz` or `.../ses-12m/dwi/scan_dwi_Registered_FA.nii.gz` is 12 months); `--age-csv` and the session name still come first
- `make-datasheet --help`: the description gives the case id of names without `_dwi`

##### 2026-12-11 (v0.9.24)
- `dmrifiberprofile run -i <folder>` / `make-datasheet`: the file names no longer need `_dwi`. A name without it is grouped by the name without its suffix (`_QCed_tensor`, `_DTI_Registered`, `_FA`, ...), the case id being the shortest such name the other names of the scan begin with (`sub-01_ses-1` for `sub-01_ses-1_QCed_tensor.nrrd` and `sub-01_ses-1_FA.nii.gz`); a part starting with a BIDS entity (`_run-2`) makes a scan of its own. Names with `_dwi` keep their case ids
- Web server: `/api/v1/files/get-readme` answers 404 (not 500) when the installed package has no README.md (pip, conda, the Docker image); the Docs page shows its link to the README on GitHub as before

##### 2026-12-10 (v0.9.23)
- Web UI (DTIPlaygroundLab, `dmriplayground`): the command schemas regenerated from 0.9.22, so the Command Builder and the command reference offer `qc-registration --reference-batch` and describe `--batch-correct` for `--build-normative`

##### 2026-12-10 (v0.9.22)
- `dmrifiberprofile qc-registration --build-normative --batch-correct`: a normative model from a reference cohort of several batches (e.g. two acquisition sequences, also both in one session). The maps of every batch are shifted to those of `--reference-batch` (default: the largest batch) before they are averaged, so that the sequence offset neither biases the mean maps nor inflates the std maps; the mean tensor is scaled by the MD shift. The shifts go to `<normative-dir>/batch_shifts.csv`, the reference batch to `manifest.json`, and the QC logs which batch a model represents

##### 2026-12-09 (v0.9.21)
- Web UI (DTIPlaygroundLab, `dmriplayground`):
  - Redesigned server file browser, used by every file and folder picker:
    - an address bar with breadcrumbs, and a path that can be typed or pasted, with completion
    - a side panel with places (home, the start folder, lab folders), favorites (★), recent folders and a folder tree
    - a list with type icons, filter, sort and an option to show only the matching files
    - multi-select with checkboxes, "Use this folder" in folder mode, and keyboard navigation
  - Tract viewer: vtk.js 38 (from 25)

##### 2026-12-09 (v0.9.20)
- Web UI (DTIPlaygroundLab, `dmriplayground`):
  - QC Results: the QC tables ("Show as table") show their values again. In v0.9.19 their rows were empty, a regression of the library update
  - Volume Selector: the suggestions follow the real dmriprep output formats, checked against a run with eddy. A suggestion from the neighbouring DWI correlation names the neighbouring volume
  - Atlas Builder: searchable run log and a link to QC Results
  - Docs page: a link to the README on GitHub when the server has none (installed packages), instead of an error
  - Other libraries replaced (markdown rendering, code editor, drag and drop), which clears the remaining security advisories
  - Fixes: tract viewer Color By before a file is loaded; a dead delete icon on the root of the atlas builder tree

##### 2026-12-09 (v0.9.19)
- Web UI (DTIPlaygroundLab, `dmriplayground`):
  - Batch Dashboard: a Cohort QC tab with a strip plot of each metric of the group QC table. Outliers are marked as in the batch report, and a click opens the dataset
  - QC Results: a subject's tract profile over the mean +-1/2 SD of its age bin (also from a row of the profile QC), and links to the DWI and tract viewers. QC Results and the Batch Dashboard remember the recently opened folders
  - Volume Selector: suggests volumes to exclude from the QC of a dmriprep run (framewise displacement, outlier slices, outliers of the NDC and of the DTI fit, exclusions of the modules). The suggestions are reviewed before they are added to `gradientsToExclude`
  - Run pages link to QC Results and, for fiber profiles, to the tract viewer, and show the log with search, an errors/warnings filter and follow-scrolling
  - Command Builder: named presets, and the dmriprep batch commands can be filled from an existing `batch.yml`
  - New page Protocol Compare (`/protocols/compare`): the differences between two protocol files, module by module
  - The DMRI Viewer loads vtk.js only for the tract view (the page loads much faster), and opens images and fiber folders from links
  - Fixes: dialogs of the Command Builder and of the fiber profile page failed; settings shared between instances of a component
  - Updated libraries (Vue 3.5, Quasar 2.36, Vite 8, axios 1.x), which clears their security advisories

##### 2026-12-09 (v0.9.18)
- Web UI (DTIPlaygroundLab, `dmriplayground`), new pages:
  - QC Results: the QC of a run, of a batch dataset or of the fiber profiles (eddy motion, image QC, DTI fit, denoising/Gibbs, registration QC, profile QC, logs), with sortable tables, per-volume charts and image galleries. Large tables and logs are read in parts, so profile QC tables of several hundred MB open
  - Batch Dashboard: the status, logs (SLURM tasks included) and group QC of a `dmriprep bids` / `run-batch` output folder
  - Command Builder: forms for the dmriprep batch commands and the fiber profile tools, built from their own command line options, with a local or SLURM (`sbatch`) command
  - Running Processes: the runs started from the web UI, which can be cancelled there
- Web UI, other changes:
  - DMRI Prep and Fiber Profile share one pipeline page and run monitor. The fiber profile page can take the datasheet written by a dmriprep batch
  - The tract viewer opens one or several fiber files from the server, including the legacy VTK files DTIPlayground writes
  - Protocol forms have file and folder pickers for module options of those types (e.g. the EXTRACT_Profile mask)
  - Options that depend on other fields are reset when their value is no longer offered (e.g. the MULTI_SHELL_Estimate model after switching the tool to amico)
  - An emptied index list (MANUAL_Exclude `gradientsToExclude`) is sent as an empty list; it made the run fail before
  - Fixes: crashes on boolean conditions in module definitions and in the protocol panels; slice requests with fractional indices for odd image sizes (HTTP 500); log polling of a finished run stopping the next one; rendered markdown is sanitized
- Documentation: "Building a normative model" in `docs/DMRIPrep.rst`, how to build the age-binned reference model of DTI_Register (`referenceNormativeModel`) with `dmrifiberprofile qc-registration --build-normative`

##### 2026-12-08 (v0.9.17)
- DTI_Register TensorSVF: new anisotropy magnitude term, `tensorRegAnisotropyWeight` (default 2). The tensor term matches the orientation of the tensors (normalised deviatoric part), not the strength of their anisotropy. Across a thin tract (cingulum, arcuate, optic tract) the orientation is nearly constant, so the tract centre was often missed: on the BCP cohort the FA along the cingulum was lower and less consistent than with DTI-Reg. The new term centres these tracts. On 138 scans of ABCD, BCP, HBCD and VSA the FA tract profiles now match the IBIS normative profiles as well as with DTI-Reg (median r 0.893 vs 0.891; 0.846 before). The white matter angle stays lower than with DTI-Reg in every scan (median 8.6 deg vs 10.4; 7.2 before), and the ventricle overlap is kept (Dice 0.80 vs 0.70). MD profiles are unchanged and better than with DTI-Reg. The cost is a higher sensitivity to the ventricle size, about half that of DTI-Reg. `tensorRegAnisotropyWeight: 0` gives the earlier registration. Study write-up: "Thin tracts: the anisotropy magnitude term" in `docs/RegistrationStudy.rst`

##### 2026-11-27 (v0.9.16)
- `dmrifiberprofile run -i <folder>` and `make-datasheet` have `--registration-folder NAME` too (a folder name or a pattern, as for `qc-registration`): the registration outputs -- the displacement field in native space (`useDisplacementField: true`), every image in atlas space -- are only taken from below the folders of that name. A scan registered more than once (two runs of DTI_Register in two folders) was left out of the detected datasheet before (two files for one column)

##### 2026-11-27 (v0.9.15)
- `dmrifiberprofile qc-registration --registration-folder NAME` (a folder name or a pattern such as `DTI_Reg*`) chooses one registration when a session holds several (two runs of DTI_Register, say): the DTI_Register outputs are only read below the folders of that name, and `sub-*/ses-*/NAME` replaces `sub-*/ses-*/AtlasReg`; it applies to `--build-normative` too. Without it, the outputs of the same scan in several folders were one entry with the path sorting first winning for each file, so the maps of two runs could be mixed

##### 2026-11-12 (v0.9.14)
- Removed participant identifiers from the repository and the package: the example scan names in the documentation, the code comments, the tests and the normative-profile example datasheet (`examples/normative_profiles/reference.csv`) now use synthetic identifiers (`sub-000101`, ...), and the file names in the two viewer screenshots of the documentation were replaced by synthetic ones. Nothing changes for users
- The sdist no longer contains `docs/`, `examples/` and `tests/` (the package never installed them)
- Documentation: new page "DTI registration study" (`docs/RegistrationStudy.rst`): the study behind TensorSVF and its defaults (139 scans of ABCD, BCP, HBCD and VSA against DTI-Reg, DTI-TK, multichannel ANTs and a hybrid; the free water term, the regularization, tract channels; the synthetic ventricle test; the tensor frame residuals)

##### 2026-11-11 (v0.9.13)
- DTI_Register defaults to the recommended registration: `method: TensorSVF` (was ANTs) and, when `tensorFlip` is empty and the global variable `tensor_flip` isn't set, `rotation` of the tensor frame (was none; auto when `initialAffine` is none, as rotation needs the initial affine). The other TensorSVF defaults (freeWater auto, weight 1, regularization 0.15, 4x2x1 levels, 200x150x100 iterations) were already those of the study. Protocols that set `method: ANTs` or a tensorFlip are unchanged; for the earlier behaviour set `method: ANTs` and `tensorFlip: none`

##### 2026-11-10 (v0.9.12)
- Residual rotation of the tensor frame: `dmrifiberprofile detect-tensor-flip` (with `--reference`), DTI_Register (tensorFlip none, auto, axes or voxel, with an initial affine; `tensor_frame_residual_deg` in the output; with none, the module first warns when a flip fits the reference better, `tensor_flip_suggested`) and `qc-registration` (per subject, column `TENSOR_frame_residual_deg`, and on the mean directions of the normative model) measure the rotation of the frame left after the flip correction and warn when it is above 5 deg and removing it lowers the mean angle to the reference by more than 1 deg. No flip corrects it; DTI_Register `tensorFlip: rotation` does. In 139 scans of ABCD, BCP, HBCD and VSA the auto correction (flips, voxel frame of oblique acquisitions) left 1-3 deg (median), and the warning flags 2 scans (11.5 and 31.5 deg)
- Alignment guard of the tensor frame checks: `detect-tensor-flip --reference` stops with an error, asking for `--transform`, when the input is not aligned with the reference (correlation of their FA at the same positions below 0.25; in 24 test scans -0.03-0.18 unregistered, 0.30-0.61 after the initial affine, 0.45-0.85 registered), as a head position would otherwise be taken for a rotation of the tensor frame. In DTI_Register, an initial affine that doesn't align the DTI with the reference makes tensorFlip auto fall back to the coherence along the tracts and tensorFlip rotation leave the frame as is, with a warning

##### 2026-11-10 (v0.9.11)
- DTI_Register: new method `TensorSVF`, a diffeomorphic registration of the tensors themselves (PyTorch; the GPU when available, otherwise the CPU: about 1.5 min on an RTX A6000, 12 min on 4 cores). It matches the orientation and shape of the tensors (normalised deviatoric part of the log tensors, weighted by the anisotropy of the reference, with finite strain reorientation), so it is insensitive to the anisotropy differences between a subject and the reference. With a free water fraction map of the DTI (`<prefix>FWf` of the FW-tensor fit, else `<prefix>NODDI_FWF`) and the matching mean map of the reference (`FWF_mean` / `NODDI_FWF_mean` of the age bins of the normative model), a free water term also aligns the ventricles (multi-shell); otherwise the tensors alone are registered (single shell). Options `freeWater` (auto, FWf, NODDI_FWF, none), `freeWaterImage`, `referenceFreeWater`, `freeWaterWeight` (1), `tensorRegRegularization` (0.15), `tensorRegSmoothing`, `tensorRegLevels`, `tensorRegIterations`, `tensorRegDevice`. On 137 scans of ABCD, BCP, HBCD and VSA (0-12 years) the median white matter principal direction angle was 7.2 deg against 10.5 deg with DTI-Reg and 8.0 deg with DTI-TK, the ventricle overlap (Dice) 0.81 with the free water term against 0.70, with smoother deformations and the least sensitivity to a synthetic change of the ventricle size. ANTs (DTI-Reg) stays the default; use `method: TensorSVF` with `tensorFlip: rotation` and a `referenceNormativeModel`
- DTI_Register: `tensorFlip: rotation` estimates any rotation of the tensor frame, flips and axis swaps included (the 24 axis permutations and flips, then a continuous refinement), from the agreement of the principal directions with the reference after the initial affine, e.g. for tensors of an oblique acquisition whose gradients were not rotated into the frame of the image; written to `tensor_frame_rotation.json` and applied to the tensor images among the diffusion metrics too

##### 2026-11-09 (v0.9.10)
- dmrifiberprofile run / make-datasheet with a folder input: the tensor of a scan (native space) is now any `<id>_dwi*_tensor.nrrd` or `<id>_dwi*_DTI.nrrd` that is not registered, deformed or LinearTrans, instead of only `<id>_dwi[_QCed]_tensor.nrrd` / `_DTI.nrrd`, so tensors with processing tags after `_dwi` are found (e.g. `999434_VSA-CVD_dwi_APPA_topupEddy_corr_noNeg_tensor.nrrd`). A scan with two such tensors is skipped with the names of both. An acquisition tag before `_dwi` (e.g. `_CMRR_dwi`) is part of the case id, so both acquisitions of a session are profiled as separate cases; `--id-regex '^(.+?_CMRR)_dwi(?=[_.])'` or `'^(?!.*_CMRR_)(.+?)_dwi(?=[_.])'` keeps only one of them

##### 2026-11-09 (v0.9.9)
- dmrifiberprofile impute-profiles `--validate`: new options for the evaluation of the imputation paper (`papers/ProfileImputation`): `--validate-real-masks yes` hides the real missing cells of another scan of the same age bin as a fourth pass (pattern `real mask`); `--validate-exclude-subjects` leaves subjects out of the validated scans for an untouched test; `--validate-norm-batches` / `--validate-model-batches` fit the age bin norm and the models of the deviations on some batches only, to separate what pooling a second cohort does to each. The other hidden values of a validation stay the same with these options (own random streams). The imputation itself is unchanged
- papers/ProfileImputation: the manuscript "Imputing diffusion profiles of white matter fiber tracts in brain development" (LaTeX), with the scripts that regenerate its tables and figures from the validation results, and the reviews of its development

##### 2026-11-07 (v0.9.8)
- dmrifiberprofile impute-profiles: **new default with a prior** (`--prior-stats-dir` or `--model`, `--norm population`): every imputed value is blended with the prediction of a transformer of the deviations (`--ensemble transformer`, `--ensemble-weights 0.25,0.75`: weight 0.25 on the cells SIREN fills within `--max-distance`, 0.75 on the others). In the validation on FA, MD, RD, AD, NDI, ODI and FWF (3 seeds x 54 scans) the error was 5.3% lower than the default of 0.9.5 (paired per scan 0.947, every scan better), and a fourth to a third lower when a whole measure is missing. It needs `--axis-dir` and about 20 minutes on a GPU to train on the profiles (hours on a CPU); `--fit-transformer-model` saves it and `--transformer-model` reuses it for another cohort; `--ensemble none` gives the imputation of 0.9.5. The transformer (`--method`/`--fallback transformer`; `--transformer-patch`, `-width`, `-layers`, `-hybrid`, `-epochs`, `-lr`) attends over patches of 8 consecutive locations of all tracts and corrects the population prediction; alone it imputed 3% better than `graph-unet`. `--ensemble graph-unet` blends with the graph U-Net instead
- dmrifiberprofile impute-profiles: the blend weights of `--ensemble` depend on the metric and the distance to the nearest observed value (`--ensemble-weights table`, the default: built-in tables fitted on the validation, the weight of the transformer from about 0.2-0.3 next to an observed value to 0.6-0.7 beyond 4 mm), and the transformer trains for 400 epochs (`--transformer-epochs`): together 7.5% less error than the default of 0.9.5 in the validation (3% less than 200 epochs with fixed weights 0.25/0.75, still available as `--ensemble-weights 0.25,0.75`). `--ensemble-weights fit` fits the table in the run on the transformer's held-out subjects (written to `ensemble_weights.csv`, saved with `--fit-transformer-model`); a CSV of weights is also accepted
- dmrifiberprofile impute-profiles: `--transformer-reference-dir` (opt-in) trains the transformer on the profiles together with the profiles of a reference cohort (same tracts and arc lengths; ages from `--transformer-reference-age-csv`), corrected to the profiles by the batch correction; the norm, the population model and SIREN stay those of the profiles. On BCP with HBCD as the reference: 12% less error than the default of 0.9.5 (5% less than without the reference), the transformer trained for 200 epochs on 2,700 scans in about an hour on a GPU
- dmrifiberprofile impute-profiles: `--acquisition-correction yes` estimates the offset of each acquisition (`--acquisition-regex`, default `_acq-([^_]+)` in the scan name) from the most common one, with a random intercept per subject so subjects scanned with several acquisitions inform it, and imputes on the corrected values (written to `acquisition_correction.csv`). In the validation on BCP it did not change the imputation error (1.001), so it is off by default
- dmrifiberprofile impute-profiles `--validate`: `transformer` in `--validate-methods`; the models of the deviations are also blended with the default (`ensemble` settings); `--validate-population-age-bandwidth` compares population models per age (no gain in the validation)

##### 2026-11-06 (v0.9.7)
- dmriprep - INTERLACE_Check: running again into an existing output (`dmriprep bids --rerun`, or `dmriprep run` into the folder of a previous run) failed with `KeyError: 'recompute'` when the module had to be computed again (changed settings, or an earlier module recomputed): it reused the computations of the previous run unless an option the pipeline no longer has was set. It now always computes when it runs (the computations of the previous run may be of another input); the same dead check was removed from BASELINE_Average

##### 2026-11-06 (v0.9.6)
- dmriprep - BRAIN_Tractography: the module wrote the tensor of its own fit as the DTI output (`<name>_DTI.nrrd`) and the global variable `dti_path`, replacing the tensor of DTI_Estimate in the protocols where it runs after it: fitted on all the shells, and with its components in the frame of the voxel axes while its header gave the measurement frame of the image, so that it was misoriented by the obliquity of the image (about 8 degrees on the IBIS test scan; axis-aligned images were not affected). With DTI_Estimate in the protocol, its tensor now stays the DTI output and the tensor of the tracking isn't written; without it, the tensor of the tracking is written, with the components first and in the space of the image. The tensor fit of the tracking (FA of the white matter mask and of the stopping criterion, peaks of the tensor method) uses the shells of DTI_Estimate (`maxBValue`, also an option of the module, empty by default): on the IBIS scan 8895 instead of 11094 streamlines, FA no longer raised by the b=3000 shell. Outputs of earlier versions: the `<name>_DTI.nrrd` of a protocol with BRAIN_Tractography after DTI_Estimate is the tracking tensor; the DTI maps (`<name>_DTI_FA`, ...) are DTI_Estimate's
- dmriprep - DTI_Estimate with `method: dtiestim`: the maps (FA, MD, AD, RD, eigenvalues, eigenvectors, colour FA) are written from the tensor, as with dipy (before, only the tensor). The brain mask of BRAIN_Mask is used (`dtiestim -M <mask> -t 0`), as with dipy; before, dtiestim masked the image with an Otsu threshold of the baseline, which left about half of the brain unfitted on the Stanford test scan
- dmriprep - MULTI_SHELL_Estimate: ADC (`tool: mrtrix3`, `model: adc`) fitted in dtiplayground (`adcImplementation: auto` or `builtin`, identical to mrtrix3's `dwi2adc` to float precision), so mrtrix3 is no longer needed; `mrtrix3` still runs `dwi2adc`. `adcMaxBValue` (default 0, off) leaves the higher shells out of the ADC fit. S0 and ADC are set to 0 outside the brain mask (dwi2adc has no mask option). Outputs `MRTRIX3_S0` / `MRTRIX3_ADC` as before
- dmriprep - MULTI_SHELL_Estimate: the DTI model is fitted on the shells up to `maxBValue` (default 1600, as DTI_Estimate), and with DTI_Estimate in the protocol its outputs are named `MULTI_SHELL_DTI` (`<name>_MULTI_SHELL_DTI_FA`, ...) instead of replacing those of DTI_Estimate (`<name>_DTI_FA`, ...)
- dmriprep - MULTI_SHELL_Estimate: `model` also lists `noddi` (tool amico) and `adc` (tool mrtrix3); for those tools the model is fixed, and another value (the `dti` of older protocols) is ignored with a note. The `ols` choice of `optimizationMethod_dti` is removed: dipy's OLS is the `lls` fit (still read). The tensors (DTI, FWDTI, DKI) and the kurtosis tensor are written with the components first

##### 2026-11-06 (v0.9.5)
- dmriprep - DTI_Estimate: protocol option `maxBValue` (default 1600). The shells with a b-value above it (whole shells, by their mean b-value) are left out of the tensor fit, with either method, and of the tensor fit QC: at high b-values the signal no longer decays mono-exponentially, which biases the tensor. `0` or empty fits all the shells; when no diffusion weighted shell is at or below it (single-shell data at b=2000), all the volumes are used, with a warning. The output image keeps all the shells for the modules after it; the log and `fit_volumes` of the result say which shells were fitted. On the IBIS 3-shell scan (b=500/1500/3000) the mean fit R2 goes from 0.85 to 0.97, the white matter MD up by 9% and FA down by 4%. **Multi-shell data reprocessed with an existing protocol get the new default** (protocols without the option take it): set `maxBValue: 0` to stay consistent with a cohort processed before
- dmriprep - DTI_Estimate: the tensor NRRD (dipy) is written with the components first (`sizes: 6 x y z`, `kinds: 3D-symmetric-matrix space space space`), as teem, 3D Slicer and the NIRAL tools write it, without the centerings and thicknesses of the axes of the DWI; the values, space, origin and measurement frame are unchanged, and 3D Slicer, dtiprocess / DTI-Reg (ITK), teem and dtiplayground read either layout
- dmriprep - BRAIN_Mask: protocol option `n4BiasCorrection` (default false): N4 bias field correction (SimpleITK) of the image the mask is computed from, the average baseline (or the b0 input of SynthStrip), for the methods fsl, synthstrip, hdbet and medianOtsu; the corrected image and the field are written to the module folder (`n4ShrinkFactor`, default 4). On the IBIS b0 with a strong intensity inhomogeneity, the bet mask stayed at a Dice of 0.99 with the mask of the uncorrected image, instead of 0.96
- dmriprep - BRAIN_Mask: with `synthstripImplementation: auto` (the default), SynthStrip runs the built-in version (torch), and FreeSurfer's `mri_synthstrip` only when torch isn't installed (or with `freesurfer`). Before, `auto` preferred FreeSurfer when it found it. The masks are identical (the same network, weights and preprocessing). dipy has no SynthStrip; its SynthSeg was not adopted: it fails on infant images (a 196 ml mask of a 6 month old brain)
- dmrifiberprofile qc-registration / qc-profiles, batches: the rows of a session with rows of different batches match the scan names by whole words first and, when none does, by a part of a word of at least 2 characters (`b2000` in `acq-b2000dir32`), still for a single batch; e.g. a `prefix` column with the prefix of `registration_qc.csv`, or a part of it

##### 2026-11-06 (v0.9.4)
- dmrifiberprofile qc-registration / qc-profiles, batches: a batch table (`--batch-column`) can have a row per scan, with the same subject and session and different batches, for a session with two scans from different scanners or protocols (two prefixes). Before, the last of those rows gave the batch of both scans. Now each scan gets the row whose values, in the columns where the rows differ (an acquisition, protocol or scan column, or the batch itself), appear in its name as whole words: the file name of its FA map for qc-registration, the column name of the profile for qc-profiles. A scan that matches no row, or rows of different batches, gets `--batch-regex` if given, else no batch, with a warning naming it; the log says which column told the scans apart
- dmrifiberprofile qc-registration: the log counts scans, not sessions ("QC on 28 scans (14 sessions)", "1/28 scans flagged")

##### 2026-11-06 (v0.9.3)
- dmrifiberprofile qc-registration: the log line of each scored session names its batch (with `--batch-column` / `--batch-regex`) and, with `--batch-correct`, the shift its maps got: that of its own batch, that of the cohort (a batch with fewer than `--batch-min-scans` scans in its age bin), or none

##### 2026-11-06 (v0.9.2)
- dmrifiberprofile qc-registration: batch correction for sites and scanners. A scanner or protocol offset of FA or of the diffusivities made every scan of a batch differ from the normative model, raising its z-scores, MAE and `CSF_MDratio`, so that a site could be flagged as a whole. `--batch-correct` removes that offset from the maps before they are compared: a robust median shift per (batch, metric, age bin), additive for FA, multiplicative for MD/RD/AD (`--batch-mult-metrics`), written to `batch_shifts.csv`; the angular metrics are not affected. The batch of a session comes from a column of the age table or of `--batch-csv` (`--batch-column site`), or from `--batch-regex` on its path; with batches, the combined score and the Mahalanobis features are also centred per batch before the outlier cut. `registration_qc.csv` has a `batch` column. A batch with fewer than `--batch-min-scans` (5) scans gets the cohort shift. On 40 IBIS sessions with a small site given FA -0.04 / MD x1.15, 4 of its 5 well registered sessions were flagged without batches and none with them; the two misregistered sessions were flagged either way
- dmrifiberprofile qc-profiles: `--envelope-batch-correct` estimates its shift per batch with the same options (`--batch-column`, `--batch-csv`, `--batch-regex`, `--batch-min-scans`); before, the testing population was always one batch, and a minority site kept its offset. `batch_shifts_<ref>.csv` has the new columns `batch`, `n_scans` and `source`; without batches the shifts are the same as before

##### 2026-11-06 (v0.9.1)
- dmriprep - DTI_Register: `ageFallback` (and the global variable `age_fallback`) is in `ageUnits`, months by default, as the ages of `ageCSV` and as `--age-fallback` of `dmrifiberprofile` in `--age-units`: `-g age_units years age_fallback 2` is 24 months. In 0.9.0 it was always in months; a protocol with `ageUnits` other than months and an `ageFallback` gives another age now. An unknown `ageUnits` ignores the fallback with a warning. `age` and `ageRegex` are still in months

##### 2026-11-06 (v0.9.0)
- **Python 3.12 and newer**: every pipeline (`dmriprep`, `dmrifiberprofile`, the `dmriplayground` web app) stopped at its first module with `AttributeError: 'FileFinder' object has no attribute 'find_module'`, the module loader using a function Python 3.12 removed. This includes the 0.8.32 Docker image (Python 3.12), which could not process data: use 0.9.0. Installations on Python 3.11 weren't affected
- dmriprep: when the result of a module is reused (rerun without `--overwrite`), its files are copied to the output folder again (`<name>_DTI.nrrd`, the maps, the tractogram, ...); before, they were only copied when the module ran, so a deleted or moved output folder came back without them. The list of files is kept in the module's `result.yml`, relative to its folder; results written by older versions don't have it, and their files are copied again only after the module runs once more
- Age table: optional fallback age for scans that neither the age table nor the age pattern gives an age: dmriprep DTI_Register option `ageFallback` (also as the global variable `ageFallback` / `age_fallback`), `dmrifiberprofile qc-registration`, `qc-profiles` and `impute-profiles` option `--age-fallback`, in the age units. It is used last and logged with the scans it was given to. Without it, nothing changes

##### 2026-11-06 (v0.8.32)
- Dependencies upgraded as one set, tested together (`requirements.txt`): dipy 1.9.0 -> 1.12.1, numpy 1.26.4 -> 2.4.6, pandas 2.2.2 -> 3.1.1, nibabel 5.2.1 -> 5.4.2, pynrrd 1.0.0 -> 1.1.3, scipy >= 1.15. **Python 3.11 or newer is now required** (dipy 1.12). `setup.py` raises the lower bounds of the compiled packages (h5py, opencv, SimpleITK, vtk, torch, matplotlib, scikit-image, scikit-learn) to their first releases built for numpy 2, so that `pip install --upgrade dtiplayground` replaces older builds in an existing environment; `fury` and `pypdf2` are no longer needed. The Docker image is based on Ubuntu 24.04 (Python 3.12, in a venv)
- dmriprep - DWI_Denoise: with `method: patch2self`, dipy 1.12 runs version 3 of Patch2Self (its default), whose results differ from those of the version of dipy 1.9. To stay consistent with a cohort denoised with Patch2Self before, keep processing it with v0.8.31. MP-PCA is unchanged
- dmriprep: on the IBIS test scan (13 modules, two phase encodings), the outputs with the new dependencies are the same as with the old ones from the same eddy output: mask and DTI maps identical, FWDTI, DKI and NODDI maps different in at most 0.03% of the brain voxels (fits at their limits), the same tractogram and QC report
- dmriprep - BRAIN_Tractography: the tractogram is written with dtiplayground's own fiber writer (`.vtk` ASCII, `.vtp` binary) instead of dipy's, which needed fury; the fibers keep their orientation colors
- dmriprep - EDDYMOTION_Correct: with pandas 3 the module stopped after eddy with `KeyError: 0` while writing its report

##### 2026-11-04 (v0.8.31)
- dmriprep - DTI_Register: the age options can be given as global variables (`dmriprep run -g`), by their name or in snake case: `ageColumn` / `age_column`, `ageSubjectColumn`, `ageSessionColumn`, `ageUnits`. Before, only `age` and `age_csv` were read from them, and a table whose columns aren't auto-detected (a LORIS export, `"VSA demographics,CandID"`) failed with "need a subject column". A value in the protocol wins, except for `ageUnits`

##### 2026-11-04 (v0.8.30)
- Age table: the subject and session columns can be named, as the age column: DTI_Register options `ageSubjectColumn` / `ageSessionColumn`, `dmrifiberprofile qc-registration`, `qc-profiles` and `impute-profiles` options `--age-subject-column` / `--age-session-column`. Auto-detection also recognises `CandID`, `cand_id` and `participant` as the subject column and `visit_label` as the session column

##### 2026-11-04 (v0.8.29)
- Age table (dmriprep DTI_Register `ageCSV`, `dmrifiberprofile qc-registration` / `qc-profiles --age-csv`): besides BIDS `sub-<id>` / `ses-<id>`, the subject and session of a scan are read from the IBIS organization, a 6 digit id folder followed by a visit folder starting with `V` (`.../999434/VSA-CVD/...` is subject `999434`, session `SA-CVD`). The session column of the table may name the visit with or without its `V`. qc-registration now finds DTI_Register outputs in such folders
- dmrifiberprofile impute-profiles: prototype of a functa model (phase 5 of the imputation plan), not yet a `--method`

##### 2026-10-30 (v0.8.28)
- dmriprep - QC_Report: with two input images and `generatePDF` true (the default) the module crashed in `MergeReports` since 2024 and the `_QCed` output wasn't written. The per-input reports of the modules before `SUSCEPTIBILITY_Correct` are back in the report
- dmriprep - QC_Report: with two input images, each excluded gradient is shown from the image it came from (the first image crashed, the second had wrong pictures), and the pictures of the same volume in both images no longer overwrite each other. `image_name_1` and `image_name_2` of `QC_report.csv` are the two inputs
- dmriprep - SUSCEPTIBILITY_Correct: `original_number_of_gradients` of `QC_report.csv` counted the volumes left after exclusions, not those of the input image. `qc_table.tsv` isn't affected

##### 2026-10-30 (v0.8.27)
- dmriprep - SUSCEPTIBILITY_Correct: option `stripBaselineOnlyImage` (default true). When one image is a full DWI and the other one was acquired for topup (baselines and at most one dummy volume that isn't a baseline), `EDDYMOTION_Correct` removes the latter at its end, after using it to refine the correction. The result has the full DWI only and starts with a baseline. A dataset reprocessed with an existing protocol is stripped too, while its results that are reused aren't: set the option to false to stay consistent with a cohort processed before
- dmriprep - SUSCEPTIBILITY_Correct: when all the baselines of a series were excluded, its lowest shell was labeled b=0, losing its directions, and given to topup as b0s. The b0 threshold is now raised only up to b=100; a series without baselines stops with an error. Datasets with fewer than the expected shells in the CNR columns may be affected
- dmriprep - SLICE_Check: when all the baselines of an image are abnormal, the one with the fewest abnormal slices is kept and becomes the first volume
- dmriprep - EDDYMOTION_Correct: volumes before the first baseline of the second image had the phase encoding of the first image. Only images that lost their first baselines are affected; to correct them, delete their `NN_EDDYMOTION_Correct` folder and rerun with `--overwrite`, as `--overwrite` alone reuses the output of eddy
- dmriprep - QC_Report: `--rerun` computes a missing image QC (before, only by deleting the result of the module); the raw image QC uses the input with the most volumes, not the first one, which can be a short scan for topup
- dmriprep - cohort QC table: mask volume and mean FA also without `BRAIN_Mask` and without an FA output (topup mask, FA of the DTI); CNR columns named by the b-value to the nearest 10, so that small differences of the b-table don't split them; `stripped_volumes` column; `batch/status.tsv` is refreshed

##### 2026-10-29 (v0.8.26)
- Documentation, "Imputation validation": the methods of phases 1 to 3 validated again with the protocol of phase 4 (the 7 measures FA, MD, RD, AD, NDI, ODI and FWF, 20 scans per age bin and at most half of a bin, 3 seeds, the same scans and hidden values as phase 4), so that all phases compare directly. The conclusions and defaults hold: the default (population model with SIREN on its residuals) 0.614 of the age-bin mean's error, SIREN on the age-bin deviations 0.688, 80 components the best; no code changes

##### 2026-10-29 (v0.8.25)
- dmrifiberprofile - impute-profiles: with the default `--norm population` (0.8.21-0.8.24), cells outside the population model were left blank: those observed in fewer than `--min-scans` (10) scans of the cohort the model is fitted on, e.g. a tract or a metric only a few scans have. They are now imputed on the age bin norm, as before 0.8.21, and the age bin mean fills what is left; rerunning such a cohort fills more cells
- dmrifiberprofile - impute-profiles: a cohort too small for a population model of its own (no cell observed in `--min-scans` scans, e.g. a few clinical scans with `--prior-stats-dir`) stopped with a ZeroDivisionError; it is now imputed on the age bin norm (`--norm age-bin`, `--fallback prior-mean`) with a warning, and with `--method population` or `--fit-model` it is a clear error. For such cohorts, impute with a `--model` fitted on a normative cohort
- dmrifiberprofile - impute-profiles `graph-unet`: works without `--prior-stats-dir` (on the norm of the profiles' own age bins; it stopped with an error); needs `--axis-dir` also with `--graph-model`, whose axes must cover the network's tracts (it crashed, or gave no values); `--fit-graph-model` files hold only tensors and plain values and are loaded without unpickling (`weights_only`), so a shared network file can't run code (networks saved by 0.8.23-0.8.24 must be fitted again); on Apple silicon (mps) the sparse graph products run on the CPU
- dmrifiberprofile - impute-profiles with several `--profiles-dir`: a scan is missing only the cells its own batch has tables for. Values were imputed into tables only another batch had (and never written), and those tables counted against `--max-missing-tracts`, which could exclude a whole batch
- dmrifiberprofile - impute-profiles: `--fit-model NAME` without `.npz` logs the file it writes (`NAME.npz`), and `--model NAME` finds it

##### 2026-10-29 (v0.8.24)
- dmrifiberprofile - impute-profiles `--validate`: the measure families follow the model fits. `noddi` is NDI, ODI and FWF (FWF is the isotropic free water fraction of the NODDI fit, missing with it); the separate `fwf` family is removed (`--validate-measure-families fwf` is now an error). `--validate-measure-families` defaults to `dti,fw,noddi`, so a scan missing its four tensor metrics (FA, MD, RD, AD) is validated too; a family is hidden only while the scan keeps observed values of another one to impute it from
- Documentation, "Imputation validation", phase 4: the validation on the 7 measures FA, MD, RD, AD, NDI, ODI and FWF, the free water tensor metrics left out (their fits failed in many scans). `--fallback graph-unet` 0.610 of the age-bin mean's error against 0.614 for the default; with the four tensor metrics missing a quarter less error (0.530 against 0.696), with NODDI missing 13% less (0.703 against 0.798)

##### 2026-10-28 (v0.8.23)
- dmrifiberprofile - impute-profiles: new method `graph-unet`, a graph convolutional U-Net after CONFETTI (github.com/styner/CONFETTI) over a multi-resolution graph of the profile locations (level L keeps every 2^L-th location of a tract; edges along the tracts and to the closest location of each other tract). It is trained on the profiles of a normative cohort to predict hidden values (gaps, ends, whole profiles, regions, a whole measure) from the observed ones, with calibrated SDs, and by default corrects the prediction of the population model (`--graph-hybrid 80`). Options `--graph-levels`, `--graph-hidden`, `--graph-convs`, `--graph-epochs` (60), `--graph-lr`, `--graph-threshold`, `--graph-fibers-dir` (CONFETTI's fiber-based edge threshold, which imputed worse); `--fit-graph-model` saves the network (.pt), `--graph-model` imputes another cohort on the same tracts with it. Training takes about 10 minutes on a GPU
- dmrifiberprofile - impute-profiles: `--fallback graph-unet` with the default (SIREN on the residuals from the population prediction within 4 mm) fills the rest with the U-Net instead of the population model. In the validation (3 seeds) the error was 0.995 of the default's for gaps, ends, whole profiles and regions, and a third smaller for a metric family a scan lacks entirely (the free water or NODDI measures: 0.43 against 0.63 of the age-bin mean's error). `--fallback population` stays the default (no network to train); `graph-unet` is recommended for cohorts with missing free water or NODDI fits
- dmrifiberprofile - impute-profiles `--validate`: `graph-unet` in `--validate-methods`, with `--validate-graph-levels`, `--validate-graph-hidden`, `--validate-graph-convs`, `--validate-graph-hybrid`, and the combined setting of `--fallback graph-unet` (documentation, "Imputation validation", phase 4)

##### 2026-10-22 (v0.8.22)
- dmrifiberprofile - qc-profiles: diffusivities (MD, RD, AD, FWMD, FWRD, FWAD) above `--max-diffusivity` (default 3.6e-3 mm²/s, 20% above free water at 37 °C, so lesions are kept) are failed fits, typically of the free water model, and are read as missing: only those values, not the profile. They are listed in `out_of_range.csv` of `--stats-dir` (per profile: number, share, largest value, arc length range) so the fits can be redone, and written empty in `--clean-dir`. A table in 10⁻³ mm²/s is compared in those units; `--min-diffusivity` sets a lower limit (default off). In HBCD the free water fit had failed somewhere in most scans (values up to 0.46 mm²/s); in BCP 16 of 423 scans had any such value. Running qc-profiles again changes the cleaned tables of such cohorts
- dmrifiberprofile - impute-profiles: `--age-norm spline|kernel`, a norm continuous in the age (natural cubic spline or local-linear kernel regression of log(age + `--age-offset`); `--spline-df`, `--spline-sd-df`, `--kernel-bandwidth cv`), fitted on the profiles or kept in a `--model`. The default stays `bins`: alone the continuous norm is 7% better than the age-bin mean, but with the default population + SIREN it gives nothing more
- dmrifiberprofile - impute-profiles: several `--profiles-dir` (e.g. two studies) are imputed together, one batch each (`--batch-names`), each put into the units of a reference batch (`--batch-reference`) with an age-aware shift and scale at every location and metric (`--batch-correction`, `--batch-shift`, `--batch-df`, `--batch-sd-df`, `--batch-scale-limit`, `--batch-robust`; `batch_correction.csv` in the report), the imputed values turned back into the units of their batch, one output folder per batch. In the validation, pooling HBCD did not improve the imputation of BCP (the same with HBCD's tensor and NODDI measures, 5% worse with all its measures), so a cohort with enough scans of every age is best imputed on its own
- dmrifiberprofile - impute-profiles `--validate`: `--validate-max-share` (default 0.5) caps `--validate-scans-per-bin` at that share of the scans of a bin, `validation_by_scan.csv` gives the errors per scan for paired comparisons, `--validate-age-norms` compares the age norms. The validation was repeated with 3 seeds and 54 scans each (documentation, "Imputation validation", phase 3b); the defaults are unchanged

##### 2026-10-18 (v0.8.21)
- dmrifiberprofile - impute-profiles: new method `population`, a probabilistic PCA of the scans' deviations from their age-bin norm over all tracts and measures together, which predicts each missing value from everything the scan has, with an SD. `--fit-model` saves a model fitted on a normative cohort (with its norm), `--model` imputes another cohort with it (no `--prior-stats-dir` needed); `--components` (default 80), `--noise`, `--max-iter`, `--min-scans`, `--sd-calibration-folds`. It also fills measures a scan lacks entirely (e.g. the free-water tensor measures)
- dmrifiberprofile - impute-profiles: `--norm population` (new default with a prior or a model): the model's prediction for a scan is its norm, `siren` imputes the residuals within 4 mm of observed values and the model fills the rest. In the validation the error relative to the age-bin mean falls from 0.614 to 0.546 overall (gaps 0.39 -> 0.37, whole profiles 0.73 -> 0.64, regions 0.83 -> 0.68) and to 0.59 for a whole missing measure. `--norm age-bin` gives the 0.8.20 behaviour. The calibrated SDs of the imputed values are written to `<report-dir>/sd/` and as `mean_sd` in `imputation_summary.csv`
- dmrifiberprofile - impute-profiles `--validate`: the population model (fitted in folds by subject), a "whole measure" pattern (`--validate-measure-families`) and `validation_calibration.csv` for the SDs (documentation, "Imputation validation", phase 3)

##### 2026-10-16 (v0.8.20)
- dmrifiberprofile - EXTRACT_Profile: resuming a run into an existing output folder (e.g. after an interruption) is much faster. When a scan is done, all its profiles are stored in one file, `00_EXTRACT_Profile/subject_profiles/<id>.npz`, with their settings and input files, so a later run reads one file per scan instead of two per profile (49,680 profiles on NFS: about 160 s -> 4 s). A scan without it (interrupted, or an output of an earlier version) reuses its `.fvp` files, now read about 8 times faster. Profiles are reused under the same conditions as before (unchanged input files, tract and settings), with one log line per scan instead of one per profile
- dmrifiberprofile - EXTRACT_Profile: `cleanup` defaults to `duringProcessing` (was `noCleanup`): the `.fvp`/`.json` file of each profile is deleted once written, and every cleanup method keeps `subject_profiles`, so a later run still reuses the profiles. Set `cleanup: noCleanup` in the protocol to keep the `.fvp` files
- dmrifiberprofile - `impute-profiles` replaces `impute` (removed). It imputes the missing values of profile tables (e.g. `Profiles_Clean` of qc-profiles: blank cells and excluded profiles alike) from the observed values of the same scan, with the 3-D positions of the tract axes (`--axis-dir`): `arc-linear`, `linear`, `knn`, `siren` or `prior-mean`. With the age-bin statistics of a normative cohort (`--prior-stats-dir`) the deviations from the norm are imputed, by default with `siren` and the age-bin mean beyond 20 mm from observed values; without, `arc-linear` fills only the gaps inside profiles. Masks of the imputed cells and `imputation_summary.csv` in `<out-dir>_report`; `--validate` compares the methods on hidden observed values (validation in the documentation, "Imputation validation")
- dmrifiberprofile - qc-profiles: `--max-missing-tracts` (default 0.5): the scans missing more than this share of their tracts after the profile QC are left out of the cleaned tables and listed in `excluded_cases.csv`

##### 2026-10-16 (v0.8.19)
- dmriprep - QC_Report: with SUSCEPTIBILITY_Correct (topup), the report failed ("TypeError: unsupported operand type(s) for +: 'int' and 'NoneType'") when the number of volumes of an input image equals one of its spatial sizes (e.g. 140 volumes of a 140x140x96 image): the number of gradients of that image was not found. It is now the axis left once the three spatial axes are taken out. To rerun such a dataset, remove its `SUSCEPTIBILITY_Correct` and `QC_Report` module folders
- dmriprep - QC_Report: with SUSCEPTIBILITY_Correct, the image QC of the report ("Image QC could not be computed: expected str, bytes or os.PathLike object, not list") was skipped; it now compares the first input image with the preprocessed image. Removing the `QC_Report` folder of a finished dataset and rerunning adds it

##### 2026-10-15 (v0.8.18)
- dmrifiberprofile - EXTRACT_Profile: a property whose image column is empty for every subject of the datasheet (e.g. FWFA or NODDI without such data) stopped the run after the profiling ("Cannot save file into a non-existent directory: '.../00_EXTRACT_Profile/FWFA'"). Such a property gets no profile table, with a warning; the tables of the other properties are written as before

##### 2026-10-15 (v0.8.17)
- dmrifiberprofile - qc-registration: the preview of a session (`previews/<session>_preview.png`, written for the flagged outliers, or for every session with `--save-all-maps`) shows 4 equally spaced axial slices across the brain of the atlas, one row per slice (labelled `z=`), instead of one slice; the panels (atlas FA, DTI FA, FA diff, FA SSIM, angular error, largest blobs) are the columns, with one colorbar per column

##### 2026-10-15 (v0.8.16)
- dmriprep, dmrifiberprofile, dmriautotract: jobs started at the same time after an upgrade (e.g. `dmriprep run` on several datasets of a cluster) could stop with "TypeError: 'NoneType' object is not subscriptable" (appbase `_initialize`): the first jobs of a new version set up its configuration and rewrite `~/.niral-dti/global_variables.yml`, and a job reading the file during a rewrite found it empty. The files of `~/.niral-dti` are now written atomically, an empty or incomplete `global_variables.yml` no longer stops a job, and the questions "Use the installed FSL/DTIPlaygroundTools? [Y/n]" take the default (yes) in a job without input

##### 2026-10-15 (v0.8.15)
- dmrifiberprofile - qc-profiles: `outliers_<ref>.csv` is merged into `profile_qc_<ref>.csv`. The outlier decision of each tract and scan (`joint_frac_inside`, `joint_frac_valid` -- `frac_valid` in the old table --, `shape_r`, `is_value_outlier`, `is_shape_outlier`, `is_outlier`) is on every metric row of that tract and scan; the rows of one metric (e.g. `metric == fa`) give one row per tract and scan. A stale `outliers_<ref>.csv` in `--stats-dir` is removed. Scripts reading `outliers_<ref>.csv` need to read `profile_qc_<ref>.csv`
- Documentation: every table and column of `Profiles_Stats` is described (DMRIFiberProfile, "The tables of Profiles_Stats")

##### 2026-10-15 (v0.8.14)
- dmrifiberprofile - qc-registration: `registration_qc.csv` gives the age of each session in `--age-units`, in the column `age_<units>` (`age_months` by default), as the tables of qc-profiles do; it was `age`, in months. Scripts reading the `age` column need the new name

##### 2026-10-14 (v0.8.13)
- dmrifiberprofile - qc-profiles: the ages in the tables of `--stats-dir` (`Profiles_Stats`) are in one unit, `--age-units` (months by default, the unit of `--age-csv`), in a column named after it: `age_months` (or `age_years`, ...). `profile_qc_<ref>.csv`, `profile_qc_<ref>_clean.csv` and `outliers_<ref>.csv` had it as `age` in months; `summary_*.csv` and `excluded_cases.csv` now have it too. Scripts reading the `age` column need the new name
- dmrifiberprofile (qc-profiles, qc-registration), dmriprep DTI_Register: ages are kept as fractional months; the age table rounded them to whole months and the ages of the session names were integers. An age bin `lo-hi` holds the ages from `lo` up to, not including, `hi + 1` months (3.5 months is in `0-3m`), so whole-month ages are in the same bins as before

##### 2026-10-14 (v0.8.12)
- dmrifiberprofile - qc-profiles: `--exclude-no-age` with plots failed while drawing the excluded profiles ("TypeError: '<=' not supported between instances of 'int' and 'NoneType'"). The profiles without an age are in no age bin and are not drawn in those plots; they are listed in `excluded_cases.csv`

##### 2026-10-14 (v0.8.11)
- dmrifiberprofile - qc-profiles: `--exclude-no-age` excludes the profiles without an age (no row in `--age-csv` and no age in the column name). They are in no age bin, so they are not QC'd against the prior; with the option they are left out of the summaries and the cleaned profiles and listed in `excluded_cases.csv` with the reason `no age`. Without it they are kept, as before, and the warning naming them says that they are not QC'd

##### 2026-10-14 (v0.8.10)
- dmrifiberprofile - qc-profiles with `--prior-stats-dir`: profiles whose arc lengths differ from those of the prior (rounding, or another sampling of the tract) were compared with nothing: `r` and `frac_inside` were empty in `profile_qc_<ref>.csv`, `batch_shifts_<ref>.csv` was empty with `--envelope-batch-correct`, and no profile was flagged, without a warning. The prior is now taken at the arc lengths of the profiles: the same position up to rounding (within 1% of the prior's spacing), else interpolated linearly (a warning names those tables); positions beyond the range of the prior are not compared. A run where no profile can be compared with the prior stops with an error, and a warning counts the profiles that cannot be compared. QC results of earlier versions with empty `r` / `frac_inside` checked nothing against the prior and should be recomputed

##### 2026-10-14 (v0.8.9)
- dmriprep - batch processing of a BIDS dataset: a `bids` call with `--participant-label` / `--session-label` replaced the batch manifest by the datasets of those subjects/sessions, so `batch-status` and the `group` report no longer listed the others, and the SLURM tasks of an earlier call still in the queue failed. The manifest now keeps the datasets of the other subjects/sessions of earlier calls on the same BIDS dataset; only the selected datasets are processed. `manifest.tsv`, `skipped.tsv` and `status.tsv` are written atomically, so calls at the same time on the same output folder do not mix their contents

##### 2026-10-14 (v0.8.8)
- dmriprep - batch processing on SLURM: a second `bids`/`run-batch` call with `--slurm` on the same output folder rewrote the dataset ids (`batch/slurm_ids.txt`) that the tasks of an array still in the queue read when they start, so they processed other datasets or none. Each SLURM script now has its own `batch/slurm_ids_<time>.txt`, and a task without a dataset id stops with a message

##### 2026-10-14 (v0.8.7)
- dmriprep - batch processing: a dataset is processed by one task at a time. A task that starts while another one is processing the same dataset (e.g. a SLURM array submitted twice) stops with exit code 75 without touching it; the lock is `batch_task.lock` in the dataset folder, and the lock of a task that is gone is taken over. A local run (`--only` of a dataset that is being processed) reports it as skipped and no longer empties the `batch_log.txt` of the running task

##### 2026-10-14 (v0.8.6)
- dmriprep: a protocol with the b0 threshold as text (`baseline_threshold: '10'`) made batch processing (`bids`, `run-batch`) and `run-dir` fail while loading the image with "TypeError: '<=' not supported between instances of 'int' and 'str'"; the threshold is now read as a number

##### 2026-10-13 (v0.8.5)
- dmrifiberprofile - qc-profiles: `-o/--out-dir <folder>` writes the output folders in that folder: `--plots-dir`, `--stats-dir`, `--clean-dir` and `--clean-plots-dir` are folders in it unless they are absolute paths (e.g. `-o ProfileQC --clean-dir Profiles_Clean` writes `ProfileQC/Profiles_Stats`, `ProfileQC/Profiles_Clean` and the plot folders). Without `-o` they are written in the working directory, as before

##### 2026-10-13 (v0.8.4)
- dmrifiberprofile - qc-profiles: the tables of the QC go to a new folder, `--stats-dir` (default `Profiles_Stats`), instead of the plot folders: the whole-tract summaries of the cleaned data (`summary_mean.csv`, `summary_median.csv`) and of all the profiles before the outliers are removed (now `summary_mean_all.csv`, `summary_median_all.csv`), `excluded_cases.csv`, `outliers_mean.csv`, `profile_qc_mean.csv` and, on the cleaned data, `profile_qc_mean_clean.csv` (`mean`: `--corr-reference`), and `batch_shifts_mean.csv`. `--plots-dir` and `--clean-plots-dir` hold only the plots. Scripts that read these tables from the plot folders need the new location

##### 2026-10-07 (v0.8.3)
- dmriprep - batch processing (`bids`, `run-batch`): an `--only` value that is not a dataset id of the batch (e.g. a subject label) is an error naming it and the dataset ids it is the start of, and pointing to `--participant-label` / `--session-label`; it was reported as "Nothing to process (all datasets are done)". Batch errors are shown as a message, without a traceback
- dmriprep - batch processing: `--dry-run` with `--slurm` or `--slurm-submit` warns that no SLURM script was written and nothing was submitted
- PyPI: the project page shows the README as the description

##### 2026-10-06 (v0.8.2)
- dmrifiberprofile - profile QC: no more pandas FutureWarning ("Not prepending group keys to the result index of transform-like apply"); the results are unchanged
- Martin Styner is credited as main developer in the --help text of all command line tools, the README, the source file headers and the package metadata (author and author email on PyPI)

##### 2026-09-24 (v0.8.1)
- Documentation only; the code is the same as 0.8.0
- README: restructured (one intro naming the tools that ship, installation, a section per tool, project information); the change log moved to CHANGELOG.md, the dependency list that was several major versions behind now points at setup.py and requirements.txt, and the unmaintained dtiplayground-native / dmriprep-ui are no longer documented
- Documentation: a reference page for every module and option of dmriprep and dmrifiberprofile (19 modules, 133 options), generated from the module definitions at build time, so a new module or option is documented by the next build
- Documentation: the readthedocs pages describe what was added in 0.7.23 - 0.8.0 (rerunning, denoising and Gibbs ringing removal, the age appropriate registration target, the QC outputs, and the analysis commands of dmrifiberprofile, which were not documented at all); the build configuration asked for a python and an OS image readthedocs has dropped
- Documentation: built and published from the repository to https://niraluser.github.io/DTIPlayground/ on every change, with warnings failing the build
- The sdists of 0.7.26 - 0.8.0 carried three CSV files of a test run (StatsPlots_Clean) at their root; they are gone, and the folders those commands write by default are ignored

##### 2026-09-24 (v0.8.0)
- The same code as 0.7.30; the minor version marks the QC work of the 0.7.24 - 0.7.30 releases:
- dmriprep - QC_Report: image QC of the raw input and of the preprocessed image (neighboring DWI correlation, bad slices, b-table fiber coherence index), in the report, the QC_Report CSV and the batch QC table
- dmriprep - EDDYMOTION_Correct: the original gradient indexes survive eddy, so the per volume QC tables, the report labels and the gradients excluded afterwards refer to the input of the pipeline
- dmrifiberprofile - qc-profiles: reads the profiles of a run (00_EXTRACT_Profile) as well as gathered tables, and finds the prior stats of either; the locations sampled outside the brain are read as missing on every metric and written empty in the cleaned tables; a profile with less than --min-valid-frac (0.75) of its positions left is an outlier
- Ages come from one table of the cohort in qc-registration (--age-csv), qc-profiles (--age-csv) and the DTI_Register module of dmriprep (ageCSV), with the same columns, units and lookup order

##### 2026-09-24 (v0.7.30)
- dmrifiberprofile - qc-profiles: the age of a profile can come from a table of the cohort (--age-csv, with --age-column and --age-units), the same table as `qc-registration --age-csv` and the ageCSV of DTI_Register, for cohorts whose session names don't carry the age; --age-regex replaces the pattern read from the column names, and the run reports where the ages came from and which profiles have none

##### 2026-09-24 (v0.7.29)
- dmriprep - DTI_Register: the age that picks the bin of the normative model can come from a table of the cohort (protocol ageCSV, with ageColumn and ageUnits), the same table as `dmrifiberprofile qc-registration --age-csv`, for cohorts whose session names don't carry the age; the order is the protocol age, then the table, then ageRegex on the path

##### 2026-09-24 (v0.7.28)
- dmrifiberprofile - qc-profiles: --prior-stats-dir also finds the age bin stats of a run (`<metric>/<tract>_<metric>_agebinstats.csv`, the metric spelled as the run writes it); before, only the gathered layout was found and the profile QC silently skipped every table of such a folder

##### 2026-09-23 (v0.7.27)
- dmrifiberprofile - qc-profiles: --min-valid-frac defaults to 0.75 (was 0.5), so a profile that lost a quarter of its positions to locations outside the brain or to missing values is flagged

##### 2026-09-23 (v0.7.26)
- dmrifiberprofile - qc-profiles: with --clean-dir, the cells at the locations sampled outside the brain are written empty in the cleaned tables (on every metric of that tract and case) instead of keeping the zeros the QC ignored

##### 2026-09-23 (v0.7.25)
- dmrifiberprofile - qc-profiles: a profile location that a metric which cannot be 0 in tissue (FA, MD, RD, AD, NDI, ODI, ...) reports as 0 was sampled outside the brain mask, and is read as missing on every metric of that tract and case (--zero-valid-metrics, default FWF, where 0 is a valid measurement; --keep-outside-brain keeps them). Before, such a 0 counted as a measurement, and in a normative set it lowered the mean and widened the envelope
- dmrifiberprofile - qc-profiles: a profile with less than --min-valid-frac of its positions left is an outlier; before, a profile that was missing everywhere passed as clean because every comparison with it is undefined

##### 2026-09-23 (v0.7.24)
- dmriprep - QC_Report: image QC of the raw input and of the preprocessed image (IMAGE_QC.tsv, IMAGE_ndc.tsv, figure): neighboring DWI correlation (NDC, per shell), bad slices (corrupted slices and signal dropouts) and the fiber coherence index of the b-table, which names the b-vector axis whose sign would raise it; protocol options imageQC and bTableCheck
- dmriprep - QC_Report CSV and batch QC table include these numbers (raw_ / qced_); the batch report marks a low neighboring DWI correlation and many bad slices
- dmriprep - EDDYMOTION_Correct: the original gradient indexes were renumbered after eddy, so the original_index of EDDY_motion.tsv and DTI_fit.tsv, the labels of the QC report and the gradients excluded by a later module did not refer to the input of the pipeline once a volume had been excluded before eddy
- dmriprep - MANUAL_Exclude: the listed (original) indexes are logged with the volume they are at in the image, with a warning when an earlier module already excluded volumes or a listed one is gone
- dmrifiberprofile - qc-profiles: --profiles-dir also takes the profiles of a run as EXTRACT_Profile writes them (00_EXTRACT_Profile/<metric>/<tract>_<metric>.csv, either orientation), so gather is not needed to QC a single run; before, its tables were read as one tract named after the metric

##### 2026-09-19 (v0.7.23)
- dmriprep - DWI_Denoise: denoising with DIPY, MP-PCA (default, automatic patch size as QSIPrep) or Patch2Self; noise level map (MP-PCA) or residual map (Patch2Self), DENOISE_QC.tsv and a before/after figure
- dmriprep - GIBBS_Correct: Gibbs ringing removal with DIPY (full Fourier acquisitions), GIBBS_QC.tsv and a before/after figure. Neither module is in the default pipeline: put them first
- dmriprep - EDDYMOTION_Correct: per volume motion (EDDY_motion.tsv: framewise displacement, translations, rotations, outlier slices) and summary (EDDY_QC.tsv: mean/max FD, maximum motion, outlier slices, b=0 SNR and CNR per shell from eddy --cnr_maps, now also reported by eddy_quad); the RMS movement counts are relative to the previous volume (the report said the first)
- dmriprep - DTI_Estimate: tensor fit QC (DTI_fit.tsv, DTI_fit_QC.tsv): R2 and correlation of each volume with the tensor prediction, poorly fitted slices, carpet plot in the QC report
- dmriprep - QC_Report CSV and batch QC table include these summaries; the batch report marks unusual motion, outlier or poorly fitted slices and low fit R2
- dmriprep - QC_Report CSV: original_number_of_gradients was wrong when the result of the first module was reused

##### 2026-09-19 (v0.7.22)
- dmrifiberprofile: `run --atlas <folder>`; without tracts (e.g. without a protocol file) all the tracts of the atlas are profiled
- dmrifiberprofile - EXTRACT_Profile: supportBandwidth defaults to 3 mm (was 1 mm); cleanup defaults to noCleanup, and the profiles of a previous run are reused only if their settings and input files are unchanged (before, a changed bandwidth or reprocessed image could reuse stale profiles)
- dmrifiberprofile: the datasheet detection follows symbolically linked folders

##### 2026-09-19 (v0.7.21)
- dmrifiberprofile: `run -i <folder>` detects the datasheet from the files below the folder (case id: the part of the file names before `_dwi`; tensor and displacement field in native space, or registered tensor in atlas space, and the maps of the other properties), with an error listing the known file names when no scan matches; `make-datasheet` writes the detected datasheet only

##### 2026-09-19 (v0.7.20)
- dmriprep - batch processing: `dmriprep bids <bids_dir> <output_dir> participant|group` (BIDS-App interface; single runs, or pairs of runs with opposite phase encoding with the phase encoding axis and readout time of the sidecars for SUSCEPTIBILITY_Correct) and `dmriprep run-batch -m <datasheet>`; protocols per acquisition (`-p PATTERN=protocol.yml`) or default protocols (`-d`); local (`-j`) or SLURM job array (`--slurm`) execution; resuming, `batch-status`, cohort QC report and dmrifiberprofile datasheet (`group` / `batch-report`)
- dmriprep: the default pipeline of two images includes SUSCEPTIBILITY_Correct before EDDYMOTION_Correct
- dmriprep - SUSCEPTIBILITY_Correct: topup is recomputed when its inputs (b0s, acqp, configuration) changed; the outputs of a previous run were reused even with other parameters or image order

##### 2026-09-19 (v0.7.19)
- dmriprep - BRAIN_Mask: method hdbet, HD-BET deep learning brain extraction (Isensee et al. 2019) of the average b0 through the hd-bet command (install it in a separate Python environment and set hdbetPath; GPU if available); options hdbetDevice, hdbetTTA, hdbetPath
- dmriprep - BRAIN_Mask: method medianOtsu, dipy's median_otsu of the average b0 (no additional software); options medianOtsuRadius, medianOtsuNumpass, medianOtsuDilate
- relative input paths work on the first run after a version change (the initialization of the local configuration no longer changes the working directory)

##### 2026-09-19 (v0.7.18)
- dmriprep - BRAIN_Mask: method synthstrip, SynthStrip deep learning brain extraction (Hoopes et al. 2022) of the axial diffusivity (synthstripInput ad, default) or the average b0 (b0), with FreeSurfer's mri_synthstrip if found, otherwise a built-in torch version (identical masks; model weights downloaded on first use); options synthstripBorder, synthstripNoCSF, synthstripImplementation, synthstripPath

##### 2026-09-18 (v0.7.17)
- dmriprep - BRAIN_Mask: betFractionalThreshold sets the fractional intensity threshold of FSL bet (-f, default 0.5)

##### 2026-09-18 (v0.7.16)
- dmrifiberprofile - qc-registration: finds the outputs of the dmriprep DTI_Register module (<scan>_DTI_Registered.nrrd, <scan>_Registered_<METRIC>.nii.gz, in any folder below the data folder) besides AtlasReg/*_Deformed*; missing FA/MD/AD/RD maps are computed from the registered tensor

##### 2026-09-18 (v0.7.15)
- dmriprep - MULTI_SHELL_Estimate: DKI/MSDKI/FWDTI tensors were invalid (5D) NRRDs and the MSDKI kurtosis tensor was empty; new full DKI model (MK, AK, RK, MKT, KFA, kurtosis tensor); FWDTI saves the free water fraction; AMICO NODDI failed and now fits the output of the previous modules (NIfTI or NRRD input); mrtrix3 dwi2adc fixed; IVIM D* output renamed DSTAR

##### 2026-09-18 (v0.7.14)
- dmrifiberprofile - qc-registration: tensor directions in physical space from the NRRD headers; --tensor-flip uses the corrections of detect-tensor-flip (flips, voxel frame); every subject is checked on its own (TENSOR_frame_best, TENSOR_frame_gain_deg, warning when another correction fits the atlas better)

##### 2026-09-18 (v0.7.13)
- dmriprep - DTI_Estimate: dipy wrote an invalid (5D) tensor NRRD; dtiestim tensors were in the voxel frame (wrong on oblique or non-LPS grids), now rotated into the image space
- dmriprep - NIfTI images: geometry (oblique space directions, origin) and bvecs (FSL convention) are read and written correctly; results from NIfTI input, dtiestim on oblique grids and EDDYMOTION_Correct (bvecs given to eddy) of earlier versions should be recomputed (--overwrite)
- dmriprep - BASELINE_Average no longer fails when saving the gradients
- dmriprep - QC_Report labels the QCed DWIs with their original gradient index and keeps its full report.md

##### 2026-09-18 (v0.7.12)
- dmriprep - QC_Report CSV: original_number_of_gradients held the remaining count (now the count before the first module, plus a remaining_number_of_gradients column), number_of_excluded_gradients counts the exclusions of all modules (before only SLICE_Check and INTERLACE_Check), image_name is the input image
- dmrifiberprofile - qc-profiles uses remaining_number_of_gradients when present

##### 2026-09-18 (v0.7.11)
- dmriprep - rerunning into an existing output directory recomputes the modules whose protocol or command line global variables changed (stored in settings.yml), and the following ones; run / run-dir --overwrite recompute all modules
- dmriprep - global variables given with -g take precedence over those stored by a previous run
- dmriprep - DTI_Register: a tensor given as input image takes precedence over dti_path

##### 2026-09-18 (v0.7.10)
- dmrifiberprofile - flip-tensor --voxel-frame and detect-tensor-flip handle tensors whose components are in the frame of the voxel axes (estimated in voxel coordinates, header with another measurement frame): on oblique grids a rotation that no flip corrects
- dmriprep - DTI_Register: tensorFlip / tensor_flip accepts voxel (and voxel,<axes>); auto chooses among the flips in the header frame and in the voxel frame

##### 2026-09-18 (v0.7.9)
- dmrifiberprofile - detect-tensor-flip: finds the flip of the tensor frame (all combinations of x, y, z) that orients a DTI correctly, by the coherence of the principal directions along the tracts and their agreement with a reference tensor (registered, or with an affine transform)
- dmriprep - DTI_Register: tensorFlip / global variable tensor_flip (none, auto or axes) detects and applies a flip of the tensor frame before the registration

##### 2026-09-18 (v0.7.8)
- dmriprep - DTI_Register registers a diffusion tensor given as the input image (-i) directly, so a standalone run no longer needs -g dti_path
- requires dmri-amico>=2.1.1: version 2.1.0 imports pkg_resources, which newer setuptools no longer provide (ModuleNotFoundError: No module named 'pkg_resources')

##### 2026-09-17 (v0.7.7)
- dmriprep - global variables given on the command line (run -g key value ...) reach the modules again; they were discarded when the pipeline was created
- dmriprep - DTI_Register: reference image, normative model and age can be given as global variables (reference_dti, reference_normative_model, age), so the module runs with default protocols from one command line

##### 2026-09-17 (v0.7.6)
- dmriprep - DTI_Register: with a normative model of the reference atlas (referenceNormativeModel), the DTI is registered to the mean tensor of the age bin of the subject (age / ageRegex), so the registration target is age appropriate

##### 2026-09-17 (v0.7.5)
- dmriprep - DTI_Register: the displacement field is applied to all diffusion metrics in the folder of the input DTI (tensor images log-Euclidean with reorientation, scalar images linearly; options registerMetrics, metricExclude)

##### 2026-09-17 (v0.7.4)
- dmriprep - DTI_Register: defaults of the FiberAnalysis pipeline (ANTS iterations 100x50x20, CC radius 2, Gaussian sigma 1, transformation step 0.25, histogram matching, FA with abs tensor correction); initial affine computed with BRAINSFit (Rigid,Affine, center of head, sampling fraction 0.5, all configurable), read from a file, or none; WarpImageMultiTransform of the configured ANTs is used

##### 2026-09-17 (v0.7.3)
- dmrifiberprofile - EXTRACT_Profile: the fibers of each subject with the sampled values (one VTK file per subject, property and tract) are only written with the new option writeFiberFiles (default false); the profiles are unchanged

##### 2026-09-17 (v0.7.2)
- dmrifiberprofile - qc-registration --build-normative: per age bin also the mean/std/count images of every deformed metric map of the reference scans (FA, MD, RD, AD, ...) and the log-Euclidean mean tensor (DTI_mean.nrrd)

##### 2026-09-17 (v0.7.1)
- dmrifiberprofile - EXTRACT_Profile: with a DTI input, <prefix>FA, MD, AD, RD are computed from the tensors of the column mapped as '<prefix> DTI Image' (e.g. FWFA from free-water corrected tensors), other properties are sampled from their own image in the same run; an empty datasheet cell leaves that property out for the subject
- examples/normative_profiles - protocol, datasheet and datasheet script to compute the normative profiles of an atlas, sampling native tensors and maps with the deformation field of each scan

##### 2026-09-17 (v0.7.0)
- dmrifiberprofile - fiber profile analysis and QC tools (from FiberProfileAnalysis): flip-tensor, parametrize-fibers, compute-axis, gather, impute, qc-registration, qc-profiles; new dependencies torch, matplotlib, scikit-image, scikit-learn, scipy
- dmrifiberprofile - parametrize-fibers replaces dtitractstat -f: parametrized fibers store the arc lengths computed like EXTRACT_Profile
- dmrifiberprofile - EXTRACT_Profile option arcLength: stored arc lengths of parametrized tracts are used by default (computed for tracts without); compute-axis uses them too (--arc-source auto). Fibers parametrized by the C++ tools store different arc lengths and should be re-parametrized
- dmrifiberprofile - exits with the return code of the command; no crash when the configuration directory doesn't exist yet

##### 2026-09-16 (v0.6.0)
- dmrifiberprofile - fiber profile extraction reimplemented in Python (dtiplayground.dmri.common.fibers); fiberprocess, FiberPostProcess and dtitractstat are no longer needed
- dmrifiberprofile - DTI input: tensors are interpolated along the fibers (log-Euclidean by default, or linear as fiberprocess) and FA, MD, AD, RD computed from them; dtiprocess is no longer needed
- dmrifiberprofile - bugs of the C++ tools fixed, which changes profile values: scalar values assigned to the wrong fibers after removing fibers that don't cross the plane, arc length starting at a cosine, imprecise plane normal, 'median' plane crash, first subject processed with different options, empty parameterized fiber file, mask and noNaN options
- dmrifiberprofile - all subjects share the same arc length samples (multiples of the step size from the plane); points with NaN values are ignored; runs no longer fail at the end
- dmriprep - EDDYMOTION_Correct / SUSCEPTIBILITY_Correct: --nthr and --b_range only passed to FSL versions that support them (FSL 6.0.3 failed); new bRange option
- dmriprep - BRAIN_Tractography: reference tract voxelized in Python (failed with DWI input); pkg_resources removed
- dmriprep - thread count from the protocol, run-dir output base name, fractional b0 threshold
- dtiplayground - dependency version ranges (numpy < 2), Python 3.9 - 3.12, vtk dependency; Docker image on ubuntu 22.04; docker-compose rewritten

##### 2023-02-23
- dmriplaygroundlabs - Modern Web UI
- dmriplayground - installation, bug fixed
- dmriprep - minor bug fixed, antspynet removed
- dmriatlas - bug fixed, added directory build mode ($ dmriatlas build-dir [dir])

##### 2022-11-10
- dmriplayground - refactored, local-server mode enabled
- dmriprep - refactored
- dmriatlas - refactored

##### 2022-10-13
- dmriplayground - executable name dpg changed to dmriplayground (dtiplaground lab)
- dmriprep - minor bug fixed
- dmriatlas - minor bug fixed in using BRAINS (parameter error)
- dmriatlas - cropping image bug fixed
- dmriatlas - issue of external software : DTIReg doesn't generate inverse deformation field if BRAINS is selected

##### 2022-10-08

- dtiplayground - dpg server development initiated
- dtiplayground - readthedocs added [ReadTheDocs](https://dtiplayground.readthedocs.io)
- dtiplayground - official dockerhub repository [DTIPlayground](https://hub.docker.com/r/niraluser/dtiplayground)
- dmriprep - BRAIN_Tractography bug fixed

##### 2022-09-22
- dmriprep - Measurement frame bug fixed (inversion of measurement frame applied)
- dmriprep - BRAIN_Tractography_v2 : partial tractography with reference dti. Registration added

##### 2022-09-13
- dmriprep - v0.4.3b8
- dmriprep - Bug fixed : Affine matrix transposition bug fixed
- dmriprep - Memory usage: redundancy and inefficient memory management has been improved
- dmriprep - Dependency removal: fury is removed from dependency
- dmriprep - DTIPlayground tools installation without compile

##### 2022-08-19
- dmriprep - v0.4.1 Release
- dmriautotract - Initialized
- dmrifiberprofile - Initialized
- dmriatlas - name changed

##### 2022-08-16
- dmriprep - dwi module moved to common namespace (dtiplayground.dmri.common.dwi)

##### 2022-08-12
- dmriprep - add BRAIN_Tractography, DTI_Register and SINGLETRACT_Process in UI

##### 2022-08-11 (0.3.8b4)
- dmriprep - Bug fixed : Conversion between NRRD and NIFTI now includes space direction conversion as well as measurement frame
- dmriprep - Bug fixed : B value rounding issue resolved

##### 2022-08-10 (0.3.8b3)
- dmriprep - **New Module** BRAIN_Tractography module for generating a tractogram of the whole brain using DIPY

##### 2022-07-22
- dmriprep - Remove option to use ANTsPyNet in BRAIN_Mask module

##### 2022-07-08
- dmriprep - update QC_Report, pdf and csv outputs directly in output directory

##### 2022-07-06
- dmriprep - **New Module** DTI_Register module added for DTI registration (for tractography), it uses DTIReg with ANTS
- dmriprep - software path related enhancement, each module can access to software path information more intuitively using self.softwares variable
- dmriprep - yaml.dump replaced by yaml.safe_dump for potential exception handling

##### 2022-06-19
- dmriprep - module commands added. add-module, remove-module
- dmriprep - FSL installation
- dmriprep - global variables in .niral-dti directory storing global information such as FSL/DTIPlaygroundTools paths

##### 2022-06-17
- dmriprep - installation of dtiplayground tools
- dmriprep - software path generation modified for the tools

##### 2022-06-07
- dmriprep - Change EDDYMOTION_Correction parameters

##### 2022-06-03
- dmriprep - Bug fix in UI (Exclude gradients module with manual selection)

##### 2022-01-26
- dmriprep - Minor bug fix (conversion related)
- dmriprep - Intermediary files can be exported during computation (in module level)

##### 2021-12-10
- dmriprep **New Module** MANUAL_Exclude module added. It is a simple utility module that can exclude gradient volumes from an image with gradient indices from user input via protocols file.

##### 2021-12-08
- dmriprep - **New Module** DTI_Estimate module added with limited capability (only dtiestim is enabled)
- dmriprep - new option --no-output-image, if it's on, there will be no QCed outputfile (only use when there should be no output file. e.g. utilities such as BRAIN_Mask, DTI_Estimate)
- dmriprep - Intermediary files can be saved in output directory with user-specified postfix. e.g. (Module).addOutputFile(sourcefile, postfix). These stored files will be copied into project directory with filename changed with postfix.

##### 2021-11-10
- dmriprep - Singularity setup in slurm cluster
- dmriprep - removed system logging
- dmriprep - Nifti affine matrix orientation problem fixed.

##### 2021-09-02
- dmriprep - Only modules listed in the protocols will be loaded.
- dmriprep - BRAIN_Mask module added (use antspynet, fsl bet), only single file modalities (t2,fa) are available.
- dmriprep - Image orientation between Nrrd and Nifti issue are mostly cleared, however 4d Nifti in Slicer doesn't work properly. Need to look into the issue

##### 2021-08-24
- dmriprep - AntsPyNet library added for brain masking
- dmriprep - BRAIN_Mask module development initiated 

##### 2021-08-12
- dmriprep : change directory name for the merged output to 'combined' from 'consolidated'
- dmriprep : configuration directory will be provided to the protocol and submodules for reading configurations.
- dmriprep : threading issue is addressed. --num-threads will cap the maximum number of threads to be used in the process

##### 2021-07-15

- dmriprep : --num-threads option is added for users to control the resource allocation. 
- dmriprep : FSL wrapping 
- dmriprep : Eddymotion/susceptibility correction implemented with 2 modules (SUSCEPTIBILITY_Correct, EDDYMOTION_Correct)
- dmriprep : Multi image input is implemented for susceptibility correction (if susceptibility correction module is not in the protocol, the input images will be QCed independently)

##### 2021-06-8
- dmriprep : Multi input enabled both for multi processing and multi-input modules (such as susceptibility correction).

##### 2021-05-20
- dtiatlasbuilder : Threading bug fixed.
- dtiatlasbuilder : 1st refactoring is finished. 

##### 2021-05-14
- dtiatlasbuilder : ported to python3, refactoring

##### 2021-04-21
- dmriprep : Baseline average implemented (DirectAverage, BaselineOptimized)
- dmriprep : Optionalized pipeline implemented 
- dmriprep : dmriprep cli implemented
- dmriprep : initial configuration directory management (default $HOME/.niral-dti/dmriprep)
- dmriprep : Minor bug fixed

##### 2021-04-18
- dmriprep : Slicewise check implemented
- dmriprep : Interlace check implemented
- dmriprep : Continuation from stopped point has been implemented , but if image itself is deformed it won't work. It only has ability to track exclusion of gradients yet.
- dmriprep : Colored output is enabled with the logger. (dmriprep.Color.WARNING, dmriprep.Color.OK ... thingks like that look in __init__.py of dmriprep module)

##### 2021-04-15
- dmriprep : Sequential Pipelining implemented

##### 2021-04-09
- dmriprep : New protocol format (YAML)
- dmriprep : New protocol template (YAML)

##### 2021-04-01
- dmriprep : Deveopement initiated
