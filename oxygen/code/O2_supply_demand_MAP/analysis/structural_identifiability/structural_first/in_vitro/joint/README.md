# Conditional joint culture analysis with flow cytometry

This directory contains every project source used to build the native model, freeze input records, fit the profiles, verify the structural certificates, and draw the result figures. A copy can be run outside the checkout. External paths supplied to the entry point contain experimental records and archived numerical tables. The programs do not source, execute or import project code from those paths.

## Inputs and software

- The synthetic-identifiability **archive directory** holds the frozen experimental graph, readout manifest, historical V4 profiles and witnesses, fitted reference vector and the sample-level flow collection workbook. The archived profiles serve as baseline evidence and possible optimization starts.
- The **figure-source directory** is the iteration5 Figure 1 `source_raw` directory. The freeze uses its sample curves and passage register. The separate production CSV supplies the corresponding 200-bin density curves.
- Build with a C++17 compiler. The native library requires the C++ standard library. Run the numerical stages with Python 3.12, NumPy 2.2.6, SciPy 1.15.3 and python-flint 0.8.0. The preparation stage uses openpyxl. Set `PYTHON` and optionally `EXCEL_PYTHON` to the chosen interpreters. A separately installed scientific package is an environment dependency.
- Use a new output run directory for a new analysis. The source checkout and the input records can both be read-only. Set the BLAS/OpenMP thread pools to one per process. Four local workers process separate mechanism grids by default.

## Reproduction

Run these commands from a stand-alone copy of this directory. The four shell variables refer to data paths chosen by the caller.

```sh
./run.sh freeze "$ARCHIVE" "$FIGURE_SOURCE" "$FLOW_GRID_CSV" "$RUN/inputs"
./run.sh build "$RUN"
./run.sh validate "$RUN"
./run.sh structure "$RUN" freeze --archive "$ARCHIVE"
./run.sh structure "$RUN" original
./run.sh structure "$RUN" second
./run.sh structure "$RUN" verify
./run.sh fit "$RUN" 16
./run.sh audit "$RUN" 16
./run.sh fit "$RUN" 20
./run.sh audit "$RUN" 20
./run.sh weights "$RUN" 16
./run.sh weights "$RUN" 20
"$PYTHON" -B local_check.py "$RUN" 16
"$PYTHON" -B local_check.py "$RUN" 20
./run.sh calendar "$RUN" "$CALENDAR_SVG"
./run.sh report "$RUN"
```

To run from the frozen bundle, copy the input and structural input folders. For verification alone, also copy the two structure folders containing the interval minors. The isolation test builds a temporary copy with access to the original project forbidden during validation.

```sh
"$PYTHON" -B isolated_test.py "$RUN" --forbid "$ORIGINAL_CHECKOUT"
./run.sh seal "$RUN" "$CALENDAR_SVG"
```

## Model and objectives

Follow the two founder backgrounds, the recorded oxygen and donation schedule, 225 count harvests, 195 death-classification fractions and six metaphase harvests (104 cells). Counts mean corrected visible-object estimates. Seeding counts and 110 historical donor-supply inequalities enter as experimental conditioning. The four added A7K branches inherit the specified donor composition. Count residuals follow the V4 within-passage AR law; the death mean is conditional on the count residual and is evaluated with the beta-binomial; metaphase counts use the chromosome distribution. The count residual scale is profiled analytically. The joint practical fit reoptimizes all 14 mechanisms and seven active observation coordinates subject to each profile constraint. These are the two shared visible-stock weights, count autocorrelation, classifier log-odds shift, count-residual loading, missegregation-stock classification share and log concentration. The empirical root compositions are fixed for the strict-inheritance fit.

Flow is evaluated at the last dated harvest of the corresponding passage before splitting. Sixteen passage assignments have a downstream donor citation. Four additional assignments are a separate sensitivity analysis. Predict the processed G0/G1 ploidy density by projecting the normalized live chromosome state to 200 positions from 0.5 to 8.5, with Gaussian centers at chromosome count / 22. The common bandwidth is the greater of twice the measured grid spacing and 1/22. Normalize on the measured grid. For scoring, floor the predicted density at 1e-12, then use observed-density-weighted log loss relative to the observed entropy. Each sample contributes one curve. Half/double sensitivities change the curve weight and reoptimize both unrestricted and restricted parameters.

Profile points are comparable to V4 at the same fixed natural values. Each arm has its own baseline. Enforce literal zero at the two registered mechanism nulls and remove the inactive companion direction. The finite-search verification requires a feasible replay, a normalized KKT residual at most 0.22, and agreement within 0.10 score units from materially separated starts. Raw starts, endpoints, objective components, active faces and donor margins are retained. Runs include reverse neighbor continuation, archived feasible endpoints and alternate starts. Eight low division-rate grid values violate the data-independent cell-supply envelope for the fixed design. Any lower restricted score releases an additional unrestricted search. Results below the cross-design reporting resolution are distinguished from differences that survive refitting. This composite score has no transferred confidence threshold.

## Structural certificates

The structural question concerns the noise-free observation map at the registered calendar and witnesses. The free-root calculation isolates a single 2N founder block and three linked flow harvests, retaining all 132 simplex tangent directions for that root, four structural observation coordinates, and 14 mechanism directions. Other root columns are zero on these rows. Counts and death reference coordinates are smooth invertible reparameterizations of the corresponding observation means conditional on their joint law. Positivity, pruning branches and historical supply are checked in outward-rounded arithmetic. The flow Gaussian projection is injective on normalized latent compositions for fixed known width and calibration. The proof and the full selected dyadic interval matrices are described in the report and the two witness directories. A certificate establishes local rank at that witness. Profile effects are evaluated separately on the experimental data.

## Outputs

- `REPORT.md`, `parameter_constraints.tsv` and `matched_profiles.tsv` give the mechanism-level conclusions and the underlying points. `mechanism_profiles.svg` shows all 14 profiles. The observation-source SVG can be placed directly in the results directory.
- `structural_comparison.tsv` separates free and strict starting mixtures. Each witness has an archived 150-by-150 matrix, labels, branch diagnostics, inverse residual and an independent certificate-verification receipt.
- `F16_w1/holdout_receipt.tsv` freezes the four withheld conditional predictions before the F20 fit. The complete predicted and observed mass functions are in each arm's predictions table.
- `validation.tsv`, `isolated_validation.tsv` and `isolation.tsv` document the input, score, gradient and isolated-build checks. Each primary arm's replay and local-direction tables document numerical checks. Half/double weight folders contain separate optimizations and point-specific classifications.
- All generated project artifacts are written to the passed-in results paths. Sources, input hashes and curve-to-harvest evidence are plain-text tables.

## V7 four-readout support calibration

Use the completed 16-flow analysis as the source. The bootstrap conditions on the measured G0/G1 density curves, donor calendar, count and classification event keys, eligible denominators and chromosome specimen sizes. Each draw generates log counts, death classifications conditional on the simulated counts and chromosome histograms under the restricted four-readout fit. Both refits use the same draw and the 16 fixed flow curves at unit weight. Exact-zero fits leave the inactive companion direction out of the restricted optimization.

For a Slurm handoff, close the active local controller after a sealed batch and stage the frozen analysis, the support checkpoint and its V7 report dependencies. Rebuild the native library from this directory instead of transferring the macOS binary. The Slurm entry point expects the layout `code/`, `logs/`, `venv/` and `results/synthetic_identifiability/` under its first argument. The environment uses Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Pass the sealed local batch number as the second argument.

```sh
sbatch --qos=xxlarge --output="$HANDOFF/logs/slurm-%j.out" \
  "$HANDOFF/code/run_hpc_support.sh" "$HANDOFF" "$SEALED_BATCH"
```

The job verifies the frozen inputs, independent baseline replay and representative saved pairs before advancing. Transfer the exact measured-flow mass as `build/flow_mass.npy` with its input and array hashes in `build/flow_mass_receipt.tsv` to preserve the archived flow hash across platforms. The job uses four single-threaded workers and preserves the existing calibration gates. A Slurm time-limit warning requests a checkpoint and requeues the same job after committed pairs have been saved.

```sh
./run.sh bootstrap-support "$RUN" "$SUPPORT"
./run.sh endpoint-support "$RUN" "$SUPPORT" --advance
./run.sh support-report "$RUN" "$SUPPORT" "$V7_HTML"
```

The support run stores 199 frozen seed inputs per anchor and verifies the first 25 before a full release. Each optimizer arm requires two materially distinct qualified starts within 0.02 score units of its feasible floor. Selected and feasible-floor objective rises must both satisfy nesting. Bound and Monte Carlo uncertainty calculations include unresolved or unrun draws. Endpoint brackets refer to the sampled component around the estimate and use a 0.02 target in registered coordinates. Reentry, numerical and model-domain gaps, and points with inconclusive Monte Carlo evidence remain visible in the table.

The HTML title and sections follow V1's count-based question through the full four-readout fit. The four additional flow curves remain in the appendix. The figures are embedded, and evidence links resolve within the results tree.

## V7 one-parameter prediction sensitivity

The separate sensitivity job uses the frozen 16-flow joint best fit. It changes only the target mechanism in normalized and native coordinates. The observation maps, other parameters, founder mixtures and experimental calendar stay fixed. The baseline and two exact-zero pilots gate the full scan. The forward-evaluation receipt counts donor-supply calls and observation prediction calls separately, and includes the reserved allowance for any previous attempt.

```sh
sbatch --account="$ACCOUNT" --partition=red --qos=xxlarge \
  "$CODE/run_sensitivity_red.sh" "$RED_V7_ROOT" "$CODE" "$SENSITIVITY"
python -B prediction_sensitivity_figures.py "$SENSITIVITY" "$RUN/F16_w1/baseline/best.tsv"
./run.sh support-report "$RUN" "$PUBLISHED_SUPPORT" "$V7_HTML" \
  --published-support --sensitivity "$SENSITIVITY"
```

`PUBLISHED_SUPPORT` is a checksum-verified copy of the endpoint tables and report evidence from a completed publication checkpoint. The read-only report option lets the sensitivity chapter be rendered from that copy while a separate Slurm job continues calibrating intervals.

`ranges.tsv` records the verified sampled component around the reference for each readout and their intersection, using half, primary and double tolerances. The next sampled value and the reason for stopping remain in the table. `sample_changes.tsv.gz` reports signed relative count changes, signed absolute death-probability changes and total variation distances for the full karyotype and flow distributions. `sample_index.tsv` records anonymized sample codes with cohort, passage code, oxygen and model day. `matched_comparison.tsv` compares the fixed-other-parameter sweep with forward replay of archived refitted vectors. The sensitivity budget covers forward evaluations and leaves the bootstrap calibration unchanged.

## Refining the V7 prediction tolerance ranges

Pass the original, complete sensitivity result directory to the refinement job. It verifies the baseline and sample hashes, reuses the archived probes, and verifies fitted-domain endpoints from the archived ledger. The refinement first probes the six original donor-supply brackets, then the 14 original prediction-tolerance brackets. Both use 0.001 in registered coordinates. A feasible point outside the prediction tolerances can expose a prediction boundary inside the original donor-supply bracket. In that case the job preserves separate brackets for prediction tolerance and donor supply. Competing readout crossings or sampled reentry inside an original bracket release the conditional reserve to target 0.0005. The 1,011 additional-call allocation includes donor-supply checks and prediction evaluations.

```sh
sbatch --account="$ACCOUNT" --partition=red --qos=xxlarge \
  "$CODE/run_sensitivity_refinement_red.sh" "$RED_V7_ROOT" "$CODE" "$SENSITIVITY" "$REFINED"
python -B prediction_sensitivity_figures.py "$REFINED" "$RUN/F16_w1/baseline/best.tsv"
./run.sh support-report "$RUN" "$PUBLISHED_SUPPORT" "$V7_HTML" \
  --published-support --sensitivity "$REFINED"
```

`refinement_before_after.tsv` gives the outcome, native endpoints, normalized gap, and first observed limiting readout or supply margin for each of the 28 directions. Supply constraint labels encode their one-based position in the native 110-constraint vector. `new_probes.tsv` identifies the new coordinates and their phase. `endpoint_replay.tsv` records the independent replay of the primary brackets, and `refinement_budget.tsv` records the new evaluation accounting.

## Adding the seed144 comparison to V7

Use the completed comparison directory containing `direction_comparison.tsv` and `scan/scan_receipt.tsv`. Each paired figure row shares one axis in the mechanism's original units. The V7 range and estimate are above the seed144 range and production reference. End labels identify each direction's first limit. The HTML embeds a preview rendered from the downloadable vector PDF and shows the side-specific ranks, common-rank subset, and supply brackets.

```sh
Rscript --vanilla draw_seed144_paired_ranges.R \
  "$COMPARISON/direction_comparison.tsv" "$COMPARISON/paired_tolerance_ranges.pdf"
pdftoppm -r 160 -singlefile -png \
  "$COMPARISON/paired_tolerance_ranges.pdf" "$COMPARISON/paired_tolerance_ranges_preview"
./run.sh support-report "$RUN" "$PUBLISHED_SUPPORT" "$V7_HTML" \
  --published-support --sensitivity "$REFINED" --seed144-comparison "$COMPARISON"
```

The report generator checks the 28 paired directions against the V7 primary tolerance archive. This rendering step uses existing scans and the selected support snapshot.

## Fixed-parameter scoring in the two native environments

`run_native_score_red.sh` evaluates the production seed144 `Q` and the V7 `J` in their original scoring environments. Its arguments are the environment, phase, study root, verified production archive, and staged RED V7 root. Run both preflights before producing the initial TSV plans with `native_score_plan.py scan <study> --ranges <refined V7 ranges.tsv>`. Plan and run the `refine` and `replay` phases in the same order. The production arm invokes the verified SIF and frozen scorer with its own isolated compilation cache. The V7 arm keeps the recorded 16 flow samples.

Each phase preserves the call ledger, native component scores, and anonymized sample predictions. Successful production calls also export observation and propagation days and donor supply. Source groups are saved separately. After collecting the completed phase directories and plans, use `summarize_native_score.py <study>` to verify the replays and assemble the comparison tables. Render the 14-page PDF with `Rscript --vanilla draw_native_score_sensitivity.R <score_and_prediction_changes.tsv> <output.pdf>`. The two score axes retain their original units.

`native_prediction_ranges.py <native-score-results> <refined-v7-results> <output>` uses the existing predictions to recover the sampled passing ranges. It tests the production growth tolerance at `log(1.05)` per day and at half and twice that value, without new forward calls. Render the paired main ranges with `Rscript --vanilla draw_seed144_paired_ranges.R <output>/paired_plot_input.tsv <output>/native_prediction_tolerance_ranges.pdf`. The dashed extensions identify the flagged endpoint brackets.

## Refining the seed144 native prediction crossings

Stage the archived `score_and_prediction_changes.tsv` and `refinement_candidates.tsv` under the new study's `plans/` directory. The preflight plan `production_endpoint_preflight.tsv` contains two seed144 reference calls and the archived failing probes on the upper sides of `lam_max` and `p_mis_base`. The production archive and scoring contract come from the native scoring workflow above.

Run `run_native_score_red.sh production endpoint_preflight <study> <production-archive> <RED-V7-root>` on RED. After the job completes, run the audit before submitting the adaptive solver. The paths below are on RED:

```sh
python -B native_prediction_refinement.py preflight "$STUDY" "$NATIVE_SCAN"
python -B native_prediction_refinement.py solve "$STUDY" "$NATIVE_SCAN" "$PRODUCTION_ARCHIVE" "$RED_V7_ROOT"
bash run_native_score_red.sh production endpoint_replay "$STUDY" "$PRODUCTION_ARCHIVE" "$RED_V7_ROOT"
python -B native_prediction_refinement.py replay "$STUDY" "$NATIVE_SCAN"
```

Run the solver and independent replay on separate `xxlarge` jobs. The solver keeps one production SIF process open and requests one fixed-vector evaluation at each midpoint. Preflight and replay run in their own processes. The forward call allocations are 4 preflight, at most 90 main midpoint, 54 targeted reserve, 10 technical reserve, and 42 independent replay. The main comparison uses 0.001 as the normalized bracket-width target, with a 0.0005 target for unresolved readout or day-switch detail. A shared failing probe retains competing readout labels. A bracket spanning a passage-day change retains that annotation independently of its readout label.

After collecting the new run and its completed replay audit, regenerate the tables and vector PDF locally:

```sh
python -B publish_native_prediction_refinement.py "$STUDY" "$NATIVE_SCAN" "$V7_REFINED" "$PREVIOUS_PAIRED"
Rscript --vanilla draw_seed144_paired_ranges.R \
  "$STUDY/paired_plot_input.tsv" "$STUDY/native_prediction_tolerance_ranges_refined.pdf"
```

The publication check compares all 28 V7 directions to the previous paired output and confirms the 21 seed144 brackets against both independently replayed probes. `refined_endpoints.tsv` includes the endpoint values, three prediction changes, readout ordering evidence, and donor supply. `refined_bracket_day_switches.tsv` gives the selected days on both sides.

To add the completed native comparison to V7, pass both comparison directories to the report renderer. `STUDY` is the completed endpoint-refinement archive. `COMPARISON` is the reference-point comparison within V7, which appears in a collapsed panel. The renderer reads the archived tables and uses Poppler to embed a preview of the existing PDF.

```sh
Rscript --vanilla draw_native_sensitivity_scales.R "$STUDY/directional_ranges.tsv" \
  "$NATIVE_SCAN/v7/preflight/parameter_registry.tsv" \
  "$NATIVE_SCAN/production/preflight/parameter_registry.tsv" "$STUDY"
```

This rendering command makes a log10-axis PDF and a 0–1-axis PDF from the saved ranges. Each PDF shows the V7 conditions on page 1 and seed144 native production on page 2. Both pages use the registered V7 domain for the linear 0–1 conversion. When both PDFs are present, the HTML adds download links and expandable previews.

```sh
./run.sh support-report "$RUN" "$PUBLISHED_SUPPORT" "$V7_HTML" \
  --published-support --sensitivity "$V7_REFINED" --seed144-comparison "$COMPARISON" \
  --native-range-comparison "$STUDY"
```

## Comparing fitted and production references within each culture environment

The V7 lanes come from the verified within-V7 archive. The matching native lanes use the original seed144 sensitivity archive and a 14-mechanism native refit with the original production nuisance values. The native refit uses the verified original production SIF. It preserves observation and passage-day rules and computes changes from the corresponding reference in each lane.

After the original production preflight, run the named `refit_opt_*` phases with one two-column mechanism start table per job. Retain the best reference checkpoint in `plans/refit_reference.rds`. Run `refit_preflight` in its own job and validate it with `native_refit_scan.py preflight <study> <study>/production/endpoint_preflight`. Submit `native_refit_scan.py scan <study> <production-archive> <RED-V7-root>` after this gate. The separate `refit_replay` job evaluates the saved plan. Run `native_refit_scan.py replay <study>` before publishing the native lanes.

```sh
for arm in v7 native; do
  python -B assemble_within_environment_ranges.py "$STUDY" "$NATIVE_REFINED" "$COMPARISON" "$arm"
  Rscript --vanilla draw_within_environment_ranges.R "$STUDY/${arm}_within_environment_ranges.tsv" \
    "$NATIVE_SCAN/v7/preflight/parameter_registry.tsv" "$NATIVE_SCAN/production/preflight/parameter_registry.tsv" \
    "$arm" "$STUDY/prediction_tolerance_within_${arm}.pdf"
done
```

Pass `--within-environment "$STUDY"` to the support renderer to embed these figures. Each PDF uses a log10 axis on page 1 and a linear 0–1 axis on page 2. In each figure, both lanes share the environment and differ in the mechanism reference vector.

## First-stage recovery of frozen V7 bootstrap pairs

The priority recovery overlays the sealed batch-27 archive with results from up to 41 existing draws at ten approved anchors. An arm is eligible only when its original reproduction flag failed. Each eligible arm has at most two additional optimization starts and the original V7 verification, nesting, and tail bounds apply. A saved admission receipt counts each start against the 86-start ceiling. Recovery uses the archived observation table and checks its hash without generating another draw.

```sh
sbatch --account="$ACCOUNT" --partition=red --qos=xxlarge \
  "$CODE/run_support_priority_recovery_red.sh" "$RED_V7_ROOT" "$CODE" "$RECOVERY"
```

`pair_recovery.tsv` records every approved draw, including draws left untouched under a stopping rule. `anchor_changes.tsv` compares the original and recovered decisions and probability bounds. The overlay's `direction_evidence.tsv` retains all 20 directions marked unresolved in the original release, alongside their current brackets, fixed-parameter tolerance endpoints, refitted co-movement, and decisions. The sealed archive remains the input for all comparisons.

The second-stage entry point takes the sealed first-stage result directory and a separate output directory. It first reviews the 30 existing candidate pairs at the five completed anchors. It then considers the three saved first-wave failures at each of two further anchors, and skips that review when the direction already has a calibrated exclusion. `wave_gate_review.tsv` distinguishes recovery of first-wave validation from a calibrated anchor decision. The original unrun pairs remain unrun.

```sh
sbatch --account="$ACCOUNT" --partition=red --qos=xxlarge \
  "$CODE/run_support_priority_recovery_stage2_red.sh" "$RED_V7_ROOT" "$CODE" "$RECOVERY" "$SECOND_RECOVERY"
```

## Targeted V7 bracket review after stage two

This review first recovers only failed restricted arms in the six archived pairs at `buffer_n_exp = 4.0842386526745225`. It then freezes 199 seeds at the `alpha_o2` coordinate `1/96`. The last 174 new `alpha_o2` pairs require at least 23 verified pairs in the first 25 and the original V7 projected batch cost check. The command starts no other anchors.

```sh
sbatch --account="$ACCOUNT" --partition=red --qos=xxlarge \
  "$CODE/run_support_priority_recovery_stage3_red.sh" "$RED_V7_ROOT" "$CODE" "$SECOND_RECOVERY" "$BRACKET_REVIEW"
```

Use a separate output directory. `release_receipt.tsv` records the first-wave decision, `endpoint_status.tsv` tracks all 28 directions, and `direction_evidence.tsv` retains the 19 directions unresolved after stage two, including any closed by this review.

