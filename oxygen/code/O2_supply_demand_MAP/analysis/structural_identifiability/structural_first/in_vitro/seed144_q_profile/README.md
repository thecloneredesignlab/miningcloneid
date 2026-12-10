# Seed144 production Q profiles

This analysis profiles the 14 culture mechanism parameters with the frozen
seed144 production score. Every constrained fit leaves the other 19 original
optimizer coordinates adjustable. The four Gaussian founder coordinates and
both original variance/smoothing coordinates are included. The study uses the
original 114 growth rates, 12 karyotype samples, 220 cells, and 20 flow curves.
It retains the production passage calendar inputs, day selection, donor reset,
score averages, and bounds. No observation from V7 enters the objective.

## Observed-data analysis

- `preflight` compares the archived, directly evaluated, and decoded seed144
  scores inside the verified archive and production SIF.
- `baseline` runs five independent start vectors. `seal_baseline` replays and
  records the lowest returned feasible vector.
- `grid pilot` registers the production-domain scan for `p_misseg`,
  `buffer_beta`, and `buffer_smax`. `grid remaining` registers the other 11
  mechanism parameters.
- Use `point GROUP initial` and `point GROUP check` as Slurm arrays. The check
  phase uses neighboring fits and can search for feasibility using the original
  production optimizer's donor penalty. A penalty is never a feasible Q.
- `seal_points GROUP` retains the best replayed vector for each frozen target
  value. It records the Q components, the alternate round scores, and the
  observation and propagation day changes relative to the reference.
- `refine_baseline` releases the target of any constrained vector that improved
  on the current reference, then improves the joint fit and updates delta Q.
  All diagnostic minima and endpoint evidence have finite-search scope.

## Conditional bootstrap pilots

The production data audit leaves the physical passage trigger, raw-count error
law, and exact flow acquisition/processing law unresolved. Candidate simulation
models retain all empirical flow curves and the recorded passage inputs.
The count-bridge working model holds the measured endpoint counts fixed,
aligns the predicted log live-count trajectory to each passage's measured
endpoints, samples the interior log counts, and computes the observed OLS
growth statistic from the resulting records. It uses one noisy value per
interior physical record. The log-count scale is estimated from the observed
interior deviations at the null generator. The 36 growth slopes with zero
interior-day leverage are held by their recorded endpoints.

Karyotypes are generated from the original smoothed native probabilities at
the 12 scored sample identities, preserving each cell count. The correlated
variant adds dependence along the recorded production segment graph as a
sensitivity to the working growth-error law. A separate Gaussian summary
generator is available for comparison with the score's working error model.

`bootstrap_count_preflight` checks the production masks, flow score, and
native passage days under fixed conditioning. A paired draw refits the same
generated observations twice with the original score. The unrestricted fit
starts once from the best restricted vector to enforce nesting. The receipt
retains score disagreement between starts and calls. A replayed cost pilot
does not assign 95% support or exclusion. A calibrated endpoint requires
adequate precision at 5%, resolved optimization, and independent coverage
checks under the stated conditional generator.

`bootstrap_freeze GROUP POINT SCENARIO` freezes the generator vector, reference
fit, design and replicate seeds. `submit_pairs_red.sh` submits the entire chosen
replicate batch on `xxlarge`, one core and thread per pair. RED manages
concurrency. CPU time is recorded for accounting. The benchmark draws and
their costs do not gate submission of a frozen batch.

Run `Rscript --vanilla summarize.R STUDY` on the collected result tree to
assemble the profiles, directional status, and available bootstrap receipts.

## Endpoint continuation

`bootstrap_branch_verify` checks the bounded karyotype-scale profile against
the full native score on a frozen draw. It verifies that this coordinate
changes only the karyotype score and preserves the native passage selections.
`bootstrap_branch_pair PLAN` continues unresolved paired fits. Each task
reconstructs and verifies the original frozen observations, screens starts
against the native score, and records the passage-day branches. It searches
distinct branches with BOBYQA and verifies the best score with independent
polishing starts. Both fits replay in the full production objective. The
original score-agreement and nesting requirements apply.

`grid_beta_lower` registers targeted lower-side observed-data points for
`buffer_beta`. The known midpoint can reuse its identical archived fit.
For a newly frozen candidate, `bootstrap_branch_fresh PLAN` records the
draw from its immutable seed and applies the same paired optimizer. The
collector reuses previously verified pairs and reports the nearest
retained/excluded bracket in natural coordinates and original normalized
coordinates. A bracket produced by pointwise tests uses the specified
working generator and still needs its independent coverage assessment.

`bootstrap_gradient_verify` checks the local finite-difference solver and
its canonical scorer replay on a frozen draw. `bootstrap_branch_polish PLAN`
uses it only on unresolved branch fits, differentiating within the selected
production-day branch. Every accepted endpoint is still replayed with the
full native scorer and the same fit-agreement tolerance.

`bootstrap_branch_combined PLAN` runs both solver stages within one array task
for a new pair and skips the second stage when the first already verifies it.
`bootstrap_rebased_pair PLAN` uses a separately frozen `count_bridge_v2`
generator from a verified observed-data polish. It reuses the previous seed
and screens any available earlier fit vectors against the new data. The new
receipt requires refitting and replay on the new draw. Earlier draws and their
receipts remain separate even when they used the same random seed.

`bootstrap_observed_followup PLAN` screens nearby verified native-day
solutions at each fixed coordinate and polishes the best candidate.
`bootstrap_observed_joint_check` releases the coordinate from the new
branches to check the unrestricted observed reference. Use
`bootstrap_freeze_polished` when a candidate must pass observed-fit agreement
before freezing. The collector preserves earlier observed checks and reports
their achieved objective scores and agreement in `observed_candidate_checks.tsv`.

Targeted grids retain their registered point IDs when additional coordinates
are appended. `bootstrap_freeze_batch PLAN` applies the polished-fit check to
each requested candidate before it freezes the design. Later Monte Carlo looks
use the next disjoint replicate IDs in that design. Numerical retries revisit
the same observations and preserve receipts from the earlier solver stages.

If a constrained fit improves the joint reference, release the fixed
coordinate with `bootstrap_joint_reference_start PLAN`. The seal phase
requires agreement of the best two starts and exact production-score and
passage-day replay. Its separate reference directory preserves prior fits.
`bootstrap_observed_joint_recheck PLAN` revisits previously frozen null fits
from the updated reference. `bootstrap_joint_pair_audit PLAN` replays the same
frozen sample and checks whether the updated reference gives a better start
for either arm. A material improvement invalidates that pair for the tail and
coverage counts until the fits are verified again. Keep the earlier generator
and reference in each frozen design so both stages are reproducible.

The `bootstrap_bank_review` role replays the saved observations with a common
start-selection rule across Monte Carlo looks. For a point registered for this
review, the collector uses the new results once all 799 replicate IDs are
present and the seeds and frozen observed statistic match the original runs.
It keeps numerical failures in the unresolved count and preserves the two sets
of pair receipts for comparison.

For new endpoint candidates, `bootstrap_freeze_fixed_starts` records a bank of
normalized starting vectors with the frozen design. The bank includes the
polished constrained fit, the joint reference, and nearby profile vectors.
Every replicate screens that same bank. Further Monte Carlo looks use the same
bank and the next frozen replicate IDs. The branch-screening retry revisits
unresolved pairs on the saved observations and applies the existing numerical
acceptance criteria. A further retry screens small starting-vector changes for
donor feasibility, preferring the native passage-day sequence of the incumbent
before trying an independent polish. A draw with no viable second start stays
unresolved.

The final recovery starts from the most recent unresolved pair and also
screens distinct passage-day sequences for each arm that still fails the
agreement check. It applies the same replay, nesting, and agreement criteria.

`conditional_crossing_evidence.tsv` records each observed exit from or re-entry
into the retained set, ordered outward from the reference. Each row uses two
adjacent decisive points with verified observed fits, or the reference and the
first decisive point. Precision is evaluated separately for each crossing.

Run `python3 verify_endpoint_evidence.py STUDY` after collecting the results.
It recomputes the tail decisions from fit receipts and binomial probabilities,
then checks every recorded crossing and domain limit. Add `--require-complete`
for the final audit, which fails while any direction remains unresolved.
