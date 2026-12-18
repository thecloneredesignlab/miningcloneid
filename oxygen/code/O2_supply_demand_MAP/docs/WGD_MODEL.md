# Whole-genome doubling in the O2 model

## Definition

Each maternal chromosome count $N$ and oxygen level $O$ determines the same
stress-associated death rate $\mu_{\mathrm{eff}}(N,O)$ used by missegregation.
The WGD probability per division in vitro is

$$
P_{\rm WGD}(N,O)=\operatorname{clip}_{[0,1]}
\left(b+a\,\frac{\mu_{\rm eff}(N,O)}{\mu_{\rm eff}(N,O)+k}\right).
$$

Here `b = p_wgd_base` is the baseline, `a = p_wgd` is the maximum
increment, and `k = k_o_wgd` is the half-saturation death rate in inverse days.
When `a = 0` the model returns `b` immediately. The value of `k` then
has no effect. In vivo this branch is always active. A WGD event routes
one maternal division to one doubled state, subject to the existing boundary
rule. Ordinary division retains weight $1-P_{\rm WGD}$.

| Fit | Natural parameter | Initial | Lower | Upper | Optimizer coordinate |
| --- | --- | ---: | ---: | ---: | --- |
| In vivo | `p_wgd_base` | 1e-4 | 1e-5 | 1e-3 | `log10_p_wgd_base` |
| In vitro | `p_wgd_base` | 1e-5 | 1e-5 | 1e-3 | `log10_p_wgd_base` |
| In vitro | `p_wgd` | 1e-4 | 0 | 1e-3 | `per_thousand_p_wgd` equals 1000 times the increment |
| In vitro | `k_o_wgd` | 1e-3 | 1e-5 | 0.02 | `log10_k_o_wgd` |

The linear increment coordinate permits exact zero. In vivo fixes `p_wgd` at
zero and excludes `k_o_wgd` from fitting. The default joint fit retains
14 soft-coupled parameters. The log10 baselines are the center plus half
the delta in vivo and the center minus half the delta in vitro. Only the
in vitro side uses `ivt__per_thousand_p_wgd` and `ivt__log10_k_o_wgd`.
The default active dimensions are 20 in vivo, 22 in vitro, and 42 joint.
The corresponding DE population sizes are 256, 256, and 420.

## Output and compatibility

- New fit summaries carry `wgd_model_version = wgd_v2`. The in vitro and
  joint summaries mark whether the in vitro half-saturation constant is active.
- A legacy result containing only `p_wgd` supplies the entire baseline.
  Replaying it gives zero induction. For a new fit initialized from an old
  seed, missing inducible coordinates use the new table defaults.
  A historical `log10_p_wgd` center or delta refers to the baseline.
- The joint in vivo projection is `best_params.tsv`. The in vitro projection
  is `invitro_effective_params.tsv`. The respective scopes in
  `joint_best_params_long.tsv` are `shared_invivo` and `invitro_effective`.
- State tables report `p_wgd_effective`, `p_wgd_induced`, and `wgd_flux`.
  The latter is the local division rate times the effective probability
  in events per viable cell per day. The population probability is
  $\sum_N X_N\lambda_N P_N / \sum_N X_N\lambda_N$ and is undefined without
  divisions. The in vitro passage table uses selected-day viable fractions.
  Fixed-O2 trajectories also report the total expected WGD events per day.
- Perturbation sweeps in vivo change `p_wgd_base`. The historical CLI
  `--p_wgd_values` and sweep column `p_wgd` remain aliases for that baseline.
  Pooled parameter comparisons use the two baselines. The in vitro increment
  remains on a linear scale. An inactive `k_o_wgd` is excluded from
  boundary interpretation.
- The parallel in vitro backend reloads its native wrapper in each worker
  and checks the initial objective against the parent. The default joint
  start table retains full precision for the lower-bound `alpha_o2`. Two
  invalid `mu_hp` overrides were removed so the fit inherits valid table or
  seed values. Parameter bounds are unchanged.

## Verification against 490b4e90abbed7a4a5a2f08908da42a1b4e9e8f9

The comparison used the same local data and separate R processes with the
native backend of each version. To repeat it, supply a pre-change checkout
containing the same input files and run the following from the new repo root.

```sh
Rscript --vanilla oxygen/tests/check_wgd_invivo_equivalence.R /path/to/pre-change-checkout
Rscript --vanilla oxygen/tests/run_unit_tests.R wgd-response event-accounting joint-soft-coupling invivo-process-analysis
```

Each parameter vector covered eight paired in vivo scenarios, 133 maternal
states and 11,208 trajectory rows at 0.05-day intervals. Lower, initial,
and upper vary only the baseline. The two random vectors vary all fitted
coordinates uniformly over the optimizer bounds with R seed 5826.
All objective components, prediction tables, and full trajectories matched
exactly in each comparison.

| Parameter vector | Original objective | Revised objective | Absolute difference |
| --- | ---: | ---: | ---: |
| Lower | 388.68852669322871 | 388.68852669322871 | 0 |
| Initial | 388.51419124785974 | 388.51419124785974 | 0 |
| Upper | 386.77602246147063 | 386.77602246147063 | 0 |
| Random 1 | 5314.3251673280483 | 5314.3251673280483 | 0 |
| Random 2 | 657.08610777051433 | 657.08610777051433 | 0 |

The uncompressed reference and revised RDS files had the same local SHA-256
digest `56d2bc84b406f1cc7824e9c75e37555d52da6b958d1eca7b42a2d197ea714300`.
The comparison script checks objects directly so serialization format changes
across R releases do not require a new hash.

The original serial in vivo fit, revised serial fit and revised three-worker
fit all used seed 5826, one DE generation and `local_optim_maxit = 1`.
They returned 61.5360543955307 after DE and 43.3227703142877 after local
refinement. The fitted baseline was 3.11013761016905e-5. The natural
parameters matched after renaming the old probability and adding the fixed
zero increment. The burden, necrosis, terminal ploidy and single-stage pass
tables were byte-identical between the original and revised serial runs.

The in vitro smoke fit returned 5.51061842930911. The default joint start
returned 665.650982017543 after one generation and short refinement. A
second joint run initialized from the two standalone smoke fits moved
from 49.708892 to 39.4686395001551. Its objective comprised 32.413748893119
in vivo, 6.20051174984928 in vitro and 0.854378857186835 for soft coupling.
Only the baseline contributed a WGD coupling term. These short runs used
seed 5826 and three workers. Both joint runs used 42 coordinates and 420
population members.

The default joint and both standalone runs produced simulation tables, plots
and HTML reports. Across 24,824 state-specific oxygen-response rows and
1,064 fixed-oxygen rate rows, recomputing effective WGD probability and event
rate from the exported inputs gave maximum absolute error below 6e-18.

An independent legacy in vitro seed10 replay produced 3.852535262605937
and ten identical exported tables with both versions. The older fixed-v2
test still expects 3.8559429273636243. The reference suite had 138 failed expectations and 24 errors. The revised
suite had 136 failed expectations and 24 errors. Two existing report isolation
checks now pass. All 62 additional expectations passed. No test acquired a
new failure or error. Local short runs and post-fit reports
check implementation and consistency. They do not establish convergence or
identifiability of the new parameters.
