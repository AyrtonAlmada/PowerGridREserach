# PowerGridREserach — EMT-informed dynamic contingency screening

Julia tools and reference data for **Counterfactual Screening of Rare Secondary
Overloads in Power Grids with a Stochastic Surrogate for Electromagnetic Transient
Simulations**, by Ayrton Almada, Laurent Pagnier, Igal Goldshtein, and Michael
(Misha) Chertkov (Paper 3).

The study calibrates a stochastic electromechanical surrogate against ParaEMT
responses to single-pole opening and reclosure. Deterministic moment propagation
identifies the effective coupling and noise amplitude. The calibrated surrogate
then supports repeated contingency simulations, accumulated overload-duration
calculations, and cross-entropy importance sampling of rare secondary overloads.

**Paper:** [arXiv:2611.20212](https://arxiv.org/abs/2611.20212)  
**Project repository:** [AyrtonAlmada/PowerGridREserach](https://github.com/AyrtonAlmada/PowerGridREserach)  
**EMT reference software:** [NatLabRockies/ParaEMT_public](https://github.com/NatLabRockies/ParaEMT_public)

The equations, protocol, and reported results below follow the manuscript reviewed
on **3 December 2026**. Section, equation, figure, and table numbers refer to that
version. The displayed results are transcribed from the paper; they are not new
simulation results.

## Repository status

The implementation statements below refer to repository commit
[`caf5cd7`](https://github.com/AyrtonAlmada/PowerGridREserach/tree/caf5cd7ebf121f30ebeacc69673864190368a195),
reviewed on 3 December 2026. This README distinguishes the paper's mathematical
specification from the current configuration and remaining reproduction work.

| Item | Current implementation or record | Relation to Paper 3 |
|---|---|---|
| Endpoint noise | `noise_structure=:phase_endpoints` constructs the lower-right phase block with one common `sigma` at both endpoints. | The required matrix construction is already present. |
| Stochastic propagation | `backend=:stratonovich_heun` implements a pathwise Stratonovich predictor–corrector. | This is an available backend; its presence does not identify the historical solver used for every paper result. |
| Default experiment | `config/wecc240.toml` selects `source_random_map` and `phase_difference`. | Both selections differ from the phase-endpoint Heun example below. |
| Duration parameters | The sampler and likelihood use rates; the configuration sets `nominal_duration_rate=0.1`. | That setting gives a mean of 10 s. The paper's mean of 0.1 s corresponds to rate 10 s⁻¹. |
| CE duration update | `cem_exponential` smooths rates. | Appendix E smooths duration means. A reciprocal parameter conversion alone does not make the two adaptation sequences identical. |
| Initial phases | `initial_state` uses `pinv(L) * p` with zero initial frequency deviations. | The resulting minimum-norm gauge must be reconciled with the paper's fixed-reference-bus coordinates. |
| Case and fault catalogue | The driver samples the 248 processed branch rows; the paper screens 329 initiating lines. | The raw-to-processed transformation and fault mapping remain necessary for reproducing that catalogue. |

The repository contains 14 ParaEMT ZIP archives and 14 surrogate ZIP archives in
the [calibration directories](#calibration-archive-and-paraemt-provenance).
Archive counts alone do not establish scenario completeness or the historical
ParaEMT revision. The checked tree contains a provenance template, but no resolved
`Manifest.toml` or complete calibration optimizer and figure-generation workflow.
The current Julia tests cover other noise selections; they do not contain a
dedicated assertion for the phase-endpoint matrices. Julia execution and new
calibration runs are outside this documentation update.

Some auxiliary documentation predates the current source and archive uploads.
In particular, `docs/VALIDATION_STATUS.md` describes the earlier preparation
environment and says that the reference dataset was not supplied. Use that file
as a record of the checks performed at that stage, alongside the current archive
inventory and the distinctions above.

## Workflow and paper structure

The workflow starts with matched EMT observations and deterministic moment-based
calibration. It then propagates the calibrated stochastic model, computes
line-specific and global overload durations, and estimates probabilities under a
specified contingency law. The fault–element map identifies which monitored
elements are exposed by each initiating fault.

The surrogate parameters specify the reduced dynamics. The CE proposal parameters
control how contingencies are sampled. Proposal adaptation leaves the calibrated
surrogate unchanged. Calibration at reclosure and subsequent assessment also use
different time settings, as summarized below.

| Paper component | Corresponding README section |
|---|---|
| Reduced dynamics and moment equations, Sec. II A–B and Appendix C | [Network and state variables](#network-and-state-variables), [piecewise surrogate](#piecewise-stochastic-surrogate), and [moment propagation](#deterministic-moment-propagation) |
| Calibration design and state transfer, Sec. III A, Sec. IV A–B, and Appendix D | [Calibration and evaluation protocol](#wecc240-calibration-and-evaluation-protocol) |
| Overload events and conditional exposure | [Dynamic overload indicators](#dynamic-overload-indicators) |
| Probability estimation, Sec. III B and Appendix E | [Cross-entropy importance sampling](#cross-entropy-importance-sampling) |
| Probabilities, uncertainty, and runtime, Sec. IV C–E and Tables II–V | [Reported screening results](#reported-screening-results) |
| Fault–element and duration-resolved results, Fig. 5 and Appendix F | [Conditional risk maps](#conditional-risk-maps) |
| Reproduction materials and provenance | [Repository organization](#repository-organization), [saved outputs](#saved-outputs-and-reproducibility), and [calibration archives](#calibration-archive-and-paraemt-provenance) |

## WECC240 calibration and evaluation protocol

Paper 3 separates parameter identification at reclosure from assessment of the
subsequent transient. The global models `M1/M2` are fitted on **25 calibration
lines and 46 pre-fault operating states**, with **`T_op = T_ev = 0.8 s`**.
Their Figure 4 assessment uses **25 disjoint faulted lines** across the same
46 injection scales, with **`T_op = 1.5 s`** and **`T_ev = 2.5 s`**.

The specialized models `M3/M4` additionally use reference observations from
those 25 assessment lines at **`T_op = T_ev = 0.8 s`**. `M3` fits **25
line-specific parameter pairs**, pooling the 46 operating states for each line.
`M4` fits **25 × 46 = 1,150 line–operating-state-specific pairs**. The parameters
are then held fixed for the same Figure 4 assessment at `(T_op, T_ev) =
(1.5, 2.5) s`. Thus, the assessment lines are unseen by the global models but
have separate, shorter-duration calibration records for the specialized models.

Figures 9–10 retain the global `M2` parameters and nominal injections while
varying one time parameter. The regenerated studies use the same random-seed
configuration and both report **`RSE_map` in `[0.068, 0.086]`** at their shared
setting **`T_op = T_ev = 1.5 s`**.

Figure numbers in this section refer to the Paper 3 manuscript accompanying this
protocol. They do not refer to the earlier Israel or IEEE 118-bus studies.

| Study | Fault set | Operating states | Open-phase duration `T_op` | State-evaluation time `T_ev` or screening horizon `T_h` |
|---|---|---|---|---|
| Global calibration, `M1/M2` | 25 `training_lines` listed below | 46 scales, `0.75:0.01:1.20` | `0.8 s` | `T_ev = 0.8 s` |
| Additional line-specific calibration, `M3` | 25 `testing_lines`; separate calibration records | 46 scales pooled within each line | `0.8 s` | `T_ev = 0.8 s` |
| Additional case-specific calibration, `M4` | Same 25 `testing_lines`; separate calibration records | One parameter pair for each line and each of the 46 scales | `0.8 s` | `T_ev = 0.8 s` |
| Common hierarchy assessment, Figure 4 | 25 `testing_lines`, for `M0`–`M4` | All 46 injection scales | `1.5 s` | `T_ev = 2.5 s` |
| Horizon study, Appendix D2 / Figure 9 | 25 `testing_lines`; fixed `M2` | Nominal injections; scale `1.0` | Fixed at `1.5 s` | `T_ev` varies from `1.5` to `2.5 s` |
| Duration study, Appendix D3 / Figure 10 | 25 `testing_lines`; fixed `M2` | Nominal injections; scale `1.0` | Varies over `0–1.5 s` | Fixed at `T_ev = 1.5 s` |
| Illustrative large-excursion transient, Figures 3 and 11 | Recorded `9#4` case | The operating state of that recorded example | `0.5 s` | Figure 3 stops at reclosure; Figure 11 continues to `10 s` |
| Probabilistic screening | Manuscript catalogue of 329 initiating lines; fixed `M2` | Operating state specified for the screening run | Sampled from the nominal law or the importance-sampling proposal | `T_h = 10 s` |

### Operating-state family and purpose of the time settings

The operating-state family is generated by uniformly scaling the nominal
active-power injection vector:

```math
P(z_\chi)=\chi P^{(0)},\qquad
\chi\in\{0.75,0.76,\ldots,1.20\}.
```

Here $`\chi`$ is the injection scale in Eq. (24), and $`P(z)`$ is the
state-space forcing defined below. The nodal injection vector is scaled by the
same factor. The nominal exponential duration mean is a separate parameter,
$`\tau_0=0.1\,\mathrm{s}`$. The pre-fault equilibrium is recomputed for each scale. The topology and dynamic
parameters remain fixed, and each EMT–surrogate comparison uses corresponding
initial conditions, the same phase reference, and the same switching sequence.

The calibration target is the electromechanical state at **reclosure**, when the
open-phase interval ends. With `T_op = T_ev = 0.8 s`, no post-reclosure evolution
is included in the fitting interval. The reduced description starts at pole
opening and does not resolve the preceding electrical fault-clearing transient.
The target therefore refers to reclosure, not to a separately simulated breaker
operation or fault-inception event.

The hierarchy assessment is deliberately more demanding. Its open-phase duration
is extended to `1.5 s`, and the state is compared at `2.5 s`, one second after
reclosure, while the trajectories can still be oscillating. All five models use
the same network-wide observation convention and assessment scenarios, with no
parameter refitting at the longer-duration endpoint.

For `M1/M2`, this tests transfer to unseen fault locations as well as a longer
disturbance and later observation. For `M3/M4`, it tests duration and
observation-time transfer for line identities and operating states already
represented in their additional `0.8 s` calibration records. Their Figure 4
errors are therefore not unseen-line prediction errors.

The original global-calibration family, the additional specialized-calibration
family, and the common Figure 4 assessment each contain `25 × 46 = 1,150`
line/operating-state cases. They are distinguished by their line catalogue,
time settings, and role in each model's fit. They are not subsets of one
1,150-scenario collection, and the later assessment observations are not fitting
targets for any model.

The illustrated oscillatory response in Figure 11(a) motivates this type of
post-reclosure assessment, but that example has its own `0.5 s` open-phase
duration. It is not the run that defines the Figure 4 timing.

### Training and testing fault identifiers

The names `training_lines` and `testing_lines` identify the **global `M1/M2`
partition by faulted line**. The two lists are disjoint, while their 46 injection
scales are shared. Accordingly, the global-model test examines held-out line
locations within the same prescribed operating-state family; it is not a test
on a disjoint set of injection scales or on a different network.

The `testing_lines` catalogue also supplies additional `0.8 s` calibration
records for `M3/M4`. This does not place those records in the global fit. A line's
calibration or assessment role depends on the model and the time settings, not
only on its identifier. The listed order is an identifier record, not a risk
ranking or a numerical branch-row index.

```julia
training_lines = [
    "X1#11",  "X2#4",   "X7#18",  "X10#11", "X10#19",
    "X10#80", "X11#14", "X11#19", "X13#14", "X13#19",
    "X13#56", "X13#80", "X18#19", "X18#33", "X22#27",
    "X27#28", "X27#51", "X28#51", "X33#36", "X34#35",
    "X34#37", "X34#49", "X34#56", "X34#80", "X35#49",
]

testing_lines = [
    "X1#10",   "X110#154", "X112#155", "X117#119", "X118#119",
    "X15#228", "X18#30",   "X2#227",   "X2#8",     "X20#24",
    "X22#31",  "X24#31",   "X26#30",   "X34#81",   "X38#39",
    "X38#43",  "X4#233",   "X4#234",   "X40#41",   "X53#55",
    "X53#56",  "X61#71",   "X64#65",   "X67#69",   "X85#86",
]

@assert length(training_lines) == length(unique(training_lines)) == 25
@assert length(testing_lines) == length(unique(testing_lines)) == 25
@assert isempty(intersect(training_lines, testing_lines))

injection_scales = collect(75:120) ./ 100
@assert length(injection_scales) == 46
```

Resolve these identifiers against `branch_map.csv` and the original case inputs
before selecting a line in the solver. Do not infer a processed row number from
the list position or change the spelling of a stored fault identifier.

### Calibration objective and model hierarchy

Parameter identification uses the phase-angle and frequency observations at the
two endpoints of the faulted line (`q = 0`). The first two surrogate moments are
propagated deterministically and compared with the reference information at
`T_op = T_ev = 0.8 s`. For the global calibration, the covariance target is
scatter across the **training operating states** at fixed training line; it is
not an ensemble of repeated random ParaEMT runs at an identical operating point.
Observations from `testing_lines` do not enter the global `M1/M2` fit or its
targets. They enter only the separate specialized calibration described below.

Let $`H`$ be the common EMT-to-surrogate observation operator and
$`W_e=W_{e,H}^{(0)}`$ the diagonal endpoint mask. At
$`T=T_{\mathrm{op}}=T_{\mathrm{ev}}=0.8\,\mathrm{s}`$, define

```math
r_{e,z}(\Theta)
=H\mu_\Theta(T;e,z)-y^{\mathrm{EMT}}_{e,z}(T).
```

For the global fit, Eq. (14) and Appendix C give

```math
\begin{aligned}
J_{\mathrm{map}}^{(0)}(\Theta)
={}&\sum_{(e,z)\in\mathcal D_{\mathrm{train}}}
\left\|W_e r_{e,z}(\Theta)\right\|_2^2\\
&+\zeta_{\mathrm{cov}}
\sum_{(e,z)\in\mathcal D_{\mathrm{train}}}
\left\|W_e\left(
H\Sigma_\Theta(T;e,z)H^{\mathsf T}
-\widehat\Sigma_e^{\mathrm{EMT}}
\right)W_e\right\|_F^2\\
&+\zeta_{\mathrm{reg}}\mathcal R(\Theta),
\qquad
\zeta_{\mathrm{cov}}=1.0,\quad
\zeta_{\mathrm{reg}}=0.5.
\end{aligned}
```

The reference covariance at each training line uses the 46 training operating
states and the sample-covariance divisor 45:

```math
\begin{aligned}
\bar y_e^{\mathrm{EMT}}
&=\frac1{46}\sum_{z\in\mathcal Z_{\mathrm{train}}}
y_{e,z}^{\mathrm{EMT}}(T),\\
\widehat\Sigma_e^{\mathrm{EMT}}
&=\frac1{45}\sum_{z\in\mathcal Z_{\mathrm{train}}}
\left(y_{e,z}^{\mathrm{EMT}}(T)-\bar y_e^{\mathrm{EMT}}\right)
\left(y_{e,z}^{\mathrm{EMT}}(T)-\bar y_e^{\mathrm{EMT}}\right)^{\mathsf T}.
\end{aligned}
```

The masked covariance and regularizer are

```math
\begin{aligned}
\Sigma_{\Theta,e,z}^{(0)}
&=W_e H\Sigma_\Theta(T;e,z)H^{\mathsf T}W_e,\\
\mathcal R(\Theta)
&=\sum_{(e,z)\in\mathcal D_{\mathrm{train}}}
\left|\log\det\left(\Sigma_{\Theta,e,z}^{(0)}+0.01I\right)\right|.
\end{aligned}
```

This is the **absolute log-determinant penalty** in Eqs. (C9)–(C10). The
identity shift is applied after masking, including directions outside the
endpoint subspace. The global covariance construction above should not be
silently assigned to every specialized fit: the archived `M3/M4` records must
identify the covariance target actually used for each model. One deterministic
trajectory at a single operating point does not supply a sample covariance.

| Model | Fitted coefficient sets | Calibration observations at `T_op = T_ev = 0.8 s` | Interpretation of Figure 4 assessment |
|---|---|---|---|
| `M0` | None; fixed `alpha = 2/3`, `sigma = 0` | No fitting | Fixed-baseline comparison |
| `M1` | One global coupling; `sigma = 0` | Original 25 `training_lines` × 46 operating states | Unseen-line, duration, and observation-time transfer |
| `M2` | One global `(alpha, sigma)` pair | Same original global-calibration family | Unseen-line, duration, and observation-time transfer |
| `M3` | 25 `(alpha_e, sigma_e)` pairs | Additional observations on the 25 `testing_lines`; each line's 46 states are fitted jointly | Duration and observation-time transfer for calibrated lines |
| `M4` | 1,150 `(alpha_ez, sigma_ez)` pairs | Same additional line/state family; a separate pair is fitted for each line and operating state | Duration and observation-time transfer for calibrated cases |

`M3` and `M4` use the same additional `25 × 46` reference family but share
parameters differently. For `M3`, the pair fitted for a line is used across its
46 operating states. For `M4`, the pair is specific to both the faulted line
and the operating state. Every pair is identified at the `0.8 s` reclosure
target and then retained without refitting when the open-phase duration is
extended to `1.5 s` and the state is assessed at `2.5 s`.

The reported global `M2` pair is **`alpha = 0.516`, `sigma = 1.5`**, in the
model's specified normalization. It remains fixed in the global-model
assessment, the temporal studies, and subsequent probability screening. The
`M3/M4` parameter sets are used for their own hierarchy comparisons, not as
replacements for that global pair in the screening calculation.

**Calibration effort and interpretation.** Relative to `M2`, the specialized
models require additional reference observations for the assessment lines and
25 or 1,150 separately fitted parameter pairs instead of one global pair. Their
smaller average `RSE_map` must be interpreted together with this additional
case-specific information and fitting effort. The enlarged reference collection
does not mean that each individual fit contains more observations than the
global fit. Nor do the numbers of fitted pairs imply wall-clock multipliers of
25 or 1,150. The CEM/MC timing comparison measures sampling cost, not the cost
of fitting the hierarchy.

### Relative state error and the temporal studies

For a specified fault, operating state, and switching time, the manuscript's
relative state error is

```math
\mathrm{RSE}_{\mathrm{map}}(e,z;T_{\mathrm{ev}},T_{\mathrm{op}})
=
\frac{
\left\|H\mu_{\Theta}(T_{\mathrm{ev}};e,z,T_{\mathrm{op}})
-y^{\mathrm{EMT}}_{e,z}(T_{\mathrm{ev}};T_{\mathrm{op}})\right\|_2
}{
\left\|y^{\mathrm{EMT}}_{e,z}(T_{\mathrm{ev}};T_{\mathrm{op}})\right\|_2
}.
```

Here `H` denotes the common observation convention, `mu` the surrogate mean,
and `y_EMT` the corresponding projected EMT state. This is a finite-time state
comparison, not an error in overload probability or the pathwise discrepancy of
one stochastic realization.

The reported ranges belong to different experiments:

| Result | Timing and operating conditions | Reported relative state error |
|---|---|---|
| Figure 4, fixed deterministic model `M0` | `T_op = 1.5 s`, `T_ev = 2.5 s`; all 46 injection scales | Approximately `0.24–0.40` |
| Figure 4, fitted deterministic model `M1` | Same assessment | Most cases approximately `0.17–0.29` |
| Figure 4, global stochastic model `M2` | Same assessment | Approximately `0.0968–0.15`; mean `0.098` |
| Figure 4, specialized models `M3/M4` | Same assessment after their additional calibration | Narrower distributions and modest further reductions |
| Figure 9 at reclosure | `T_op = T_ev = 1.5 s`; nominal injections | Approximately `0.068–0.086` |
| Figure 9 after reclosure | `T_op = 1.5 s`, `T_ev = 2.5 s`; nominal injections | Approximately `0.11–0.15` |
| Figure 10 at its longest tested duration | `T_op = T_ev = 1.5 s`; nominal injections | Approximately `0.068–0.086` |

The main improvement in the reported hierarchy occurs from `M1` to `M2`.
Because $`\mathrm{RSE}_{\mathrm{map}}`$ scores the projected mean state, the
paper relates this improvement to the contribution of the noise-induced drift.
The smaller additional reductions from `M3/M4` require the specialized reference
information described above. This state-error comparison does not establish the
same ordering of overload-probability accuracy.

Appendix D reports `M4` coupling values approximately `0.342–0.810`, with mean
`0.558`, and noise amplitudes approximately `1.070–2.643`, with mean `1.620`,
in the manuscript's normalization. These are ranges across the 1,150 fitted
pairs; the screening calculations retain the global pair `(0.516, 1.5)`.
The sequence-informed deterministic reference $`\alpha_{\mathrm{seq}}\simeq0.560`$
motivates the direction of the coupling correction. It is not an additional
implemented or tested member of the hierarchy.

Figures 9–10 contain **no injection-rescaling sweep** and use the same fixed
`M2` pair. Figure 9 varies the observation time after reclosure at `1.5 s`;
Figure 10 varies the open-phase duration while keeping the observation time
at `1.5 s`.

The regenerated studies use the **same random-seed configuration**. At
`T_op = T_ev = 1.5 s`, the reported errors agree and span **`[0.068, 0.086]`**
in both plots. The largest displayed error over Figure 10's tested duration
range is approximately **`0.086` (8.6%)**. This shared-endpoint agreement
replaces the previous discrepant records; it does not make the two complete
sweeps interchangeable.

The nominal-injection range of `0.11–0.15` in Figure 9 at `T_ev = 2.5 s`
remains distinct from Figure 4's `0.0968–0.15`, which includes all 46 injection
scales. Both ranges are retained for their respective operating-state
populations. The dashed curves in Figures 9–10 are empirical guides, not
universal error bounds.

**Mean and numerical-run records.** The exact conditional mean obtained from
the deterministic moment equations is seed-independent for fixed inputs. The
common seed documents the regenerated numerical runs; it does not redefine
`RSE_map`. Each plotting record must identify how `H mu` was evaluated, the
actual seed, and any ensemble size and averaging rule used. The seed value and
an ensemble construction are not inferred from agreement at the shared
endpoint. Preserve the regenerated arrays and plotting records together with
the corresponding `RSEmap1.pdf` and `RSEmap2.pdf` figures.

### Scope of the screening calculation

The 25 training lines and 25 testing lines do not define the full screening
catalogue. Paper 3 samples among **329 initiating lines**, using the same fixed
global parameter pair. This extends the model's application beyond the
line-disjoint assessment set; it is not an EMT validation of all 329 lines.
The screening horizon is `T_h = 10 s`, distinct from the `0.8 s` calibration
time and `2.5 s` hierarchy-assessment time. The reported screening
trajectory-evaluation interval is `0.01 s`; it does not specify the internal
integration step.

The nominal open-phase duration has exponential **mean `0.1 s`**. This
probability law is separate from the fixed durations used for calibration and
stress testing. The conditional risk matrix averages over the nominal duration
and surrogate drivers; the duration-resolved plots condition on duration
instead. Agreement in the state metric does not establish accuracy of every
resulting overload-probability estimate.

## Reported screening results

The following values reproduce Tables II–IV at their displayed precision.
Both methods use the same calibrated `M2` surrogate and nominal contingency law.
The probabilities are conditional on a fault occurring in the 329-line catalogue.
These tables estimate the global exceedance probability
$`Q(\gamma)=\mathbb P(S>\gamma)`$.

### Probability estimates and statistical uncertainty

| γ [s] | Method | Final samples | Probability estimate | Standard error | Relative SE [%] |
|---:|:---|---:|---:|---:|---:|
| 0 | CEM | 25,000 | 0.05600 | 0.001678 | 2.997 |
| 0 | MC | 125,000 | 0.05606 | 0.0006506 | 1.161 |
| 0.5 | CEM | 40,000 | 0.02628 | 0.0005430 | 2.067 |
| 0.5 | MC | 175,000 | 0.02636 | 0.0003830 | 1.453 |
| 5 | CEM | 105,000 | 0.007743 | 0.0002290 | 2.958 |
| 5 | MC | 250,000 | 0.007872 | 0.0001767 | 2.245 |
| 10 | CEM | 155,000 | 0.002723 | 0.0001940 | 7.125 |
| 10 | MC | 300,000 | 0.002900 | 0.00009818 | 3.385 |

### Evaluation budgets and measured runtimes

Each displayed CEM run includes one adaptation of `250 × 20 = 5,000`
trajectories, followed by its final estimation batch. MC has no adaptation stage.

| γ [s] | Method | Total evaluations | Adaptation [s] | Estimation [s] | Total [s] |
|---:|:---|---:|---:|---:|---:|
| 0 | CEM | 30,000 | 924.1 | 3,538 | 4,462 |
| 0 | MC | 125,000 | 0 | 22,100 | 22,100 |
| 0.5 | CEM | 45,000 | 941.5 | 6,235 | 7,177 |
| 0.5 | MC | 175,000 | 0 | 31,850 | 31,850 |
| 5 | CEM | 110,000 | 938.7 | 18,760 | 19,700 |
| 5 | MC | 250,000 | 0 | 45,360 | 45,360 |
| 10 | CEM | 160,000 | 950.2 | 27,330 | 28,280 |
| 10 | MC | 300,000 | 0 | 55,470 | 55,470 |

The paper rounds stage times and totals independently, so the displayed stage
values need not sum exactly to the displayed total. These are measured sampling
costs; they exclude offline EMT reference generation and parameter identification.

At the reported budgets, CEM uses fewer evaluations and less total time, with
MC-to-CEM runtime ratios `4.952`, `4.438`, `2.303`, and `1.961` in increasing
threshold order. **The CEM standard error is larger at every reported threshold.**
The runtime comparison therefore has different sampling precision at each method's
chosen budget. It does not establish a matched-precision speedup.

Appendix E separates the effect of sample count using the ratio of estimated
per-draw contribution variances:

```math
\widehat V_{\mathrm{ratio}}
=\frac{N_{\mathrm{MC}}\,
\widehat{\mathrm{se}}_{\mathrm{MC}}^{\,2}}
{N_{\mathrm{CEM}}\,
\widehat{\mathrm{se}}_{\mathrm{CEM}}^{\,2}},
```

where both counts refer to final batches. The weight diagnostics and reported
ratios are:

| γ [s] | CEM weight ESS | CEM maximum normalized weight | MC maximum normalized weight | MC/CEM contribution-variance ratio |
|---:|---:|---:|---:|---:|
| 0 | 20,090 | 0.00005976 | 0.000008000 | 0.7517 |
| 0.5 | 32,140 | 0.00003817 | 0.000005714 | 2.1761 |
| 5 | 84,370 | 0.00001429 | 0.000004000 | 1.4184 |
| 10 | 124,500 | 0.00001573 | 0.000003333 | 0.4957 |

For MC, the weight ESS equals the final sample count. The per-draw variance
comparison favors CEM at `γ = 0.5` and `5 s`, and MC at `γ = 0` and `10 s`.
The proposal is adapted to large global scores, so its efficiency depends on
the exceedance threshold used in the final estimate.

CEM–MC agreement concerns estimation under their common surrogate. It does not
independently establish agreement of the overload events or tail probabilities
with EMT. Larger sampling budgets reduce statistical uncertainty while leaving
model discrepancy unchanged.

### Computational context

Section IV E reports a mean surrogate evaluation time of approximately `0.19 s`.
Table V reproduces an external ParaEMT benchmark of `29 s` on one core and
`28 s` on eight cores for a `1 s` simulated horizon with a `50 μs` internal step.
The horizon, fidelity, numerical settings, and potentially hardware differ.
Those values provide computational context; they do not support a controlled
surrogate-to-EMT speedup or a full EMT-ensemble runtime extrapolation.

The complete screening runs take hours per threshold at the reported budgets.
The study is a proof of concept. Operational update time would include adaptation
and final estimation at the required precision. Parallel trajectories and proposal
reuse across nearby operating states remain options to evaluate.

### Conditional risk maps

Figure 5 displays $`Q_{ij}(e;1\,\mathrm{s})`$ over
$`T_h=10\,\mathrm{s}`$. Rows are ten displayed initiating faults; columns are
monitored elements. Each entry conditions on its row's fault and averages over
the nominal duration law and surrogate randomness. The row order is not a ranking
of the scalar scores $`Q(e;\gamma)`$, and the entries do not estimate how often
the initiating fault occurs. An entry describes secondary exposure when the
monitored element differs from the faulted element; otherwise it is self-exposure.
The continuous colorbar has labeled ticks through `0.015` and is independent of
the probability classes in Figure 12.

Figure 12 instead conditions on open-phase duration and varies that duration over
a fixed `10 s` screening window. The paper reports `150,000` surrogate simulations
for this assessment, without identifying that count as a separate budget for every
line or duration. Its line-specific event is $`S_{ij}>1\,\mathrm{s}`$, with the
following illustrative classes:

| Figure 12 label | Duration-conditioned exceedance probability |
|---|---|
| Safe | Less than `0.025` |
| Warning | From `0.025` through `0.04`, inclusive |
| Emergency | Greater than `0.04` |

These labels are screening categories, not NERC or WECC criteria, relay settings,
or guarantees of security. A large probability conditional on a long open-phase
interval can coexist with a small duration-marginalized probability under a
nominal duration mean of `0.1 s`. In the original Figure 12 graphics, `T_ev = 10 s`
denotes the total trajectory window, and `T* = 1` denotes the exposure threshold
`γ = 1 s`; neither label specifies a calibration target.

## Repository organization

The checked repository contains the following files and directories:

| Path | Purpose |
|---|---|
| [`Project.toml`](Project.toml) | Julia project dependencies |
| [`PowerGridsFunctions3.jl`](PowerGridsFunctions3.jl) | Convenience loader |
| [`src/PowerGridsFunctions3.jl`](src/PowerGridsFunctions3.jl) | Surrogate construction, trajectory propagation, moments, overload metrics, and CEM |
| [`config/wecc240.toml`](config/wecc240.toml) | Experiment configuration; see the model and duration-convention differences above |
| [`examples/wecc240/`](examples/wecc240/) | Single-trajectory example |
| [`scripts/run_wecc_cem.jl`](scripts/run_wecc_cem.jl) | CEM run driver |
| [`scripts/audit_inputs.py`](scripts/audit_inputs.py) | Processed-network audit |
| [`scripts/index_calibration.py`](scripts/index_calibration.py) | Calibration-manifest checks |
| [`scripts/capture_paraemt_provenance.py`](scripts/capture_paraemt_provenance.py) | Capture of ParaEMT source and environment provenance |
| [`test/runtests.jl`](test/runtests.jl) | Julia tests; phase-endpoint coverage remains to be added |
| [`data/wecc240/upstream/`](data/wecc240/upstream/) | Original ParaEMT case inputs and upstream notice |
| [`data/wecc240/processed/`](data/wecc240/processed/) | Surrogate branch and bus tables |
| [`data/wecc240/metadata/`](data/wecc240/metadata/) | Bus/branch mappings, input audit, and calibration-manifest template |
| [`data/wecc240/calibration/emt/`](data/wecc240/calibration/emt/) | `ParaEMT1.zip` through `ParaEMT14.zip` |
| [`data/wecc240/calibration/surrogate/`](data/wecc240/calibration/surrogate/) | `Surrogate1.zip` through `Surrogate14.zip` |
| [`legacy/source/`](legacy/source/) | Preserved historical source files |
| [`provenance/`](provenance/) | Input checksums, preparation records, and a ParaEMT provenance template |
| [`docs/`](docs/) | Data dictionary, implementation notes, migration guidance, and reproducibility records |
| [`RELEASE_MANIFEST.csv`](RELEASE_MANIFEST.csv) | Recorded release inventory |

Run directories such as `results/wecc240/runs/wecc-run-001/` are generated outputs;
they are not present in the checked tree. Earlier README references to
`legacy/israel/` and `manuscript/` do not correspond to directories in this revision.
The [migration guide](docs/MIGRATION.md) describes how historical case materials
can be retained separately when preparing a broader release.

## Network and state variables

The reduced state uses the ordering

```math
X_t = \begin{bmatrix}
\omega_t \\
\theta_t
\end{bmatrix}
\in\mathbb{R}^{2n},
```

where `n` is the number of modeled nodes, `omega` is the frequency-deviation
state, and `theta` contains absolute phase coordinates relative to the fixed
reference bus used in the paper. These are not deviations from the pre-fault
phase vector. The nominal drift is

```math
A=\begin{bmatrix}
-M^{-1}D & -M^{-1}L\\
I & 0
\end{bmatrix},
\qquad
P(z) = \begin{bmatrix}
M^{-1}p(z) \\
0
\end{bmatrix}.
```

Here, `M` and `D` are diagonal effective inertia and damping matrices, `L` is
the weighted network Laplacian, and `p(z)` is the power-injection vector for
operating state `z`. These are the effective parameters of the supplied reduced
model, not automatically the detailed machine parameters in the EMT model.

The repository's [input audit](data/wecc240/metadata/input_audit.json) records
**243 bus rows and 248 branch rows** in the processed inputs. The supplied
ParaEMT JSON contains **243 buses, 329 lines, and 122 transformers**. The processed
branch graph has **70 connected components**; its topology is not silently
completed by adding missing elements. The input audit records these differences
and the supplied effective inertia and damping values. These processed-file
counts do not establish a one-to-one representation of the manuscript's
329-line screening catalogue. Resolve that mapping before reproducing the
screening experiment; do not replace its catalogue by the training/testing
lists or assume that every source line is a row in the processed branch table.

Original bus IDs and state indices are distinct. Use `bus_map.csv` and
`branch_map.csv` when matching trajectories, fault labels, and original case
files. Input schemas are documented in [DATA_DICTIONARY.md](docs/DATA_DICTIONARY.md).

## Piecewise stochastic surrogate

For a faulted line `e = (i,j)`, let its endpoint set be
$`\mathcal N_0(e)=\{i,j\}`$. With pole opening at time zero, the model is

```math
\begin{cases}
\displaystyle dX_t = \bigl[A_e(\alpha)X_t+P(z)\bigr]\,dt + \sum_{a\in\mathcal N_0(e)}G_{e,a}(\sigma)X_t\circ dW_t^a, & 0\leq t<T_{\mathrm{op}} \\
\dot{X}_t = AX_t+P(z), & T_{\mathrm{op}}<t\leq T_{\mathrm{end}}
\end{cases}
```

`T_end` denotes the final time of the particular run: `T_ev` for a finite-time
state comparison or `T_h` for overload screening. It does not identify those
two quantities as the same experimental setting.

The state is continuous at reclosure. The independent Wiener drivers act only
during the open-phase interval. The affected line has effective coupling
$`\alpha\beta_e`$ during that interval and nominal coupling $`\beta_e`$ afterward.

The code's time arguments are:

| Argument | Meaning |
|---|---|
| `T1` | Pole-opening time; `0.0 s` for the manuscript protocols |
| `T2` | Reclosure time; equals `T_op` when `T1 = 0` |
| `T2 - T1` | Open-phase duration |
| `T3` | `T_ev` for state comparisons; `T_h` for screening |
| `saveat` | Spacing of saved trajectory observations |
| `dt` | Maximum internal integration step during stochastic propagation |

For calibration-reference evaluation at every fitted hierarchy level (`M1`–`M4`),
use `T1=0.0`, `T2=0.8`, and `T3=0.8`, selecting the line catalogue and coefficient
set appropriate to that model. For the Figure 4 assessment, use `T1=0.0`,
`T2=1.5`, and `T3=2.5` without refitting. The state is not reset at `T2`;
when `T2=T3`, the run ends at the reclosure state.

When reclosure occurs after `T3`, the altered network remains active throughout
the observed interval. The original duration draw remains unchanged in the
importance-sampling likelihood ratio.

### Localized phase-endpoint noise

The paper uses one amplitude shared by the two endpoints of each faulted line.
Its sharing across scenarios follows the hierarchy: $`\sigma`$ for the global
model, $`\sigma_e`$ for `M3`, and $`\sigma_{e,z}`$ for `M4`. Writing the selected
amplitude as $`\sigma`$, the noise matrix is

```math
G_{e,a}(\sigma)=
\begin{bmatrix}
0 & 0\\
0 & \sigma M^{-1}\mathbf{e}_a\mathbf{e}_a^{\mathsf T}
\end{bmatrix},
\qquad a\in\mathcal N_0(e),
```

where $`\mathbf{e}_a`$ is the `a`th canonical vector in $`\mathbb{R}^n`$ and
$`M=\mathrm{diag}(m_1,\ldots,m_n)`$, with $`m_a>0`$. Independent endpoint
amplitudes are not part of the fitted hierarchy in this paper.

With the state ordering above, each matrix is diagonal and rank one for nonzero
amplitude, with its only nonzero entry at

```math
[G_{e,a}]_{n+a,n+a}=\frac{\sigma}{m_a}.
```

**The noise acts on phase, not frequency.** Its contribution to the phase equation
is

```math
d\theta_t=\omega_t\,dt+
\sum_{a\in\mathcal N_0(e)}\frac{\sigma}{m_a}
\mathbf{e}_a\theta_a(t)\circ dW_t^a.
```

Consequently, `omega` is the frequency-deviation state supplying the phase drift;
it is not the pathwise derivative of the noisy phase process.

This model depends on the phase reference: multiplying absolute phase coordinates
does not preserve invariance under adding a common constant to every phase.
Calibration data, initial conditions, and surrogate runs must use the same fixed
reference convention. In the checked source, `initial_state` instead chooses the
minimum-norm pre-fault solution $`\theta_0=L^+p(z)`$ with zero initial frequency
deviations. The input `Theta0` field is retained as metadata but is not used by
that initializer. This implementation convention needs to be reconciled with
the paper's fixed reference before reproducing the calibration. Re-centering or
wrapping the saved trajectories after simulation does not change the stochastic
model that was propagated.

The manuscript reports $`[\sigma]=\mathrm{s}^{-1/2}`$ in its state and inertia
normalization. Record that normalization with each fitted amplitude and retain
the coefficient $`\sigma/m_a`$ in the implemented matrix.

### Stratonovich integration

For the pathwise Stratonovich scheme implemented in the current module, select:

```julia
backend = :stratonovich_heun
```

The predictor and corrector use the **same Wiener increments** within each step.
For an open-phase step of length `h`, the scheme is

```math
\widetilde X=X_n+h f(X_n)+\sum_{a\in\mathcal N_0(e)}G_{e,a}X_n\Delta W_n^a,
```

```math
X_{n+1}=X_n+\frac h2\bigl[f(X_n)+f(\widetilde X)\bigr]
+\frac12\sum_{a\in\mathcal N_0(e)}G_{e,a}(X_n+\widetilde X)\Delta W_n^a,
\qquad \Delta W_n^a\sim\mathcal{N}(0,h),
```

where $`f(X)=A_e(\alpha)X+P(z)`$. These are the implemented Heun steps, rather
than an identification of the historical solver used for all manuscript runs.
The integrator lands on opening and reclosure
times rather than taking a stochastic step across a switching event. After
reclosure, propagation uses the nominal affine dynamics without further noise.

`dt` and `saveat` have different roles. For example, `dt=0.001` and `saveat=0.01`
use internal steps no larger than 0.001 s while saving observations every 0.01 s,
with switching times also retained. Report both settings and check step-size
convergence before interpreting calibrated parameters or overload probabilities.

### Deterministic moment propagation

The equivalent Itô drift during the open-phase interval is

```math
A_{e,\mathrm I}=A_e(\alpha)+\frac12\sum_{a\in\mathcal N_0(e)}G_{e,a}^{\,2}.
```

For the specified matrices, this correction belongs to the phase--phase block.
It changes the mean dynamics but is not, in general, a scalar change in the line
coupling parameter `alpha`.

The mean $`\mu=\mathbb{E}[X_t]`$ and covariance $`\Sigma`$ satisfy

```math
\dot\mu=A_{e,\mathrm I}\mu+P(z),
```

```math
\dot\Sigma=A_{e,\mathrm I}\Sigma+\Sigma A_{e,\mathrm I}^{\mathsf T}
+\sum_{a\in\mathcal N_0(e)}G_{e,a}
(\Sigma+\mu\mu^{\mathsf T})G_{e,a}^{\mathsf T}.
```

After reclosure, the equations reduce to

```math
\dot\mu=A\mu+P(z),\qquad
\dot\Sigma=A\Sigma+\Sigma A^{\mathsf T}.
```

The function
`moment_rhs(...; convention=:stratonovich)` evaluates these right-hand sides for
the matrices supplied to it. It does not integrate the piecewise moment system,
switch matrices at reclosure, build the observation and covariance targets, or
optimize the calibration objective. Those steps require the corresponding
calibration workflow. The current trajectory scorer accepts one scalar parameter
pair; dispatching the fitted `M3/M4` collections requires additional orchestration.

The Itô correction is used when forming Itô moment equations. It must not be added
a second time to the Stratonovich drift supplied to the Heun integrator.

## Installation and model checks

From the repository root:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
```

Retain the generated `Manifest.toml` and actual test output with the tested
release. The current tests should be extended to check the phase-endpoint
matrices and their nonzero Stratonovich–Itô correction.

The current `prepare_contingency` and `make_surrogate_score` support
`noise_structure=:phase_endpoints`. For each endpoint `r`, the builder creates
a `2n`-by-`2n` zero matrix and sets `(n+r,n+r)` to `sigma/m_r`.

The following example explicitly selects and checks that structure. It is an
API example using the current initializer, not a complete reproduction of the
paper's phase reference, case mapping, calibration, or Figure 4 data.

```julia
using CSV, DataFrames, Random
include("PowerGridsFunctions3.jl")

using .PowerGridsFunctions3

case = load_case(
    "data/wecc240/processed/branch240E3.csv",
    "data/wecc240/processed/bus240E3.csv"
)

system = prepare_system(case.df, case.df2; injection_scale=1.02)
line_row = 1  # API example only; resolve a manuscript fault using branch_map.csv.
alpha = 0.516
sigma = 1.5

contingency = prepare_contingency(
    system, line_row;
    alpha,
    sigma,
    noise_structure=:phase_endpoints
)

n = system.n
endpoints = (Int(case.df.From[line_row]), Int(case.df.To[line_row]))
expected_G = [zeros(Float64, 2n, 2n) for _ in endpoints]
for (k, r) in enumerate(endpoints)
    expected_G[k][n+r, n+r] = sigma / system.df2.Inertia[r]
end

@assert length(contingency.G) == length(expected_G)
for k in eachindex(expected_G)
    @assert isapprox(contingency.G[k], expected_G[k]; atol=1e-12, rtol=1e-12) "Noise matrix does not match the README model."
end

DFX = simulate_trajectory(
    contingency;
    T1=0.0,
    T2=1.5,
    T3=2.5,
    saveat=0.01,
    dt=0.001,
    backend=:stratonovich_heun,
    rng=Xoshiro(2026),
    include_frequency=true
)
```

This single-trajectory example uses the global `M2` pair, the Figure 4 time
settings, and one of its injection scales. The example row, seed, internal step,
and saved grid are not a reconstruction of the figure's complete run
configuration. In particular, `Xoshiro(2026)` is an example stream, not the
recorded common seed of the regenerated temporal studies.

To evaluate a calibration-reference trajectory, set `T2=T3=0.8`. Select a line
from `training_lines` for the global `M1/M2` calibration, or from `testing_lines`
for the additional `M3/M4` calibration records. Parameter fitting itself uses
the deterministic moment equations and calibration objective, not this single
realization. To assess `M3` or `M4` at the Figure 4 settings, use the pair already
fitted for that line or line/state case, respectively; do not substitute the
`M2` pair or refit at the later endpoint.

For Figures 9–10, set `injection_scale=1.0`, retain the global `M2` pair, and
vary only the time specified in the protocol table. Use the recorded common
random-seed configuration when reproducing the regenerated runs. Match each
parameter set to its actual model definition and numerical records; changing
the model or integration method does not establish that an earlier calibration
remains valid.

The output contains phase columns `x1`, ..., `xn`, optional frequency columns
`omega1`, ..., `omegan`, and `Time`. Reclosure is saved once. When changing the
operating point, scale the nominal power-injection vector and recompute the
initial equilibrium; use that same scaled operating state in all intervals.

## Dynamic overload indicators

For a monitored line `{i,j}`, the reduced flow proxy is

```math
p_{ij}(t)\approx\beta_{ij}[\theta_i(t)-\theta_j(t)].
```

The line score and global score are

```math
S_{ij}=\int_0^{T_{\mathrm{h}}}
\mathbb{I}\{|p_{ij}(t)|>\overline p_{ij}\}\,dt,
\qquad S=\sum_{\{i,j\}\in\mathcal{E}_m}S_{ij}.
```

The implementation uses a left-endpoint integration rule on the actual saved time
intervals. `Sij` is cumulative time above a limit; `S` is accumulated line-overload
time across the monitored set. Neither quantity is a peak-flow value or a direct
temperature calculation. The endpoint of the saved grid is not counted as an
additional time interval.

`line_overload_indicators` supports an explicit monitored-row subset. The current
`make_surrogate_score` instead aggregates over every processed branch row. Match
that choice to the intended monitored set before comparing a run with the paper.

Simultaneous overloads contribute separately to $`S`$, so the global score can
exceed $`T_h`$ even though each $`S_{ij}`$ is at most $`T_h`$. This accounts for
the nonzero global probability reported at $`\gamma=10\,\mathrm{s}`$ with a
10-s screening horizon.

The unconditional and fault-conditioned probabilities are

```math
\begin{aligned}
Q_{ij}(\gamma)&=\mathbb P(S_{ij}>\gamma),
&Q(\gamma)&=\mathbb P(S>\gamma),\\
Q_{ij}(e;\gamma)&=\mathbb P(S_{ij}>\gamma\mid e),
&Q(e;\gamma)&=\mathbb P(S>\gamma\mid e).
\end{aligned}
```

Here “unconditional” means averaged over the specified initiating-fault law; the
study as a whole remains conditioned on a fault occurring in the catalogue.
For positive thresholds, the global event need not equal the union of the
line-specific threshold events. In general,

```math
Q(\gamma)\ne\sum_{\{i,j\}\in\mathcal E_m}Q_{ij}(\gamma).
```

The primary output uses nominal monitored-line coefficients. Large phase
separations limit the validity of the linearized flow proxy.
`phase_difference_diagnostics` records per-path maxima and temporal exceedance
fractions; these are not ensemble probabilities. Severe cases require appropriate
nonlinear or EMT-level assessment.

## Cross-entropy importance sampling

Appendix E uses unweighted elite-based adaptation with 250 trajectories per
iteration, 20 iterations, 25 elites, and retention factor $`\kappa=0.9`$.
It learns categorical fault probabilities $`\phi`$ and one shared exponential
duration mean $`r`$. The factorized proposal does not learn line–duration
dependence. The initial categorical law is uniform, the initial proposal mean
is $`r^{(0)}=1.0\,\mathrm{s}`$, and the nominal mean remains
$`\tau_0=0.1\,\mathrm{s}`$.

For $`n_E=329`$ initiating lines, the nominal and proposal densities are

```math
p_Z(e,\tau)=\frac1{n_E\tau_0}
\exp\!\left(-\frac{\tau}{\tau_0}\right),\qquad
q_\nu(e,\tau)=\frac{\phi_e}{r}
\exp\!\left(-\frac{\tau}{r}\right),\qquad \tau\ge0.
```

The duration parameters $`\tau_0`$ and $`r`$ are means in seconds. The catalogue
size is 329, rather than the 25 lines used in either global calibration or testing.

### Elite selection and adaptation

At iteration $`\ell`$, select exactly the 25 largest global scores from the 250
sampled trajectories. Let $`\mathcal I_\ell`$ contain their sample indices. Ties
must be resolved to retain exactly 25 observations. The elite updates are

```math
\widehat\phi_e^{(\ell)}
=\frac1{25}\sum_{k\in\mathcal I_\ell}\mathbb I\{e_k=e\},
\qquad
\widehat r^{(\ell)}
=\frac1{25}\sum_{k\in\mathcal I_\ell}\tau_k.
```

The manuscript then smooths probabilities and duration means:

```math
\begin{aligned}
\phi_e^{(\ell)}
&=0.9\,\phi_e^{(\ell-1)}+0.1\,\widehat\phi_e^{(\ell)},\\
r^{(\ell)}
&=0.9\,r^{(\ell-1)}+0.1\,\widehat r^{(\ell)}.
\end{aligned}
```

Categorical probabilities are renormalized after each update. No likelihood
weights enter these updates. The elite score threshold is distinct from the
final event threshold $`\gamma`$. Adaptation stops after 20 iterations; the
paper does not use a separate convergence stopping rule. The current code orders
score ties by sample index, while its rate update differs from the mean update
above, as explained below.

### Frozen proposal and probability estimates

After adaptation, freeze both components, $`\phi^*=\phi^{(20)}`$ and
$`r^*=r^{(20)}`$, and generate a fresh final batch. Maintain
$`\phi_e^*>0`$ for every nominally possible initiating line and $`r^*>0`$.
With the same conditional stochastic-driver law under nominal and proposal
sampling, the complete likelihood ratio is

```math
w_k
=\frac{r^*}{n_E\phi_{e_k}^*\tau_0}
\exp\!\left[
\left(\frac1{r^*}-\frac1{\tau_0}\right)\tau_k
\right].
```

No additional driver likelihood factor is needed. For a strict global exceedance,
the ordinary importance-sampling estimate is

```math
\widehat Q(\gamma)
=\frac1N\sum_{k=1}^N w_k\,\mathbb I\{S_k>\gamma\}.
```

For a conditional risk-map entry and a conditional global score, use

```math
\begin{aligned}
\widehat Q_{ij}(e;\gamma)
&=\frac1{N\pi_e}\sum_{k=1}^N
w_k\,\mathbb I\{e_k=e\}\,\mathbb I\{S_{ij}^{(k)}>\gamma\},\\
\widehat Q(e;\gamma)
&=\frac1{N\pi_e}\sum_{k=1}^N
w_k\,\mathbb I\{e_k=e\}\,\mathbb I\{S_k>\gamma\},
\qquad \pi_e=\frac1{n_E}.
\end{aligned}
```

The denominator uses the nominal mass $`\pi_e`$, rather than the learned
proposal mass $`\phi_e^*`$. The Figure 5 entries measure more than one second
of accumulated element exposure within the 10-s horizon. They do not measure
the probability that the open-phase duration itself exceeds one second.

These formulas specify the conditional estimates. The standard scorer returns
only the global scalar score, and `final_samples.csv` does not retain every
path's line-specific indicators. Producing the full fault–element matrix requires
retaining the individual $`S_{ij}`$ values or replaying the saved trajectories
from their durations, fault indices, driver seeds, and exact model settings.

All comparisons are strict `>`, including at `γ = 0`. Final probability
estimates use ordinary weights and are not clipped to `[0,1]`. Normalized weights
are reserved for diagnostics. Zero observed events do not establish zero risk.
Keep the original duration draw in the weight even when it exceeds the screening
horizon and the altered network remains active throughout the observed trajectory.

### Sampling uncertainty and weight diagnostics

For $`Y_k=w_k\mathbb I\{S_k>\gamma\}`$, the final-batch standard error is

```math
\widehat{\mathrm{se}}(\widehat Q)
=\sqrt{\frac{\sum_{k=1}^N(Y_k-\widehat Q)^2}{N(N-1)}},
\qquad
\operatorname{RelSE}(\widehat Q)
=\frac{\widehat{\mathrm{se}}(\widehat Q)}{\widehat Q}.
```

The standard-error calculation requires $`N>1`$ and a finite contribution
variance; relative SE additionally requires $`\widehat Q>0`$. With positive
categorical masses, $`r^*>\tau_0/2`$ is a sufficient condition for finite second
moments of the weights in this exponential family.

The weight-based diagnostics in Table III are

```math
\operatorname{ESS}_w
=\frac{\left(\sum_{k=1}^N w_k\right)^2}{\sum_{k=1}^N w_k^2},
\qquad
\widetilde w_k=\frac{w_k}{\sum_{j=1}^N w_j},
\qquad
\widetilde w_{\max}=\max_k\widetilde w_k.
```

Weight ESS describes the distribution of all weights. It does not replace the
event-specific standard error. The run driver also records event-contribution
ESS and hit counts as additional diagnostics.

### Mean–rate convention in the current sampler

In a mean-parameterized sampler, a unit-exponential draw is multiplied by the
duration mean:

```julia
using Random
rng = Xoshiro(2026)  # Illustrative stream; not a manuscript run identifier.

tau0_mean_s = 0.1
proposal_mean_s = 1.0  # Initial value; use the frozen learned mean for estimation.

tau_nominal = tau0_mean_s * randexp(rng)
tau_proposal = proposal_mean_s * randexp(rng)
```

The checked Julia implementation instead uses `randexp(rng) / rate`.
Its fields `r0`, `res.r`, and `lambda` are rates in inverse seconds, and `res.π`
contains the learned categorical proposal. Thus the manuscript's nominal law
requires `lambda = 10.0`, or `nominal_duration_rate = 10.0` in the configuration.
The current setting `0.1` represents a mean of 10 s.

With $`\lambda_0^{\mathrm{rate}}=1/\tau_0`$ and
$`\lambda_q^{\mathrm{rate}}=1/r^*`$, the equivalent likelihood is

```math
w_k
=\frac{\lambda_0^{\mathrm{rate}}}
{n_E\phi_{e_k}^*\lambda_q^{\mathrm{rate}}}
\exp\!\left[
\left(\lambda_q^{\mathrm{rate}}-\lambda_0^{\mathrm{rate}}\right)\tau_k
\right].
```

For fixed nominal and proposal laws, this rate-form likelihood is equivalent
to the mean-form expression. The adaptation sequences still differ:
`cem_exponential` currently updates its rate by smoothing the reciprocal elite
mean. Reproducing Eq. (E11) requires smoothing the means first and taking a
reciprocal only where a rate-based sampler or likelihood needs one. Changing a
field name or only the nominal rate does not implement that update. Historical
outputs must retain the convention used when they were generated.

### Configuration and run driver

For the phase-endpoint Heun model and the paper's nominal duration law, the
relevant top-level entries in the TOML configuration are

```toml
backend = "stratonovich_heun"
noise_structure = "phase_endpoints"
nominal_duration_rate = 10.0
proposal_initial_rate = 1.0
```

The two rate entries represent means of `0.1 s` and `1.0 s`, respectively.
These settings do not resolve the mean-smoothing update, phase-reference
convention, or 329-line catalogue mapping. Complete those implementation and
input checks before treating a run as a reproduction of Paper 3.

The driver command, with a new output directory, is

```sh
julia --project=. scripts/run_wecc_cem.jl config/wecc240.toml results/wecc240/runs/wecc-run-001
```

Use a small final batch when checking a revised configuration. The driver uses
separate adaptation and final-estimation streams, and all stochastic trajectory
draws use the RNG supplied to the scorer. Failed or nonfinite solves raise an
error rather than adding a non-exceedance to the estimate. Several thresholds
can be evaluated from the same final batch; in that case, adaptation is counted
once. Each displayed CEM run in the paper's timing table instead includes its
own adaptation. The current scorer and cached contingency models are serial;
parallel evaluation requires separate mutable caches and random streams.

## Saved outputs and reproducibility

| File | Contents |
|---|---|
| `summary.csv` | Final sample count, estimate, SE, relative SE, ESS, maximum normalized weight, event ESS, hit count, and stage times |
| `final_samples.csv` | Sampled line, duration, score, driver seed, and log-weight |
| `pilot_samples.csv` | Adaptation samples and elite flags |
| `adaptation_history.csv` | Iteration-level scores, thresholds, and duration-parameter history, with the mean/rate convention identified |
| `adaptation_phi.csv` | Categorical proposal history |
| `proposal.csv` | Frozen line probabilities and shared duration parameter; identify whether the stored field is a mean or rate |
| `run.toml` | Experiment settings, seeds, environment, timing scope, and source/input hashes |
| `bus_map.csv`, `branch_map.csv` | State-index and original-case mappings |
| `checksums.csv` | Checksums of saved run files |
| `Project.toml`, `Manifest.toml` | Project specification and resolved environment when available |

Preserve samples as well as seeds. Record the phase reference, mass normalization,
state ordering, the amplitude shared by the fault endpoints, opening and reclosing
times, internal `dt`,
output `saveat`, and event-comparison convention. Keep the exact source revision
that generated each result.

For calibration and state-error figures, record the experiment name, model
level, line-catalogue membership, calibration or assessment role, injection
scale, `T_op`, `T_ev`, observation mask, and parameter-fit identifier. A global
`testing_lines` identifier can occur in an `M3/M4` calibration record at `0.8 s`
and in a Figure 4 assessment record at `(T_op, T_ev) = (1.5, 2.5) s`; these
records must remain distinguishable.

Link the one global `M2` pair, the 25 line-specific `M3` pairs, and the 1,150
case-specific `M4` pairs to their actual calibration inputs and optimization
records. Record the objective terms, covariance-target source, regularization,
and optimizer settings for each fitting level. A case-specific pair does not
imply that a covariance was estimated from a single deterministic EMT trajectory.

For the regenerated temporal studies, retain the common seed, source revision,
input and output hashes, and plotting configuration. Record the shared-endpoint
check at `T_op = T_ev = 1.5 s` and its reported `[0.068, 0.086]` range.
Distinguish moment-based state predictions from individual trajectories and
empirical ensemble means, recording any ensemble size and averaging rule.
These numerical records must not treat a seed as an input to the exact
deterministic moment solution.

Record adaptation and estimation runtimes separately, including compilation and
initialization policies. The current driver records input loading and nominal
system preparation separately from the adaptation-plus-estimation timer. File
serialization is also outside that timer, so its `total_time_s` is not complete
end-to-end latency. Read [REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) for the
run-record specification and [VALIDATION_STATUS.md](docs/VALIDATION_STATUS.md) for
the checks completed during the earlier preparation stage. A new release should
add the actual phase-endpoint test results and its resolved model, phase-reference,
duration-parameter, and catalogue settings.

## Calibration archive and ParaEMT provenance

The reference records have three distinct roles:

| Reference family | Line catalogue and operating states | Time settings | Use |
|---|---|---|---|
| Global calibration | 25 `training_lines` × 46 scales = 1,150 cases | `T_op = T_ev = 0.8 s` | Fit the global `M1/M2` coefficients |
| Additional specialized calibration | 25 `testing_lines` × 46 scales = 1,150 cases | `T_op = T_ev = 0.8 s` | Fit 25 `M3` pairs and 1,150 `M4` pairs from the same additional reference family |
| Figure 4 assessment | The same 25 `testing_lines` × 46 scales = 1,150 cases | `T_op = 1.5 s`, `T_ev = 2.5 s` | Score `M0`–`M4` with all coefficients fixed |

The exact global partition is given under
[Training and testing fault identifiers](#training-and-testing-fault-identifiers).
The specialized calibration enlarges the reference information available beyond
that used by the global fit; it does not make every individual local fit larger
than the global fit. `M3` and `M4` organize the same additional reference family
into different parameter-sharing rules. Archive membership and completeness
must be established from scenario metadata, not from the number of ZIP files.

Earlier repository documentation describes a sweep over 15 open-phase durations
with **17,250** line/scale/duration combinations. That description remains subject
to verification against an archive manifest. It is a separate archive description, not the
definition of Figures 9–10: those figures use nominal injections without an
injection-rescaling sweep. None of these counts determines the number of
independent stochastic realizations.

The calibration dataframes are stored as ZIP archives because of the number
and total size of the CSV files:

| Data source | Repository directory | Available archives |
|---|---|---|
| ParaEMT reference trajectories | [`data/wecc240/calibration/emt/`](data/wecc240/calibration/emt/) | `ParaEMT1.zip` through `ParaEMT14.zip` (14 archives) |
| Surrogate trajectories | [`data/wecc240/calibration/surrogate/`](data/wecc240/calibration/surrogate/) | `Surrogate1.zip` through `Surrogate14.zip` (14 archives) |

Download the required archives from the appropriate directory and extract
each into its own subdirectory, named after the archive, to avoid overwriting
files with matching names. For example, extract `ParaEMT1.zip` into
`data/wecc240/calibration/emt/ParaEMT1/` and `Surrogate1.zip` into
`data/wecc240/calibration/surrogate/Surrogate1/`. Match reference and surrogate
trajectories using their scenario identifiers and metadata, not ZIP numbers.

Keep EMT references and surrogate outputs in different directories. A historical
filename beginning with `ParaEMTDF` does not identify the generating simulator.
Each manifest entry must record that source, the exact line mapping, operating
scale, `T_op`, `T_ev` or `T_h`, projection/units, model-specific calibration or
assessment role, and checksum. Retain the global training/testing catalogue
membership separately from that role. Include the random-seed configuration
when trajectory generation or numerical assessment uses sampling. Two files
with the same fault label need not belong to the same experiment. Keep the
regenerated Figures 9–10 records distinguishable from their earlier versions.

For the **global `M1/M2` calibration collection**, populate the metadata with
its training trajectory records and paths to the extracted CSV files, then run:

```sh
python scripts/index_calibration.py --metadata YOUR_METADATA.csv --data-root . --output data/wecc240/metadata/calibration_manifest.csv --require-1150
```

In this example, `--require-1150` applies to the 1,150-case global-calibration
collection. Keep the additional `M3/M4` calibration references and the Figure 4
assessment in separate manifests. Each also has 1,150 line/state cases, but their
line membership or time settings differ from the global-calibration collection.
Do not combine families or multi-duration records merely to satisfy a count.
Verify the actual line identifiers, the 46 scales, time settings, and model roles;
a count check alone does not establish the partition or prevent fitting on
assessment records.

Capture ParaEMT provenance from the checkout and Python environment that generated
the reference trajectories:

```sh
python scripts/capture_paraemt_provenance.py /path/to/ParaEMT_public provenance/paraemt/calibration-run --run-label wecc240-calibration
```

This records the full commit, local modifications, input/source hashes, and Python
environment. The upstream `main` URL is a project link, not a historical version
identifier. Use the actual recorded commit in the release citation. See
[PARAEMT_PROVENANCE.md](docs/PARAEMT_PROVENANCE.md).

The final reproducibility archive must also include the raw-to-processed case
transformation, EMT switching and projection scripts, calibration optimizer, and
analysis scripts used to generate figures and tables. These were not all present
in the supplied source package.

## Data availability, citations, and licensing

The ParaEMT reference and surrogate calibration dataframes are publicly
accessible in the ZIP archives linked under
[Calibration archive and ParaEMT provenance](#calibration-archive-and-paraemt-provenance).

Freeze the tested code as a versioned release and archive the associated reference
data with a manifest and checksums. Link the code revision and data version in
the paper's bibliography and the release record. The checked repository has no
`manuscript/` directory or completed archival DOI record; this README does not
assign an unverified release identifier.

The manuscript cites this repository for the exact fault identifiers, the global
`M1/M2` training/testing partition, and the additional `M3/M4` calibration
allocation documented above. Versioned experiment records should also identify
the regenerated common-seed temporal studies and their replacement figures.
A repository citation is:

> A. Almada, “PowerGridREserach: Power-grid dynamic screening code,” GitHub
> repository. https://github.com/AyrtonAlmada/PowerGridREserach

Associate that citation with the actual code commit and data manifest when
reproducing a reported experiment. A link to the current repository does not
identify the historical revision that generated a result.

When using this study, cite the paper as well as the code and data version:

> A. Almada, L. Pagnier, I. Goldshtein, and M. Chertkov,
> “Counterfactual Screening of Rare Secondary Overloads in Power Grids with a
> Stochastic Surrogate for Electromagnetic Transient Simulations,”
> [arXiv:2611.20212](https://arxiv.org/abs/2611.20212).

The related studies are available at [arXiv:2510.18007](https://arxiv.org/abs/2510.18007)
and [arXiv:2602.12293](https://arxiv.org/abs/2602.12293). The manuscript bibliography
also identifies the ParaEMT publications and case-data sources.

Preserve the [upstream notice](data/wecc240/upstream/UPSTREAM_LICENSE.md) for the
original case inputs. The checked tree contains no root project `LICENSE` file;
the code's licensing terms should be specified by the rights holders. An upstream
notice does not by itself license this project's code.

This software supports research into contingency screening. It is not a protection
relay implementation or an operational security certification. Probability-zone
boundaries and overload-duration thresholds must be identified for each study;
they are not universal protection requirements.
