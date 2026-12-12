# Numerical Behavior

This page documents the library's contract around numerical edge cases so users know what to expect and how to build robust systems on top of it.

## NaN propagation

ctrlpp does **not** silently clamp, saturate, or replace NaN/Inf values that
arise from user-supplied inputs. If you feed a controller or estimator inputs
that produce intermediate overflow (for example, a PID with `Kp = 1e200` and
`error = 1e200`), the output will be NaN or Inf.

This is intentional. In a real-time control system, a NaN in the actuator
command is a loud signal that something upstream is broken. Silently clamping
the output to a "safe" value would mask the root cause and make debugging
harder.

**Your responsibility:** validate inputs at system boundaries (sensor readings,
setpoints, configuration parameters) before passing them to ctrlpp. The library
trusts that inputs are mathematically reasonable.

### Where that contract has been narrowed

The paragraph above no longer describes the whole library, and the exceptions
are named individually rather than as a category. A surface that carries a
carried state, rather than merely producing an output, cannot honor
faithful propagation and remain usable: one poisoned sample destroys the memory
permanently, and every later step then produces NaN from valid data. Those
surfaces **reject** instead.

**Reject a non-finite operand before mutating anything** (a rejected step leaves
the carried estimate bitwise unchanged and reports the specific cause on the
failure channel):

| Surface | Return |
|---|---|
| `kalman_filter::update` | `expected<void, kalman_update_error>` |
| `ekf::update` | `expected<void, ekf_update_error>` |
| `ukf::update` | `expected<void, ukf_update_error>` |
| `mekf::update` | `expected<void, mekf_update_error>` |
| `manifold_ukf::update` | `expected<void, manifold_ukf_update_error>` |
| `luenberger_observer::update` | `expected<void, luenberger_update_error>` |
| `mhe::update` | `expected<void, ekf_update_error>` (forwarded from the embedded filter) |
| `nmhe::update` | `expected<void, ekf_update_error>` (forwarded from the embedded filter) |
| `complementary_filter::update`, all three overloads | `expected<void, cf_update_error>` |
| `particle_filter::update` | `expected<void, pf_update_error>` (particles, weights and random generator unchanged on refusal) |
| `rls::update` | `expected<void, rls_update_error>` |
| `recursive_arx::update` | `expected<void, recursive_arx_update_error>` (forwarded from the embedded `rls`, plus a non-finite input) |
| `online_planner_2nd::update`, `online_planner_3rd::update` | `expected<void, trajectory_error>` (a non-finite target) |
| `pid::set_params`, `pid::set_integral` | `expected<void, pid_config_error>` |
| `pid::compute`, both overloads | `expected<vector_t, pid_step_error>` |
| `mrac_controller::evaluate` | `expected<input_type, mrac_step_error>` |
| `l1_controller::evaluate` | `expected<input_type, l1_step_error>` |

The last three carry a payload where the estimator updates carry none, because a
controller step produces the command it was asked for. A refusal there means the
caller has **no control output for this cycle**, which is a materially different
situation from an estimator declining a measurement and leaving its estimate
standing: an actuator will be driven by something regardless. The caller decides
what -- hold the last successful command, drive a configured safe value, or fail
over -- and the controller does not choose, because the right answer is a
property of the plant.

Two of those surfaces reject more than a non-finite operand. `pid::compute` also
rejects a step that is not a positive finite duration; it used to answer a
non-positive step with the stored output on the *success* path, which the caller
could not tell apart from a freshly computed command, so a stopped clock read as
a steady loop. And `pid::compute`'s four-argument overload rejects a non-finite
tracking signal before delegating, because that signal is back-assigned into the
integrator once the cycle succeeds.

**Rejected at construction, so the operand never enters the recursion at all.**
`kalman_filter`, `ekf`, `ukf` and `rls` are built through a fallible `create`
which is their only construction path, and which rejects a configuration
carrying a non-finite `Q`, `R`, `x0` or `P0` (`filter_error`), or -- for `rls` --
a forgetting factor outside `(0, 1]`, an initial covariance that is non-finite, asymmetric or indefinite, or a
covariance bound that is not finite or not positive (`rls_error`). `mhe`, `nmhe` and `recursive_arx`
embed one of those types and forward its rejection. This is the earliest point
at which such a mistake can be reported, and reporting it here is what keeps it
from surfacing as a non-finite estimate several steps later, in a place that
names nothing.

The boundary is **finiteness, symmetry and definiteness**. A `Q`, `R` or `P0`
whose asymmetry exceeds the rounding bound is refused as
`asymmetric_process_noise`, `asymmetric_measurement_noise` or
`asymmetric_initial_covariance`, and one whose asymmetry is within it is stored
as its symmetrized matrix (see
[the drift convention below](#rounding-drift-is-accepted-structure-is-refused)).
A matrix with an eigenvalue below `-floor`, with the floor
`max(N eps max|M_ij|, N denorm_min)` (the symmetric eigensolver's
backward-error order, kept from underflowing to zero), is refused as
`indefinite_process_noise`, `indefinite_measurement_noise` or
`indefinite_initial_covariance`: a matrix that is not symmetric positive
semidefinite is not a covariance, for any filter. The same checks run in `mekf`
and `manifold_ukf` after their initial quaternion, and in
`kalman_filter::set_noise` and `kalman_filter::reset_covariance`, which refuse
before assigning anything. A singular positive semidefinite matrix (a singular
or zero `P0`, a rank-one `Q`, a noiseless `R`) is accepted, and so is an
ill-conditioned one with entries many orders of magnitude apart: conditioning
is a numerical-behavior question, which is what this page is about, and not a
domain violation.

`particle_filter` is built the same way, through `create` or
`make_particle_filter`, and additionally refuses a singular `R`, because it
scores every particle with `R`'s inverse and log-determinant. A singular
positive semidefinite `Q` or `P0` is still accepted. The refusals are listed in
[particle-filter.md](../../api/estimation/particle-filter.md).

**Still propagate faithfully,** with no rejection channel:

- **`predict` on every estimator in the table.** Its input is a command the
  caller already owns and the plant already took, so refusing it would leave the
  filter with no propagation for a step that happened. A prediction that poisons
  the carried estimate is not silent: the next `update` rejects, names the cause,
  and, on a type with a `health()` query, latches it to `non_finite_estimate`. The two
  unscented filters, `ukf` and `manifold_ukf`, report it earlier: their
  `predict` judges what it produced and latches `non_finite_estimate` as soon as
  it returns.
- **The configuration and reset paths that are not fallible.**
  `luenberger_observer`'s constructor, `set_gain`, `set_model` and `reset`,
  and `kalman_filter::set_model`, assign what they are given. A value
  that seeds the carried state, such as an initial parameter matrix, is refused
  by the next step, which latches the type's `health()` query, which is what
  that query exists for. A value the step only multiplies by, such as an
  observer gain or an adaptation rate, makes every step's result non-finite, so
  every step is refused as `non_finite_result` and `health()` is not latched.
  `pid` is the exception: `create`, `set_params`
  and `set_integral` refuse a non-finite or contradictory value with a
  `pid_config_error`, and `freeze_integral` and `reset` take no value that
  could be non-finite. `create` is its only construction path; the
  constructor is private. So are `mrac_controller::create` and
  `l1_controller::create`, which refuse a non-finite or indefinite
  configuration with an `mrac_error` or an `l1_error`; the `reset` of either
  restores the values its `create` accepted.
- **`l1_controller`'s projection, in one specific case.** The elementwise clamp
  propagates a `NaN` unchanged, but it *replaces* an infinity with the configured
  bound whenever that bound is finite -- so a finite, in-range command can come
  out of an estimate that carries no information, and nothing downstream can
  detect it. That substitution is reported through `health()` as
  `projection_clamped_non_finite` rather than through the failure channel,
  because the cycle did produce the command the algorithm prescribes. See the
  L1 API page for the mechanism.
- **`ekf_config::numerical_eps`, and the scalar options of the quaternion
  filters** (`mekf_config::dt` and `numerical_eps`, the geodesic-mean options of
  `manifold_ukf_config`, and the gains and step of `cf_config`). Their factories
  validate the initial quaternion, the noise and initial covariances, or both,
  but not these scalars.
- **The online planners' `reset` and `sample`.** Their position and time
  arguments are not checked; only `update`'s target is.
- Every other surface in the library not named above. The propagation contract
  above is what governs them.

## What the library does guard against

ctrlpp hardens its internals against degenerate-but-valid inputs that would
otherwise produce silent corruption through intermediate overflow:

- **Spline knot spans:** B-spline evaluation treats a knot span as empty only
  when it is exactly zero, the 0/0 := 0 convention of the B-spline recurrences,
  and evaluates every positive span as given. A span short enough that a
  derivative control point overflows is refused by `bspline_trajectory::create`
  as `spline_error::unrepresentable_spline` instead of being evaluated.

- **Thomas solver pivot collapse:** The tridiagonal solver checks every pivot
  once during forward elimination against a counted rounding bound scaled by
  the pivot's row, and refuses a pivot it cannot tell from zero (a NaN pivot
  included) as a typed error instead of returning a solution. The cyclic solver
  applies the same refusal to its Sherman-Morrison denominator, which vanishes
  exactly when the cyclic matrix is singular. `cubic_spline::create` reports
  either refusal as `spline_error::unrepresentable_spline`.

- **DARE arithmetic range, and what a common rescale carries:** The discrete
  algebraic Riccati equation solver equilibrates the weights before forming the
  symplectic matrix, then establishes two things about the answer before
  reporting success: that it retains more than half of the scalar type's
  significand, and that the closed loop it produces is inside the unit disk. The
  first is a statement about the ANSWER rather than about the residual, and the
  distinction is load-bearing: measured over 2.5 million poses against
  extended-precision solutions by a different algorithm, the answers that keep
  half the significand and the answers that do not are *contiguous* on the
  residual, so no threshold on that quantity separates them. What is compared
  instead is an estimate of the answer's own relative forward error, obtained by
  inverting the residual map's derivative -- the Stein operator built from the
  closed loop -- against the residual, and the margin it is compared against is
  `sqrt(eps)`, which for a radix-2 type is exactly the retention of half the
  fractional significand bits and is therefore derived rather than fitted. It
  returns
  `ctrlpp::expected<dare_result<Scalar, NX, NU>, dare_error>`, so a refusal is
  named rather than represented by a bare empty result:
  `dare_error::non_finite_input` when A, B, Q or R contains NaN or Inf, and
  `dare_error::arithmetic_limit` when finite inputs cannot produce a verified
  stabilizing result at the scalar type's precision.

  Equilibration's claim is that multiplying both weights by a common positive
  factor poses the same arithmetic problem, and the verification has to honor
  that claim rather than re-introduce the range limit the equilibration removed.
  So the verification runs on the equilibrated problem and the claim about the
  caller's own scale is **carried** across the rescale: the equation is
  homogeneous of degree one in `(P, Q, R)` together and the gain is homogeneous
  of degree zero, so the accuracy estimate is homogeneous of degree zero -- the
  residual it inverts and the solution norm it divides by both scale by the same
  factor -- and the stabilizing spectrum and the definiteness transport unchanged
  as well. Only what homogeneity cannot supply is checked directly -- that the
  rescaled solution is finite, and that it is still positive semi-definite at the
  scale actually returned.

  The check is still repeated at the caller's scale wherever its operands
  resolve, with every magnitude formed by dividing out the operand's largest
  entry first, so it neither overflows nor underflows on finite operands. It
  cannot widen what is accepted; where it resolves and disagrees, **it
  declines**, and where it cannot be formed the carried claim stands alone.

  What is carried and what is refused. Every common-scaled pose whose answer the
  type can represent, and whose answer retains more than half the significand, is
  carried. The ceiling is a derived property -- `max_finite /
  max|P_equilibrated|`, the point at which the returned solution itself stops
  being representable -- and not a constant. At the bottom the binding quantity is
  the rescale's own precision: once the product is subnormal the answer loses
  significand, the gain it implies departs from the equilibrated gain, and the
  solver refuses once that departure exceeds the counted-operation margin. In the
  weight-RATIO direction the binding quantity is the accuracy estimate: a state
  weighting whose condition number reaches `1e8`, or an input weight ten decades
  under the state weight, produces an answer that has lost more than half the
  significand, and it is refused rather than returned.

- **CARE arithmetic range, at both ends:** The continuous algebraic Riccati
  solver verifies the solution it extracted -- residual bound and
  closed-loop spectrum -- before reporting success, on every solve. **That is
  true of every selectable method, not only of the default one**, and it is one
  rule reached from three paths rather than three rules that resemble each
  other. It used to be true of the default alone: on a controllable and
  detectable near-axis family the two Schur tags returned an unstable closed
  loop in 150 of 814 and 156 of 839 successes, while the published result
  contract promised a stabilizing matrix without qualifying by method. A Schur
  method that cannot certify what it extracted now declines with
  `care_error::unverified_solution`. Both legs of that verification are counted
  rather than tuned, and the residual leg is counted at the basis the extraction
  actually reads: every continuous path takes its subspace basis from a
  `2n`-by-`2n` factorization, the two Schur tags from the Hamiltonian and the
  default tag from the sign-function projector, so the bound counts a
  `2n`-by-`2n` Householder factorization and its solve. Counting it at `n` would
  under-count every path by roughly a factor of eight and refuse answers that are
  correct. The closed-loop leg walks the factor block by block and decides each
  2 by 2 block by its discriminant, because a block holding two real eigenvalues
  has a half-trace that is neither of them and testing the half-trace can certify
  a mode in the open right half-plane. Every
  magnitude entering that verification, and entering the iteration's own
  convergence test, is computed in a form that neither overflows nor underflows
  on finite operands: a magnitude is formed by dividing out the operand's
  largest entry first, so a matrix of finite entries whose sum of squares would
  leave the top of the range still yields a finite magnitude, and one whose sum
  of squares would leave the bottom still yields a nonzero one. **A magnitude
  that cannot be resolved declines rather than certifies** -- an infinite
  comparison on both sides is not evidence, and a residual scale of zero would
  turn the acceptance test into `0 <= 0`.

  The bottom of the range is where the default path actually failed, and the
  rest of this entry is about that path specifically. Its
  stable-subspace factorization compares a squared quantity against an absolute
  floor -- the scalar type's smallest normal value -- and the quantity in
  question is the square of the solution's own coupling. A solution smaller than
  the square root of the smallest normal value therefore had the information
  discarded, and the solver returned success carrying `P = 0`. It now rescales
  that factorization by an exact power of two derived from the operand, which
  the factorization is equivariant under, and the band is answered rather than
  lost. Where the rescale does not reach -- the Newton step forms its own
  inverse, whose entries are reciprocal squared magnitudes and reach zero
  independently -- the answer is refused, not returned.

  A solution below the representable band is therefore **declined**, and so is
  one the arithmetic can form but not verify.

  **`ctrlpp::care` equilibrates both weightings before it builds the
  Hamiltonian**, for every method tag. It divides `Q` and `R` by the smallest
  power of two at or above their largest entry, solves at that scale, and
  multiplies the solution back, exactly, because a power of two changes only the
  exponent. The equation is homogeneous of degree one in `(P, Q, R)` taken
  together, so the rescale changes nothing about the answer, and the gain
  `K = R^-1 B' P` does not move at all.
  What it changes is which poses have an answer: the rescale is a block-diagonal
  similarity of the Hamiltonian -- with `D = diag(I, sI)`, `D^-1 H D` is exactly
  the Hamiltonian of the divided pose -- so it cannot move the spectrum, and the
  divisor is chosen to land both off-diagonal blocks at unit order at once.

  Swept over eighteen decades of a common rescale in both directions, on a
  comfortably damped family and a structurally simple one: **all three tags
  answer all 1,152 draws of each population.** Without the equilibration the
  default answers 652 and 655, and only `balanced_schur_care_method`, whose
  DGEBAL-style balance is the same similarity by a different route, answers every
  draw. A caller whose weights sit far from their dynamics' own scale does not
  need to select a tag to get an answer; see
  [lqr](../../api/control/lqr.md) for what the tags cost in arithmetic.

  **Both Riccati solvers decide definiteness with one check,
  `detail::psd_within_rounding`**, at the extraction, at the discrete
  verification and at the discrete re-check at the caller's scale. It divides an
  `n x n` solution `P` by the power of two `s` at or above its largest entry, so
  its verdict does not depend on `P`'s scale, adds a shift `tau` to the diagonal
  of `P_s = P / s`, and accepts when a Cholesky factorization of `P_s + tau I`
  completes. With `u = eps / 2`, `gamma_k = k u / (1 - k u)`,
  `f = ||P_s||_F` and `d = max(0, max_i (P_s)_ii)`:

      tau = (u f / (1 - u) + w d) / ((1 - w) (1 - (m + 1) u)),
      w = u + c_n (1 + u),   c_n = n gamma_(n+1) / (1 - gamma_(n+1))

  `u f / (1 - u)` bounds how far one rounding per entry moves the smallest
  eigenvalue (Weyl's inequality); `w d` covers the one rounding of each shifted
  diagonal entry and Demmel's completion condition `lambda_min(H) > c_n` on the
  diagonally scaled matrix `H` (Higham, *Accuracy and Stability of Numerical
  Algorithms*, 2nd ed., 2002, Thm 10.7, p. 200); and `m = ceil(n^2 / 2) + 7` counts
  the roundings in evaluating `tau` itself, the norm's included, so the computed
  shift lies strictly above the real one. The factorization therefore completes
  on every matrix within one rounding per entry of a positive semi-definite
  matrix. The theorem's failure clause bounds what is accepted: a matrix passes
  only if `lambda_min(P) > -s (tau + (c_n (1 + u) + u) (d + tau))`, a band of
  order `n^2 u max|P_ij|`. A solution whose own forward error leaves it indefinite
  beyond that band is refused as `non_psd_solution`, because a consumer such as
  the MPC terminal weight needs a positive semi-definite matrix.

  **The acceptance check's cost is now TIMED, and the counted figure it replaces
  was not a cost.** The operation count put the continuous check at "at most
  8.3 percent" of the solve; timed with the check as the independent variable it
  exceeds that at every `NX` from 4 to 24, reaching 14.9 percent, and it runs from
  0.87x to 2.00x the counted figure depending on the tag and the size. A count is
  an honest statement about arithmetic and a poor predictor of wall time at sizes
  where the whole working set is cache-resident, so budget from a timing. The
  selection between tags is unaffected: the default pays the larger RELATIVE
  overhead precisely because it has the cheaper solve to pay it out of, and it
  wins on absolute time at every swept size.

  Those counts are **pinned by an assertion**, not merely recorded here, so a
  future tightening of the acceptance rule that costs those answers breaks a
  test rather than leaving this recommendation wrong.

  Two criteria agree that the answers are right, and they are worth
  distinguishing. Each draw's gain is compared against the same pose at unit
  weight scale, which is a **scale-invariance consistency check**: the gain
  `K = R^-1 B' P` does not move under a common rescale, so the two must agree --
  but the reference comes from the same solver under the same tag, so it cannot
  detect an error common to both scales, and a weight-scale defect is exactly
  that error. The structurally simple family additionally admits a **closed
  form**: for `A = -I`, `B = I`, `Q = R = sI` the equation collapses to
  `p^2 + 2sp - s^2 = 0`, giving `P = s(sqrt(2) - 1) I` and a gain of
  `(sqrt(2) - 1) I` at every `s`. That criterion owes the solver nothing. Zero
  disagreements under either, for all three tags, with a worst relative error
  against the closed form of `8.04e-16` for the default tag and `6.70e-16` for
  the two Schur tags.

  **This does not mean the balanced variant answers everything.** It answers the
  poses a bad weight scale would otherwise lose. On the near-axis band -- where a
  plant eigenvalue is driven toward the imaginary axis and the stable and
  unstable invariant subspaces stop being separated -- the same variant declines
  every one of 112 poses, and no balance repairs that, because the obstacle is
  the pose rather than its scaling.

- **L1 DC gain inversion:** The L1 adaptive controller validates that the
  predictor model's DC gain is invertible before computing the feedforward gain
  `K_r`. Construction goes through the fallible factory
  `l1_controller::create`, which returns
  `ctrlpp::expected<l1_controller, l1_error>` and reports
  `l1_error::singular_predictor` when (I - A_m) is singular,
  `l1_error::singular_dc_gain` when the DC gain (I - A_m)^{-1} B is singular or
  non-finite, and `l1_error::non_finite_gain` when `K_r` is non-finite. The
  overload that takes a cutoff and a sample rate also reports
  `l1_error::invalid_filter_config` when the low-pass filter cannot be designed.
  Before the gain is computed, both overloads report
  `l1_error::invalid_parameter_bounds` when a channel's projection bounds do not
  form a range: a NaN bound, `theta_min` above `theta_max`, `theta_min` at plus
  infinity or `theta_max` at minus infinity. The infinite defaults are valid, and
  the cutoff overload reports a rejected filter design first. It does not throw.

- **Particle filter weight depletion:** When no particle explains a finite
  measurement (every likelihood is zero), the normalizer resets to uniform
  weights rather than producing NaN from `-inf - (-inf)` or dividing by a zero
  total. The step succeeds and latches `pf_health::weights_reset`, so the
  depletion stays distinguishable from a refused measurement. A non-finite
  measurement never reaches this guard: `update` refuses it with
  `pf_update_error::non_finite_measurement` and leaves the particles, the weights
  and the random generator unchanged.

- **Particle filter resampling overflow:** Roughening scales its jitter with the
  cloud's coordinate range, so a cloud near the edge of the representable range
  can overflow it (the range overflows to infinity, or the jitter carries a
  particle past the largest finite value). Every resampling is checked for
  finiteness afterward; one that left a particle non-finite is undone from a
  copy of the set before it, the step keeps its conditioned weights and succeeds,
  and `pf_health::resampling_rolled_back` latches. `update` therefore never
  reports success with a non-finite particle.

- **UKF covariance update:** The unscented Kalman filter uses the algebraically
  complete minimum mean-square-error reduction `P = P - K*S*K^T`, where
  `S = Pzz + R` and `K = Pxz*S^{-1}`. Because `K*S*K^T = K*Pxz^T`, this term is
  exactly the uncertainty the measurement removes and no extra `K*R*K^T` term is
  added. The reduction is taken from the covariance the sigma set represents,
  which is the matrix `S S^T` of the square root the points were built from.
  When the carried covariance was not positive definite and had to be repaired
  to the nearest symmetric positive definite matrix, that is the repaired
  matrix, so the posterior is the repaired covariance less the gain term and,
  with a nonnegative center weight, is positive semidefinite up to rounding.
  The repair is reported through `health()` as `covariance_repaired`. The
  predicted covariance is judged before that: when its unpivoted Cholesky
  factorization fails, which is the factorization the next sigma-point
  generation attempts first on the same matrix, `predict` latches
  `covariance_repaired` itself. A committed update judges the posterior it
  leaves the same way, so `covariance()` never reports an indefinite matrix
  beside a healthy status after either call. That posterior can be indefinite
  from a positive definite prior when the center weight is negative (Julier
  with a negative `kappa`, or Merwe with `alpha = 1`, `beta = 0`,
  `kappa = -1`), because the joint sigma-point covariance of state and
  measurement is then no longer positive semidefinite. The manifold UKF
  follows the same rule in its tangent space and reports all of it through its
  own `health()`.

- **MOESP degenerate data:** The subspace identification algorithm refuses
  with `sysid_error::model_not_identified` when the singular value
  decomposition of the projection fails (a finite record whose LQ factor
  overflows, at entries around `1e154` and up), when the condition number of
  the projection is not finite (its `NX`-th singular value is zero, as for an
  all-zero record) or when an extracted system matrix is non-finite.
  `moesp_singular_values` refuses a failed decomposition the same way. It
  returns no sentinel model, so a returned model always has a finite condition
  number.

- **N4SID degenerate data:** `n4sid` refuses with
  `sysid_error::model_not_identified` when the squared norm of the LQ factor is
  not finite (entries around `1e154` and up), before any rank-revealing
  decomposition reads it; when the singular value decomposition of the weighted
  projection fails, as when the projection underflows to NaN near `1e-160`;
  when the condition number is not finite; when the least-squares system for
  `B` and `D` is rank deficient, decided on unit-norm columns at a relative
  threshold of `10 * eps * N`; or when the free response or a fit metric is not
  finite. The CVA weighting refuses a record whose future outputs, with the
  future inputs removed, are singular to working precision, such as a
  noise-free record, with `sysid_error::weighting_not_invertible`. A noise
  model that cannot be formed is not a refusal: when the output residual
  covariance is singular against the output, the Riccati equation refuses, or
  the gain or innovation covariance is not finite, `noise_model` is empty and
  `A`, `B`, `C` and `D` are still returned. See
  [n4sid refusals](../../api/sysid/n4sid.md#refusals) and
  [the noise model](../../api/sysid/n4sid.md#the-noise-model).

- **RLS denominator guard:** The recursive least-squares estimator forms the
  gain denominator `lambda + phi^T P phi` and refuses the sample, before it
  writes anything, when that denominator is not finite
  (`rls_update_error::non_finite_denominator`), cannot be told from zero
  (`denominator_below_resolution`: at or below
  `denominator_rounding_ops * eps` times `lambda` or times
  `||phi|| ||P phi||`, with `denominator_rounding_ops = 2 (2 NP - 1) + 1`
  counted from the two products and the addition, in `ctrlpp/sysid/rls.h`), or
  is negative (`indefinite_covariance`). A candidate update whose result is not
  finite is refused as `non_finite_result`. `update` returns
  `ctrlpp::expected<void, rls_update_error>`, so the caller learns that a sample
  was skipped and why; see
  [error-reporting.md](error-reporting.md#current-state-of-the-conversion)
  for every enumerator.

- **Predictive-control backend results:** A solver can report an accepted status
  and still return a result that is not usable. `nmpc_dynamic` and `nmpc_static`
  refuse one whose decision vector is shorter than the posed problem, whose
  consumed decision vector, objective, solve time or primal residual is not
  finite, or whose iteration count is negative, with
  `solver_error::invalid_backend_result`, and `nmhe` falls back to its embedded
  filter under the same check. `mpc` and `mhe` apply the same check and also
  require a dual of the posed length with finite entries and a finite dual
  residual. A controller commits nothing from a refused result: the warm start,
  the previous input used by the rate constraints and the stored solution keep
  the last accepted solve.

- **Predictive-control configuration:** `mpc::create`, `nmpc_dynamic::create`
  and `nmpc_static::create` refuse, with a typed `controller_construction_error`
  (the alternative of each class's construction-error variant), input or state bounds
  that hold a NaN, a lower bound of `+inf`, an upper bound of `-inf` or a lower
  bound above its upper bound; a rate bound with a NaN or negative entry; a
  non-finite, structurally asymmetric or indefinite cost weight; and a
  non-finite or non-positive penalty on an active soft constraint, except that
  linear MPC's linear slack weight may be zero and is refused only when it is
  non-finite or negative. Equal bounds,
  an infinite bound in its open direction and a rate bound of zero or `+inf`
  are accepted.

## Rounding drift is accepted, structure is refused

An input that must carry a structural property, such as the symmetry of a
covariance or the unit norm of a rotation quaternion, is judged by its defect:
how far it is from having the property.
The defect is compared with a counted rounding bound `c * N * eps * scale`,
never below the underflow term `N * denorm_min`; the subsections below give the
count for each input, and where a single count does not cover the arithmetic
that realistically forms it.

- A defect within the bound is **drift**, the residue of the rounded arithmetic
  that formed the input. It is accepted and projected onto the property, and
  the projected input is what the library stores and uses. An input that
  already has the property is left bitwise untouched.
- A defect beyond the bound is **structure**: the input is a different object
  from the one the property describes. It is refused with a typed error that
  names the input.

`N` is a count in machine epsilons, `eps = 2 u`, derived for each application
from the convention that an `n`-term inner product carries at most about `n u`
of its scale, with `u` the unit roundoff (Higham, *Accuracy and Stability of
Numerical Algorithms*, 2nd ed., 2002, Sec. 3.1). The counted factor `c` is the
order-one prefactor of that count. It
is a defaulted parameter of the shared helpers, `symmetrize_within_drift` and
`psd_decomposition` in `ctrlpp/detail/covariance_ops.h` and
`checked_unit_quaternion` in `ctrlpp/estimation/detail/filter_configuration.h`,
default 1 (the filters' covariance asymmetry check uses the per-pair bound given
under Covariances instead), and not a field of any configuration. The absolute term is the gradual-underflow part of the
standard model, `fl(x op y) = (x op y)(1 + delta) + eta` with
`|eta| <= denorm_min / 2` (Higham, Sec. 2.12, Eq. (2.8), p. 56). Without it the bound would
collapse to zero for a subnormal-scale input, which would then be judged with
no tolerance at all; at and above `scale = denorm_min / (c eps)` the bound is
the relative term exactly, so no normal-scale verdict depends on it.

### Covariances

A covariance is symmetric positive semidefinite by definition. Each `Q`, `R` and
`P0` is checked in this order:

1. A non-finite entry is refused (`non_finite_process_noise`,
   `non_finite_measurement_noise`, `non_finite_initial_covariance`).
2. The defect is `max|M_ij - M_ji|` and the scale is `max|M_ij|`. Each triangle
   of a matrix formed by one product carries at most `N u` of that scale, so the
   two triangles of one exactly symmetric matrix differ by at most
   `2 N u = N eps` times it: that is the count behind `c = 1`. A filter's
   covariance is often a congruence instead, `J P J'` for a covariance carried
   to other coordinates or `G Qc G'` for a dense `Qc`, and its rounding scales
   with `|J| |P| |J|'`, which cancellation can lift far above `max|M_ij|`: with
   Gaussian `2 x 2` factors, `N eps` refuses about one product in two hundred,
   the worst of 200000 at 257 times the bound. For a positive definite `P` that
   rounding is at most about `N eps sqrt(N) cond(P) sqrt(M_ii M_jj)`, a scale
   of the pair's own variances that does not change with the units. The
   filters therefore judge each pair against
   `sqrt(eps) sqrt(|M_ii| |M_jj|) + max(N eps max|M_kl|, N denorm_min)`: a pair
   is drift when it agrees to half the working digits of `sqrt(M_ii M_jj)`,
   which covers `cond(P)` up to about `1 / (N sqrt(eps))`, and the one-product
   term keeps a floor under a pair whose diagonal canceled, so nothing the
   one-product count admits is refused. A transposed block or a mistyped entry
   differs in the leading digits of its own pair's scale and is structure, even
   beside a variance many decades larger; one bound for the whole matrix,
   `sqrt(eps) max|M_ij|`, would stop checking every pair whose variances are
   `1 / sqrt(eps)` below the largest. In `float` half the working digits is
   about `3.5e-4`, so a congruence of a `P` whose condition number is above
   about `1e3` has no symmetric digits left and can be refused. The predictive
   controllers' cost weights keep the one-product bound with `c = 1`. Within the bound,
   each differing pair is replaced in both positions by its midpoint
   `M_ij + (M_ji - M_ij) / 2`, which cannot overflow, and an equal pair is never
   written. Beyond it the matrix is refused (`asymmetric_process_noise`,
   `asymmetric_measurement_noise`, `asymmetric_initial_covariance`).
3. The definiteness verdict runs on the symmetrized matrix. An eigenvalue below
   `-floor`, with `floor = max(c N eps max|M_ij|, N denorm_min)`, is refused
   (`indefinite_process_noise`, `indefinite_measurement_noise`,
   `indefinite_initial_covariance`). The relative term is the order of the
   symmetric eigensolver's backward error (the Weyl perturbation bound). The
   absolute term exists because the relative one underflows to zero below
   `max|M_ij| = denorm_min / (c eps)`, where a positive semidefinite matrix
   whose rounded entries put an eigenvalue one subnormal unit below zero would
   otherwise be refused.

Across matrices the order is the order the configuration declares its fields;
the particle filter's singular-`R` check follows `R`'s definiteness.

This applies to `Q`, `R` and `P0` at every filter factory
(`kalman_filter`, `ekf`, `ukf`, `mekf`, `manifold_ukf` and `particle_filter`,
whose sampling factors, inverse and log-determinant are formed from the
symmetrized matrices) and at `kalman_filter::set_noise` and
`kalman_filter::reset_covariance`. It applies in the same order to the cost
weights `Q`, `R` and a set `Qf` at `mpc::create`, `nmpc_dynamic::create` and
`nmpc_static::create` (`non_finite_cost_weight`, `asymmetric_cost_weight`,
`indefinite_cost_weight`); a cost weight needs only to be positive
semidefinite, so the same verdict serves, and the symmetrized copy is what the
posed cost and its gradient use. `mpc::create` applies the same order to the
`P` of an ellipsoidal terminal set (`non_finite_terminal_set`,
`asymmetric_terminal_set`, `indefinite_terminal_set`). The one exception is `R`
where the Riccati
solve inverts it: `mpc::create` with `Qf` unset refuses a singular `R`
(`singular_input_weight`), by the solve's own rank test on its equilibrated
weighting, and so does `terminal_ingredients`. With `Qf` unset, `mpc::create`
also refuses every other Riccati failure, carrying the solve's own `dare_error`,
rather than pose another terminal cost, and `terminal_ingredients` reports a
declined solve with the same `dare_error`. The convention does not apply to the weight matrices
of the regulators and the Riccati solvers, nor to
the moving-horizon estimators' own copies of `Q`, `R` and `P0`: `mhe` and
`nmhe` forward the embedded filter's refusal, but the copies they keep for
their own cost are stored as given.

The cost weights' floor and the Riccati solve's definiteness band on its
solution `P` each grant their own matrix its rounding, but they do not compose.
The admitted negative part of `Q` reaches
`P` through the inverse of the Stein operator `X -> X - A_K^T X A_K`: on a stable mode with
eigenvalue `a` that `B` cannot reach, that is an amplification by
`1 / (1 - a^2)`, which grows without bound as `a -> 1`, while `P`'s band scales
only with `P`'s own magnitude. A `Q` accepted at its floor can therefore give a `P` the
solve refuses as `non_psd_solution`. With `A = diag(0.1, 0.8125)`, `B = [1; 0]`,
`Q = diag(1, -2 eps)` and `R = 1`, admission accepts `Q`, whose eigenvalue
`-2 eps` is exactly its floor, and the exact `p22 = -2 eps / (1 - 0.8125^2)` is
`-512 eps / 87`, about `-5.89 eps`. `P` is diagonal, so the check refuses it
exactly when `p22 <= -s tau`, and with `p11 = 1.005` that band is about
`4.02 eps` (`8 u p11` to first order). Both checks stay as they
are. The refusal is the exact-arithmetic verdict on the admitted `Q`. A band on
`P` wide enough to accept every `P` an admitted `Q` can produce would grow with
the amplification and hand the QP an indefinite terminal weight. A floor on `Q`
strict enough to guarantee a semidefinite `P` would refuse singular semidefinite
weights that are legitimate, such as an output weighting `C^T Q_y C` with fewer
outputs than states.

### Unit quaternions

A rotation quaternion is unit by definition. The initial attitude `q0` of
`mekf`, `manifold_ukf` and `complementary_filter` is checked before any other
configuration field:

1. A zero or non-finite norm is refused (`degenerate_quaternion`): normalizing
   it would produce NaN.
2. The defect is `| ||q0|| - 1 |` and the scale is 1. The bound is
   `16 c eps_float`, about `1.9e-6` at `c = 1`, counted in single-precision
   epsilons for every scalar, so an attitude formed in `float` and widened to
   `double`, one epsilon of `float` from unit, is drift in a `double` filter.
   A quaternion normalized once in working precision has a norm defect of at
   most `(N / 2 + 2) u` with `N = 4` (the four-term sum of squares, the square
   root and the division), and each unnormalized composition of unit rotations
   adds about one more: measured, a chain of fifty `so3::compose` products of
   `so3::exp` rotations reaches 18 float epsilons in `float` and about `4e-17`
   per product in `double`. Sixteen therefore cover about forty compositions in
   `float` and any chain met in practice in `double`, while a literal written
   to four digits, `(0.7071, 0.7071, 0, 0)` at 80 float epsilons from unit, is
   refused. Beyond the bound `q0` is refused (`non_unit_quaternion`): a
   quaternion of norm 2 is not an inaccurate attitude but no attitude at all.
3. Within the bound the drift is projected away: the filter stores
   `q0.normalized()`. A `q0` whose computed norm is exactly one is divided by
   one and so stored bitwise as given.

The unit tests sweep quaternions from the producers an application uses, at
both precisions: normalized Gaussian 4-vectors, angle-axis conversions,
`so3::exp` of random rotation vectors, yaw-pitch-roll compositions of three
angle-axis rotations, chains of forty `so3::compose` products, a double unit
quaternion rounded to float and a float one widened to double. Every draw is
accepted at `c = 1`.

### Rotation matrices and rigid transforms

No ctrlpp input takes a rotation matrix or an element of SE(n) today. One that
does follows the same rule. The defects are the orthogonality defect
`||R^T R - I||` and the orientation defect `|det R - 1|`, each against a bound
of the same form `max(c N eps, N denorm_min)` with `N` counted from the
arithmetic that forms it (an entry of `R^T R` is an `n`-term inner product). Within
the bound the input is projected onto the group: `R` is replaced by its
orthogonal polar factor, the nearest orthogonal matrix in the Frobenius norm
(Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., 2002,
Sec. 19.10, p. 377), and the translation of a rigid transform is kept.
Anything else is refused with a typed error; a reflection, `det R = -1`, is
structure, not drift.

## Summary

| Layer | Behavior |
|---|---|
| Inputs (your code) | Validate at system boundaries |
| Constructor/config | Library rejects or falls back on degenerate configs. `kalman_filter`, `ekf`, `ukf` and `rls` reject a non-finite noise or initial-condition field through a fallible `create`, which is their only construction path; `kalman_filter`, `ekf`, `ukf`, `mekf`, `manifold_ukf` and `particle_filter` also refuse a structurally asymmetric or indefinite `Q`, `R` or `P0`, and `rls` an asymmetric or indefinite `P0`, each storing a drift-asymmetric one symmetrized ([the drift convention](#rounding-drift-is-accepted-structure-is-refused)), and `kalman_filter::set_noise` and `reset_covariance` do the same before assigning. `mekf`, `manifold_ukf` and `complementary_filter` refuse an initial quaternion whose norm is not one within rounding and normalize one whose norm is. A singular positive semidefinite or an ill-conditioned configuration is accepted. `particle_filter` (through `create` or `make_particle_filter`, likewise its only path) additionally refuses a singular `R`, because it scores with `R`'s inverse and log-determinant; a singular positive semidefinite `Q` or `P0` is accepted and sampled without lifting its zero eigenvalues. Of the predictive controllers, `mpc`, `nmpc_dynamic` and `nmpc_static` (through `create`, their only path) refuse inconsistent or non-finite bounds, a NaN or negative rate bound, a non-finite, structurally asymmetric or indefinite cost weight, storing a drift-asymmetric one symmetrized, and an invalid penalty on an active soft constraint; `mpc` also refuses a plant whose `A`, `B` or `C` is not finite and a weight that overflows when mapped to state space |
| Algorithm internals | Library uses numerically stable formulations |
| Outputs | NaN/Inf propagates faithfully, never silently clamped, except on the surfaces named above |
| Carried estimator state | The estimator, identification and planner `update` surfaces in the table above reject a non-finite operand before mutating anything |
| Carried controller state | `pid::compute` (both overloads), `mrac_controller::evaluate` and `l1_controller::evaluate` reject before mutating anything, and return the command on the success channel. `mpc`, `nmpc_dynamic` and `nmpc_static` refuse a non-finite or short backend result as `solver_error::invalid_backend_result` and commit nothing from it |

Where a surface has a typed failure return, a degenerate step is reported
through that return instead of being left to propagate as NaN. See
[error-reporting.md](error-reporting.md) for the reporting channels and for
which surfaces have one.
