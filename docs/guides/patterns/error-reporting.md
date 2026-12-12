# Error Reporting

ctrlpp reports through two channels, and answers a third kind of question outside
both of them. Which one an operation uses is decided by a single question: did the
operation do what the caller asked?

## 1. Failure

A fallible operation returns `ctrlpp::expected<T, E>`, where `E` is a per-module
error enumeration. This is the channel for "I could not do what you asked":
construction, setup, solve, update, reconfigure.

```cpp
template <ctrlpp_floating_scalar Scalar, std::size_t NX, std::size_t NU,
          detail::conditioning_policy Cond = detail::pivot_ratio_conditioning>
ctrlpp::expected<dare_result<Scalar, NX, NU>, dare_error>
dare(const Eigen::Matrix<Scalar, int(NX), int(NX)>& A,
     const Eigen::Matrix<Scalar, int(NX), int(NU)>& B,
     const Eigen::Matrix<Scalar, int(NX), int(NX)>& Q,
     const Eigen::Matrix<Scalar, int(NU), int(NU)>& R,
     Cond /*tag*/ = {});
```

The caller branches on the result and reaches the value through `operator*`:

```cpp
auto ctrl_result = controller::create(cfg, 5.0, 100.0);
if(!ctrl_result.has_value())
{
    std::cerr << "invalid L1 configuration\n";
    return 1;
}
auto& ctrl = *ctrl_result;
```

A rejection is `return ctrlpp::unexpected(<enum>::<value>);`. Success for an
operation that produces no value is `return {};`.

A discarded `ctrlpp::expected` compiles, so a failure the caller ignores is a
silent runtime no-op; see [section 4](#4-discarded-results).

## 2. Disposition

When an operation **succeeded** but produced something other than what was
commanded, that is not a failure and is not reported through `ctrlpp::expected`.
A fallback taken, a substituted shape, a limit raised to make the request
feasible: the operation ran, and it produced a valid, usable result. The report is
a separate aggregate the caller reads back from the object.

The reason for keeping this out of the failure channel is behavioral, not
stylistic. Forcing a caller to unwrap a non-failure through the failure path
teaches the caller that the failure path is usually noise, and a caller who has
learned that will eventually ignore a real failure.

The moving-horizon estimator is the worked example. Its diagnostics type
lives in `ctrlpp/mhe/mhe_diagnostics.h`; the default constructor sets `status`
to `solve_status::error`, `used_ekf_fallback` to `false` and every other field
to zero:

```cpp
template <typename Scalar>
struct mhe_diagnostics
{
    mhe_diagnostics();

    solve_status status;
    std::int32_t iterations;
    Scalar solve_time;
    Scalar cost;
    Scalar primal_residual;
    Scalar dual_residual;
    Scalar max_constraint_violation;
    Scalar max_residual_bound_violation;
    Scalar total_slack;
    bool used_ekf_fallback;
};
```

and is read back through `diagnostics()` in `ctrlpp/mhe.h`:

```cpp
const mhe_diagnostics<Scalar>& diagnostics() const { return m_diagnostics; }
```

When the estimator falls back to an EKF step, it produced a valid estimate. It
did not fail. `used_ekf_fallback` plus `status` is how the caller learns which of
the two it got.

A refused measurement is **not** on this channel, and putting it here was the
mistake worth naming. Nothing was produced for the aggregate to describe, and the
one accessor a caller would reach for -- `state()` -- goes on returning the
estimate the last accepted measurement produced. So `mhe::update` and
`nmhe::update` return `expected<void, ekf_update_error>`, forwarding the embedded
filter's verdict, and the aggregate goes on describing the last step that
succeeded. The two accessors then always describe the same step, and
`used_ekf_fallback == false` means one thing -- the window solve produced this
estimate -- rather than doubling as "nothing produced anything".

## 3. State health

A persistent question about the object, of the form "is the state I am carrying
still degraded from something that happened earlier", is neither of the above. It
is a plain `const` member function returning a per-module status enumeration.

A per-call disposition cannot answer it, because the question outlives the call:
a covariance that had to be repaired three steps ago is still a repaired
covariance now, and the call that just returned cleanly has nothing to say about
it.

The unscented filter is the in-tree precedent. From
`ctrlpp/estimation/ukf.h`:

```cpp
enum class ukf_health
{
    ok,
    covariance_repaired,
    non_finite_estimate
};
```

```cpp
ukf_health health() const { return m_health; }
```

It reports whether the carried estimate is still degraded from an earlier step:
`covariance_repaired` for a covariance that a sigma-point generation repaired, or
that `predict` or a committed `update` left not positive definite, and
`non_finite_estimate` for a non-finite estimate. A measurement refused because it
is itself non-finite does not set it; an update refused because the carried
estimate or covariance is already non-finite latches `non_finite_estimate`.

The status is latched where the degradation happens, not where it is first
consumed: `ukf::predict` and `manifold_ukf::predict` judge the estimate they
produced and latch the rung it warrants, and a committed `update` of either
filter judges the covariance it leaves the same way, so a caller reading
`covariance()` after either call never sees an indefinite matrix beside `ok`,
nor a non-finite prediction.

Discarding one of these queries is harmless: it is a question the caller may ask
whenever it wants, and never asking it is a legitimate choice.

## 4. Discarded results

Neither the result type nor any other library type carries an attribute that
makes discarding it a diagnostic, so a discarded `ctrlpp::expected` compiles.
Dropping a reported failure inside a control loop leaves a step that did nothing
while the caller believes it succeeded, and destroys the enumerator that named
the cause. Branch on every fallible return.

Within the repository, the style lint flags a call to a fallible library function
made as a bare statement, discarding its result, in the library and in the
examples. A name shared with an infallible surface (`update`, `compute`,
`evaluate`, `solve`, `normalize`) cannot be told apart at the call site, so a
discarded result of one of those goes unflagged.

## Current state of the conversion

**This describes the library as it stands at this commit, not a finished state.**

Following the convention today: the fallible `create` factories and the discrete
algebraic Riccati solver report failure through `ctrlpp::expected` (channel 1).
Every solver backend adapter reports setup failure through a fallible
`setup(problem)` returning `ctrlpp::expected<void, E>`, and the dispatchers
`setup_qp_solver` and `setup_nlp_solver` forward that typed error rather than
flattening it, so the cause of a setup failure is readable at the seam. The
moving-horizon and nonlinear moving-horizon estimators report their EKF fallback
through `diagnostics()` (channel 2), and the two online planners report what each
`update` planned, including a braked replan or a substituted shape, through their
own `diagnostics()`.

The per-step measurement `update` on all seven estimator types is on channel 1:
`kalman_filter`, `ekf`, `ukf`, `mekf`, `manifold_ukf`, `luenberger_observer`,
and all three `complementary_filter` overloads return
`ctrlpp::expected<void, E>` with a per-module error enumeration
(`kalman_update_error`, `ekf_update_error`, and so on -- one per module, not one
shared enum). Each rejects a non-finite operand **before mutating anything**, so
a rejected step leaves the carried estimate bitwise unchanged. Each also carries
the channel-3 state-health query: `health()`, returning a per-module latching
enumeration, so a caller can ask whether the estimate it is carrying is still
degraded from an earlier step. Two of those queries predate this convention
(`ukf_health`, `manifold_ukf_health`) and were extended rather than replaced.

`particle_filter::update` is on channel 1 as well, returning
`ctrlpp::expected<void, pf_update_error>` (`non_finite_state`,
`non_finite_measurement`, `non_finite_result`). It refuses before committing a
weight or drawing from its random generator, so a refused step leaves the
particles, the weights and the generator bitwise unchanged. Its channel-3 query
`health()` returns `pf_health` (`ok`, `weights_reset`,
`resampling_rolled_back`, `non_finite_estimate`). A weight depletion, where no
particle explains a finite measurement, is not a rejection: the step resets the
weights to uniform, succeeds with a valid but uninformed posterior, and latches
`weights_reset`, so it stays distinguishable from a refused measurement. A
rolled-back resampling is the same kind of success-path rung: when roughening
would leave a particle non-finite, the step restores the particles from before
the resampling, keeps its conditioned weights, succeeds, and latches
`resampling_rolled_back`.

The complementary filter's zero-norm acceleration and magnetic skips stay on the
success path and are **not** rejections. They are channel-2 shaped -- the step
ran and produced a valid attitude, it simply had no correction to apply -- and
they are candidates for an explicit disposition report rather than for channel 1.

The recursive least-squares estimator is on channel 1 too. `rls::update` returns
`ctrlpp::expected<void, rls_update_error>` and decides every refusal before it
writes a member, so a refused sample leaves the parameters and the covariance
bitwise unchanged and the enumerator says why the sample was skipped:

| Enumerator | Condition |
| --- | --- |
| `non_finite_state` | the carried parameters or covariance hold a non-finite entry |
| `non_finite_observation` | the observation `y` is not finite |
| `non_finite_regressor` | the regressor `phi` holds a non-finite entry |
| `non_finite_denominator` | the gain denominator `lambda + phi' P phi` overflowed |
| `indefinite_covariance` | the denominator is negative beyond rounding, so `P` is not positive semidefinite along `phi` |
| `denominator_below_resolution` | the denominator cannot be told from zero: it is at or below `denominator_rounding_ops * eps` times `lambda` or times `\|phi\| \|P phi\|` |
| `non_finite_result` | the prediction error, the gain, the next parameters, the next covariance, its trace or the trace bound is not finite |

The table is in declaration order; the checks run in the order state,
observation, regressor, a non-finite denominator, resolution, sign, result.
`recursive_arx::update` refuses a non-finite input `u` as `non_finite_input` and
forwards the embedded estimator's refusal as the `recursive_arx_update_error`
enumerator of the same name, writing its regressor history only once the sample
is accepted. The online planners' `update` refuses a non-finite target with
`trajectory_error::non_finite_input` before it writes anything.

The per-step `compute` and `evaluate` surfaces on the three stateful controllers
are on channel 1 as well: `pid::compute` (both overloads),
`mrac_controller::evaluate` and `l1_controller::evaluate` return
`ctrlpp::expected<vector_t, pid_step_error>`,
`ctrlpp::expected<input_type, mrac_step_error>` and
`ctrlpp::expected<input_type, l1_step_error>` -- the result **carries the control
vector**, because a controller step produces the command it was asked for and
channel 1 is the result type over whatever the operation produces. Each rejects
a non-finite operand before mutating anything, commits nothing from a cycle whose
result is non-finite (`pid` restores the state it captured before the cycle), and
carries a channel-3 `health()` query (`pid_health`, `mrac_health`, `l1_health`)
that latches `non_finite_carried_state` when a cycle is refused because the
controller's own carried state is non-finite.

A refusal on these three is not the same event as a refusal on an estimator
update. A refused estimator step leaves the estimate standing; a refused
controller cycle means the caller has **no control output for this cycle**, and
an actuator is going to be driven by something regardless. The caller chooses
what -- hold the last successful command, drive a configured safe value, or fail
over -- and the API deliberately does not choose, because the right answer is a
property of the plant. This is also why none of the three was reduced to
`expected<void, E>` with the command written through a reference parameter: that
would satisfy the shape of the convention while deleting the operation's output.

`l1_controller` additionally reports on channel 3 a success-path fact that no
per-cycle result could carry: its clamping projection substitutes a configured
bound for an infinite adaptation estimate, producing a finite in-range command
from a meaningless estimate. `health()` latches
`projection_clamped_non_finite` when that happens.

### Configuration validated at construction

`kalman_filter`, `ekf`, `ukf` and `rls` validate their configuration on
channel 1 at construction, so a mistake made before the object ever ran is
reported where it was made rather than as a non-finite estimate at the first
step.

Each of the four exposes `create` as its **only** construction path -- the plain
constructors are private, reachable solely through a `validated_tag` the factory
holds. A validating factory beside a public constructor validates nothing,
because any caller can take the other door. That also sets the naming: the
`try_` prefix marks a fallible factory beside a non-fallible constructor, so the
four, which have no such constructor, name theirs `create`, and the sigma-point
strategies, whose default constructors stay public, keep `try_create`.

A variant keeps the factory the only door while letting the result be built in
place: the constructor is public, but its tag is a passkey whose default
constructor is private and which only the class can make. `ctrlpp::expected`
can then construct the object in its own storage through its `std::in_place`
constructor, and guaranteed copy elision carries that storage to the caller, so
the factory never holds a whole object in its frame. `particle_filter` uses it,
because its object holds the whole particle set. Both nonlinear MPC classes use
it too, `nmpc_dynamic` and `nmpc_static` (the default `nmpc`), and so does the
linear `mpc`, for the same reason: their solver lives inline and can only be set
up once the controller exists, so the solver is set up on the object built in
place, and a setup failure is assigned into that same result. `nmpc_static`'s solver carries its whole workspace inline,
so its passkey constructor also takes the solver by rvalue reference, where a
by-value parameter would hold a second solver in the in-place construction's
own frame at `-O0`. When a step can only run on the constructed
object in this way, the factory builds one named result with `std::in_place`,
assigns `ctrlpp::unexpected(cause)` to it if that step fails, and returns the
result from its only return statement. The single return statement is what lets
the compiler elide the copy (GCC elides it only when every return names the same
variable, including returns that precede the result's declaration), so the
refusals that need no object are returned by the caller of the function that
builds the result, never from that function itself. `ctrlpp::expected` assigns
an `unexpected` in place, as `std::expected` does, so the failure path builds no
second object either.

The three filters share `filter_error`, which gained
`non_finite_process_noise`, `non_finite_measurement_noise`,
`non_finite_initial_state` and `non_finite_initial_covariance` -- one shared
enumeration rather than three identical copies, because the three configuration
aggregates declare the same four fields and feed them into the same recursion.
`rls` carries its own `rls_error`: `non_positive_forgetting_factor` for a
forgetting factor that is not finite or not above zero,
`forgetting_factor_above_unity`, `non_finite_initial_covariance`,
`asymmetric_initial_covariance`, `indefinite_initial_covariance` and
`non_positive_covariance_bound` for a covariance bound that is not finite or not
above zero. It checks `P0` for finiteness, then for symmetry with the drift
bound below, storing an asymmetry within it symmetrized, then for definiteness
within one rounding per entry, the test the Riccati solvers apply to their
solutions.

**Every filter that takes a `Q`, `R` or `P0` refuses one that is non-finite,
structurally asymmetric or indefinite.** A matrix with an eigenvalue below
`-floor`, with the floor `max(N eps max|M_ij|, N denorm_min)` (the symmetric
eigensolver's backward-error order, kept from underflowing to zero), is not a
covariance, whatever the filter does with it, so `filter_error` also carries
`indefinite_process_noise`, `indefinite_measurement_noise` and
`indefinite_initial_covariance`. Nor is a matrix whose triangles differ by more
than rounding: `filter_error` carries `asymmetric_process_noise`,
`asymmetric_measurement_noise` and `asymmetric_initial_covariance` for an
pair whose asymmetry `|M_ij - M_ji|` is beyond its bound
`sqrt(eps) sqrt(|M_ii| |M_jj|) + max(N eps max|M_kl|, N denorm_min)`, wide
enough for a covariance computed as a congruence `J P J'` and scaled by the
pair's own variances, so a large variance elsewhere does not hide a half-filled
correlation between two small ones. An asymmetry within the bound is drift:
the matrix is accepted, the filter stores its symmetrized form (each differing
pair replaced by its midpoint), and the definiteness check runs on that
symmetrized matrix. Each matrix is checked for finiteness, then for symmetry,
then for definiteness, and the matrices in declaration order; the convention
and its count are in
[numerical-behavior.md](numerical-behavior.md#rounding-drift-is-accepted-structure-is-refused).
A **singular** positive
semidefinite matrix is accepted: a point-mass `P0`, a rank-one `Q` and a
noiseless `R` are legitimate models, and the Kalman-family recursions invert
only the innovation covariance, never `R` alone. An ill-conditioned
configuration, such as a covariance with entries many orders of magnitude
apart, is accepted too: conditioning is a numerical-behavior question, not a
domain violation. `rls_error` keeps one enumerator that is *not* a domain
condition, `forgetting_factor_above_unity`: the arithmetic there is well defined and the consequence is an estimator that silently stops
adapting, so it is enforced as the type's stated `(0, 1]` contract, not as
arithmetic.

`mekf` and `manifold_ukf` apply the same checks to their `Q`, `R` and `P0` after
the initial quaternion, and `mekf` refuses a non-finite initial bias between `R`
and `P0`, the order its configuration declares them, with its own
`non_finite_initial_bias`: the bias seeds part of the carried state, but it is
not the initial state `x0` the other filters take. All three attitude factories,
`mekf`, `manifold_ukf` and `complementary_filter`, check the initial quaternion
first: a zero or non-finite norm is `degenerate_quaternion`, and a norm that
differs from one by more than the rounding bound `16 eps_float`, counted in
single-precision epsilons for every scalar, is
`non_unit_quaternion`, because a rotation quaternion is unit by definition. A
norm defect within the bound is drift and is normalized away, under the same
[convention](numerical-behavior.md#rounding-drift-is-accepted-structure-is-refused)
as a covariance's asymmetry. `kalman_filter::set_noise` and
`kalman_filter::reset_covariance`, the two setters that replace a covariance
after construction, return `ctrlpp::expected<void, filter_error>` and refuse
with the same enumerators before assigning anything; `set_noise` validates both
matrices before it assigns either.

The two moving-horizon estimators embed an extended filter and hand it the same
noise fields, so `mhe` and `nmhe` became fallible too and forward that filter's
rejection verbatim, the symmetry and definiteness refusals included. That is not plumbing:
both also invert `Q` and `R` to form the arrival-cost and stage weights, so a
non-finite entry poisons the posed problem as well as the filter, and a
singular `Q`, `R` or `P0`, which the filter accepts, is refused by their own
`moving_horizon_configuration_error` (`non_invertible_process_noise`,
`non_invertible_measurement_noise`, `non_invertible_initial_covariance`).

`particle_filter` validates its configuration on channel 1 as well, through
`particle_filter::create` and `make_particle_filter`, which return
`ctrlpp::expected<particle_filter, filter_error>`; its constructor takes the
`validated_tag` passkey only the class can make, and the factory builds the
filter in the caller's storage. It refuses the same finiteness, symmetry and
definiteness conditions, samples and scores the symmetrized matrices, and, in
addition, refuses a singular `R` (`singular_measurement_noise`): it
scores every particle with R's inverse and log-determinant, which a singular R
does not have. A singular but positive semidefinite `Q` or `P0` is still
accepted, because a rank-one process noise and a point-mass prior have a
Gaussian to sample.

`pid` validates its configuration on channel 1: `pid::create`,
`pid::set_params` and `pid::set_integral` refuse a value that cannot work with a
`pid_config_error` and leave the controller untouched. `create` is its only
construction path; the constructor is private. The adaptive controllers do the
same: `mrac_controller::create` and `l1_controller::create` refuse a non-finite
or indefinite configuration with an `mrac_error` or an `l1_error`.

Not on channel 1: `predict` on those seven estimator types (the two unscented
filters' `predict` latches `health()` on what it produced, but refuses nothing);
the construction of `luenberger_observer`, the `reset`
of the observer, `luenberger_observer::set_gain`
and `set_model`, and `kalman_filter::set_model`, through which a non-finite value
enters silently and is caught only by the next step's rejection, and by the
`health()` latch when it seeds the carried state;
`ekf_config::numerical_eps`, whose own domain condition (finite and strictly
positive, since the central-difference stencil divides by it) is not checked at
construction; the remaining configuration fields of the quaternion filters,
`mekf_config::dt` and `numerical_eps`, the geodesic-mean options of
`manifold_ukf_config`, and the gains and step of `cf_config`, whose
`complementary_filter` factory validates only the initial quaternion; and the
online planners' `reset` and `sample`, whose position and time arguments are
not checked. The NaN and Inf propagation contract described in
[numerical-behavior.md](numerical-behavior.md) is what governs those surfaces.

### No failure is signaled by an empty optional any more

No public surface of `lib/` reports a failure through `std::optional`. These
surfaces moved onto channel 1:

| Surface | Enumeration | What the empty result used to discard |
| --- | --- | --- |
| `lqr_gain` (both discrete overloads) | `dare_error`, **forwarded** | which condition refused the pair |
| `lqr_gain_continuous` | `care_error`, forwarded | the same, plus its own non-finite rejection |
| `lqi_gain` | `dare_error`, forwarded | the augmented solve's cause |
| `place`, `place_observer` | `place_error`, **new** | a structural refusal versus a numerical one |
| `so3::normalize` | `so3_error`, new | that the postcondition was not met at all |
| `detail::validate_biquad_design` | `dsp_error` | nothing -- see below |

Two internal helpers still carry a refusal as an engaged `std::optional`, the
inverted shape described below: the predictive controllers' configuration
admission and the argmin adapter's setup admission. Both are in
`ctrlpp::detail`, and their callers return the refusal through
`ctrlpp::expected`.

The three LQR forms and `lqi_gain` **forward** an enumeration that already
existed one call below rather than inventing a name for it. The cause was
computed and typed by the Riccati solver and then thrown away at the seam; the
repair is to stop throwing it away, not to describe it a second time where the
two descriptions can drift apart.

`place` had **no** enumeration, so one was derived from its actual refusal
sites, one enumerator per distinct cause. The dividing line that mattered there
is structural versus numerical: `multi_input_not_supported` and
`multi_output_not_supported` cannot be lifted by changing any number, while
`poles_not_conjugate_symmetric` and `uncontrollable_pair` are conditions on the
data. Sharing an enumerator across that line would send a caller to change the
one thing that cannot help.

`validate_biquad_design` is the exception that proves the rule and is recorded
as such: it returned `std::optional<dsp_error>`, an **inverted** shape where
an empty result meant success and an engaged one carried the error. It lost no
information. It was converted so the library has one channel shape rather than
two, and that is its only justification: it is not a defect fix.

Every call site branches. None substitutes a default value for a refused
result, because relocating a dishonesty is not removing it.

### Two enumerators added, for causes that were being reported as something else

Both Riccati enumerations gained `singular_r`. The discrete pencil and the
continuous Hamiltonian both invert the input weighting, and the discrete pencil
also inverts the state matrix, for which `singular_a` already existed; the
missing counterpart meant a
caller who set a weighting to zero deliberately was told their input was
non-finite. Worse, a weighting that is **rank-deficient but nonzero** never went
non-finite at all -- the rank-revealing solve returns a least-squares answer over
the leading rank columns -- so both solvers ran to completion and reported
success on a problem the caller had not posed. The condition is read off the
factorization each build already forms, so no second factorization was added.

`singular_u11` in both enumerations was **documented rather than renamed**, which
is a distinction worth keeping straight. It covers two situations at once: a pair
with no stabilizing solution that the eigenvalue-count test cannot see, and a
numerical failure to separate the invariant subspace on a genuinely well-posed
pair. Both were measured on one sweep. Renaming it after the structural cause
would over-claim on every well-posed row; leaving it undocumented would leave a
caller reading a numerical symptom as the whole story. Stating what it covers,
and that it does not distinguish the two, is the honest option and costs nothing
at runtime.

That is not the same as writing a comment in place of a fix. Where a cause is
already computed and typed one call below, forwarding it is free and a comment
explaining the loss would be the defect wearing a fix's clothes. Here **no
mechanism computes the cause at all**, and adding one is a stabilizability test
with its own threshold to derive.

### An honest postcondition is a channel-1 question too

`so3::normalize` documented a unit-norm postcondition and did not deliver it for
three families of input, with no channel to say so. It is now fallible, with
`so3_error::non_finite_input` and `so3_error::zero_quaternion` naming the two
inputs that genuinely have no unit representative; every other finite quaternion
is normalized, including ones whose squared norm is not representable. See
[so3](../../api/lie/so3.md).

### A limit the caller stated is refused by default, and raised only on request

`trapezoidal_trajectory` cannot reconcile some boundary velocities over the
commanded displacement at the commanded acceleration. By default that is a
failure, `trajectory_error::acceleration_limit_infeasible`, because returning a
profile above a limit the caller stated is the silent success channel 1 exists
to prevent. A caller whose limit is advisory opts in with
`acceleration_limit_policy::raise_to_feasible`; the operation then **succeeds**
with the profile correct under the raised limit, and the raise is channel 2,
reported through `disposition()` -- carrying the commanded and the realized
acceleration, not a flag. See
[trapezoidal_trajectory](../../api/trajectory/trapezoidal-trajectory.md).

## Limitations

### ctrlpp::expected implements part of the std::expected interface

`ctrlpp::expected` is the library's own class template at every language level:
`ctrlpp/expected.h` names it whether or not the standard library ships
`<expected>`, and where it does, `ctrlpp::expected` and `ctrlpp::unexpected`
only gain explicit conversions to and from `std::expected` and
`std::unexpected`. The members it has are construction from a value, from a
`ctrlpp::unexpected`, and in place through `std::in_place` (for a non-void value
type) or `ctrlpp::unexpect`; copy, move and assignment from a
`ctrlpp::unexpected`; `has_value()` and `operator bool`; `error()`; and, for a
non-void value type, `operator*`, `operator->`, `value()` and `value_or()`.
`value()` on an error throws `ctrlpp::detail::bad_expected_access` when
exceptions are enabled and calls `std::abort` when they are not.

It does not have `swap`, `emplace`, the monadic operations `and_then`,
`or_else`, `transform` and `transform_error`, `error_or`, equality comparison,
or a default constructor for a non-void value type; `ctrlpp::expected<void, E>`
has no `value()` and no `operator*`, and `ctrlpp::unexpected` has no `swap` and
no equality comparison. Code that must compile under both C++20 and C++23 uses
only the members listed above; code built as C++23 that wants the rest converts
the result explicitly to `std::expected`. The storage and its interaction with
the standard type are described in the [real-time safety
matrix](../../rt-safety-matrix.md).
