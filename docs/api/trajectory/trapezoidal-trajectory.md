# trapezoidal_trajectory

Trapezoidal velocity profile (LSPB) with three phases: acceleration, cruise, deceleration. Solves phase durations from kinematic limits `v_max` and `a_max`. Handles the triangular degenerate case when displacement is too short for full cruise phase, and non-null initial/final velocities, refusing by default a command they make feasible only above `a_max`.

| Property | Value |
|----------|-------|
| **Header** | `ctrlpp/trajectory/trapezoidal_trajectory.h` (includes `ctrlpp/trajectory/trapezoidal_types.h`, which declares `acceleration_limit_policy` and `trapezoidal_disposition`) |
| **Errors** | `trajectory_error`, declared in `ctrlpp/trajectory/trajectory_error.h` |

## Template Parameters

| Parameter | Description |
|-----------|-------------|
| `Scalar` | A type satisfying `ctrlpp_floating_scalar` (`std::floating_point`) |

Output dimension is fixed at ND=1 (scalar trajectory).

## Config

```cpp
struct config {
    Scalar q0, q1;         // start/end positions
    Scalar v_max, a_max;   // kinematic limits
    Scalar v0{}, v1{};     // initial/final velocities (default 0)
    std::uint32_t boundary_velocity_rounding_ops{}; // admitted excess of v0, v1 over v_max, in units of eps * v_max; default 0, at most 1 / eps
    acceleration_limit_policy acceleration_policy{acceleration_limit_policy::refuse}; // what to do when v0, v1 need more than a_max
};
```

## Construction

```cpp
static expected<trapezoidal_trajectory, trajectory_error> create(config const& cfg);
```

`create` is the **only** construction path. There is no public non-fallible constructor: a profile object either satisfies its contract or it was never built, so an unrealizable command is a value the caller has to inspect rather than a profile that quietly stands in for one.

```cpp
auto profile = ctrlpp::trapezoidal_trajectory<double>::create(cfg);
if (!profile) {
    // profile.error() names which part of the contract the command failed
}
```

Construction solves phase durations from the kinematic constraints. Negative displacement is handled via sigma transformation. When `v_max` cannot be reached, the profile degenerates to a triangular shape with `v_peak = sqrt((2*a*h + v0^2 + v1^2) / 2)`; that is one of the shapes this family covers and is reported by `is_triangular()`, not a rejection.

When the two boundary velocities are not feasible over the commanded displacement at the commanded acceleration (see Realizability below for the exact test), they are feasible at the smallest larger acceleration, the bound of B&M eq. (3.14). That value is a division by the commanded displacement, so it has no representable answer once the displacement is small enough, and none at all when it is zero; such a command is `unreachable_boundary_velocity` under either policy below.

## The acceleration limit policy

```cpp
enum class acceleration_limit_policy
{
    refuse,             // default
    raise_to_feasible,
};
```

An acceleration limit the caller states is a bound, so by default `create` honors it. A command that is realizable only at an acceleration above `a_max` is refused with `trajectory_error::acceleration_limit_infeasible`. That is a different answer from `unreachable_boundary_velocity`, which no acceleration realizes: here a larger `a_max`, or the opt-in below, builds the command.

With `.acceleration_policy = ctrlpp::acceleration_limit_policy::raise_to_feasible`, the limit is raised to the eq. (3.14) bound and the profile is built at it. The profile is correct and respects the raised limit in every phase, and the raise is reported through `disposition()`:

```cpp
template <typename Scalar>
struct trapezoidal_disposition
{
    trapezoidal_disposition();        // both fields zero

    Scalar commanded_acceleration;    // the a_max passed to create
    Scalar realized_acceleration;     // the magnitude every ramp actually uses
};
```

A default-constructed disposition holds zero in both fields; `create` fills both in.

```cpp
auto cfg = ctrlpp::trapezoidal_trajectory<double>::config{
    .q0 = 0.0, .q1 = 1.0, .v_max = 5.0, .a_max = 1.0, .v0 = 0.0, .v1 = 3.0,
    .acceleration_policy = ctrlpp::acceleration_limit_policy::raise_to_feasible};
auto const profile = ctrlpp::trapezoidal_trajectory<double>::create(cfg);
if(profile && profile->disposition().realized_acceleration > profile->disposition().commanded_acceleration)
{
    // the profile is valid and respects realized_acceleration in every
    // phase; it does NOT respect the limit that was commanded
}
```

The commanded and realized values are carried rather than a flag, so a supervisory layer can compare the two and act. `realized_acceleration == commanded_acceleration` exactly when nothing was raised, which is every successful profile under `refuse`.

The refusal is the last check `create` makes, after the realized phase durations have been checked. So `refuse` returns `acceleration_limit_infeasible` exactly where `raise_to_feasible` would return a profile whose realized acceleration exceeds `a_max`, and every other outcome, success or rejection, is the same under both policies.

The disposition is fixed when the profile is built and is never recomputed: the raise is decided once, and `rescale_to` holds the acceleration magnitude fixed by construction.

## Rejections

Checked in order:

| Condition | Error |
|-----------|-------|
| NaN or infinite `q0`, `q1`, `v0`, or `v1` | `trajectory_error::non_finite_input` |
| NaN, infinite, or non-positive `v_max` | `trajectory_error::non_positive_velocity_limit` |
| NaN, infinite, or non-positive `a_max` | `trajectory_error::non_positive_acceleration_limit` |
| `boundary_velocity_rounding_ops * eps` above 1 | `trajectory_error::boundary_velocity_rounding_ops_out_of_range` |
| `abs(v0) - v_max` or `abs(v1) - v_max` above `boundary_velocity_rounding_ops * eps * v_max` | `trajectory_error::boundary_velocity_exceeds_limit` |
| a displacement the two boundary velocities cannot be reconciled with at a representable acceleration | `trajectory_error::unreachable_boundary_velocity` |
| a negative phase duration or total duration | `trajectory_error::unreachable_boundary_velocity` |
| a duration outside the representable range, or a total that underflowed to zero on a nonzero displacement or velocity change | `trajectory_error::unrepresentable_duration` |
| under `acceleration_limit_policy::refuse` (the default), a command the checks above admit only at an acceleration above `a_max` | `trajectory_error::acceleration_limit_infeasible` |

### The velocity limit is a precondition

`abs(v0) <= v_max` and `abs(v1) <= v_max` are preconditions of the type, not invariants construction restores. Raising the limit to fit a boundary velocity would return a profile that violates a bound the caller stated, which is the same silent-success defect a rejection exists to prevent; honoring the limit while accepting the command would need a ramp that runs backwards in time, since the acceleration phase spans `(v_v - v0) / a` and a cruise velocity held under the limit with `v0` above it makes that span negative. Reaching the limit exactly is inside the domain: the ramp attached to that boundary velocity simply vanishes.

`boundary_velocity_rounding_ops` counts the roundings the caller's own chain put on a boundary velocity, for example a velocity handed over from evaluating a previous segment. A boundary velocity whose excess over `v_max` is at most `boundary_velocity_rounding_ops * eps * v_max` is admitted and clamped to `+-v_max`, and that clamped value is what the profile stores and `evaluate` reports. The default 0 is the exact contract. The library picks no count of its own because it cannot see the caller's chain. The count is refused above `1 / eps`, which is `2^23` in `float`: `k` roundings bound a relative error by `k u / (1 - k u)` with `u = eps / 2` (Higham 2002, Lemma 3.1), the admitted `k eps` covers that bound exactly while `k eps <= 1`, and a larger count describes no chain of roundings.

### Realizability

Both ramps of a three-phase profile run toward one cruise velocity lying at or above each boundary velocity, so the profile sweeps at least the signed ground the transition between those two velocities already sweeps. In the positive-displacement frame, with `v_hi` and `v_lo` the larger and smaller boundary velocity, that ground is `(v_hi - v_lo)(v_hi + v_lo) / (2a)`, and the shape exists exactly when the triangular peak reaches `v_hi`, that is when `a h` is at least `(v_hi - v_lo)(v_hi + v_lo) / 2`. This is B&M eq. (3.14) made necessary as well as sufficient: the right side is positive only when `v_hi + v_lo > 0`, and there it equals the equation's `|v0^2 - v1^2| / 2`. When `v_hi + v_lo <= 0`, the boundary velocity pointing away from the target is the larger in magnitude, the ramp from it crosses zero, and the commanded acceleration serves however short the displacement is; no raise is applied. A cruise shape adds no condition, since its peak is the velocity limit, which bounds both boundary velocities.

A command short of a positive ground is not realizable within this shape at any acceleration the scalar type can hold. The clearest instance is a zero commanded displacement whose boundary velocities sum to a positive value, which asks the axis to shed speed it carries toward the target while covering no ground.

Three kinds of zero-displacement command are realizable and are not rejected: equal boundary velocities, where there is no speed change to cover; opposed boundary velocities of equal magnitude, where the ramp between them sweeps exactly zero ground; and boundary velocities summing to a negative value, where the axis reverses through zero and returns. A zero displacement takes the positive frame, so its verdict is the limit of a vanishing positive displacement: `(v0, v1) = (-0.5, 0)` is realized, and its mirror `(0.5, 0)` is not.

The feasibility test is not trusted where its own arithmetic underflows. Below the square root of the smallest normal value the boundary velocities square into the subnormal range, and below the square root of the smallest subnormal they square to exactly zero, so the product form of eq. (3.14) can read as satisfied on a command that does not satisfy it. Above the square root of the largest finite value the mirror failure occurs: both sides of the product form overflow and the test compares infinity with infinity. Wherever half the difference of the squares is subnormal or not finite, the acceleration the command requires is formed instead as one scaled quotient, with fractions and exponents carried apart, and compared with the commanded one, so such a command needs a raise (refused under the default policy, raised under `raise_to_feasible`), or is unreachable when the raise is not representable or the displacement is zero, exactly as it would be at any other scale.

The triangular ramps are computed in the rationalized form `(h + (v_to^2 - v_from^2) / (2a)) / (v_peak + v_from)` whenever the boundary velocity they leave from is positive, rather than as `(v_peak - v_from) / a`. The peak is a rounded result, and when it lies within a few units in the last place of the boundary velocity the difference cancels catastrophically: at `q1 = v0 = v1 = 1e200` with `a_max = 1` and `v_max = 2e200` the analytic profile is a triangle of duration 1, while the difference form yields either a refusal or a duration of the order of one unit in the last place of `v0` (about 1e184 s here), depending on which way the standard library's `hypot` rounds. On the eq. (3.14) boundary, where a raised acceleration is placed, the rationalized ramp is exactly zero and is computed as a residual within four roundings of it, which is read as that zero. The peak itself switches to a scaled `hypot` form below the smallest normal radicand as well as above the largest finite one.

The realized phase durations are still checked directly rather than inferred from the test that is supposed to guarantee them: a negative one is reported as `unreachable_boundary_velocity`, because `evaluate` clamps into `[0, T]`, where a lower bound above the upper one is undefined behavior rather than an odd clamp. Checking the durations themselves keeps that guarantee independent of the test's own rounding, without introducing a constant of its own.

## Member Functions

| Function | Signature | Description |
|----------|-----------|-------------|
| `create` | `static expected<trapezoidal_trajectory, trajectory_error> create(config const&)` | The only construction path; reports an unrealizable command |
| `evaluate` | `trajectory_point<Scalar, 1> evaluate(Scalar t) const` | Position, velocity, acceleration at time `t` |
| `duration` | `Scalar duration() const` | Total duration `T = T_a + T_v + T_d` |
| `is_triangular` | `bool is_triangular() const` | At construction, true when the triangular peak stays below `v_max`, so there is no cruise phase; after `rescale_to`, true when the rescaled cruise phase has zero duration |
| `peak_velocity` | `Scalar peak_velocity() const` | The velocity of largest magnitude the profile reaches, signed in the original frame; its magnitude is the peak speed. It is the cruise velocity, or a boundary velocity where one exceeds the cruise velocity in magnitude, as after a valley or ramp-through rescale |
| `cruise_velocity` | `Scalar cruise_velocity() const` | The velocity of the constant-velocity phase, or the peak of a triangular profile, signed in the original frame |
| `phase_durations` | `std::array<Scalar, 3> phase_durations() const` | `{T_accel, T_cruise, T_decel}` |
| `disposition` | `trapezoidal_disposition<Scalar> const& disposition() const` | The commanded acceleration limit against the one this profile realizes |
| `rescale_to` | `expected<void, trajectory_error> rescale_to(Scalar T_new)` | Rebuild at a longer duration for multi-axis sync |
| `can_rescale_to` | `expected<void, trajectory_error> can_rescale_to(Scalar T_new) const` | Whether `rescale_to(T_new)` would succeed, without mutating |

`evaluate` forms each ramp sample from whichever of the ramp's two exact end states is nearer in time, so no sample rounds past either end velocity, and none exceeds `v_max`. `evaluate(duration())` returns `q1`, `v1` and the acceleration of the last phase the profile runs.

This is measured in `double` and in `float` by sampling every representable instant within 64 steps of each phase switch. The boundary velocities are a few fixed fractions of `v_max` and seeded values over `[-v_max, v_max)`, in both directions of travel: 8,305 commands in `double` and 8,304 in `float`. Each command whose boundary velocities sweep positive ground adds two more at a half and at 2^-20 of that ground, which are realizable only above `a_max`: 8,398 in `double` and 8,590 in `float`. Every command is built under `raise_to_feasible`, so those are measured as raised profiles, and again under the default, which refuses every one of them with `acceleration_limit_infeasible` and returns the identical outcome on every other command. Each profile is also rescaled to longer durations where `can_rescale_to` allows it, adding 17,070 and 17,138 rescaled profiles. Over 9,057,580 sampled instants in `double` and 9,119,135 in `float`, zero samples exceed `v_max`, and zero exceed the acceleration the profile reports. The output is byte-identical from eight builds on x86-64 Linux: g++ 16.2.1 at `-O0`, `-O2` and `-O3`, and at `-O2` with `-ffp-contract=off` and with `-ffp-contract=fast`; clang 23.1.1 at `-O2` with and without `-ffp-contract=fast`; and clang 18.1.8 at `-O2` against libstdc++ 15.3.0.

## Time Rescaling

`rescale_to()` rebuilds the profile at a lower cruise velocity rather than patching the one it has. The commanded displacement, both boundary velocities, and the acceleration magnitude are held fixed and the cruise velocity that realizes the requested duration is solved in closed form, so the traversed displacement and the terminal velocity hold by construction.

**The duration the profile reports is the duration it realizes.** The stored duration stays the sum of the three realized phase durations and is never assigned the requested value after the solve. When the request cannot be met the call reports a typed failure; it does not accept the request and quietly realize something else. The one request it meets without a solve is one within fifteen roundings of the current duration, `T_new - T <= 15 eps T`: no solve resolves a change that small, so the profile is kept as it stands and realizes its current duration, short of the request by at most that floor.

The solve covers all three shapes the three-phase parametrization admits, and picks between them by monotonicity: the total duration falls as the cruise velocity grows, so exactly one shape can contain the root.

| Shape | Validity | Solve |
|-------|----------|-------|
| plateau | cruise velocity at or above both boundary velocities | quadratic in the cruise velocity's **rise above** the larger boundary velocity |
| ramp-through | cruise velocity strictly between the two boundary velocities | linear in the reciprocal of the cruise velocity, single root |
| valley | cruise velocity at or below both boundary velocities | quadratic in the cruise velocity's **decrement below** the smaller boundary velocity |

The valley shape is emitted, not rejected: with both boundary velocities above the cruise velocity a long duration needs, the profile decelerates away from the initial velocity, holds a low cruise velocity, and accelerates back up to the final one. A root is accepted only inside its own shape's validity interval, with all three phase durations nonnegative and the cruise velocity within the velocity limit; a root failing any of those is a rejection rather than a clamped value.

### How accurate the realized duration is

The guarantee is two-tier.

**Exact** on the branches whose closed form inverts cleanly. A request equal to the current duration succeeds and changes nothing, which is the path the slowest axis of a synchronized set always takes, and the ramp-through shape is linear in the reciprocal of the cruise velocity with a single root and no selection.

**A derived bound, in units in the last place at the input scale**, on the two solved branches. Both are solved for the distance from their own shape boundary rather than for the cruise velocity itself, because that distance is routinely orders of magnitude smaller than the velocity it sits on. Carrying the velocity instead would discard most of the distance's significant digits before the phase durations ever saw them, and it would make the solve's conditioning proportional to the square of the boundary velocity rather than to the answer.

Measured through this API over 400,000 randomly drawn retimings per branch, spanning four decades of boundary velocity and eight of acceleration:

| Branch | Requests near the shape boundary | Requests across the shape's whole range |
|--------|----------------------------------|-----------------------------------------|
| plateau | 4 units in the last place, worst case | 27 units in the last place, worst case |
| valley | 4 units in the last place, worst case | see the caveat below |

One caveat is stated rather than hidden. As the cruise velocity approaches zero, which happens when the displacement exceeds `(v0^2 + v1^2) / (2 a)` and arbitrarily long durations become reachable, the cruise phase's duration is a residual displacement divided by that vanishing velocity. That division amplifies the residual's own rounding without bound, and it does so for any parametrization of this profile family rather than for this solve in particular. In the sweep above, six of 390,595 accepted valley retimings had a cruise velocity 25 or more orders of magnitude below the boundary velocities, and those reached 5.4e5 units in the last place. Requests that do not drive the cruise velocity to nothing are not affected.

The same caveat applies, for the same reason, to the ramp-through shape when the two boundary velocities straddle zero: its cruise velocity is the residual displacement divided by the requested duration less the fixed duration of its two ramps, so a request far longer than those ramps drives that velocity to nothing. A sweep of 1.5 million accepted retimings across twelve decades of each limit found the realized duration within a part in 1e9 of the request everywhere except there, where it reached a fifth of the request. A caller that needs a duration guarantee on this shape should keep the request within a few multiples of the ramp duration, which `phase_durations()` reports.

### Rejections

A request equal to the current duration succeeds first, before any rejection is tested. A standstill, `q0 == q1` with both boundary velocities zero, is held for any longer request as a cruise at zero velocity, so its position, velocity and acceleration stay exact. A request within fifteen roundings above the current duration keeps the profile unchanged, as stated above. Otherwise, checked in order:

| Condition | Error |
|-----------|-------|
| NaN, infinite, or non-positive `T_new` | `trajectory_error::non_positive_duration` |
| a duration below the current one | `trajectory_error::duration_shorter_than_current` |
| a request below the arithmetic resolution of the expression that would answer it | `trajectory_error::unrepresentable_duration` |
| a duration the displacement, limits, and boundary velocities cannot realize together | `trajectory_error::unreachable_duration` |

The last two are kept apart on purpose, because they tell the caller to change different things. `unreachable_duration` means no admissible shape exists for the request: change the limits or the command. `unrepresentable_duration` means a shape may well exist and the arithmetic cannot locate it: change the request.

Five forward conditions on the inputs decide the second, and all are stated against the inputs rather than by comparing a realized duration back against the request. No tolerance anywhere in the library compares the two.

- **The ramp residual must be resolved.** The residual is the commanded displacement less the distance the two ramps sweep between the boundary velocities. It collapses whenever the profile was built at a raised acceleration under `raise_to_feasible`, because that raised value is defined by making those two equal. Both solved branches are governed by it: the plateau's whole admissible velocity range and the valley's whole admissible duration window are functions of it alone. Its floor is six chained rounding operations, at the scale of the largest operand that entered.
- **The increment or decrement against the boundary duration must be resolved.** That boundary duration is itself accurate only to some units in the last place, and the difference measured against it inherits that error. Its floor is fifteen chained rounding operations, at the scale of the largest operand that entered the boundary duration rather than at the scale of the duration alone.
- **The plateau's linear coefficient must be resolved.** That coefficient is the residual over the larger boundary velocity less the duration decrement, a difference where the valley's mirror is a sum. Both of its terms grow without bound as that boundary velocity vanishes against the commanded displacement, and deep in the plateau they agree to the full width of the significand. Its floor is twenty-three chained rounding operations, at the larger of the two terms' own scales. Only a coefficient that cannot be told apart from zero is reported here; one that is decisively negative means no such shape exists and is reported as unreachable.
- **The solve must stay within the velocity limit.** The duration falls as the cruise velocity rises, and a request longer than the current duration needs a cruise velocity no higher than the current one, which lies within the limit. A cruise velocity solved above the limit, or a plateau discriminant below zero, is therefore rounding the solve could not resolve. In a sweep of 52,297 profiles in `double` and 52,278 in `float`, each asked for 1, 2, 4, 16, 64, 256, 1,024 and 4,096 units in the last place above its current duration, no request within 4 units was refused and 54 and 56 requests in all were refused as unrepresentable, most at 64 units.
- **The discriminant must be representable.** A squared linear coefficient leaves the finite range on a long move at a small cruise velocity, well before anything about the request is unreasonable. An infinite discriminant drives the root selection's denominator to infinity and its root to zero, which yields a cruise velocity sitting exactly on the shape boundary -- inside its own validity interval, with every phase duration nonnegative, and realizing the boundary's duration for a request that asked for something else.

None of the coefficients is fitted. Each is a count of the arithmetic operations chained to produce the quantity, multiplied by the scalar type's epsilon.

Reachability is derived rather than assumed, and no epsilon takes part in the decision. The cruise duration is what runs out: the shape whose validity interval reaches down toward a vanishing cruise velocity fixes the supremum of the reachable durations, and whether that supremum is finite is the sign of that shape's own residual displacement term. With both boundary velocities positive, the durations grow without bound exactly when the displacement exceeds `(v0^2 + v1^2) / (2 a)`. Below that the supremum is finite, and rather than precompute it from a square root of a difference of two nearly equal quantities, the solve decides it where it is exact: a non-positive linear coefficient means the valley's quadratic has no positive root, so no cruise velocity on the far side of the boundary answers the request, and a negative discriminant means the request lies past the valley's reachable extreme. The plateau spans every duration from the current one to its boundary, so its negative discriminant is the rounding case above.

`can_rescale_to()` runs the identical solve and discards the result, so the two cannot disagree. That is what lets [`synchronize()`](synchronize.md) check every axis before it commits any of them.

## Triangular Degenerate Case

When the displacement is too small for the profile to reach `v_max`, the cruise phase collapses to zero duration. The profile becomes triangular: accelerate to `v_peak < v_max`, then immediately decelerate. This is detected and handled automatically during construction.

## Usage Example

```cpp
// Usage: ./program | gnuplot -p -e "set datafile separator ','; plot '-' using 1:2 with lines title 'pos', '' using 1:3 with lines title 'vel', '' using 1:4 with lines title 'acc'"

#include "ctrlpp/trajectory/trapezoidal_trajectory.h"

#include <iostream>

int main()
{
    auto const created = ctrlpp::trapezoidal_trajectory<double>::create({
        .q0 = 0.0, .q1 = 10.0,
        .v_max = 5.0, .a_max = 2.0
    });
    if (!created) {
        std::cerr << "The commanded move has no trapezoidal profile\n";
        return 1;
    }
    auto const& traj = created.value();
    for (double t = 0; t <= traj.duration(); t += 0.01) {
        auto pt = traj.evaluate(t);
        std::cout << t << "," << pt.position(0) << "," << pt.velocity(0) << "," << pt.acceleration(0) << "\n";
    }
}
```

## Limitations

### A boundary velocity above v_max is refused, with zero tolerance by default

`create` refuses a command with `boundary_velocity_exceeds_limit` when `abs(v0)` or `abs(v1)` exceeds `v_max` by more than `boundary_velocity_rounding_ops * eps * v_max`. The field defaults to 0, so by default the comparison carries no tolerance at all: a boundary velocity one unit in the last place above `v_max` is refused. The test runs before anything that depends on the displacement, so no displacement, however long, changes the verdict, and the error does not say by how much the limit was missed. A caller whose boundary velocity comes out of its own arithmetic (a velocity scaled to the limit, synchronized across axes, or read back from another segment) can land above `v_max` by rounding; it declares that arithmetic's rounding count in `boundary_velocity_rounding_ops`, and the profile then admits the excess and clamps the velocity to `+-v_max`.

### Composing segments through via points is not supported

The library computes no velocity at a via point. [`piecewise_trajectory`](piecewise-trajectory.md) places segments one after another in time and does not choose the velocity at which one segment ends and the next begins. A caller that composes point-to-point profiles through via points computes each join velocity itself and passes it as `v1` of one segment and `v0` of the next, and a join velocity meant to land on `v_max` that rounds above it meets the refusal above. Point-to-point composition with via points is not a supported workflow.

### A zero displacement with unequal boundary speeds summing to a positive value is refused

With `q0 == q1`, a command whose boundary speeds differ (`abs(v0) != abs(v1)`) and whose boundary velocities sum to a positive value is refused as `unreachable_boundary_velocity`, under either acceleration policy: the acceleration it would need is a division by the zero displacement. The other zero-displacement commands are realized, as Realizability above describes: equal boundary velocities, opposed ones of equal magnitude, and boundary velocities summing to a negative value, so `(v0, v1) = (-0.5, 0)` is built and `(0.5, 0)` is refused.

## See Also

- [double-s-trajectory](double-s-trajectory.md)<br/> jerk-limited alternative (7-segment)
- [modified-trap-trajectory](modified-trap-trajectory.md)<br/> smooth acceleration variant
- [time-scaling](time-scaling.md)<br/> duration computation for elementary paths
- [Trajectory Generation Theory](../../background/trajectory-generation.md)
