# double_s_trajectory

Double-S (7-segment) velocity profile with jerk-limited motion. Computes a time-optimal S-curve that respects velocity, acceleration, and jerk constraints simultaneously. The 7 segments are: jerk(+), const-accel, jerk(-), cruise, jerk(-), const-decel, jerk(+).

| Property | Value |
|----------|-------|
| **Header** | `ctrlpp/trajectory/double_s_trajectory.h` |
| **Errors** | `trajectory_error`, declared in `ctrlpp/trajectory/trajectory_error.h` |

## Template Parameters

| Parameter | Description |
|-----------|-------------|
| `Scalar` | A type satisfying `ctrlpp_floating_scalar` (`std::floating_point`) |

Output dimension is fixed at ND=1 (scalar trajectory).

## Config

```cpp
struct config {
    Scalar q0, q1;              // start/end positions
    Scalar v_max, a_max, j_max; // kinematic limits
    Scalar v0{}, v1{};          // initial/final velocities (default 0)
    std::uint32_t boundary_velocity_rounding_ops{}; // admitted excess of v0, v1 over v_max, in units of eps * v_max; default 0, at most 1 / eps
};
```

## Construction

```cpp
static expected<double_s_trajectory, trajectory_error> create(config const& cfg);
```

`create` is the **only** construction path. There is no public non-fallible constructor: a profile object either satisfies its contract or it was never built, so an unrealizable command is a value the caller has to inspect rather than a profile that quietly stands in for one.

```cpp
auto profile = ctrlpp::double_s_trajectory<double>::create(cfg);
if (!profile) {
    // profile.error() names which part of the contract the command failed
}
```

Construction follows the B&M flowchart (Fig 3.18) to solve all phase durations. Handles negative displacement via sigma transformation. A zero displacement with both boundary velocities zero produces the standstill, and one between opposite equal boundary velocities produces a single ramp from one to the other; the standstill branch is keyed on exact equality, so a displacement small enough to underflow the rest of the algebra is a rejection rather than a command rounded down to a resting axis.

Nonzero initial and final velocities `v0`, `v1` are supported through the general B&M Sec 3.4.1 formulation: the acceleration phase ramps from `v0` and the deceleration phase ramps to `v1`, so `evaluate(0)` reports `v0` and `evaluate(duration())` reports `v1`, both with zero acceleration. When `v0 = v1 = 0` the solver reduces exactly to the symmetric Sec 3.4.3 special case.

In the no-cruise sub-case the peak velocity is solved directly against the commanded displacement, and each ramp takes whichever of its two closed forms applies -- constant-acceleration segment present, or triangular in acceleration when the velocity change is too small to build up to `a_max`. All three limits stay respected in both shapes. `evaluate` uses each constant-jerk segment only at times strictly within it, measured from the end its formula is anchored at, and the constant-acceleration segments report the stored peak acceleration, so a sample at a segment switch never rounds above `a_max`. Each constant-acceleration segment is sampled from the nearer of its two exact end states, the exit state of the jerk segment before it or the entry state of the one after it, so no sample rounds past either end velocity, however short the neighboring jerk segment is. Every jerk time the profile stores is at most the longest time whose product with `j_max` does not round above `a_max`. Where the two ramps carry different square roots of the peak the solve falls back to a bracketed search that terminates by exhaustion of the floating-point bracket, not on an iteration count. Every cruise-free peak is formed at or below `v_max` by construction, never clipped to it. At rest-to-rest the cruise is decided on `c = v_max T_a - h`, the distance the cruise-free profile at `v_max` lacks, and the peak is formed as `v_max` minus its deficit, or directly as the root when that is nearer. The profile that reaches neither limit bounds its jerk time so that `j_max T_j^2` does not round above `v_max`. With nonzero boundary velocities the rise is solved within the branch's own domain, at most `v_max - max(v0, v1)` in the positive frame, and the peak is formed from the nearer of `v_max` and the larger boundary velocity.

This is measured in `double` and in `float` by sampling every representable instant within 64 steps of each segment switch. The population has three parts per type: 8,304 commands whose boundary velocities are a few fixed fractions of `v_max` and seeded values over `[-v_max, v_max)`, on displacements that admit both cruise and cruise-free profiles; 384 long profiles, of about 2^13, 2^26 and 2^39 seconds in `double` and 2^6, 2^12 and 2^18 seconds in `float`, whose jerk segments last near or below the resolution of the sample times there and whose end velocity is `+-v_max`; and 2,064 commands whose boundary speed is walked one representable value at a time across `a_max^2 / j_max`. With the recorded reproducers that is 10,754 configurations in `double` and 10,753 in `float`. Over 7,931,173 sampled instants in `double` and 7,917,511 in `float`, zero samples exceed `v_max` and zero exceed `a_max`. The output is byte-identical from eight builds on x86-64 Linux: g++ 16.2.1 at `-O0`, `-O2` and `-O3`, and at `-O2` with `-ffp-contract=off` and with `-ffp-contract=fast`; clang 23.1.1 at `-O2` with and without `-ffp-contract=fast`; and clang 18.1.8 at `-O2` against libstdc++ 15.3.0.

## Rejections

Checked in order:

| Condition | Error |
|-----------|-------|
| NaN or infinite `q0`, `q1`, `v0`, or `v1` | `trajectory_error::non_finite_input` |
| NaN, infinite, or non-positive `v_max` | `trajectory_error::non_positive_velocity_limit` |
| NaN, infinite, or non-positive `a_max` | `trajectory_error::non_positive_acceleration_limit` |
| NaN, infinite, or non-positive `j_max` | `trajectory_error::non_positive_jerk_limit` |
| `boundary_velocity_rounding_ops * eps` above 1 | `trajectory_error::boundary_velocity_rounding_ops_out_of_range` |
| `abs(v0) - v_max` or `abs(v1) - v_max` above `boundary_velocity_rounding_ops * eps * v_max` | `trajectory_error::boundary_velocity_exceeds_limit` |
| a displacement below the distance the transition between the boundary velocities already sweeps | `trajectory_error::unreachable_boundary_velocity` |
| a negative segment duration or total duration | `trajectory_error::unreachable_boundary_velocity` |
| a duration outside the representable range | `trajectory_error::unrepresentable_duration` |
| a constructed peak velocity that did not come out at or below `v_max`, which, with every peak formed at or below it by construction, only a non-finite peak can produce | `trajectory_error::unrepresentable_duration` |
| a total that underflowed to zero on a nonzero displacement | `trajectory_error::unrepresentable_duration` |

### The velocity limit is a precondition

`abs(v0) <= v_max` and `abs(v1) <= v_max` are preconditions of the type, not invariants construction restores. Raising the limit to fit a boundary velocity would return a profile that violates a bound the caller stated, which is the same silent-success defect a rejection exists to prevent. Reaching the limit exactly is inside the domain: the ramp attached to that boundary velocity simply vanishes.

`boundary_velocity_rounding_ops` counts the roundings the caller's own chain put on a boundary velocity, for example a velocity handed over from evaluating a previous segment. A boundary velocity whose excess over `v_max` is at most `boundary_velocity_rounding_ops * eps * v_max` is admitted and clamped to `+-v_max`, and that clamped value is what the profile stores and `evaluate` reports. The default 0 is the exact contract. The library picks no count of its own because it cannot see the caller's chain. The count is refused above `1 / eps`, which is `2^23` in `float`: `k` roundings bound a relative error by `k u / (1 - k u)` with `u = eps / 2` (Higham 2002, Lemma 3.1), the admitted `k eps` covers that bound exactly while `k eps <= 1`, and a larger count describes no chain of roundings.

### Realizability

A seven-segment profile cannot sweep less ground than the fastest admissible transition from the larger of the two boundary velocities to the smaller one, so a command shorter than that distance is not realizable within this shape, because reaching it would require overshooting the target and returning. That minimum is the swept distance of the cruise-free profile whose peak rises by nothing above the larger boundary velocity, computed from the same ramp expressions the profile is built out of rather than from a separate approximation of them.

A zero commanded displacement is realizable in two ways: the standstill, with both boundary velocities zero, and the direct transition between opposite equal boundary velocities, `v1 = -v0`, which is point-symmetric about its midpoint and so sweeps exactly zero ground. That transition sits exactly on the bound above. Any other pair asks the axis to change speed while covering no ground this family can express.

## 7-Segment Structure

```
velocity
  ^
  |     /------\
  |    / |    | \
  |   /  |    |  \
  |  /   |    |   \
  | /    |    |    \
  +--+---+----+---+---> time
   1  2   3  4  5  6  7

1: jerk(+)  2: const-accel  3: jerk(-)
4: cruise
5: jerk(-)  6: const-decel  7: jerk(+)
```

## Degenerate Cases

The profile degenerates when kinematic limits cannot all be reached:

- **v_max not reached:** Cruise phase (segment 4) collapses to zero
- **a_max not reached:** Constant-accel/decel phases (segments 2,6) collapse to zero
- **Doubly degenerate:** Both v_max and a_max unreachable; purely jerk-limited profile. At rest-to-rest its jerk time is `T_j = cbrt(h / (2*j_max))`, lowered where needed so that `j_max T_j` does not round above `a_max` and `j_max T_j^2` does not round above `v_max`

## Member Functions

| Function | Signature | Description |
|----------|-----------|-------------|
| `create` | `static expected<double_s_trajectory, trajectory_error> create(config const&)` | The only construction path; reports an unrealizable command |
| `evaluate` | `trajectory_point<Scalar, 1> evaluate(Scalar t) const` | Position, velocity, acceleration at time `t` |
| `evaluate` | `void evaluate(Scalar t, Scalar& q, Scalar& dq, Scalar& ddq) const` | The same three values written into caller-provided storage, bit-identical to the by-value form |
| `duration` | `Scalar duration() const` | Total duration |
| `is_degenerate` | `bool is_degenerate() const` | True if v_max or a_max not reached |
| `peak_velocity` | `Scalar peak_velocity() const` | The largest velocity reached in the positive-displacement frame, at or above both boundary velocities there: nonnegative for either direction of travel, unlike `trapezoidal_trajectory::peak_velocity`, which is signed. A boundary velocity that opposes the motion can exceed it in magnitude, so the peak speed is the larger of it and the two boundary speeds |
| `phase_durations` | `std::array<Scalar, 7> phase_durations() const` | Per-segment durations |
| `rescale_to` | `expected<void, trajectory_error> rescale_to(Scalar T_new)` | Rebuild under scaled limits for multi-axis sync |
| `can_rescale_to` | `expected<void, trajectory_error> can_rescale_to(Scalar T_new) const` | Whether `rescale_to(T_new)` would succeed, without mutating |

## Time Rescaling

`rescale_to()` rebuilds the profile under scaled kinematic limits rather than patching the one it has. A time scaling that slows a profile by a factor divides its velocity by that factor, its acceleration by its square, and its jerk by its cube, so the three limits are multiplied by the first, second, and third power of one scale factor and the profile is constructed again from the same command.

The rebuild goes back through `create`, so the scaled command is held to the same contract the original was and a scale that produces no profile is reported rather than applied.

The two boundary velocities are left **unscaled**. They are what the caller commanded the axis to enter and leave with, not limits, and scaling them would land a synchronized axis at the wrong terminal velocity. Displacement, terminal velocity, and continuity then hold by construction. The stored duration stays whatever the rebuilt profile realizes and is never assigned the requested value; it lands within a few units in the last place of it.

With both boundary velocities at rest the duration is exactly proportional to the reciprocal of the scale, so the scale is the ratio of the current duration to the requested one and a single rebuild settles it. That ratio rounds, so where the rebuild falls a unit or two in the last place short of the request, the scale is stepped one unit toward zero until the realized duration is at least the request; on both paths a rescale realizes at least the duration asked for. With a nonzero boundary velocity that proportionality fails, and the scale is found by halving a bracket that runs from the scale at which the commanded boundary velocities themselves reach the scaled velocity limit up to the profile's own scale. Termination is bracket exhaustion, when the midpoint falls on an endpoint: no tolerance and no iteration cap. The worst case is derived rather than chosen. Halving an interval whose endpoints share a binary exponent reaches the spacing of the representable values after one step more than the significand width, which is 25 evaluations at single precision and 54 at double precision; a bracket spanning several exponents costs one further step per exponent spanned. A derivative step is not used: the duration carries real kinks where the segment shape flips, so a Newton step can leave the bracket, and bounding a safeguarded variant would require an iteration cap.

A request equal to the current duration succeeds and changes nothing, before any rejection is tested; that is the path the slowest axis of a synchronized set always takes. A standstill is held for any longer request as a cruise at zero velocity, so its position, velocity and acceleration stay exact. Otherwise, checked in order:

| Condition | Error |
|-----------|-------|
| NaN, infinite, or non-positive `T_new` | `trajectory_error::non_positive_duration` |
| a duration below the current one | `trajectory_error::duration_shorter_than_current` |
| a rest-to-rest rescale whose stepped scale still falls short of the request | `trajectory_error::unrepresentable_duration` |
| a duration no admissible scale realizes, including a scaled command that `create` refuses for any reason | `trajectory_error::unreachable_duration` |

With a nonzero boundary velocity the reachable durations are bounded, because the boundary velocities stay fixed while the velocity limit falls: the limit cannot drop below the speed the caller commanded the axis to enter or leave with, so the scale stays above `max(abs(v0), abs(v1)) / v_max`. The family has no cruise below the boundary velocities, which the trapezoid's valley shape provides, so the bound is reached quickly: B&M Example 3.9 (`v0 = 1`, `v_max = 5`) stretches to three times its duration and is refused at ten. A synchronized set whose slowest axis is much slower than a double-S axis entering or leaving in motion can therefore be refused as a whole.

`can_rescale_to()` runs the identical solve and discards the result. No closed-form reachability predicate exists for this family, so replaying the same deterministic computation is what makes the check and the commit agree, and it is what lets [`synchronize()`](synchronize.md) check every axis before it commits any of them.

## Usage Example

```cpp
// Usage: ./program | gnuplot -p -e "set datafile separator ','; plot '-' using 1:2 with lines title 'pos', '' using 1:3 with lines title 'vel', '' using 1:4 with lines title 'acc'"

#include "ctrlpp/trajectory/double_s_trajectory.h"

#include <iostream>

int main()
{
    auto const created = ctrlpp::double_s_trajectory<double>::create({
        .q0 = 0.0, .q1 = 10.0,
        .v_max = 5.0, .a_max = 10.0, .j_max = 50.0
    });
    if (!created) {
        std::cerr << "The commanded move has no double-S profile\n";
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

### A zero displacement is realized only at rest or between opposite equal velocities

With `q0 == q1`, `create` builds the standstill when both boundary velocities are zero and the single ramp when `v1 = -v0`, and refuses every other command as `unreachable_boundary_velocity`, as Realizability above states. Unlike `trapezoidal_trajectory`, it builds no zero-displacement reversal that leaves and returns.

## See Also

- [trapezoidal-trajectory](trapezoidal-trajectory.md)<br/> simpler 3-segment alternative
- [modified-trap-trajectory](modified-trap-trajectory.md)<br/> smooth acceleration variant
- [Trajectory Generation Theory](../../background/trajectory-generation.md)
