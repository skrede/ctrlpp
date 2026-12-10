# modified_sin_trajectory

Modified sinusoidal motion law: a sinusoidal central region with cycloidal regions at start and end, joined with continuous acceleration. The motion is rest to rest, and the duration is user-specified (not solved from kinematic limits).

| Property | Value |
|----------|-------|
| **Header** | `ctrlpp/trajectory/modified_sin_trajectory.h` |
| **Errors** | `trajectory_error`, declared in `ctrlpp/trajectory/trajectory_error.h` |

## Template Parameters

| Parameter | Constraint | Description |
|-----------|------------|-------------|
| `Scalar` | `ctrlpp_floating_scalar` | Floating-point type |

Output dimension is fixed at ND=1 (scalar trajectory).

## Config

```cpp
struct config {
    Scalar q0;  // start position
    Scalar q1;  // end position
    Scalar T;   // total duration (user-specified)
};
```

`config` has no defaults; every field is required.

## Construction

```cpp
static expected<modified_sin_trajectory, trajectory_error> create(config const& cfg);
```

`create` is the **only** construction path. The public constructor `explicit modified_sin_trajectory(config const& cfg)`, which validated nothing, is gone: code that built the profile directly now calls `create` and inspects the result. The direction of travel is the sign of `q1 - q0`; the profile is built for `h = abs(q1 - q0)` and mirrored for a negative displacement. `evaluate` clamps `t` to `[0, T]`.

## Rejections

Checked in order:

| Condition | Error | Reason |
|-----------|-------|--------|
| NaN or infinite `q0`, `q1` or `T` | `trajectory_error::non_finite_input` | `evaluate` would propagate it into every sample |
| `T <= 0`, including `-0.0` | `trajectory_error::non_positive_duration` | `evaluate` divides by `T`, and clamping `t` to `[0, T]` is undefined for a negative `T` |
| `abs(q1 - q0)` is not finite, or the peak velocity `h * (1/T) * 4A` or the peak acceleration `h * (1/T) * (1/T) * 4*pi*A`, with `A = pi/(pi+4)`, is not finite as `evaluate` forms it | `trajectory_error::unrepresentable_duration` | `evaluate` would return an infinite or NaN velocity or acceleration |

A zero displacement (`q0 == q1`) is accepted wherever `1/T` is representable; below that, `evaluate` would form `0 * inf`.

## Profile Structure

Three regions spanning the full profile, symmetric about T/2:

| Region | Interval | Description |
|--------|----------|-------------|
| A-B | [0, T/8) | Cycloidal start |
| B-C | [T/8, 7T/8) | Sinusoidal middle |
| C-D | [7T/8, T] | Cycloidal end (symmetric to A-B) |

Normalized velocity profile (tau = t/T) with `A = pi/(pi+4)`:

- **A-B:** `v(tau) = A*(1 - cos(4*pi*tau))`
- **B-C:** `v(tau) = A*(1 + 3*sin(4*pi*tau/3 - pi/6))`
- **C-D:** `v(tau) = A*(1 - cos(4*pi*(1-tau)))` (symmetry)

## Key Constants

- **Peak velocity:** `4*pi*h / ((pi+4)*T)`, about `1.760*h/T`
- **Peak acceleration:** `4*pi^2*h / ((pi+4)*T^2)`, about `5.528*h/T^2`

## Member Functions

| Function | Signature | Description |
|----------|-----------|-------------|
| `evaluate` | `trajectory_point<Scalar, 1> evaluate(Scalar t) const` | Position, velocity, acceleration at time `t` |
| `duration` | `Scalar duration() const` | Total duration `T` |
| `peak_velocity` | `Scalar peak_velocity() const` | `4*pi*h / ((pi+4)*T)`, a nonnegative speed for either direction of travel |

## Usage Example

```cpp
// Usage: ./program | gnuplot -p -e "set datafile separator ','; plot '-' using 1:2 with lines title 'pos', '' using 1:3 with lines title 'vel', '' using 1:4 with lines title 'acc'"

#include "ctrlpp/trajectory/modified_sin_trajectory.h"

#include <iostream>

int main()
{
    auto const created = ctrlpp::modified_sin_trajectory<double>::create({.q0 = 0.0, .q1 = 5.0, .T = 2.0});
    if (!created) {
        std::cerr << "The commanded move has no modified sinusoidal profile\n";
        return 1;
    }
    auto const& traj = *created;
    for (double t = 0; t <= traj.duration(); t += 0.01) {
        auto pt = traj.evaluate(t);
        std::cout << t << "," << pt.position(0) << "," << pt.velocity(0) << "," << pt.acceleration(0) << "\n";
    }
}
```

## See Also

- [modified-trap-trajectory](modified-trap-trajectory.md)<br/> alternative smooth profile
- [harmonic-path](harmonic-path.md)<br/> elementary harmonic motion law
- [cycloidal-path](cycloidal-path.md)<br/> elementary cycloidal motion law
- [Trajectory Generation Theory](../../background/trajectory-generation.md)
