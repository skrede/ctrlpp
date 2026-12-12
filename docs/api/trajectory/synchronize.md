# synchronize

Multi-axis trajectory synchronization. Retimes multiple independent trajectory profiles to finish simultaneously at the duration of the slowest axis. Works with any profile satisfying the `syncable_profile` concept.

## Header

```cpp
#include "ctrlpp/trajectory/synchronize.h"
```

## Concept

### syncable_profile

```cpp
template <typename T>
concept syncable_profile = requires(T& p, T const& cp, typename T::scalar_type dur) {
    { p.duration() } -> std::convertible_to<typename T::scalar_type>;
    { p.rescale_to(dur) } -> std::same_as<ctrlpp::expected<void, trajectory_error>>;
    { cp.can_rescale_to(dur) } -> std::same_as<ctrlpp::expected<void, trajectory_error>>;
};
```

A profile is syncable if it exposes a `scalar_type` alias, a `duration()` method returning the current profile duration, a `rescale_to(T)` method that retimes the profile and reports whether the request is realizable, and a const `can_rescale_to(T)` query with the same return that answers the same question without mutating. The rescaling return is constrained exactly, so a profile whose rescaling cannot report failure fails at the concept rather than at the call site.

The following trajectory types satisfy `syncable_profile`:

- `trapezoidal_trajectory`
- `double_s_trajectory`

## Free Functions

### synchronize (variadic)

```cpp
template <syncable_profile... Profiles>
ctrlpp::expected<void, trajectory_error> synchronize(Profiles&... profiles);
```

Synchronize a heterogeneous set of axis profiles. Finds the maximum duration across all profiles, compared in the `std::common_type_t` of their `scalar_type`s, and retimes each to it.

### synchronize (contiguous view)

```cpp
template <syncable_profile Profile>
ctrlpp::expected<void, trajectory_error> synchronize(std::span<Profile> profiles);
```

Runtime-sized variant for a contiguous run of identical profile types. The view carries no ownership, so the same call serves a `std::vector`, a plain array, or a statically allocated buffer, and nothing on this path allocates. An empty view returns success and touches nothing. Construct the view at the call site:

```cpp
std::vector<ctrlpp::trapezoidal_trajectory<double>> axes = /* ... */;
auto const synced = ctrlpp::synchronize(std::span{axes});
```

## All or nothing

Both overloads run in two passes. Every axis is first asked, through `can_rescale_to()`, whether it can reach the target duration; only once all of them have answered yes is any axis retimed. A rejection returns the `trajectory_error` of the first axis, in argument or view order, that refuses, with nothing mutated, so a partially synchronized set is never handed back.

The two passes go through the same solve inside each profile, so the checking pass cannot pass an axis that the committing pass then fails. Neither pass builds an owning copy of anything, which is why the runtime-sized overload takes a view rather than a container.

The slowest axis never trips the shortening rejection. The target is a bit-exact copy of that axis's own reported duration, so it compares equal and takes the success no-op path; the value compared is the axis's own stored duration rather than a recomputed one, so there is no float-equality fragility in it.

## Multi-Axis Coordination

When multiple axes must move together (for example a 3-axis Cartesian robot), each axis computes its own time-optimal profile independently. `synchronize()` then slows the faster axes to match the slowest, so all axes start and stop together.

Each profile is rebuilt at the longer duration rather than patched, so the commanded displacement and the commanded boundary velocities still hold afterwards. An axis that keeps its position, `q0 == q1` at rest, has duration zero and joins the set: both profile types hold a standstill for any longer duration, so it waits at its position for the whole move. Retiming is only ever a slowdown, and an axis whose displacement, limits, and boundary velocities cannot reach the target duration is reported instead of being retimed to something else. See the rescaling entries on both profile pages for the exact rejection lists.

Synchronization rests on each axis reporting the duration it actually realizes rather than the one it was handed. No axis assigns itself the requested duration after its solve, so `duration()` afterwards is the sum of that axis's own realized phase durations. Where the retiming is not exact it is bounded, and the trapezoidal page states that bound in units in the last place along with the configurations that escape it -- both of them shapes whose cruise velocity has been driven to nothing, where the amplification belongs to the profile family rather than to the solve. An axis that cannot meet the target reports a typed failure instead of accepting it and realizing something else, which is what keeps a synchronized set synchronized. The realized durations therefore agree to within those bounds, a few units in the last place in the ordinary case, and not bit for bit: only the slowest axis keeps its duration exactly, a trapezoidal axis within fifteen roundings below the target keeps its own duration, and a double-S axis realizes at least the target.

A double-S axis that enters or leaves in motion can be slowed only so far, because its velocity limit cannot be scaled below its boundary speeds; the double-S page gives the bound. A set whose slowest axis is several times slower than such an axis can be refused for that axis alone.

## Usage Example

```cpp
// Usage: ./program | gnuplot -p -e "set datafile separator ','; plot '-' using 1:2 with lines title 'x', '' using 1:3 with lines title 'y', '' using 1:4 with lines title 'z'"

#include <ctrlpp/trajectory/synchronize.h>
#include <ctrlpp/trajectory/trapezoidal_trajectory.h>

#include <iostream>

int main()
{
    // Three-axis motion: each axis has different displacement. Construction is
    // fallible too, and create() is the only path to a profile, so a command
    // with none is reported here rather than standing in as an axis that never
    // moves.
    using axis = ctrlpp::trapezoidal_trajectory<double>;
    auto const built_x = axis::create({.q0 = 0, .q1 = 10, .v_max = 2, .a_max = 5});
    auto const built_y = axis::create({.q0 = 0, .q1 = 3,  .v_max = 2, .a_max = 5});
    auto const built_z = axis::create({.q0 = 0, .q1 = 7,  .v_max = 2, .a_max = 5});
    if (!built_x || !built_y || !built_z) {
        std::cerr << "At least one commanded axis move has no trapezoidal profile\n";
        return 1;
    }
    auto x_axis = built_x.value();
    auto y_axis = built_y.value();
    auto z_axis = built_z.value();

    // Before: each axis has different duration
    // After: all axes finish at the same time
    auto const synced = ctrlpp::synchronize(x_axis, y_axis, z_axis);
    if (!synced) {
        std::cerr << "Synchronization rejected: the slowest axis duration is not "
                     "reachable for every axis\n";
        return 1;
    }

    double T = x_axis.duration();
    constexpr double dt = 0.01;
    for (double t = 0.0; t <= T; t += dt) {
        auto px = x_axis.evaluate(t);
        auto py = y_axis.evaluate(t);
        auto pz = z_axis.evaluate(t);
        std::cout << t << "," << px.position(0) << "," << py.position(0)
                  << "," << pz.position(0) << "\n";
    }
}
```

## See Also

- [trapezoidal-trajectory](trapezoidal-trajectory.md)<br/> Trapezoidal profile with `rescale_to()` support
- [double-s-trajectory](double-s-trajectory.md)<br/> Double-S profile with `rescale_to()` support
- [trajectory-types](trajectory-types.md)<br/> `trajectory_error`, the rejection channel of both
- [Trajectory Generation Theory](../../background/trajectory-generation.md)<br/> Multi-axis synchronization algorithms
