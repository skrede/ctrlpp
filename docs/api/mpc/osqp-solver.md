# osqp_solver

> **Requires OSQP.** Enable with `-DCTRLPP_BUILD_OSQP=ON` when configuring CMake.

OSQP-based QP solver backend for linear MPC and MHE. Satisfies the `qp_solver` concept and can be named as the `Solver` template parameter of `mpc` and `mhe`; a configured instance is passed to `mpc`'s `create`, while `mhe` builds its own, at `eps_abs = eps_rel = 1e-6` for a window without slacks (see [mhe](mhe.md#the-solver-cannot-be-configured)). Wraps the OSQP C library with RAII lifetime management, warm-starting from the vectors a caller supplies, and configurable tolerances. The type is move-only.

## Header

| Form | Header |
|------|--------|
| `osqp_solver` | `#include <ctrlpp/mpc/osqp_solver.h>` |
| `osqp_options` | `#include <ctrlpp/mpc/osqp_options.h>` (also included by `osqp_solver.h`) |

```cpp
class osqp_solver;
```

## qp_solver Concept

`osqp_solver` satisfies the `qp_solver` concept defined in `<ctrlpp/mpc/qp_solver.h>`:

```cpp
template <typename S>
concept qp_solver = requires { typename S::scalar_type; }
    && requires(S solver, const qp_update<typename S::scalar_type>& upd) {
        { solver.solve(upd) } -> std::same_as<qp_result<typename S::scalar_type>>;
    }
    && requires(S solver, const qp_problem<typename S::scalar_type>& prob) {
        { solver.setup(prob).has_value() } -> std::convertible_to<bool>;
    };
```

Any type satisfying this concept can replace `osqp_solver` as the solver backend. There is one setup shape: `setup(problem)` returns a `ctrlpp::expected<void, E>` over the backend's own setup-error enum, through which the backend reports its setup failures. A backend with no setup failure mode writes a trivially succeeding fallible setup rather than an infallible one. `argmin_solver`'s setup refuses the problems its bridge cannot hold, with the `argmin_setup_error` enumerators listed under [argmin setup refusals](argmin-solver.md#rejections). `osqp_solver` provides `setup` in every build mode, including `-fno-exceptions`.

## Constructors

```cpp
explicit osqp_solver(const osqp_options& options = {});
```

Constructs the solver from an [`osqp_options`](#osqp_options), which holds the OSQP settings and the adapter's refine. A caller names only the fields it changes, in declaration order, and every other field keeps its default:

```cpp
ctrlpp::osqp_solver solver{ctrlpp::osqp_options{.scaling = 10}};
```

```cpp
explicit osqp_solver(double eps_abs,
                     double eps_rel = 1e-3,
                     std::int32_t max_iter = 4000,
                     bool verbose = false,
                     bool warm_starting = true,
                     bool polishing = true);
```

The positional form sets the first six fields of `osqp_options` and leaves `refine`, `refine_eps_rel`, `scaling` and `check_termination` at their defaults; it keeps source compatibility with the earlier six-parameter constructor.

### osqp_options

Defined in `<ctrlpp/mpc/osqp_options.h>`.

```cpp
struct osqp_options {
    double eps_abs{1e-3};
    double eps_rel{1e-3};
    std::int32_t max_iter{4000};
    bool verbose{false};
    bool warm_starting{true};
    bool polishing{true};
    bool refine{true};
    double refine_eps_rel{1e-6};
    std::int32_t scaling{2};
    std::int32_t check_termination{25};
};
```

The tolerances and the iteration budget are OSQP's own defaults; `polishing` defaults to on here, where OSQP ships it off, and `scaling` defaults to 2, where OSQP's own default is 10 (see [Why scaling defaults to 2](#why-scaling-defaults-to-2)). `refine` and `refine_eps_rel` are not OSQP settings.

Polishing adds a solve on the active set after ADMM stops, which costs time but no ADMM iterations. Over 60 closed-loop steps of a horizon-20 double integrator, both settings took the same 1550 iterations, and polishing roughly doubled the wall time. Turn it off, or use `qp_preset::speed`, to compare against an OSQP wrapper run at OSQP's defaults.

| Field | Default | Description |
|-----------|---------|-------------|
| `eps_abs` | `1e-3` | Absolute convergence tolerance |
| `eps_rel` | `1e-3` | Relative convergence tolerance |
| `max_iter` | `4000` | Maximum ADMM iterations. Valid range `[1, 2147483647]`; `setup` refuses 0 or a negative value with `osqp_setup_error::setup_failed` |
| `verbose` | `false` | Print solver progress |
| `warm_starting` | `true` | Enable primal/dual warm-starting. With `false`, every solve starts from zero and the warm start a `qp_update` carries is ignored, so `mpc` solves each step cold |
| `polishing` | `true` | Enable solution polishing |
| `refine` | `true` | Re-solve a solve whose polish failed; see [Refining a solve whose polish failed](#refining-a-solve-whose-polish-failed) |
| `refine_eps_rel` | `1e-6` | Relative tolerance of that re-solve, which runs at `refine_eps_rel` and only when it is below `eps_rel`; at an `eps_rel` at or below it, the first solve is returned unrefined. Must be finite and nonnegative, and nonzero when `eps_abs` is zero, or `setup` refuses it with `osqp_setup_error::setup_failed`, whether `refine` is on or off |
| `scaling` | `2` | Number of Ruiz equilibration iterations OSQP runs at setup; 0 switches equilibration off. Must be nonnegative; OSQP's own settings check refuses a negative count at setup, reported as `osqp_setup_error::setup_failed` |
| `check_termination` | `25` | Interval, in ADMM iterations, of OSQP's stopping test, OSQP's own default; 0 switches the test off, so every solve runs `max_iter` iterations. A solve takes a multiple of this interval, so a warm-started solve that has converged after a few iterations still runs 25; a smaller interval ends it sooner at the cost of evaluating the test more often. OSQP also sets its automatic rho-update interval to a multiple of this one, so the interval changes when rho adapts too. Must be nonnegative; OSQP's settings check refuses a negative interval at setup, reported as `osqp_setup_error::setup_failed` |

### Why scaling defaults to 2

Soft state bounds add a one-entry sign row per slack to the QP. With OSQP's own 10 Ruiz iterations those rows are scaled so far that they set the primal normalizer of OSQP's rho estimate, and rho then stops adapting. Take 30 closed-loop steps of the two-state double integrator of [Your first MPC](../../guides/intro/your-first-mpc.md), with horizon 10, `Q = I`, `R = 0.1`, `|x| <= 5` and no input bound, started at `x_0 = (10, 0)`, beyond its state bounds. At `scaling = 10` and linear weights of 0, 1e1 and 1e2, 9 of the 30 solves stop at `max_iter` without converging; at the default of 2, all 30 converge. From starting positions of 6 to 20, `scaling = 10` leaves up to 19 of the 30 solves unconverged at weights of 0 and 1e2, while the default converges on every solve at weights of 0, 1e2 and 1e3, the largest taking 875 iterations.

`.scaling = 10` restores OSQP's own behavior. At very tight tolerances the default can need more iterations; see [the limitation](#very-tight-tolerances-can-need-more-iterations-at-the-default-scaling).

### Preset constructor

```cpp
explicit osqp_solver(qp_preset preset);
```

Constructs the solver from a backend-agnostic accuracy/speed preset instead of individual settings. The presets differ in a single knob, solution polishing:

| Preset | Polishing | When to use |
|--------|-----------|-------------|
| `qp_preset::accuracy` | on | The QP solution feeds a tolerance-sensitive consumer, or tight constraint feasibility is required. |
| `qp_preset::speed` | off | Warm-resolve linear MPC, where the unpolished iterate already meets the control tolerance and the per-step polish refinement is unnecessary. |

Without polishing, OSQP stops once the primal residual is within `eps_abs + eps_rel * max(‖Ax‖∞, ‖z‖∞)`, so a constraint can be exceeded by up to that amount. The regulation example's first input is -1.00004 against `|u| <= 1`. Polishing re-solves on the active set and normally lands on the bound. When polishing fails, `osqp_solver` solves the QP once more at a tighter relative tolerance, as [Refining a solve whose polish failed](#refining-a-solve-whose-polish-failed) describes. Under `qp_preset::speed` no polish runs, so none fails and the refine never runs: on the four-state double integrator described in that section, the first input at the default linear slack weight then stays off by up to 0.129 (see [the limitation](#with-polishing-off-the-refine-never-runs)). Use `qp_preset::accuracy` together with a tighter `eps_abs` and `eps_rel` when a bound must hold to a tighter tolerance.

`qp_preset` (defined in `ctrlpp/mpc/qp_types.h`) is shared across every backend modeling the `qp_solver` concept, so a call site can pick the accuracy/speed tradeoff independently of the chosen solver:

```cpp
ctrlpp::osqp_solver solver{ctrlpp::qp_preset::speed};
```

## Supporting Types

### osqp_setup_error

Defined in `<ctrlpp/mpc/qp_types.h>` beside `solve_status`, the plain value enum each solve reports.

```cpp
enum class osqp_setup_error : std::uint8_t {
    settings_allocation_failed,  // OSQPSettings_new returned null
    setup_failed                 // refine_eps_rel is invalid, or osqp_setup rejected the data or settings, or could not allocate its workspace
};
```

## Methods

### setup

```cpp
ctrlpp::expected<void, osqp_setup_error> setup(const qp_problem<double>& problem);
```

Fallible setup: initializes the OSQP workspace from a QP problem (cost matrices P, q and constraint matrices A, l, u). Only the upper triangle of `P` is passed to OSQP, which is the convention `qp_problem::P` follows. Every call first releases the previous workspace, so a refused setup leaves none. A `refine_eps_rel` the `osqp_options` table rules out is refused next, with `osqp_setup_error::setup_failed`, before OSQP is called; every other setting is checked by OSQP itself. Returns an empty `expected` on success and an `osqp_setup_error` on failure. This is the only setup API and is available in every build, including `-fno-exceptions` builds.

An absent bound side is passed to OSQP in its own convention, `OSQP_INFTY` (1e30 in a double build). A lower bound at or below `-OSQP_INFTY`, including `-inf`, is passed as `-OSQP_INFTY`, and an upper bound at or above `+OSQP_INFTY`, including `+inf`, as `+OSQP_INFTY`. OSQP does not map an IEEE infinity itself: its duality gap would evaluate `inf * 0` to NaN, and every solve would run to `max_iter`. Every other value, NaN included, is passed unchanged. A lower bound of `+inf` or an upper bound of `-inf` poses an empty row rather than an absent side, so it is passed unchanged and OSQP's `l <= u` check refuses it with `osqp_setup_error::setup_failed`. A problem whose `l` or `u` length differs from the row count of A is refused the same way.

OSQP reads `OSQP_INFTY` as absent through its Ruiz equilibration, so on a row whose entries are far above 1e4 an absent side can read as a very large finite bound instead.

### solve

```cpp
qp_result<double> solve(const qp_update<double>& update);
```

Solves the QP with updated cost vector, bounds, and optional warm-start vectors. Returns a `qp_result` containing the primal/dual solution, solver status, objective value, iteration count, solve time, and residuals. An empty vector in the update leaves that part of the problem as it was.

The bounds are mapped to `OSQP_INFTY` as at setup, into buffers sized at setup, so a solve allocates nothing for them. The result is `solve_status::error`, with no solve run, when:

- `l` or `u` has a length other than 0 or the posed row count;
- OSQP refuses the update, for example an empty row from an infinite initial state. OSQP keeps the previous q, l and u on a refused update, so solving anyway would answer the previous problem;
- no setup has succeeded yet.

### Refining a solve whose polish failed

OSQP stops when the dual residual is small relative to the largest of `‖q‖∞`, `‖A^T y‖∞` and `‖P x‖∞`. `mpc` puts the linear slack weight of its [soft state constraints](mpc.md#soft-state-constraints) into `q` whether or not a bound is active, so at the default tolerances a soft-constrained `mpc` can stop early, on an iterate that polishing then fails to correct. Take 50 closed-loop steps of the four-state, two-input double integrator: two decoupled axes with a step of 0.1, horizon 20, `Q = I`, `R = 0.1 I`, `|u| <= 1`, `|x| <= 5`, from `x_0 = (1, 0, -0.5, 0)`, never reaching a state bound. At the default `soft_linear_penalty` of 1e3, its first input differs from that of the hard problem solved to 1e-9 by up to 0.129 without the refine, and by 1.7e-15 with it.

The refine runs when `refine_eps_rel` is below `eps_rel`, polishing is on, OSQP reports the problem solved and the polish failed, that is, `status_polish` is negative, which includes a linear-system error while polishing. A polish that finds no active set has not failed. The refine warm-starts OSQP from the first solve's primal and dual iterate and solves once more at `eps_rel = refine_eps_rel`, every other setting unchanged, polishing included. It runs at most once per call, and the re-solve has the same `max_iter`, so a solve takes at most `2 * max_iter` iterations. The original settings are restored before `solve` returns.

A re-solve that OSQP reports solved is returned as `solve_status::optimal`, whether or not its own polish succeeds. Any other re-solve is discarded: the first iterate is returned as `solve_status::solved_inaccurate`, never as `optimal`, and `mpc` reports it as `solve_result_status::solved_inaccurate`. OSQP is then warm-started back onto that iterate, so that, when warm starting is on and the next `qp_update` carries no warm start of its own, the next solve continues from the iterate returned. Either way, the reported iterations and solve time cover both solves. With `osqp_options::refine` off, `solve` returns OSQP's result unchanged.

The refine also runs at a linear weight of 0, wherever a polish fails. Its cost was measured over closed loops with the refine on and off, at the default settings: on the double integrator above; on the program of [Your first MPC](../../guides/intro/your-first-mpc.md); on the scalar example under [soft state constraints](mpc.md#soft-state-constraints); and on a tracking problem for the two-state double integrator of that guide, with horizon 20, `Q = I`, `R = 0.1`, `|u| <= 3`, position within 5 and velocity within 2, driven from rest at the origin to a position of 10 over 80 steps. Once a refined input differs, the two loops visit different states, so the difference in iterations is not the refine's cost alone.

| Problem | Linear weight | Solves | Refined | Iterations, on / off | Largest solve, on / off |
|---------|---------------|--------|---------|----------------------|-------------------------|
| Double integrator | 0 | 50 | 0 | 1250 / 1250 | 25 / 25 |
| Double integrator | 1e3 | 50 | 5 | 1475 / 1400 | 150 / 75 |
| Your first MPC | 0 | 101 | 0 | 3875 / 3875 | 225 / 225 |
| Your first MPC | 1e3 | 101 | 5 | 5650 / 4850 | 300 / 150 |
| Scalar example | 0 | 1 | 0 | 75 / 75 | 75 / 75 |
| Scalar example | 1e3 | 1 | 0 | 75 / 75 | 75 / 75 |
| Tracking | 0 | 80 | 19 | 13075 / 5625 | 575 / 300 |
| Tracking | 1e3 | 80 | 59 | 11650 / 4200 | 925 / 200 |

The tracking problem at the default linear weight is the costliest case measured: its largest solve rises from 200 to 925 iterations, within the bound of 8000.

## Limitations

### The adapter checks the bound lengths, not the cost vector or the warm start

`setup` refuses an `l` or `u` whose length differs from the row count of `A`, and OSQP's own data check refuses a `P` that is not `n x n` for `n = P.cols()`, an `A` that is not `m x n`, an empty `q` and an `l > u` row, all as `osqp_setup_error::setup_failed`. The length of `q` is not checked: OSQP reads `n` entries from it. `solve` refuses an `l` or `u` whose length is neither 0 nor the posed row count, but a non-empty `q`, `warm_x` or `warm_y` is read for the posed length (`n`, `n` and `m` entries) without a check, so a shorter vector is read past its end and a longer one is read only up to that length. `mpc` always passes vectors of the posed lengths. A caller driving `osqp_solver` directly owns those lengths.

`solve` before a successful `setup`, or after a refused one, returns `solve_status::error` without solving. A second `setup` builds a new workspace for the new problem, so no warm start carries over.

### With polishing off the refine never runs

The refine is triggered by a failed polish, so with `polishing = false`, as under `qp_preset::speed`, an iterate the stopping test accepted too early is returned as `optimal`: on the double integrator of [the refine's section](#refining-a-solve-whose-polish-failed), the first input at the default linear slack weight stays off by up to 0.129. Where that matters, use `qp_preset::accuracy`, or a tighter `eps_rel`.

### Very tight tolerances can need more iterations at the default scaling

The default of two Ruiz iterations, chosen in [Why scaling defaults to 2](#why-scaling-defaults-to-2), can cost iterations when the tolerances are very tight. On the tracking problem of [the refine's section](#refining-a-solve-whose-polish-failed), at the default linear weight and `eps_abs = eps_rel = 1e-9`, 27 of the 80 solves exceed a budget of 200000 iterations at the default scaling. With a budget of 1000000 every solve converges and the first input lies as close to the hard problem's as at `scaling = 10`, 4.6e-6, but the largest solve takes 287450 iterations against 165750 at `scaling = 10`, 1.7 times as many. Over the other problems and weights of that section, at linear weights of 0 and 1e3, the largest solve at these tolerances ranged from 0.22 to 3.3 times that at `scaling = 10`, so the default costs more on some problems and less on others. With tolerances this tight, raise `max_iter` with them, or construct the solver with `osqp_options{.scaling = 10}`.

## Type Aliases

```cpp
using scalar_type = double;
```

OSQP operates in double precision only.

## Usage Example

```cpp
// gnuplot: plot "< ./osqp_demo" using 1:3 with lines title "state"
#include <ctrlpp/mpc.h>
#include <ctrlpp/mpc/osqp_solver.h>
#include <ctrlpp/model/propagate.h>

#include <Eigen/Dense>

#include <utility>
#include <iostream>

int main()
{
    constexpr std::size_t NX = 2;
    constexpr std::size_t NU = 1;
    constexpr double dt = 0.1;

    ctrlpp::discrete_state_space<double, NX, NU, NX> sys{
        (Eigen::Matrix2d() << 1.0, dt, 0.0, 1.0).finished(),
        (Eigen::Vector2d() << 0.5 * dt * dt, dt).finished(),
        Eigen::Matrix2d::Identity(),
        Eigen::Matrix<double, 2, 1>::Zero()};

    ctrlpp::mpc_config<double, NX, NU> cfg{
        .horizon = 15,
        .Q = Eigen::Vector2d(10.0, 1.0).asDiagonal(),
        .R = Eigen::Matrix<double, 1, 1>::Identity()};

    // Custom solver settings: tighter tolerance, fewer iterations
    ctrlpp::osqp_solver solver{ctrlpp::osqp_options{.eps_abs = 1e-5, .eps_rel = 1e-5, .max_iter = 2000}};

    auto created = ctrlpp::mpc<double, NX, NU, ctrlpp::osqp_solver>::create(sys, cfg, std::move(solver));
    if(!created)
        return 1;
    auto& controller = *created;

    Eigen::Vector2d x(3.0, 0.0);

    for(int k = 0; k < 50; ++k)
    {
        auto u_opt = controller.solve(x);
        if(!u_opt)
            break;

        x = ctrlpp::propagate(sys, x, u_opt->input);
        std::cout << "k=" << k << "  x=[" << x.transpose() << "]\n";
    }
}
```

## See Also

- [mpc](mpc.md)<br/> linear MPC using OSQP
- [mhe](mhe.md)<br/> linear MHE using OSQP
- [argmin-qp-solver](argmin-qp-solver.md)<br/> header-only argmin QP backend with the same concept surface
- [nlopt-solver](nlopt-solver.md)<br/> NLopt NLP solver backend
- [guides/mpc/solver-injection](../../guides/mpc/solver-injection.md)<br/> solver injection guide
- [background/mpc](../../background/mpc.md)<br/> QP formulation and theory
