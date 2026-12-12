# Your First MPC Controller

> **Requires OSQP.** Enable with `-DCTRLPP_BUILD_OSQP=ON`.

This tutorial builds a model predictive controller (MPC) for a double
integrator, a system with position and velocity states driven by a force
input. MPC plans an optimal trajectory over a finite horizon while respecting
state and input constraints.

**Prerequisites:** ctrlpp installed per [Getting Started](../../getting-started.md),
OSQP enabled.

## The System

A double integrator discretized with sampling time `dt`:

```
x = [position, velocity]
u = [force]

A = [1  dt ]    B = [0.5*dt^2]
    [0  1  ]        [dt      ]
```

## Complete Program

```cpp
// Usage: ./your_first_mpc | gnuplot -p -e "set datafile separator ','; plot '-' skip 1 using 1:2 with lines title 'position', '' using 1:3 with lines title 'velocity', '' using 1:4 with lines title 'control'"
#include <ctrlpp/mpc.h>
#include <ctrlpp/mpc/osqp_solver.h>
#include <ctrlpp/model/propagate.h>

#include <Eigen/Dense>

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <utility>

int main()
{
    constexpr std::size_t NX = 2;
    constexpr std::size_t NU = 1;
    constexpr double dt = 0.1;

    // Double integrator state-space
    ctrlpp::discrete_state_space<double, NX, NU, NX> sys{
        (Eigen::Matrix2d() << 1.0, dt, 0.0, 1.0).finished(),
        (Eigen::Vector2d() << 0.5 * dt * dt, dt).finished(),
        Eigen::Matrix2d::Identity(),
        Eigen::Matrix<double, 2, 1>::Zero()};

    // MPC configuration: horizon, cost weights, constraints
    ctrlpp::mpc_config<double, NX, NU> cfg{
        .horizon = 20,
        .Q = Eigen::Vector2d(10.0, 1.0).asDiagonal(),
        .R = Eigen::Matrix<double, 1, 1>::Identity(),
        .u_min = Eigen::Matrix<double, 1, 1>::Constant(-1.0),
        .u_max = Eigen::Matrix<double, 1, 1>::Constant(1.0),
        .x_min = Eigen::Vector2d(
            -std::numeric_limits<double>::infinity(), -2.0),
        .x_max = Eigen::Vector2d(
            std::numeric_limits<double>::infinity(), 2.0)};

    // Create MPC with OSQP solver backend. create validates the configuration
    // and returns ctrlpp::expected<mpc, construction_error>, whose third
    // alternative is the backend's own setup error, osqp_setup_error.
    auto created = ctrlpp::mpc<double, NX, NU, ctrlpp::osqp_solver>::create(sys, cfg);
    if (!created)
    {
        std::cerr << "MPC configuration rejected\n";
        return EXIT_FAILURE;
    }
    auto controller = *std::move(created);

    // Initial state: position=5, velocity=0 (regulate to origin)
    Eigen::Vector2d x(5.0, 0.0);
    constexpr double duration = 10.0;

    std::cout << "time,position,velocity,control\n";

    for (double t = 0.0; t < duration; t += dt)
    {
        auto u_opt = controller.solve(x);
        if (!u_opt)
        {
            // solve() returns ctrlpp::expected<solve_output, solver_error>;
            // u_opt.error() carries the solver_error on the failure branch.
            std::cerr << "MPC solve failed at t=" << t << "\n";
            return EXIT_FAILURE;
        }

        // Reach the applied input explicitly through ->input; u_opt->status
        // carries the soft solve_result_status (converged / solved_inaccurate /
        // budget_exhausted). A budget_exhausted input is not projected onto the
        // constraints and can lie outside [u_min, u_max]; check
        // controller.diagnostics().max_path_constraint_violation or saturate it
        // before applying it to real hardware.
        Eigen::Matrix<double, 1, 1> u = u_opt->input;

        std::cout << std::fixed << std::setprecision(4)
                  << t << "," << x[0] << "," << x[1] << ","
                  << u[0] << "\n";

        x = ctrlpp::propagate(sys, x, u);
    }
}
```

## How MPC Works

At every time step:

1. **Solve**<br/>`controller.solve(x)` formulates a quadratic program (QP) over
   the prediction horizon. It finds the optimal sequence of inputs that
   minimizes the cost while satisfying constraints.

2. **Apply first input**<br/>only the first input from the optimal sequence is
   applied. This is the *receding horizon* principle.

3. **Propagate**<br/>the system advances one step, and the whole process repeats.

## Key Configuration

| Field     | Purpose                                         |
| --------- | ----------------------------------------------- |
| `horizon` | Number of prediction steps                      |
| `Q`       | Output cost weight; with `C = I`, as here, it weighs the state |
| `R`       | Input cost weight (penalize control effort)     |
| `u_min/max` | Input constraints (actuator limits), always hard |
| `x_min/max` | State constraints (e.g., velocity limits), softened by default |

`Qf` is left unset, so the terminal cost is the DARE solution. The velocity limits
are softened: the QP may exceed them at a cost linear in the excess, weighted by
`soft_linear_penalty`, plus a quadratic one, weighted by `soft_penalty`. While the
linear weight exceeds the problem's multipliers, the limits hold to the solver's
tolerance: in this run the velocity peaks at 2.0000. Set
`.hard_state_constraints = true` to pose them as hard constraints; see
[soft state constraints](../../api/mpc/mpc.md#soft-state-constraints).

## Next Steps

- [MPC API Reference](../../api/mpc/mpc.md)<br/> full interface, diagnostics, terminal
  sets, limitations
- [Solver Injection Guide](../mpc/solver-injection.md)<br/> swapping QP/NLP
  solver backends
- [Observer-Controller Composition](../estimation/observer-controller.md)<br/>
  MPC with state estimation
- [MPC Theory](../../background/mpc.md)<br/> QP formulation, stability,
  terminal constraints
