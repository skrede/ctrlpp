// Competitive benchmark: ctrlpp::mpc vs TinyMPC (ADMM, embedded LMPC)
// Problem: discrete double-integrator NX=4 NU=2 horizon N=10, box-bounded.

#define ANKERL_NANOBENCH_IMPLEMENT
#include <nanobench.h>

#include "bench_csv.h"
#include "bench_construct.h"

#include "lmpc/double_integrator.h"

#include "ctrlpp/mpc.h"
#include "ctrlpp/mpc/osqp_solver.h"
#include "ctrlpp/model/state_space.h"

#include <tinympc/tiny_api.hpp>
#include <tinympc/types.hpp>

#include <Eigen/Dense>

#include <cstdio>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <algorithm>

namespace
{

constexpr char const* deviation_metric = "max abs deviation of the two arms' planned input sequences u_0..u_{N-1} on TinyMPC's effective weights Q + rho I and R + rho I";
constexpr char const* residual_metric = "max of the residuals this arm reports against its own tolerance";
constexpr char const* ctrlpp_label = "ctrlpp::mpc::solve";
constexpr char const* tinympc_label = "tiny_solve";

}

int main(int argc, char** argv)
{
    namespace problems = ctrlpp::bench::problems::lmpc;

    constexpr std::size_t NX = 4;
    constexpr std::size_t NU = 2;
    constexpr int N = 10;
    constexpr tinytype rho = 1.0;

    auto sys = problems::make_double_integrator_4_2_state_space();
    auto cfg = problems::make_double_integrator_4_2_config(N);
    auto x0 = problems::double_integrator_4_2_x0_default();

    tinyMatrix A_dyn = sys.A.cast<tinytype>();
    tinyMatrix B_dyn = sys.B.cast<tinytype>();
    tinyMatrix f_dyn = tinyVector::Zero(NX);
    tinyMatrix Q = cfg.Q.cast<tinytype>();
    tinyMatrix R = cfg.R.cast<tinytype>();

    TinySolver* tiny = nullptr;
    // TinyMPC counts knot points, ctrlpp counts steps.
    int rc = tiny_setup(&tiny, A_dyn, B_dyn, f_dyn, Q, R, rho, static_cast<int>(NX), static_cast<int>(NU), N + 1, 0);
    if(rc != 0)
    {
        std::fprintf(stderr, "tiny_setup failed: %d\n", rc);
        return 1;
    }

    tinyMatrix x_min_mat = (*cfg.x_min).cast<tinytype>().replicate(1, N + 1);
    tinyMatrix x_max_mat = (*cfg.x_max).cast<tinytype>().replicate(1, N + 1);
    tinyMatrix u_min_mat = (*cfg.u_min).cast<tinytype>().replicate(1, N);
    tinyMatrix u_max_mat = (*cfg.u_max).cast<tinytype>().replicate(1, N);
    tiny_set_bound_constraints(tiny, x_min_mat, x_max_mat, u_min_mat, u_max_mat);
    tiny_set_x_ref(tiny, tinyMatrix::Zero(NX, N + 1));
    tiny_set_u_ref(tiny, tinyMatrix::Zero(NU, N));

    // TinyMPC writes a line to std::cout on every converged solve; nanobench prints through its own stream on the same buffer.
    std::ostream report{std::cout.rdbuf()};
    std::cout.setstate(std::ios_base::badbit);
    tinyVector tiny_x0 = x0.cast<tinytype>();
    tiny_set_x0(tiny, tiny_x0);
    const bool tiny_solved = tiny_solve(tiny) == 0 && tiny->solution->solved == 1;

    // tiny_setup adds rho I to Q and R (tiny_api.cpp:116-117) and tiny_precompute_and_set_cache adds it again (tiny_api.cpp:317-318), so
    // TinyMPC's answer solves stage weights Q + rho I, R + rho I and terminal weight Pinf - rho I; ctrlpp's arm is posed that problem.
    cfg.Q += rho * Eigen::Matrix4d::Identity();
    cfg.R += rho * Eigen::Matrix2d::Identity();
    cfg.Qf = Eigen::Matrix4d(tiny->cache->Pinf - rho * tinyMatrix::Identity(NX, NX));
    cfg.hard_state_constraints = true;

    auto ctrlpp_mpc = ctrlpp::bench::built_or_exit(ctrlpp::mpc<double, NX, NU, ctrlpp::osqp_solver>::create(sys, cfg), "ctrlpp_mpc");
    const bool ctrlpp_solved = ctrlpp_mpc.solve(x0).has_value();
    const auto ctrlpp_plan = ctrlpp_mpc.trajectory();
    if(!ctrlpp_solved || !ctrlpp_plan.has_value() || !tiny_solved)
    {
        std::fprintf(stderr, "a solver declined the problem; the reported figures would be meaningless\n");
        return 1;
    }

    double input_deviation = 0.0;
    for(int k = 0; k < N; ++k)
        input_deviation = std::max(input_deviation, (ctrlpp_plan->second[static_cast<std::size_t>(k)] - tiny->solution->u.col(k)).cwiseAbs().maxCoeff());

    // Both arms stop at 1e-3, but TinyMPC tests its absolute ADMM primal and dual residuals on every iteration while
    // OSQP applies its own residual test and then polishes, so the two answers sit at different distances from the exact one.
    const ctrlpp::mpc_diagnostics<double> ctrlpp_diag = ctrlpp_mpc.diagnostics();
    const double ctrlpp_residual = std::max(ctrlpp_diag.primal_residual, ctrlpp_diag.dual_residual);
    const double tinympc_residual = std::max({tiny->work->primal_residual_state, tiny->work->primal_residual_input, tiny->work->dual_residual_state, tiny->work->dual_residual_input});

    auto solve_ctrlpp = [&]
    {
        auto u = ctrlpp_mpc.solve(x0);
        ankerl::nanobench::doNotOptimizeAway(u);
    };
    auto solve_tinympc = [&]
    {
        tiny_set_x0(tiny, tiny_x0);
        tiny_solve(tiny);
        ankerl::nanobench::doNotOptimizeAway(tiny->solution);
    };

    ankerl::nanobench::Bench bench;
    bench.output(&report);
    bench.title("LMPC: ctrlpp vs TinyMPC").warmup(50).minEpochIterations(100).performanceCounters(true).relative(true);
    ctrlpp::bench::apply_smoke_switch(bench, argc, argv);

    ctrlpp::bench::report_accuracy(bench, deviation_metric, input_deviation);
    bench.run(ctrlpp_label, solve_ctrlpp).run(tinympc_label, solve_tinympc);
    ctrlpp::bench::run_own_criterion_pair(bench, residual_metric, ctrlpp_label, ctrlpp_residual, solve_ctrlpp, tinympc_label, tinympc_residual, solve_tinympc);

    std::ofstream csv("bench_lmpc_vs_tinympc.csv");
    bench.render(ctrlpp::bench::csv_tpl, csv);
}
