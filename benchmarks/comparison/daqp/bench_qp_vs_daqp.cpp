// Competitive benchmark: ctrlpp OSQP wrapper vs DAQP (dual active-set)

#define ANKERL_NANOBENCH_IMPLEMENT
#include <nanobench.h>

#include "bench_csv.h"

#include "qp/qp_accuracy.h"
#include "qp/qp_reference.h"
#include "qp/dense_mpc_shaped.h"

#include "ctrlpp/mpc/osqp_solver.h"
#include "ctrlpp/mpc/qp_types.h"

extern "C" {
#include <api.h>
#include <types.h>
}

#include <Eigen/Dense>

#include <cstdio>
#include <vector>
#include <fstream>

namespace
{

namespace problems = ctrlpp::bench::problems::qp;

using row_major_matrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

constexpr char const* deviation_metric = "max abs deviation of the two arms' primal solutions x";
constexpr char const* kkt_metric = "relative Karush-Kuhn-Tucker residual of this arm's own primal-dual answer";
constexpr char const* ctrlpp_label = "ctrlpp::osqp_solver::solve";
constexpr char const* daqp_label = "daqp_quadprog";
constexpr double tolerance = 1e-3;
constexpr int iteration_budget = 4000;

bool accepted(ctrlpp::solve_status status)
{
    return status == ctrlpp::solve_status::optimal || status == ctrlpp::solve_status::solved_inaccurate;
}

bool accepted(int exitflag)
{
    return exitflag == DAQP_EXIT_OPTIMAL || exitflag == DAQP_EXIT_OPTIMAL_INEXACT;
}

}

int main(int argc, char** argv)
{
    const problems::dense_program program = problems::make_dense_mpc_program();
    if(!problems::poses_active_constraint(program))
    {
        std::fprintf(stderr, "no constraint row binds at the solution; the rows would not measure constraint handling\n");
        return 1;
    }

    ctrlpp::qp_problem<double> ctrlpp_problem{
            .P = problems::make_dense_mpc_hessian(), .q = program.q, .A = problems::make_dense_mpc_constraint_matrix(), .l = program.l, .u = program.u};
    ctrlpp::osqp_solver ctrlpp_solver{ctrlpp::osqp_options{.eps_abs = tolerance, .eps_rel = tolerance, .max_iter = iteration_budget}};
    if(!ctrlpp_solver.setup(ctrlpp_problem).has_value())
    {
        std::fprintf(stderr, "ctrlpp::osqp_solver setup failed; a timing measured against a solver that was never set up is meaningless\n");
        return 1;
    }
    ctrlpp::qp_update<double> ctrlpp_update{.q = program.q, .l = program.l, .u = program.u};
    const ctrlpp::qp_result<double> ctrlpp_answer = ctrlpp_solver.solve(ctrlpp_update);

    row_major_matrix H = program.P;
    row_major_matrix A = program.A;
    Eigen::VectorXd f = program.q;
    Eigen::VectorXd lower = program.l;
    Eigen::VectorXd upper = program.u;
    std::vector<int> sense(static_cast<std::size_t>(A.rows()), 0);
    DAQPProblem daqp_qp{};
    daqp_qp.n = static_cast<int>(H.cols());
    daqp_qp.m = static_cast<int>(A.rows());
    daqp_qp.ms = 0;
    daqp_qp.H = H.data();
    daqp_qp.f = f.data();
    daqp_qp.A = A.data();
    daqp_qp.bupper = upper.data();
    daqp_qp.blower = lower.data();
    daqp_qp.sense = sense.data();

    DAQPSettings daqp_settings;
    daqp_default_settings(&daqp_settings);
    daqp_settings.primal_tol = tolerance;
    daqp_settings.iter_limit = iteration_budget;

    Eigen::VectorXd daqp_x = Eigen::VectorXd::Zero(H.cols());
    Eigen::VectorXd daqp_lam = Eigen::VectorXd::Zero(A.rows());
    DAQPResult daqp_res{};
    daqp_res.x = daqp_x.data();
    daqp_res.lam = daqp_lam.data();
    daqp_quadprog(&daqp_res, &daqp_qp, &daqp_settings);
    const Eigen::VectorXd daqp_answer_x = daqp_x;
    // DAQP's multiplier is nonpositive on an active lower bound and nonnegative on an active upper bound
    // (daqp_extract_result in DAQP's api.c), which is OSQP's sign convention.
    const Eigen::VectorXd daqp_answer_y = daqp_lam;

    if(!accepted(ctrlpp_answer.status) || !accepted(daqp_res.exitflag))
    {
        std::fprintf(stderr, "a solver declined the program; the reported figures would be meaningless\n");
        return 1;
    }

    auto solve_ctrlpp = [&]
    {
        auto r = ctrlpp_solver.solve(ctrlpp_update);
        ankerl::nanobench::doNotOptimizeAway(r);
    };
    auto solve_daqp = [&]
    {
        daqp_quadprog(&daqp_res, &daqp_qp, &daqp_settings);
        ankerl::nanobench::doNotOptimizeAway(daqp_x);
    };

    ankerl::nanobench::Bench bench;
    bench.title("QP: ctrlpp vs DAQP").warmup(50).minEpochIterations(100).performanceCounters(true).relative(true);
    ctrlpp::bench::apply_smoke_switch(bench, argc, argv);

    ctrlpp::bench::report_accuracy(bench, deviation_metric, (ctrlpp_answer.x - daqp_answer_x).cwiseAbs().maxCoeff());
    bench.run(ctrlpp_label, solve_ctrlpp).run(daqp_label, solve_daqp);
    ctrlpp::bench::run_own_criterion_pair(bench, kkt_metric, ctrlpp_label, problems::kkt_relative_residual(program, ctrlpp_answer.x, ctrlpp_answer.y), solve_ctrlpp, daqp_label,
            problems::kkt_relative_residual(program, daqp_answer_x, daqp_answer_y), solve_daqp);

    std::ofstream csv("bench_qp_vs_daqp.csv");
    bench.render(ctrlpp::bench::csv_tpl, csv);
}
