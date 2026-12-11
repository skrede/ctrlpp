#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_INPUT_FIT_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_INPUT_FIT_H

#include "ctrlpp/sysid/detail/n4sid_state_fit.h"
#include "ctrlpp/sysid/detail/subspace_metrics.h"

#include "ctrlpp/sysid/sysid_types.h"

#include "ctrlpp/types.h"
#include "ctrlpp/expected.h"

#include "ctrlpp/model/state_space.h"

#include <Eigen/Dense>

#include <cstddef>

namespace ctrlpp::detail
{

// @cite vanoverscheedemoor1996 -- p. 119 and eqs. (4.57)-(4.59), p. 126: L = [A; C] Gamma_i^+, M = Gamma_(i-1)^+
// and X = [I_l 0; 0 Gamma_(i-1)], from the recomputed Gamma. M is stored behind l zero columns so that its columns
// line up with those of L.
template <typename Scalar>
struct input_fit_terms
{
    Eigen::MatrixX<Scalar> L;
    Eigen::MatrixX<Scalar> M;
    Eigen::MatrixX<Scalar> X;
};

template <typename Scalar, std::size_t NX, std::size_t NY>
input_fit_terms<Scalar> make_input_fit_terms(const n4sid_state<Scalar, NX, NY>& state, Eigen::Index block_rows)
{
    static constexpr auto nx = static_cast<Eigen::Index>(NX);
    static constexpr auto ny = static_cast<Eigen::Index>(NY);
    auto const past = ny * (block_rows - 1);
    Eigen::MatrixX<Scalar> const gamma = observability_matrix(state.A, state.C, block_rows);
    Eigen::MatrixX<Scalar> AC(nx + ny, nx);
    AC << state.A, state.C;

    input_fit_terms<Scalar> terms{AC * pseudo_inverse(gamma), Eigen::MatrixX<Scalar>::Zero(nx, ny * block_rows), Eigen::MatrixX<Scalar>::Zero(ny * block_rows, ny + nx)};
    terms.M.rightCols(past) = pseudo_inverse<Scalar>(gamma.topRows(past));
    terms.X.topLeftCorner(ny, ny).setIdentity();
    terms.X.bottomRightCorner(past, nx) = gamma.topRows(past);
    return terms;
}

// N_(k+1) of eqs. (4.57)-(4.59); the identity enters only N_1, in its output rows.
template <typename Scalar>
Eigen::MatrixX<Scalar> n_block(const input_fit_terms<Scalar>& terms, Eigen::Index k)
{
    auto const nx = terms.M.rows();
    auto const ny = terms.L.rows() - nx;
    auto const width = terms.L.cols() - k * ny;

    Eigen::MatrixX<Scalar> block = Eigen::MatrixX<Scalar>::Zero(nx + ny, terms.L.cols());
    block.topLeftCorner(nx, width) = terms.M.rightCols(width);
    block.leftCols(width) -= terms.L.rightCols(width);
    if(k == 0)
        block.bottomLeftCorner(ny, ny).diagonal().array() += Scalar{1};
    return block * terms.X;
}

// @cite vanoverscheedemoor1996 -- eq. (4.61), p. 127 (sum_k Q_k^T kron N_k, formed block by block). U_f = [L11 0]
// is zero past its first r1 columns, so only the equations of those columns involve [D; B]; the rest are left out,
// which leaves the least-squares solution unchanged.
template <typename Scalar>
Eigen::MatrixX<Scalar> kronecker_system(const Eigen::MatrixX<Scalar>& L11, const input_fit_terms<Scalar>& terms, Eigen::Index inputs)
{
    auto const q = terms.L.rows();
    Eigen::MatrixX<Scalar> system = Eigen::MatrixX<Scalar>::Zero(L11.cols() * q, inputs * q);
    for(Eigen::Index k = 0; k < L11.rows() / inputs; ++k)
    {
        Eigen::MatrixX<Scalar> const N_k = n_block(terms, k);
        for(Eigen::Index r = 0; r < L11.cols(); ++r)
            for(Eigen::Index c = 0; c < inputs; ++c)
                system.block(r * q, c * q, q, q) += L11(k * inputs + c, r) * N_k;
    }
    return system;
}

template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
struct n4sid_input
{
    Matrix<Scalar, NX, NU> B;
    Matrix<Scalar, NY, NU> D;
};

// The rank is decided on unit-norm columns, so that a large input offset, which only scales columns, does not read as
// missing excitation. The rounding level of an input that leaves [D; B] undetermined grows with the record length
// (at most 0.46 eps N measured); exciting records, offsets up to 1e9 included, stay above 1.8e-10.
template <typename Scalar>
expected<Eigen::VectorX<Scalar>, sysid_error> solve_kronecker_system(Eigen::MatrixX<Scalar> system, const Eigen::VectorX<Scalar>& rhs, Eigen::Index samples)
{
    Eigen::VectorX<Scalar> const norms = system.colwise().norm().transpose();
    if(!(norms.array() > Scalar{0}).all())
        return unexpected(sysid_error::model_not_identified);
    system = system * norms.cwiseInverse().asDiagonal();
    Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixX<Scalar>> cod(system);
    cod.setThreshold(Scalar{10} * Eigen::NumTraits<Scalar>::epsilon() * static_cast<Scalar>(samples));
    if(cod.rank() < cod.cols())
        return unexpected(sysid_error::model_not_identified);
    return Eigen::VectorX<Scalar>{cod.solve(rhs).cwiseQuotient(norms)};
}

// @cite vanoverscheedemoor1996 -- Sec. 4.4.3, eqs. (4.55)-(4.61), pp. 125-127 (B and D by least squares on
// vec P = [sum_k Q_k^T kron N_k] vec [D; B]). A rank-deficient system, as from an input that is not persistently
// exciting, leaves [D; B] undetermined and is refused.
template <std::size_t NX, std::size_t NU, std::size_t NY, typename Scalar>
expected<n4sid_input<Scalar, NX, NU, NY>, sysid_error> fit_input_matrices(const n4sid_regressors<Scalar>& regressors, const n4sid_state<Scalar, NX, NY>& state, Eigen::Index samples)
{
    static constexpr auto nx = static_cast<Eigen::Index>(NX);
    static constexpr auto nu = static_cast<Eigen::Index>(NU);
    static constexpr auto ny = static_cast<Eigen::Index>(NY);
    auto const block_rows = regressors.Z_i.rows() / ny;
    auto const terms = make_input_fit_terms(state, block_rows);

    Eigen::MatrixX<Scalar> P(nx + ny, regressors.Y_ii.cols());
    P << terms.M.rightCols(ny * (block_rows - 1)) * regressors.Z_next, regressors.Y_ii;
    P -= terms.L * regressors.Z_i;

    auto const r1 = regressors.U_f.rows();
    auto const DB = solve_kronecker_system<Scalar>(kronecker_system<Scalar>(regressors.U_f.leftCols(r1), terms, nu), P.leftCols(r1).reshaped(), samples);
    if(!DB)
        return unexpected(DB.error());

    n4sid_input<Scalar, NX, NU, NY> input;
    input.B = DB->reshaped(nx + ny, nu).bottomRows(nx);
    input.D = DB->reshaped(nx + ny, nu).topRows(ny);
    return input;
}

// @cite vanoverscheedemoor1996 -- p. 127 (x0 included in the simulation-error fit): the least-squares x0 of
// the record minus the response of (A, B, C, D) from a zero state. An overflowed regressor C A^k is refused, since
// the decomposition would turn it into a finite but meaningless x0.
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY, typename DerivedY, typename DerivedU>
expected<Vector<Scalar, NX>, sysid_error> fit_initial_state(
        const discrete_state_space<Scalar, NX, NU, NY>& sys, const Eigen::MatrixBase<DerivedY>& Y, const Eigen::MatrixBase<DerivedU>& U)
{
    Eigen::MatrixX<Scalar> const free = Y - simulate_from_initial_state(sys, Vector<Scalar, NX>::Zero().eval(), U);
    Eigen::MatrixX<Scalar> const regressor = observability_matrix(sys.A, sys.C, Y.cols());
    if(!regressor.allFinite())
        return unexpected(sysid_error::model_not_identified);
    return Vector<Scalar, NX>{Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixX<Scalar>>(regressor).solve(free.reshaped())};
}

}

#endif
