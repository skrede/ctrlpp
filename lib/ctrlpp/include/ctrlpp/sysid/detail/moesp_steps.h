#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_MOESP_STEPS_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_MOESP_STEPS_H

// @cite verhaegen2007 -- Verhaegen & Verdult, "Filtering and System Identification: A Least Squares Approach", 2007, Sec. 9.6 (PO-MOESP)

#include "ctrlpp/sysid/detail/subspace_lq.h"
#include "ctrlpp/sysid/detail/subspace_rank.h"

#include "ctrlpp/sysid/sysid_types.h"

#include "ctrlpp/types.h"
#include "ctrlpp/expected.h"

#include <Eigen/Dense>

#include <cstddef>
#include <utility>
#include <algorithm>

namespace ctrlpp::detail
{

template <typename Scalar>
struct moesp_lq_result
{
    Eigen::MatrixX<Scalar> O_i;
    Eigen::MatrixX<Scalar> Y_future;
    Eigen::MatrixX<Scalar> U_future;
    Eigen::Index i;
    Eigen::Index j;
};

// @cite verhaegen2007 -- PO-MOESP projection L32 of the LQ factorization
template <typename Scalar>
Eigen::MatrixX<Scalar> extract_moesp_projection(const subspace_lq<Scalar>& lq)
{
    auto const& L = lq.L;
    auto c1 = std::min(lq.r1, L.cols());
    auto c2 = std::min(lq.r2, L.cols() - c1);
    auto br3 = std::min(lq.r3, L.rows() - lq.r1 - lq.r2);

    if(c2 <= 0 || br3 <= 0)
        return Eigen::MatrixX<Scalar>::Zero(lq.r3, 1);

    return L.block(lq.r1 + lq.r2, c1, br3, c2);
}

// @cite verhaegen2007 -- PO-MOESP projection via LQ decomposition
template <typename Derived1, typename Derived2>
moesp_lq_result<typename Derived1::Scalar> moesp_projection(const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& U, Eigen::Index i)
{
    auto const lq = factor_subspace_lq(Y, U, i);
    auto O_i = extract_moesp_projection(lq);

    auto Y_future = block_hankel(Y, i, i, lq.j);
    auto U_future = block_hankel(U, i, i, lq.j);

    return {O_i, Y_future, U_future, i, lq.j};
}

// @cite verhaegen2007 -- Verhaegen & Verdult, "Filtering and System Identification: A Least Squares Approach", 2007, Sec. 9.2.2, Eq. (9.10), p. 299 (A from the shift relation)
template <typename Scalar, std::size_t NX>
Matrix<Scalar, NX, NX> extract_system_A(const Eigen::MatrixX<Scalar>& Gamma, Eigen::Index ny)
{
    static constexpr auto nx = static_cast<Eigen::Index>(NX);
    auto gamma_rows = Gamma.rows();
    Eigen::MatrixX<Scalar> Gamma_trunc = Gamma.topRows(gamma_rows - ny);
    Eigen::MatrixX<Scalar> Gamma_shifted = Gamma.bottomRows(gamma_rows - ny);

    Eigen::MatrixX<Scalar> A_dyn = Gamma_trunc.colPivHouseholderQr().solve(Gamma_shifted);

    Matrix<Scalar, NX, NX> A;
    for(Eigen::Index r = 0; r < nx; ++r)
        for(Eigen::Index c = 0; c < nx; ++c)
            A(r, c) = A_dyn(r, c);
    return A;
}

template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
struct moesp_input_response
{
    Matrix<Scalar, NX, NU> B;
    Matrix<Scalar, NY, NU> D;
    Vector<Scalar, NX> x0;
};

template <typename Scalar, typename Derived>
void add_input_kronecker(Eigen::Ref<Eigen::MatrixX<Scalar>> M, const Eigen::MatrixBase<Derived>& u)
{
    auto const n = M.rows();
    for(Eigen::Index j = 0; j < u.size(); ++j)
        M.block(0, j * n, n, n).diagonal().array() += u(j);
}

template <typename Scalar>
struct input_response_regression
{
    Eigen::MatrixX<Scalar> Phi;
    Eigen::VectorX<Scalar> y;
};

// @cite verhaegen2007 -- Verhaegen & Verdult, "Filtering and System Identification: A Least Squares Approach", 2007, Sec. 9.2.4.3, Eqs. (9.23)-(9.25), pp. 306-307 (x0, B, D jointly)
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY, typename Derived1, typename Derived2>
input_response_regression<Scalar> input_response_regressors(
        const Matrix<Scalar, NX, NX>& A, const Matrix<Scalar, NY, NX>& C, const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& U)
{
    static constexpr auto nx = static_cast<Eigen::Index>(NX);
    static constexpr auto nu = static_cast<Eigen::Index>(NU);
    static constexpr auto ny = static_cast<Eigen::Index>(NY);
    auto const samples = Y.cols();
    input_response_regression<Scalar> regression{Eigen::MatrixX<Scalar>::Zero(samples * ny, nx * nu + ny * nu + nx), Eigen::VectorX<Scalar>(samples * ny)};
    Matrix<Scalar, NX, NX * NU> X = Matrix<Scalar, NX, NX * NU>::Zero();
    Matrix<Scalar, NY, NX> free_response = C;
    for(Eigen::Index t = 0; t < samples; ++t)
    {
        regression.Phi.block(t * ny, 0, ny, nx * nu) = C * X;
        add_input_kronecker<Scalar>(regression.Phi.block(t * ny, nx * nu, ny, ny * nu), U.col(t));
        regression.Phi.block(t * ny, nx * nu + ny * nu, ny, nx) = free_response;
        regression.y.segment(t * ny, ny) = Y.col(t);
        X = (A * X).eval();
        add_input_kronecker<Scalar>(X, U.col(t));
        free_response = (free_response * A).eval();
    }
    return regression;
}

// An input that does not excite every column, a step or a single sinusoid against two states, leaves B, D and x0
// undetermined, and the minimum-norm solution would be one of infinitely many exact fits; it is refused instead.
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY, typename Derived1, typename Derived2>
expected<moesp_input_response<Scalar, NX, NU, NY>, sysid_error> recover_initial_state_and_BD(
        const Matrix<Scalar, NX, NX>& A, const Matrix<Scalar, NY, NX>& C, const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& U)
{
    static constexpr auto nx = static_cast<Eigen::Index>(NX);
    static constexpr auto nu = static_cast<Eigen::Index>(NU);
    static constexpr auto ny = static_cast<Eigen::Index>(NY);
    auto regression = input_response_regressors<Scalar, NX, NU, NY>(A, C, Y, U);
    auto const theta = solve_full_column_rank<Scalar>(std::move(regression.Phi), regression.y, Y.cols());
    if(!theta)
        return unexpected(theta.error());
    return moesp_input_response<Scalar, NX, NU, NY>{theta->head(nx * nu).reshaped(nx, nu), theta->segment(nx * nu, ny * nu).reshaped(ny, nu), theta->tail(nx)};
}
}

#endif
