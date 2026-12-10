#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_SUBSPACE_LQ_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_SUBSPACE_LQ_H

#include <Eigen/Dense>

#include <algorithm>

namespace ctrlpp::detail
{

template <typename Derived>
Eigen::MatrixX<typename Derived::Scalar> block_hankel(const Eigen::MatrixBase<Derived>& signal, Eigen::Index start, Eigen::Index block_rows, Eigen::Index cols)
{
    auto ny = signal.rows();
    Eigen::MatrixX<typename Derived::Scalar> H(ny * block_rows, cols);

    for(Eigen::Index bi = 0; bi < block_rows; ++bi)
        for(Eigen::Index c = 0; c < cols; ++c)
            H.block(bi * ny, c, ny, 1) = signal.col(start + bi + c);
    return H;
}

// @cite verhaegen2007 -- Verhaegen & Verdult, "Filtering and System Identification: A Least Squares Approach", 2007, Sec. 9.6 (stacked Hankel matrix [U_f; U_p; Y_p; Y_f])
template <typename Scalar, typename Derived1, typename Derived2>
Eigen::MatrixX<Scalar> assemble_subspace_hankel(const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& U, Eigen::Index i, Eigen::Index j)
{
    auto ny = Y.rows();
    auto nu = U.rows();

    auto Y_past = block_hankel(Y, 0, i, j);
    auto Y_future = block_hankel(Y, i, i, j);
    auto U_past = block_hankel(U, 0, i, j);
    auto U_future = block_hankel(U, i, i, j);

    auto r1 = nu * i;
    auto r2 = (nu + ny) * i;
    auto r3 = ny * i;

    Eigen::MatrixX<Scalar> H(r1 + r2 + r3, j);
    H.topRows(r1) = U_future;
    H.middleRows(r1, nu * i) = U_past;
    H.middleRows(r1 + nu * i, ny * i) = Y_past;
    H.bottomRows(r3) = Y_future;
    return H;
}

// The lower-triangular factor L of H = L Q, partitioned by the row blocks U_f (r1 rows), [U_p; Y_p] (r2) and
// Y_f (r3); L keeps min(j, r1 + r2 + r3) columns.
template <typename Scalar>
struct subspace_lq
{
    Eigen::MatrixX<Scalar> L;
    Eigen::Index r1;
    Eigen::Index r2;
    Eigen::Index r3;
    Eigen::Index i;
    Eigen::Index j;
};

// LQ factorization computed as the transposed Householder QR of H^T.
template <typename Derived1, typename Derived2>
subspace_lq<typename Derived1::Scalar> factor_subspace_lq(const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& U, Eigen::Index i)
{
    using Scalar = typename Derived1::Scalar;

    auto ny = Y.rows();
    auto nu = U.rows();
    Eigen::Index j = Y.cols() - 2 * i + 1;

    auto r1 = nu * i;
    auto r2 = (nu + ny) * i;
    auto r3 = ny * i;

    auto H = assemble_subspace_hankel<Scalar>(Y, U, i, j);
    Eigen::HouseholderQR<Eigen::MatrixX<Scalar>> qr(H.transpose());
    Eigen::MatrixX<Scalar> R_h = qr.matrixQR().topRows(std::min(j, r1 + r2 + r3)).template triangularView<Eigen::Upper>();
    return {R_h.transpose(), r1, r2, r3, i, j};
}

}

#endif
