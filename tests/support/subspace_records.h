#ifndef HPP_GUARD_CTRLPP_TESTS_SUPPORT_SUBSPACE_RECORDS_H
#define HPP_GUARD_CTRLPP_TESTS_SUPPORT_SUBSPACE_RECORDS_H

#include <Eigen/Dense>

#include <cstdint>

namespace ctrlpp::test
{

// Park and Miller, "Random number generators: good ones are hard to find", Communications of the ACM, 1988.
// Every step is exact in double, so another language reproduces the record bit for bit.
inline Eigen::RowVectorXd lcg(std::int64_t seed, Eigen::Index n)
{
    constexpr std::int64_t modulus = 2147483647;
    Eigen::RowVectorXd samples(n);
    std::int64_t x = seed;
    for(Eigen::Index k = 0; k < n; ++k)
    {
        x = (16807 * x) % modulus;
        samples(k) = static_cast<double>(x) / static_cast<double>(modulus) - 0.5;
    }
    return samples;
}

// Innovation form from x(0) = 0: x(k+1) = A x(k) + B u(k) + K e(k), y(k) = C x(k) + D u(k) + e(k).
inline Eigen::MatrixXd simulate_innovation(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, const Eigen::MatrixXd& C, const Eigen::MatrixXd& D, const Eigen::MatrixXd& K,
        const Eigen::MatrixXd& U, const Eigen::MatrixXd& E)
{
    Eigen::MatrixXd Y(C.rows(), U.cols());
    Eigen::VectorXd x = Eigen::VectorXd::Zero(A.rows());
    for(Eigen::Index k = 0; k < U.cols(); ++k)
    {
        Y.col(k) = C * x + D * U.col(k) + E.col(k);
        x = A * x + B * U.col(k) + K * E.col(k);
    }
    return Y;
}

}

#endif
