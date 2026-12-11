#include "ctrlpp/sysid/n4sid.h"

#include <Eigen/Dense>

#include <array>
#include <cstdio>
#include <string>
#include <vector>
#include <complex>
#include <cstddef>
#include <cstdint>

namespace
{

constexpr Eigen::Index samples = 2000;

struct csv_row
{
    std::vector<std::string> names;
    std::vector<double> values;
};

// Park and Miller, "Random number generators: good ones are hard to find", Communications of the ACM, 1988.
// Every step is exact in double, so the reference script draws the same sequence.
Eigen::RowVectorXd lcg(std::int64_t seed, Eigen::Index n)
{
    constexpr std::int64_t modulus = 2147483647;
    Eigen::RowVectorXd sequence(n);
    std::int64_t x = seed;
    for(Eigen::Index k = 0; k < n; ++k)
    {
        x = (16807 * x) % modulus;
        sequence(k) = static_cast<double>(x) / static_cast<double>(modulus) - 0.5;
    }
    return sequence;
}

Eigen::Matrix2Xd simulate(const Eigen::Matrix2Xd& U, const Eigen::Matrix2Xd& E)
{
    Eigen::Matrix3d A;
    A << 0.8, 0.1, 0.0, -0.2, 0.9, 0.0, 0.0, 0.0, 0.5;
    Eigen::Matrix<double, 3, 2> B;
    B << 0.5, 0.0, 0.3, 0.2, 0.0, 1.0;
    Eigen::Matrix<double, 2, 3> C;
    C << 1.0, 0.0, 0.0, 0.0, 0.0, 1.0;
    Eigen::Matrix2d D;
    D << 0.0, 0.1, 0.0, 0.0;
    Eigen::Matrix<double, 3, 2> K;
    K << 0.3, 0.0, 0.1, 0.1, 0.0, 0.4;

    Eigen::Matrix2Xd Y(2, U.cols());
    Eigen::Vector3d x = Eigen::Vector3d::Zero();
    for(Eigen::Index k = 0; k < U.cols(); ++k)
    {
        Y.col(k) = C * x + D * U.col(k) + E.col(k);
        x = A * x + B * U.col(k) + K * E.col(k);
    }
    return Y;
}

// The coefficients after the leading one, expanded from the eigenvalues as the reference's poly() does.
std::array<double, 3> characteristic_polynomial(const Eigen::Matrix3d& A)
{
    Eigen::Vector3cd const eigenvalues = Eigen::EigenSolver<Eigen::Matrix3d>(A, false).eigenvalues();
    std::array<std::complex<double>, 4> coefficients{1.0, 0.0, 0.0, 0.0};
    for(std::size_t j = 0; j < 3; ++j)
        for(std::size_t k = j + 1; k > 0; --k)
            coefficients[k] -= eigenvalues(static_cast<Eigen::Index>(j)) * coefficients[k - 1];
    return {coefficients[1].real(), coefficients[2].real(), coefficients[3].real()};
}

void add_matrix(csv_row& row, const std::string& prefix, const Eigen::Matrix2d& M)
{
    for(Eigen::Index r = 0; r < 2; ++r)
        for(Eigen::Index c = 0; c < 2; ++c)
        {
            row.names.push_back(prefix + "_" + std::to_string(r + 1) + std::to_string(c + 1));
            row.values.push_back(M(r, c));
        }
}

template <typename System, typename Noise>
csv_row invariants(const System& sys, const Noise& noise)
{
    csv_row row;
    auto const coefficients = characteristic_polynomial(sys.A);
    for(std::size_t j = 0; j < coefficients.size(); ++j)
    {
        row.names.push_back("charpoly_" + std::to_string(j + 1));
        row.values.push_back(coefficients[j]);
    }

    add_matrix(row, "markov_0", sys.D);
    Eigen::Matrix<double, 2, 3> CA_k = sys.C;
    for(std::int32_t k = 1; k <= 5; ++k)
    {
        add_matrix(row, "markov_" + std::to_string(k), CA_k * sys.B);
        CA_k = CA_k * sys.A;
    }

    CA_k = sys.C;
    for(std::int32_t k = 0; k <= 4; ++k)
    {
        add_matrix(row, "noise_markov_" + std::to_string(k), CA_k * noise.K);
        CA_k = CA_k * sys.A;
    }
    add_matrix(row, "info_Re", noise.innovation_covariance);
    return row;
}

void print(const csv_row& row)
{
    for(std::size_t j = 0; j < row.names.size(); ++j)
        std::printf("%s%s", j == 0 ? "" : ",", row.names[j].c_str());
    std::printf("\n");
    for(std::size_t j = 0; j < row.values.size(); ++j)
        std::printf("%s%.15e", j == 0 ? "" : ",", row.values[j]);
    std::printf("\n");
}

}

int main()
{
    Eigen::Matrix2Xd U(2, samples);
    U << lcg(7, samples), lcg(11, samples);
    Eigen::Matrix2Xd E(2, samples);
    E << 0.2 * lcg(13, samples), 0.2 * lcg(17, samples);
    Eigen::Matrix2Xd const Y = simulate(U, E);

    // SLICOT weighs the SVD of the reference's n4sid() the MOESP way, so this arm identifies with the MOESP weighting.
    auto const result = ctrlpp::n4sid<3, 2, 2>(Y, U, {.weighting = ctrlpp::n4sid_weighting::moesp, .block_rows = 10});
    if(!result)
    {
        std::fprintf(stderr, "n4sid refused the record: sysid_error %d\n", static_cast<int>(result.error()));
        return 1;
    }
    if(!result->noise_model)
    {
        std::fprintf(stderr, "n4sid identified no noise model on a noisy record\n");
        return 1;
    }

    print(invariants(result->system, *result->noise_model));
}
