#ifndef HPP_GUARD_CTRLPP_DETAIL_DIAGONAL_BALANCE_H
#define HPP_GUARD_CTRLPP_DETAIL_DIAGONAL_BALANCE_H

// LAPACK DGEBAL phase 2 without the permutation phase: equilibrates the off-diagonal row and column
// absolute sums by the diagonal similarity M' = D^-1 M D. Power-of-two factors make the similarity exact, so
// M' has M's eigenvalues.
// @cite lapack_dgebal : Reference LAPACK SRC/dgebal.f phase 2 algorithm

#include <Eigen/Core>

#include <cmath>
#include <limits>
#include <cstdint>
#include <algorithm>

namespace ctrlpp::detail
{

// DGEBAL's SCLFAC, FACTOR, SFMIN1, SFMAX1, SFMIN2 and SFMAX2, with SFMIN1 = SAFMIN / PREC: a precision's worth of
// headroom above the smallest normal number keeps the scaled sums, and the scale itself, clear of the subnormal range.
template <typename Scalar>
struct dgebal_limits
{
    Scalar sclfac;
    Scalar factor;
    Scalar sfmin1;
    Scalar sfmax1;
    Scalar sfmin2;
    Scalar sfmax2;
};

template <typename Scalar>
constexpr dgebal_limits<Scalar> make_dgebal_limits()
{
    const Scalar sclfac = Scalar{2};
    const Scalar factor = Scalar{19} / Scalar{20};
    const Scalar sfmin1 = std::numeric_limits<Scalar>::min() / std::numeric_limits<Scalar>::epsilon();
    const Scalar sfmin2 = sfmin1 * sclfac;
    return {sclfac, factor, sfmin1, Scalar{1} / sfmin1, sfmin2, Scalar{1} / sfmin2};
}

// The off-diagonal column and row sums c and r, and the largest magnitudes ca and ra in that column and row.
template <typename Scalar>
struct dgebal_sums
{
    Scalar c;
    Scalar r;
    Scalar ca;
    Scalar ra;
};

// The power of two that brings the column sum and the row sum closest without carrying any of the four magnitudes out
// of DGEBAL's limits.
template <typename Scalar>
Scalar dgebal_scale_factor(dgebal_sums<Scalar>& sums)
{
    constexpr dgebal_limits<Scalar> limits = make_dgebal_limits<Scalar>();
    auto& [c, r, ca, ra] = sums;
    Scalar g = r / limits.sclfac;
    Scalar f = Scalar{1};
    while(c < g && std::max({f, c, ca}) < limits.sfmax2 && std::min({r, g, ra}) > limits.sfmin2)
    {
        f *= limits.sclfac;
        c *= limits.sclfac;
        ca *= limits.sclfac;
        r /= limits.sclfac;
        g /= limits.sclfac;
        ra /= limits.sclfac;
    }
    g = c / limits.sclfac;
    while(g >= r && std::max(r, ra) < limits.sfmax2 && std::min({f, c, g, ca}) > limits.sfmin2)
    {
        f /= limits.sclfac;
        c /= limits.sclfac;
        g /= limits.sclfac;
        ca /= limits.sclfac;
        r *= limits.sclfac;
        ra *= limits.sclfac;
    }
    return f;
}

// DGEBAL declines a factor that would carry the accumulated scale of an index past SFMIN1 or SFMAX1.
template <typename Scalar>
bool dgebal_scale_admissible(Scalar f, Scalar scale)
{
    constexpr dgebal_limits<Scalar> limits = make_dgebal_limits<Scalar>();
    if(f < Scalar{1} && scale < Scalar{1} && f * scale <= limits.sfmin1)
        return false;
    return !(f > Scalar{1} && scale > Scalar{1} && scale >= limits.sfmax1 / f);
}

template <typename Scalar, int N>
dgebal_sums<Scalar> dgebal_sums_of(const Eigen::Matrix<Scalar, N, N>& M, Eigen::Index i)
{
    dgebal_sums<Scalar> sums{Scalar{0}, Scalar{0}, M.col(i).cwiseAbs().maxCoeff(), M.row(i).cwiseAbs().maxCoeff()};
    for(Eigen::Index j = 0; j < N; ++j)
    {
        if(j == i)
            continue;
        sums.r += std::abs(M(i, j));
        sums.c += std::abs(M(j, i));
    }
    return sums;
}

// The sweep cap is a safety ceiling, not a prediction: the count of power-of-two scalings an index can take
// inside the representable range, once per index. Stopping at it is safe because every applied step updates M
// and D_out together, so M == D^-1 M_original D holds exactly at any cut point.
template <typename Scalar, int N>
void balance_diagonal(Eigen::Matrix<Scalar, N, N>& M, Eigen::Matrix<Scalar, N, 1>& D_out)
{
    constexpr std::int32_t max_sweeps = N * (std::numeric_limits<Scalar>::max_exponent - std::numeric_limits<Scalar>::min_exponent);
    constexpr dgebal_limits<Scalar> limits = make_dgebal_limits<Scalar>();

    D_out = Eigen::Matrix<Scalar, N, 1>::Ones();
    bool noconv = true;
    for(std::int32_t sweep = 0; noconv && sweep < max_sweeps; ++sweep)
    {
        noconv = false;
        for(Eigen::Index i = 0; i < N; ++i)
        {
            dgebal_sums<Scalar> sums = dgebal_sums_of<Scalar, N>(M, i);
            if(sums.r == Scalar{0} || sums.c == Scalar{0})
                continue;
            const Scalar s = sums.c + sums.r;
            const Scalar f = dgebal_scale_factor(sums);
            if((sums.c + sums.r) < limits.factor * s && dgebal_scale_admissible(f, D_out(i)))
            {
                noconv = true;
                D_out(i) *= f;
                M.row(i) /= f;
                M.col(i) *= f;
            }
        }
    }
}
}

#endif
