#include "ctrlpp/sysid/n4sid.h"

#include <Eigen/Dense>

#include <array>
#include <cmath>
#include <limits>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <algorithm>

namespace
{

using ctrlpp::sysid_error;

constexpr std::size_t order = 2;

// A 16-bit code times 2^e, e in [-1114, 1083], so a channel reaches subnormals, zero and overflow; a zero exponent
// field gives |value| < 1. The two extreme codes stand for NaN and infinity.
double sample(std::int16_t code, std::int16_t exponent)
{
    if(code == std::numeric_limits<std::int16_t>::min())
        return std::numeric_limits<double>::quiet_NaN();
    if(code == std::numeric_limits<std::int16_t>::max())
        return std::numeric_limits<double>::infinity();
    return std::ldexp(static_cast<double>(code), exponent % 1100 - 15);
}

template <std::size_t NU, std::size_t NY>
ctrlpp::expected<void, sysid_error> predicted_shape(std::size_t block_rows, Eigen::Index samples)
{
    auto const i = ctrlpp::detail::resolve_n4sid_block_rows(block_rows, samples, static_cast<Eigen::Index>(NU), static_cast<Eigen::Index>(NY), order);
    auto const n = static_cast<std::size_t>(samples);
    if(i == 0 || (i - 1) * NY < order)
        return ctrlpp::unexpected(sysid_error::block_rows_below_order);
    if(i > n || n + 1 < 2 * i + 2 * (NU + NY) * i)
        return ctrlpp::unexpected(sysid_error::too_few_samples);
    return {};
}

template <typename Result>
bool accepted_finite(const Result& result)
{
    auto const& sys = result.system;
    bool const metrics_finite = std::ranges::all_of(result.metrics, [](const auto& m) { return std::isfinite(m.nrmse) && std::isfinite(m.vaf); });
    return sys.A.allFinite() && sys.B.allFinite() && sys.C.allFinite() && sys.D.allFinite() && result.initial_state.allFinite() && std::isfinite(result.condition_number) &&
            result.singular_values.allFinite() && metrics_finite;
}

template <std::size_t NU, std::size_t NY, typename DerivedY, typename DerivedU>
void check(const DerivedY& Y, const DerivedU& U, const ctrlpp::n4sid_config& cfg)
{
    auto const result = ctrlpp::n4sid<order, NU, NY>(Y, U, cfg);
    if(auto const shape = predicted_shape<NU, NY>(cfg.block_rows, Y.cols()); !shape)
    {
        if(result.has_value() || result.error() != shape.error())
            abort();
        return;
    }
    if(!Y.allFinite() || !U.allFinite())
    {
        if(result.has_value() || result.error() != sysid_error::non_finite_sample)
            abort();
        return;
    }
    if(result)
    {
        if(!accepted_finite(*result))
            abort();
        return;
    }
    bool const cva_refusal = result.error() == sysid_error::weighting_not_invertible && cfg.weighting == ctrlpp::n4sid_weighting::cva;
    if(result.error() != sysid_error::model_not_identified && !cva_refusal)
        abort();
}

}

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t* data, std::size_t size)
{
    // A SISO record of 24 samples and a 2-by-2 record of 32 samples, each channel with its own exponent. At three
    // block rows both pass every shape precondition at order two: (3 - 1) l >= 2, 25 >= 6 + 4 * 3 and 33 >= 6 + 8 * 3.
    constexpr Eigen::Index siso = 24;
    constexpr Eigen::Index mimo = 32;
    constexpr std::size_t channels = 6;
    constexpr std::size_t header = 2 + 2 * channels;
    constexpr std::size_t count = 2 * siso + 4 * mimo;

    // Missing bytes read as zero, so every input length reaches the identification within libFuzzer's max_len.
    std::array<std::uint8_t, header + 2 * count> bytes{};
    std::memcpy(bytes.data(), data, std::min(size, bytes.size()));

    ctrlpp::n4sid_config cfg;
    cfg.weighting = static_cast<ctrlpp::n4sid_weighting>(bytes[0] % 3);
    cfg.block_rows = bytes[1] < 128 ? 3 : static_cast<std::size_t>(bytes[1] % 8);

    std::array<std::int16_t, channels> exponents{};
    std::memcpy(exponents.data(), bytes.data() + 2, sizeof(exponents));
    std::array<double, count> values{};
    for(std::size_t k = 0; k < count; ++k)
    {
        std::int16_t code = 0;
        std::memcpy(&code, bytes.data() + header + 2 * k, sizeof(code));
        auto const channel = k < 2 * siso ? k % 2 : 2 + (k - 2 * siso) % 4;
        values[k] = sample(code, exponents[channel]);
    }

    Eigen::Map<const Eigen::Matrix<double, 2, Eigen::Dynamic>> const siso_record(values.data(), 2, siso);
    Eigen::Map<const Eigen::Matrix<double, 4, Eigen::Dynamic>> const mimo_record(values.data() + 2 * siso, 4, mimo);
    check<1, 1>(siso_record.row(0), siso_record.row(1), cfg);
    check<2, 2>(mimo_record.topRows(2), mimo_record.bottomRows(2), cfg);
    return 0;
}
