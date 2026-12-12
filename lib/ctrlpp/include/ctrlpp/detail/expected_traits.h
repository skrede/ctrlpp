#ifndef HPP_GUARD_CTRLPP_DETAIL_EXPECTED_TRAITS_H
#define HPP_GUARD_CTRLPP_DETAIL_EXPECTED_TRAITS_H

#include <utility>
#include <version>
#include <type_traits>

#if defined(__cpp_lib_expected)
    #include <expected>
#endif

namespace ctrlpp
{

template <typename E>
class unexpected;

}

namespace ctrlpp::detail
{

template <typename T, typename E>
class expected;

template <typename U>
inline constexpr bool is_unexpected_specialization = false;

template <typename E>
inline constexpr bool is_unexpected_specialization<ctrlpp::unexpected<E>> = true;

template <typename U>
inline constexpr bool is_expected_specialization = false;

template <typename T, typename E>
inline constexpr bool is_expected_specialization<expected<T, E>> = true;

#if defined(__cpp_lib_expected)
template <typename T, typename E>
inline constexpr bool is_expected_specialization<std::expected<T, E>> = true;
#endif

// The constraints of [expected.object.cons]: a bool value type is not constructed from another expected, whose explicit
// operator bool would turn its error into a success.
template <typename T, typename E, typename U>
concept expected_value_convertible =
        std::is_constructible_v<T, U> && !std::is_same_v<std::remove_cvref_t<U>, expected<T, E>> && !std::is_same_v<std::remove_cvref_t<U>, std::in_place_t> &&
        !is_unexpected_specialization<std::remove_cvref_t<U>> && !(std::is_same_v<std::remove_cv_t<T>, bool> && is_expected_specialization<std::remove_cvref_t<U>>);

}

#endif
