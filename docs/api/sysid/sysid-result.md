# sysid_result

Result containers returned by the system identification algorithms. Each result type bundles the identified state-space model with algorithm-specific metadata and fit metrics.

Each type has a default constructor only: it value-initializes every field, setting `initial_state` to zero and leaving `noise_model` empty, and the identification routine assigns the fields it fills.

## Header and Alias

| Form | Header |
|------|--------|
| `arx_result<Scalar, NX, NU, NY>` | `#include <ctrlpp/sysid/sysid_result.h>` |
| `arx_diagnostics<Scalar>` | `#include <ctrlpp/sysid/sysid_result.h>` |
| `moesp_result<Scalar, NX, NU, NY>` | `#include <ctrlpp/sysid/sysid_result.h>` |
| `n4sid_result<Scalar, NX, NU, NY>` | `#include <ctrlpp/sysid/sysid_result.h>` |
| `innovation_model<Scalar, NX, NY>` | `#include <ctrlpp/sysid/sysid_result.h>` |
| (convenience) | `#include <ctrlpp/sysid.h>` |

## arx_result

```cpp
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
struct arx_result {
    arx_result();

    discrete_state_space<Scalar, NX, NU, NY> system;
    fit_metrics<Scalar> metrics;
    arx_diagnostics<Scalar> diagnostics;
};
```

Carried on the value branch of the `ctrlpp::expected<arx_result<...>, sysid_error>` returned by `batch_arx`, with `NU = NY = 1`. Contains the identified system in observer canonical form, fit metrics computed by simulating the model against the training data, and diagnostics from the least-squares stage that produced it. See [batch-arx](batch-arx.md) for the rejection list on the error branch.

| Field | Type | Description |
|-------|------|-------------|
| `system` | `discrete_state_space<Scalar, NX, NU, NY>` | Identified state-space model |
| `metrics` | `fit_metrics<Scalar>` | NRMSE and VAF |
| `diagnostics` | `arx_diagnostics<Scalar>` | Rank and residual of the least-squares fit |

## arx_diagnostics

```cpp
template <typename Scalar>
struct arx_diagnostics {
    arx_diagnostics();

    std::size_t effective_samples;
    std::size_t parameter_count;
    std::size_t numerical_rank;
    Scalar residual_norm;
};
```

What the least-squares stage resolved, as distinct from how well the identified model reproduces the record. `metrics` answers "does this model predict the data"; `diagnostics` answers "did the data determine this model".

| Field | Type | Description |
|-------|------|-------------|
| `effective_samples` | `std::size_t` | Regressor rows the fit was formed from: the record length less `max(NA, NB)` |
| `parameter_count` | `std::size_t` | Regressor columns, `NA + NB` |
| `numerical_rank` | `std::size_t` | Rank of the regressor matrix, counted by the column-pivoting QR against the active threshold |
| `residual_norm` | `Scalar` | Euclidean norm of the least-squares residual over those rows |

A `numerical_rank` below `parameter_count` means the record did not determine every coefficient direction. Such a fit is returned rather than refused, so this field is what makes the deficiency visible; see [batch-arx](batch-arx.md) for the rank threshold that decides it.

`effective_samples` is smaller than the scored sample count. The goodness-of-fit metrics simulate the identified model over the whole record from a zero initial state, so they score the `max(NA, NB)` startup samples that the regressor skips.

`residual_norm` is the residual of the **fit**, over the same rows the rank was counted from, not the residual of the simulation the metrics score. On a record generated exactly from a model of the fitted order it sits at the arithmetic's rounding level; on a disturbed record it cannot exceed the norm of the disturbance, because the fit returns a minimizer.

## moesp_result

```cpp
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
struct moesp_result {
    moesp_result();

    discrete_state_space<Scalar, NX, NU, NY> system;
    Eigen::VectorX<Scalar> singular_values;
    std::array<fit_metrics<Scalar>, NY> metrics;
    Scalar condition_number;
    Vector<Scalar, NX> initial_state;
};
```

Returned by `moesp` inside a `ctrlpp::expected`, with the `NU` and `NY` of the call. Contains the identified system, the singular values of the PO-MOESP `L32` projection (which the caller can inspect when choosing the order), one set of fit metrics per output, the ratio of the largest to the `NX`-th singular value, and the estimated initial state. The metrics simulate the identified model from `initial_state`.

| Field | Type | Description |
|-------|------|-------------|
| `system` | `discrete_state_space<Scalar, NX, NU, NY>` | Identified state-space model |
| `singular_values` | `Eigen::VectorX<Scalar>` | Singular values of the `L32` projection, largest first |
| `metrics` | `std::array<fit_metrics<Scalar>, NY>` | NRMSE and VAF per output: `metrics[k]` scores output `k` |
| `condition_number` | `Scalar` | `singular_values(0) / singular_values(NX - 1)`, the spread of the singular values the order-`NX` truncation keeps; always finite on a returned result |
| `initial_state` | `Vector<Scalar, NX>` | State at the first sample in the identified state basis, estimated jointly with `B` and `D` |

## n4sid_result

```cpp
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
struct n4sid_result {
    n4sid_result();

    discrete_state_space<Scalar, NX, NU, NY> system;
    Eigen::VectorX<Scalar> singular_values;
    std::array<fit_metrics<Scalar>, NY> metrics;
    Scalar condition_number;
    Vector<Scalar, NX> initial_state;
    std::optional<innovation_model<Scalar, NX, NY>> noise_model;
};
```

Returned by `n4sid` inside a `ctrlpp::expected`, with the `NU` and `NY` of the call. The fields it shares with `moesp_result` mean the same, except that `singular_values` are those of the weighted oblique projection, and `initial_state` is fitted to the simulation error over the whole record once `B` and `D` are known. `noise_model` is the forward innovation model, empty when the record reads as noise-free or the Riccati equation behind it refuses; see [n4sid](n4sid.md#the-noise-model).

| Field | Type | Description |
|-------|------|-------------|
| `system` | `discrete_state_space<Scalar, NX, NU, NY>` | Identified state-space model |
| `singular_values` | `Eigen::VectorX<Scalar>` | Singular values of the weighted projection, largest first |
| `metrics` | `std::array<fit_metrics<Scalar>, NY>` | NRMSE and VAF per output, of the model simulated from `initial_state` without noise |
| `condition_number` | `Scalar` | `singular_values(0) / singular_values(NX - 1)`; always finite on a returned result |
| `initial_state` | `Vector<Scalar, NX>` | State at the first sample in the identified state basis |
| `noise_model` | `std::optional<innovation_model<Scalar, NX, NY>>` | Kalman gain and innovation covariance, or empty |

## innovation_model

```cpp
template <typename Scalar, std::size_t NX, std::size_t NY>
struct innovation_model {
    innovation_model();

    Matrix<Scalar, NX, NY> K;
    Matrix<Scalar, NY, NY> innovation_covariance;
};
```

The noise part of the forward innovation model `x(k+1) = A x(k) + B u(k) + K e(k)`, `y(k) = C x(k) + D u(k) + e(k)`, with `innovation_covariance` the covariance of `e`. `K` is in the identified state basis, like `A`, `B` and `C`. The default constructor sets both matrices to zero.

| Field | Type | Description |
|-------|------|-------------|
| `K` | `Matrix<Scalar, NX, NY>` | Kalman gain of the steady-state predictor |
| `innovation_covariance` | `Matrix<Scalar, NY, NY>` | Covariance of the innovation `e`, symmetric |

## Usage Example

```cpp
#include <ctrlpp/sysid/moesp.h>
#include <ctrlpp/sysid/n4sid.h>
#include <ctrlpp/sysid/batch_arx.h>

#include <Eigen/Dense>

#include <iostream>
#include <random>

int main()
{
    constexpr int N = 500;
    Eigen::RowVectorXd Y(N);
    Eigen::RowVectorXd U(N);

    std::mt19937 rng(42);
    std::normal_distribution<double> input_dist(0.0, 1.0);

    Y(0) = 0.0;
    U(0) = input_dist(rng);
    for(int t = 1; t < N; ++t)
    {
        U(t) = input_dist(rng);
        Y(t) = 0.8 * Y(t - 1) + 0.4 * U(t - 1);
    }

    // ARX identification
    auto arx = ctrlpp::batch_arx<1, 1>(Y, U);
    if(!arx)
    {
        std::cerr << "ARX identification rejected the record\n";
        return 1;
    }
    std::cout << "ARX: NRMSE=" << arx->metrics.nrmse
              << "  VAF=" << arx->metrics.vaf << "%\n";
    if(arx->diagnostics.numerical_rank < arx->diagnostics.parameter_count)
        std::cout << "  warning: the record determined only "
                  << arx->diagnostics.numerical_rank << " of "
                  << arx->diagnostics.parameter_count << " coefficients\n";

    // MOESP identification
    auto ss = ctrlpp::moesp<1>(Y, U);
    if(!ss)
    {
        std::cerr << "MOESP identification rejected the record\n";
        return 1;
    }
    std::cout << "MOESP: NRMSE=" << ss->metrics[0].nrmse
              << "  VAF=" << ss->metrics[0].vaf << "%"
              << "  cond=" << ss->condition_number << "\n";

    // N4SID identification; this record is noise-free, so no noise model is expected
    auto n4 = ctrlpp::n4sid<1>(Y, U);
    if(!n4)
    {
        std::cerr << "N4SID identification rejected the record\n";
        return 1;
    }
    std::cout << "N4SID: NRMSE=" << n4->metrics[0].nrmse
              << "  noise model: " << (n4->noise_model ? "present" : "empty") << "\n";
}
```

## See Also

- [fit-metrics](fit-metrics.md)<br/> goodness-of-fit metric computation
- [batch-arx](batch-arx.md)<br/> batch ARX identification
- [moesp](moesp.md)<br/> PO-MOESP subspace identification
- [n4sid](n4sid.md)<br/> combined deterministic-stochastic subspace identification
- [recursive-arx](recursive-arx.md)<br/> recursive ARX identification
- [rls](rls.md)<br/> recursive least squares
- [model/state-space](../model/state-space.md)<br/> state-space representation
