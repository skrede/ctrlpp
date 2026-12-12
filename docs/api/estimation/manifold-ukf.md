# manifold_ukf

Unscented Kalman Filter on the SO(3) manifold with geodesic mean computation. Sigma points are generated in the tangent space (Lie algebra so(3)), mapped onto the manifold via the exponential map composed on the right of the estimate, propagated through the dynamics model, and their statistics are recovered using the logarithmic map and an iterative geodesic (Karcher) mean. This avoids the quaternion norm constraint and singularities of Euler angle representations. The state is the attitude alone; there is no bias state.

## Header and Alias

| Form | Header |
|------|--------|
| `ctrlpp::manifold_ukf<Scalar, NY, Dynamics, Measurement, Strategy>` | `#include <ctrlpp/estimation/manifold_ukf.h>` |
| `ctrlpp::manifold_ukf<Scalar, NY, Dynamics, Measurement, Strategy>` | `#include <ctrlpp/manifold_ukf.h>` (convenience) |
| `ctrlpp::manifold_ukf_config`, `ctrlpp::manifold_ukf_update_error`, `ctrlpp::manifold_ukf_health`, the two model concepts | `#include <ctrlpp/estimation/manifold_ukf_types.h>` (included by `manifold_ukf.h`) |
| `ctrlpp::so3_merwe_sigma_points`, `ctrlpp::manifold_sigma_point_strategy`, `ctrlpp::manifold_sigma_result` | `#include <ctrlpp/estimation/sigma_points/so3_sigma_points.h>` (included by `manifold_ukf.h`) |

`manifold_ukf` satisfies `ObserverPolicy` and `CovarianceObserver` ([observer-policy](observer-policy.md)).

## Template Parameters

| Parameter | Constraint | Description |
|-----------|------------|-------------|
| `Scalar` | `ctrlpp_floating_scalar` | Floating-point type (e.g. `double`, `float`) |
| `NY` | `std::size_t`, `NY > 0` | Measurement dimension |
| `Dynamics` | satisfies `manifold_ukf_dynamics_model<Dynamics, Scalar>` | Callable: `(const Quaternion<Scalar>&, const Vector<Scalar, 3>&) -> Quaternion<Scalar>` |
| `Measurement` | satisfies `manifold_ukf_measurement_model<Measurement, Scalar, NY>` | Callable: `(const Quaternion<Scalar>&) -> Vector<Scalar, NY>` |
| `Strategy` | satisfies `manifold_sigma_point_strategy<Strategy, Scalar>` | Manifold sigma point generator (default: `so3_merwe_sigma_points<Scalar>`) |

The state dimension is always 3 (tangent space of SO(3)). The nominal state is a unit quaternion.

## Type Aliases

```cpp
using state_vector_t  = Vector<Scalar, 4>;     // quaternion as (w,x,y,z)
using input_vector_t  = Vector<Scalar, 3>;      // angular velocity
using output_vector_t = Vector<Scalar, NY>;
using cov_matrix_t    = Matrix<Scalar, 3, 3>;   // tangent-space covariance
using meas_cov_t      = Matrix<Scalar, NY, NY>;
```

## Config (`manifold_ukf_config`)

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `Q` | `Matrix<Scalar, 3, 3>` | Identity | Discrete process noise covariance in tangent space, added once per `predict` call |
| `R` | `Matrix<Scalar, NY, NY>` | Identity | Measurement noise covariance |
| `q0` | `Eigen::Quaternion<Scalar>` | Identity | Initial quaternion estimate, unit within rounding |
| `P0` | `Matrix<Scalar, 3, 3>` | Identity | Initial tangent-space covariance |
| `geodesic_mean_max_iter` | `std::int32_t` | `30` | Maximum iterations for geodesic mean computation |
| `geodesic_mean_tol` | `Scalar` | `1e-9` | Absolute convergence tolerance on the norm of the weighted mean tangent residual, in radians |

## Construction

### create

```cpp
static ctrlpp::expected<manifold_ukf, filter_error> create(Dynamics dynamics, Measurement measurement,
                                                           manifold_ukf_config<Scalar, NY> config,
                                                           Strategy strategy = Strategy{});
```

`create` is the only construction path. There is no non-fallible constructor, so a degenerate configuration is a value the caller has to inspect and never a filter that quietly stands in for one; there is no CTAD deduction guide either, since nothing is left to deduce from. Validates the initial quaternion first, before the normalization that seeds the filter state: a `q0` with zero or non-finite norm is rejected with `filter_error::degenerate_quaternion` (from `<ctrlpp/estimation/estimation_types.h>`), since normalizing such a quaternion produces NaN and silently poisons the whole filter state. A `q0` whose norm differs from one by more than the rounding bound `16 eps_float`, about `1.9e-6`, counted in single-precision epsilons for every scalar, is rejected with `filter_error::non_unit_quaternion`: a rotation quaternion is unit by definition, so `(2, 0, 0, 0)` names no attitude. A norm defect within the bound is rounding drift, the residue of the arithmetic that formed `q0`, and is normalized away; every quaternion produced by a working-precision normalization, an angle-axis conversion or `so3::exp` is within it, in either precision, and so is one formed in `float` and widened to `double`. A chain of unnormalized compositions of such rotations is within it up to about forty compositions in `float` and for any length met in practice in `double`; a longer `float` chain, or a literal written to four digits such as `(0.7071, 0.7071, 0, 0)`, needs `normalized()` first. The convention and its count are in [Rounding drift is accepted, structure is refused](../../guides/patterns/numerical-behavior.md#rounding-drift-is-accepted-structure-is-refused). As a static member of a class template, `create` requires explicit template arguments, e.g. `manifold_ukf<double, 3, Dynamics, Measurement>::create(d, m, cfg)`.

After the quaternion, `create` checks `Q`, `R` and `P0` in that order, each for finiteness, then for symmetry, then for definiteness, as every Kalman-family factory does:

| Enumerator | Condition |
|------------|-----------|
| `filter_error::non_finite_process_noise` / `asymmetric_process_noise` / `indefinite_process_noise` | `Q` has a non-finite entry / an asymmetry beyond the rounding bound / an eigenvalue below `-floor` |
| `filter_error::non_finite_measurement_noise` / `asymmetric_measurement_noise` / `indefinite_measurement_noise` | `R` has a non-finite entry / an asymmetry beyond the rounding bound / an eigenvalue below `-floor` |
| `filter_error::non_finite_initial_covariance` / `asymmetric_initial_covariance` / `indefinite_initial_covariance` | `P0` has a non-finite entry / an asymmetry beyond the rounding bound / an eigenvalue below `-floor` |

The definiteness floor is `max(N eps max|M_ij|, N denorm_min)`, the order of the symmetric eigensolver's backward error, kept from underflowing to zero. The asymmetry bound is per pair, `sqrt(eps) sqrt(|M_ii| |M_jj|) + max(N eps max|M_kl|, N denorm_min)`: a matrix computed as a congruence `J P J'` can leave its triangles apart by far more than `N eps` of its scale, and that rounding follows the pair's own variances, so a pair counts as agreeing when it agrees to half the working digits of `sqrt(M_ii M_jj)`, and a large variance elsewhere in the matrix does not widen the bound of a pair of small ones. Half the working digits is about `3.5e-4` in `float`, so there a congruence of a `P` whose condition number is above about `1e3` has no symmetric digits left and can be refused. When every pair's asymmetry `|M_ij - M_ji|` is within its bound, the asymmetry is rounding drift: the matrix is accepted, stored as its symmetrized form (each differing pair replaced by its midpoint), and judged for definiteness as that matrix. A matrix that is not symmetric positive semidefinite is not a covariance; the convention and its count are in [Rounding drift is accepted, structure is refused](../../guides/patterns/numerical-behavior.md#rounding-drift-is-accepted-structure-is-refused). A singular positive semidefinite matrix is accepted; when the unpivoted Cholesky factorization the sigma points are built from fails on it, the first sigma-point generation repairs it and `health()` reports `covariance_repaired`. The geodesic-mean options are not validated here.

## Methods

### predict

```cpp
void predict(const input_vector_t& omega);
```

Generates manifold sigma points around the current quaternion, propagates each through the dynamics model (each result normalized), and computes the geodesic mean and tangent-space covariance of the propagated set. The time step is embedded in the dynamics model, so no `dt` is passed here, and `Q` is added unchanged once per call. The mean iteration starts at the propagated center point and repeats `mean = mean * exp(sum_i Wm_i log(mean^-1 q_i))`, each `q_i` first flipped to the mean's hemisphere, until the residual's norm is below `geodesic_mean_tol` or `geodesic_mean_max_iter` iterations have run; a budget of zero or less runs none and reports non-convergence. The covariance is `sum_i Wc_i e_i e_i' + Q`, symmetrized, with `e_i = log(mean^-1 q_i)` about the final mean. `predict` then judges what it produced and latches [`health`](#health): `non_finite_estimate` when the predicted attitude or tangent covariance has a non-finite entry, otherwise `mean_not_converged` when the geodesic-mean iteration exhausted its budget without converging, otherwise `covariance_repaired` when the predicted tangent covariance is not positive definite. Definiteness is decided by the unpivoted Cholesky factorization of the predicted covariance, which is the factorization the next sigma-point generation attempts first on that same matrix, so `predict` reports exactly the repair that generation will make. A committed [`update`](#update) judges the tangent covariance it leaves the same way, so `covariance()` never reports an indefinite matrix beside `health() == ok`, after either call. The cost is one 3 x 3 Cholesky factorization per step; the arithmetic of the prediction itself is unchanged.

### update

```cpp
ctrlpp::expected<void, manifold_ukf_update_error> update(const output_vector_t& z);
```

A refused step leaves the attitude, the covariance and the innovation bitwise unchanged, preserves the attitude quaternion's unit norm exactly, and the caller may retry with the next sample. The first three causes are checked before anything is computed; the fourth is checked on the computed result, which is then discarded. Each cause is an exact domain condition, not a tuning preference.

| Condition | Error | Why it is a separate cause |
|---|---|---|
| the carried attitude quaternion is already non-finite | `manifold_ukf_update_error::non_finite_state` | The sigma points are generated **around** that quaternion, so every one of them is non-finite before the measurement is used at all |
| the carried tangent-space covariance is already non-finite | `manifold_ukf_update_error::non_finite_covariance` | The covariance recursion is driven by the geodesic mean and by `Q` and `R`, never by the measurement |
| the supplied measurement has a non-finite component | `manifold_ukf_update_error::non_finite_measurement` | The gain carries it into the tangent correction, so one such sample makes the attitude quaternion non-finite and no later normalization recovers it |
| the updated attitude, covariance or innovation is non-finite although the carried estimate and the measurement were finite | `manifold_ukf_update_error::non_finite_result` | The step's own arithmetic failed: the measurement model returned a non-finite value at a sigma point, a product overflowed, or the innovation covariance was zero with one output |

`predict` is deliberately not fallible. Its input is a command the caller already owns and the plant already took, so refusing it would leave the filter with no propagation for a step that happened. A prediction that poisons the carried estimate, or predicts a tangent covariance that is not positive definite, is reported by [`health`](#health) instead, which `predict` latches itself; the next `update` then refuses to start from a non-finite estimate. A refusal with `non_finite_state` or `non_finite_covariance` latches `non_finite_estimate`; one with `non_finite_measurement` does not. An update refused with `non_finite_result` leaves `health()` as it was, so the rung `predict` latched survives the refusal.

On a step that runs: generates fresh manifold sigma points `q_i` around the carried attitude `q`, evaluates `z_i = h(q_i)`, and forms `z_pred = sum_i Wm_i z_i`, `S = sum_i Wc_i (z_i - z_pred)(z_i - z_pred)' + R` and `Pxz = sum_i Wc_i log(q^-1 q_i)(z_i - z_pred)'`, each `q_i` first flipped to the hemisphere of `q`. The gain `K = Pxz S^-1` is solved with a column-pivoting QR factorization of `S` (a division when `NY = 1`), and the attitude becomes `q * exp(K(z - z_pred))`, normalized. After the correction, the tangent-space covariance is transported into the corrected frame with the reset Jacobian `G = J_r(delta_phi)`, the right Jacobian of SO(3) (Sola, Deray and Atchuthan 2021, Eq. 143), mirroring the MEKF reset, so the reported covariance stays anchored to the updated attitude rather than the pre-correction frame: `P = G (P - K S K') G'`, symmetrized. The reduction is taken from the tangent covariance the sigma set represents: after a repair of a non-positive-definite covariance that is the repaired matrix, so a repaired update carries a covariance that, with a nonnegative center weight, is positive semidefinite up to rounding, and `health()` reports `covariance_repaired`.

A committed update then judges the tangent covariance it leaves by the same unpivoted Cholesky factorization `predict` uses, and latches `covariance_repaired` from `ok` when it fails; it never lowers `mean_not_converged` or `non_finite_estimate`. The reduction can leave an indefinite posterior from a positive definite prior when the center weight is negative, as with `so3_merwe_sigma_points` at `alpha = 1`, `beta = 0`, `kappa = -1`, whose center weight is -1/2. With a nonnegative center weight the joint sigma-point covariance of tangent state and measurement is positive semidefinite, and so is the posterior; a negative one removes that guarantee, so with a unit prior and a measurement whose linear part reads one tangent axis, the posterior variance along that axis is `1 - 1/S`, negative once the sigma-point `Pzz` pulls `S` below 1. The judgment costs one 3 x 3 Cholesky factorization per committed update and changes no value: the attitude, covariance and innovation are the ones the update computed. An update refused with `non_finite_result` still leaves `health()` as it was.

### state

```cpp
const state_vector_t& state() const;
```

Returns the quaternion as a 4-vector (w, x, y, z).

### covariance

```cpp
const cov_matrix_t& covariance() const;
```

Returns the 3x3 tangent-space covariance.

### innovation

```cpp
const output_vector_t& innovation() const;
```

### attitude

```cpp
const Eigen::Quaternion<Scalar>& attitude() const;
```

Returns the quaternion estimate directly.

### health

```cpp
manifold_ukf_health health() const;
```

Returns the persistent state-health status, one of `manifold_ukf_health::ok`, `manifold_ukf_health::covariance_repaired`, `manifold_ukf_health::mean_not_converged` or `manifold_ukf_health::non_finite_estimate`, in that order of severity. It answers a question a per-call result cannot, because the question outlives the call: whether the carried estimate is still degraded from a step several samples ago. The enumerators are ordered by severity and the status latches, never returning to a lower rung on its own. It moves to `covariance_repaired` the first time `predict` or a committed `update` produces a tangent covariance that is not positive definite, or a non-positive-definite tangent covariance had to be repaired to the nearest symmetric positive definite matrix during sigma-point generation, in `predict` or in a committed `update`, signaling a numerically degraded but still usable estimate; it moves to `mean_not_converged` the first time a geodesic (Karcher) mean iteration exhausts its iteration budget without meeting `geodesic_mean_tol`, signaling that the predicted attitude may be a non-converged iterate rather than the true geodesic mean; it moves to `non_finite_estimate` the first time the carried attitude or covariance is non-finite, which is not recoverable by any further step. `predict` latches each of these on what it produced and a committed `update` latches `covariance_repaired` on what it leaves, so a poisoned or indefinite estimate is visible as soon as the call that produced it returns rather than at the next sigma-point generation. An update refused with `non_finite_state` or `non_finite_covariance` latches `non_finite_estimate`; one refused with `non_finite_measurement` or `non_finite_result` leaves the status as it was.

## Supporting Types

### so3_merwe_sigma_points

Default manifold sigma point strategy. Generates 2*3+1 = 7 Merwe sigma points around zero in the tangent space from the tangent covariance, and lifts each onto SO(3) as `q * exp(t_i)`, normalized.

Header: `#include <ctrlpp/estimation/sigma_points/so3_sigma_points.h>`

It shares `merwe_options` with the tangent-space strategy it lifts, and forwards that strategy's parameter-domain check unchanged through its own fallible factory:

```cpp
static ctrlpp::expected<so3_merwe_sigma_points, filter_error> try_create(options_t opts = options_t{});
```

See [ukf](ukf.md) for the two rejections and the reason each parameter has an exact domain. This strategy keeps the `try_` prefix because it has a real non-fallible counterpart: default construction takes in-domain defaults and cannot fail, so the prefix distinguishes two genuine alternatives rather than restating the return type.

Its `generate` returns a `manifold_sigma_result` carrying the points, the weights, `spd_repaired` and the 3 x 3 `factor`, the square root of the tangent covariance the points were built from, all forwarded from the tangent-space strategy. A custom manifold strategy that sets `spd_repaired` must fill `factor` with the repaired square root, since the filter reduces the covariance from `factor * factor^T` when the flag is set.

### manifold_sigma_point_strategy

A custom strategy satisfies `manifold_sigma_point_strategy<S, Scalar>`: a static `num_points` convertible to `std::size_t`, a nested `options_t`, and a `const` member `generate(const Eigen::Quaternion<Scalar>& q, const Matrix<Scalar, 3, 3>& P)` returning something convertible to `manifold_sigma_result<Scalar, S::num_points>`.

## Usage Example

```cpp
// Usage: ./program | gnuplot -p -e "set datafile separator ','; plot '-' using 1:2 with lines title 'attitude error (rad)'"

#include <ctrlpp/estimation/manifold_ukf.h>
#include <ctrlpp/lie/so3.h>

#include <Eigen/Dense>
#include <Eigen/Geometry>

#include <cmath>
#include <iostream>
#include <random>

int main()
{
    using Scalar = double;
    constexpr std::size_t NY = 3;
    constexpr Scalar dt = 0.01;

    // Gyroscope integration dynamics
    auto dynamics = [dt](const Eigen::Quaterniond& q,
                         const Eigen::Vector3d& omega) -> Eigen::Quaterniond {
        Eigen::Vector3d step = omega * dt;
        return (q * ctrlpp::so3::exp(step)).normalized();
    };

    // Accelerometer measurement (gravity in body frame)
    auto measurement = [](const Eigen::Quaterniond& q) -> ctrlpp::Vector<Scalar, NY> {
        return q.toRotationMatrix().transpose() * Eigen::Vector3d{0, 0, 9.81};
    };

    ctrlpp::manifold_ukf_config<Scalar, NY> cfg{
        .Q = Eigen::Matrix3d::Identity() * 1e-6,
        .R = Eigen::Matrix3d::Identity() * 0.1,
        .P0 = Eigen::Matrix3d::Identity() * 0.01
    };

    using filter_t = ctrlpp::manifold_ukf<Scalar, NY, decltype(dynamics), decltype(measurement)>;
    auto created = filter_t::create(dynamics, measurement, cfg);
    if(!created)
    {
        std::cerr << "invalid manifold UKF configuration\n";
        return 1;
    }
    auto& filter = *created;

    std::mt19937 rng(42);
    std::normal_distribution<> noise(0.0, 0.1);

    Eigen::Quaterniond q_true = Eigen::Quaterniond::Identity();
    Eigen::Vector3d omega{0.1, 0.05, 0.02};
    Eigen::Vector3d step = omega * dt;

    for (int k = 0; k < 500; ++k) {
        q_true = (q_true * ctrlpp::so3::exp(step)).normalized();

        Eigen::Vector3d g_body = q_true.toRotationMatrix().transpose() * Eigen::Vector3d{0, 0, 9.81};
        for (int i = 0; i < 3; ++i) g_body(i) += noise(rng);

        filter.predict(omega);
        if(!filter.update(g_body))
        {
            std::cerr << "manifold UKF rejected the measurement\n";
            return 1;
        }

        auto q_est = filter.attitude();
        Eigen::Vector3d err = ctrlpp::so3::log(q_true.conjugate() * q_est);
        std::cout << k * dt << "," << err.norm() << "\n";
    }
}
```

## See Also

- [mekf](mekf.md)<br/> multiplicative EKF alternative for attitude estimation
- [ukf](ukf.md)<br/> Euclidean UKF for non-manifold problems
- [complementary-filter](complementary-filter.md)<br/> lightweight sensor fusion
- [so3](../lie/so3.md)<br/> SO(3) quaternion utilities used by manifold UKF
- [background/attitude-estimation](../../background/attitude-estimation.md)<br/> manifold filtering theory
