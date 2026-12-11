# System Identification

Online and offline methods for identifying linear dynamic system models from
input-output data. Online methods (RLS, recursive ARX) update estimates
sample-by-sample; offline methods (batch ARX, MOESP, N4SID) operate on collected
datasets. The ARX routines work on single-input single-output data and RLS on a
scalar output; the subspace routines, `moesp` and `n4sid`, identify
multi-input multi-output state-space models. The model order is always the
caller's choice.

`#include <ctrlpp/sysid.h>` includes every public header of the module.

## Types

### Online

- [rls](rls.md)<br/> Recursive least squares with bounded covariance
- [recursive_arx](recursive-arx.md)<br/> Recursive ARX with `to_state_space()` conversion

### Offline

- [batch_arx](batch-arx.md)<br/> Batch ARX identification via column-pivoting QR factorization
- [moesp](moesp.md)<br/> PO-MOESP subspace identification at a caller-chosen order
- [n4sid](n4sid.md)<br/> Combined deterministic-stochastic subspace identification with a noise model

### Utilities

- [fit_metrics](fit-metrics.md)<br/> NRMSE and VAF goodness-of-fit metrics
- [sysid_result](sysid-result.md)<br/> Identification result containers
- `sysid_error`, the record-validation error of `batch_arx`, `moesp` and `n4sid`, is declared in `ctrlpp/sysid/sysid_types.h` and listed on [batch_arx](batch-arx.md#record-validation-sysid_error)

## When to use

Pick **RLS** for scalar-output online parameter tracking with exponential
forgetting.

Pick **recursive ARX** when you need an online ARX model that can be converted
to state-space for direct use with Kalman filters or MPC.

Pick **batch ARX** for offline identification of ARX models from a collected
dataset &mdash; uses QR factorization for numerical stability.

Pick **MOESP** for offline subspace identification when you want a state-space
model directly. You choose the order `NX`; `moesp_singular_values` returns the
singular-value spectrum to inform that choice.

Pick **N4SID** for offline subspace identification of a noisy record when you
also want the noise model: it returns the Kalman gain and the innovation
covariance of the forward innovation model along with `A`, `B`, `C` and `D`,
and lets you choose the N4SID, MOESP or CVA weighting. You choose the order
`NX`; `n4sid_singular_values` returns the spectrum.

## Theory

For the mathematical background, see
[System Identification Theory](../../background/sysid.md).
