# System Identification

System identification builds mathematical models of dynamic systems from
measured input-output data. The goal is to find a model that accurately
predicts the system's behavior, suitable for control design (LQR, MPC) or
state estimation (Kalman filter, MHE)
[1, Ch. 1, pp. 1--17].

System identification is essential when first-principles models are
unavailable, too complex, or insufficiently accurate. It provides a
data-driven alternative that can capture the actual behavior of physical
systems including unmodeled dynamics and nonlinearities.

The methods ctrlpp ships identify linear time-invariant models of
single-input single-output systems at orders the caller chooses: batch and
recursive ARX, recursive least squares, and PO-MOESP subspace identification.

## The Identification Problem

Given a sequence of input-output measurements $\{u(t), y(t)\}_{t=1}^{N}$,
the identification problem is to find a model $\hat{y}(t) = g(u(t), \theta)$
parametrized by $\theta$ that minimizes the prediction error
[1, Ch. 7, pp. 197--234]:

$$
V(\theta) = \sum_{t=1}^{N} \lVert y(t) - \hat{y}(t \mid \theta) \rVert^2
$$

The model structure (how $\hat{y}$ depends on past data and $\theta$) and the
model order (how many parameters) must be chosen by the user.

## ARX Models

The AutoRegressive with eXogenous input (ARX) model relates the current output
to past outputs and inputs [1, Sec. 4.2, pp. 81--82]:

$$
y(t) = a_1 y(t-1) + \cdots + a_{n_a} y(t-n_a) + b_1 u(t-1) + \cdots + b_{n_b} u(t-n_b) + e(t)
$$

In compact regression form with parameter vector
$\theta = [a_1, \ldots, a_{n_a}, b_1, \ldots, b_{n_b}]^\top$ and regressor
$\varphi(t) = [y(t-1), \ldots, y(t-n_a), u(t-1), \ldots, u(t-n_b)]^\top$
[1, eqs. (4.11)--(4.12), p. 82]:

$$
y(t) = \varphi(t)^\top \theta + e(t)
$$

This is ctrlpp's sign convention: every coefficient enters with a plus sign.
Ljung writes the same model with the output terms on the left,
$y(t) + a_1 y(t-1) + \cdots + a_{n_a} y(t-n_a) = b_1 u(t-1) + \cdots + e(t)$
[1, eq. (4.7), p. 81], so his $a_i$ are the negatives of the $a_i$ here and of
the coefficients `batch_arx` and `recursive_arx` return.

ARX is linear-in-parameters: the unknown coefficients can be estimated by
ordinary least squares. The model orders $n_a$ (output) and $n_b$ (input)
are selected by the user, typically using cross-validation or information
criteria (AIC, BIC) [1, Sec. 16.4, pp. 500--507].

## Batch Least Squares

For offline identification with $N$ data samples, the ARX parameters are
estimated by minimizing the sum of squared residuals
[1, Ch. 7, pp. 199--205]:

$$
\hat{\theta} = \arg\min_\theta \sum_{t=n+1}^{N} (y(t) - \varphi(t)^\top \theta)^2,
\qquad n = \max(n_a, n_b)
$$

The solution is the well-known least squares formula:

$$
\hat{\theta} = (\Phi^\top \Phi)^{-1} \Phi^\top Y
$$

where $\Phi = [\varphi(n+1), \ldots, \varphi(N)]^\top$ is the regression
matrix and $Y = [y(n+1), \ldots, y(N)]^\top$; the sum starts where every
regressor entry is a measured sample. For numerical stability, QR
factorization is preferred over the normal equations
[2, Sec. 14.3.4, pp. 373--374]; `batch_arx` solves with a column-pivoting QR,
which also returns a finite minimizer when $\Phi$ is rank-deficient.

## Recursive Least Squares (RLS)

RLS updates parameter estimates online as new data arrives, using the
Sherman-Morrison rank-1 covariance update
[1, Ch. 11, pp. 361--386]:

$$
K_t = \frac{P_{t-1} \, \varphi_t}{\lambda + \varphi_t^\top P_{t-1} \, \varphi_t}
$$

$$
\hat{\theta}_t = \hat{\theta}_{t-1} + K_t \bigl(y_t - \varphi_t^\top \hat{\theta}_{t-1}\bigr)
$$

$$
P_t = \frac{1}{\lambda} \bigl(P_{t-1} - K_t \, \varphi_t^\top P_{t-1}\bigr)
$$

### Forgetting Factor

The forgetting factor $\lambda \in (0, 1]$ discounts old data, allowing the
estimator to track slowly varying parameters
[1, Sec. 11.2, eq. (11.26), p. 368]:

- $\lambda = 1$: all data weighted equally (standard least squares)
- $\lambda < 1$: exponential discounting of old data
- Typical values: $\lambda = 0.98$--$0.995$ [1, Sec. 11.6, p. 379]

Smaller $\lambda$ increases sensitivity to recent data but reduces estimation
precision and can cause covariance blow-up. Bounding the covariance matrix $P$
(e.g., resetting when its trace exceeds a threshold) prevents numerical
instability [1, Sec. 11.7, pp. 383--384]. ctrlpp bounds it by rescaling, not
resetting: when the trace of $P_t$ exceeds $n_p$ times `cov_upper_bound`, with
$n_p$ the parameter count, $P_t$ is scaled down to that trace.

## Subspace Identification (MOESP)

Subspace identification estimates a state-space model $(A, B, C, D)$ directly
from input-output data, without first choosing an input-output model
structure. ctrlpp's `moesp` implements the PO-MOESP algorithm [3, Ch. 9] for
single-input single-output records, at an order $n$ the caller passes as `NX`:

### Block Hankel Matrices

1. Construct block Hankel matrices from the data. For output sequence
   $\{y_0, y_1, \ldots\}$ with block row dimension $i$:

$$
Y = \begin{bmatrix} y_0 & y_1 & \cdots & y_{j-1} \\ y_1 & y_2 & \cdots & y_j \\ \vdots & \vdots & \ddots & \vdots \\ y_{i-1} & y_i & \cdots & y_{i+j-2} \end{bmatrix}
$$

### Observability Matrix Estimation

2. Stack the past and future input and output Hankel matrices as
   $[U_f; U_p; Y_p; Y_f]$ and compute its LQ factorization. The block $L_{32}$
   is the part of the future outputs orthogonal to the future inputs,
   correlated with the past inputs and outputs, which serve as instrumental
   variables. Its singular value decomposition (SVD) estimates the column
   space of the extended observability matrix
   $\mathcal{O}_i = [C^\top, (CA)^\top, \ldots, (CA^{i-1})^\top]^\top$
   [3, Sec. 9.6]. A gap in the singular value spectrum indicates the order;
   ctrlpp returns the spectrum (`moesp_singular_values`, and
   `singular_values` on the result) and keeps the leading $n$ directions for
   the $n$ it was given, without choosing the order itself.

### State-Space Extraction

3. Extract $(A, B, C, D)$ from the identified subspace using least-squares.
   The matrices are unique up to a similarity transformation
   [3, Sec. 9.2.2, pp. 298--299; Sec. 9.2.4.3, pp. 306--307; Sec. 9.6.1, p. 329].
   ctrlpp takes $C$ as the first block row of the estimated
   $\mathcal{O}_i$, solves the shift relation for $A$, and then fits $B$,
   $D$ and the initial state $x_0$ in one least-squares problem, so the record
   need not start at rest.

The PO-MOESP algorithm itself extends to multi-input multi-output systems;
ctrlpp's implementation does not, and refuses a record with more than one
row.

## ARX to State-Space Conversion

Identified ARX parameters can be converted to a discrete state-space
representation in observer canonical form
[1, Ch. 4, pp. 95--100]. With $n = \max(n_a, n_b)$ states, and $a_i = 0$ for
$i > n_a$ and $b_i = 0$ for $i > n_b$:

$$
A = \begin{bmatrix} a_1 & 1 & 0 & \cdots & 0 \\ a_2 & 0 & 1 & \cdots & 0 \\ \vdots & & & \ddots & \vdots \\ a_{n-1} & 0 & 0 & \cdots & 1 \\ a_n & 0 & 0 & \cdots & 0 \end{bmatrix}, \quad
B = \begin{bmatrix} b_1 \\ b_2 \\ \vdots \\ b_n \end{bmatrix}, \quad
C = \begin{bmatrix} 1 & 0 & \cdots & 0 \end{bmatrix}, \quad
D = 0
$$

The coefficients are in the sign convention above. Taking $n$ from the larger
order keeps every $b_i$ when $n_b > n_a$.

This state-space form can be directly used with Kalman filters, LQR, and MPC.

## Model Validation

Fit metrics quantify how well the identified model matches held-out data
[1, Sec. 16.4, p. 500]. The metrics `batch_arx` and `moesp` return score
the model simulated over the identification record itself;
`compute_fit_metrics` scores a prediction of any other record.

- **NRMSE** (Normalized Root Mean Square Error):

$$
\text{NRMSE} = \frac{\lVert y - \hat{y} \rVert}{\lVert y - \bar{y} \rVert}
$$

  The error norm divided by the centered-output norm, matching the shipped
  `fit_metrics` computation. A value of 0 is a perfect fit; smaller values
  indicate a better fit (a constant reference signal falls back to 0 for a
  perfect prediction and infinity otherwise).

- **VAF** (Variance Accounted For):

$$
\text{VAF} = 100 \left(1 - \frac{\text{var}(y - \hat{y})}{\text{var}(y)}\right) \%
$$

  Measures the percentage of output variance explained by the model; 100 is
  a perfect fit. Both variances are taken about their own means with
  $N - 1$ degrees of freedom. This is a variant of the VAF of
  [3, Sec. 10.4.3, Eq. (10.22), p. 383], which uses uncentered mean squares,
  clips the result at 0% and scores a one-step prediction where ctrlpp scores
  a simulation; ctrlpp's value is not clipped and can be negative.

Always validate on data not used for identification (cross-validation) to
detect overfitting.

## References

[1] L. Ljung, "System Identification: Theory for the User," 2nd ed., Prentice
Hall, 1999.

[2] A. K. Tangirala, "Principles of System Identification: Theory and
Practice," CRC Press, 2015.

[3] M. Verhaegen and V. Verdult, "Filtering and System Identification: A
Least Squares Approach," Cambridge University Press, 2007.
