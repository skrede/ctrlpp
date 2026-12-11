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

The methods ctrlpp ships identify linear time-invariant models at orders the
caller chooses: batch and recursive ARX and recursive least squares on
single-input single-output data, and PO-MOESP and N4SID subspace
identification on multi-input multi-output records.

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

## Subspace Identification

Subspace identification estimates a state-space model $(A, B, C, D)$ directly
from input-output data, without first choosing an input-output model
structure. ctrlpp ships two subspace routines, both for records with $m$
inputs and $l$ outputs, at an order $n$ the caller passes as `NX`: `moesp`
implements the PO-MOESP algorithm [3, Sec. 9.6.1, pp. 326--329], and `n4sid`
the combined deterministic-stochastic algorithm of van Overschee and De Moor
[4, Sec. 4.4.4, Fig. 4.8, p. 131], which also identifies a noise model.

### Block Hankel Matrices

Both start from block Hankel matrices of the data. For the output sequence
$\{y_0, y_1, \ldots\}$, with $y_k \in \mathbb{R}^l$, $i$ block rows and
$j = N - 2i + 1$ columns:

$$
Y_p = \begin{bmatrix} y_0 & y_1 & \cdots & y_{j-1} \\ y_1 & y_2 & \cdots & y_j \\ \vdots & \vdots & \ddots & \vdots \\ y_{i-1} & y_i & \cdots & y_{i+j-2} \end{bmatrix},
\qquad
Y_f = \begin{bmatrix} y_i & y_{i+1} & \cdots & y_{i+j-1} \\ \vdots & \vdots & \ddots & \vdots \\ y_{2i-1} & y_{2i} & \cdots & y_{2i+j-2} \end{bmatrix}
$$

$U_p$ and $U_f$ are built the same way from the inputs, and
$W_p = [U_p; Y_p]$ holds the past data. The stacked matrix
$[U_f; W_p; Y_f]$ is reduced by an LQ factorization, so every projection
below is formed from its small triangular factor
$L = [L_{11}\ 0\ 0;\ L_{21}\ L_{22}\ 0;\ L_{31}\ L_{32}\ L_{33}]$
rather than from the data [4, eq. (4.40), p. 113; Sec. 6.1.1, p. 162].
The block $L_{32}$ is the part of the future outputs orthogonal to the
future inputs that is correlated with the past data.

### MOESP

`moesp` takes the singular value decomposition (SVD) of $L_{32}$. Its leading
$n$ left singular vectors, scaled by the square roots of their singular
values, estimate the extended observability matrix
$\Gamma_i = [C^\top, (CA)^\top, \ldots, (CA^{i-1})^\top]^\top$ up to a
similarity transform [3, Sec. 9.6.1, pp. 326--329; Sec. 9.2.2, p. 299]. A gap
in the singular value spectrum indicates the order; ctrlpp returns the
spectrum (`moesp_singular_values`, and `singular_values` on the result) and
keeps the leading $n$ directions for the $n$ it was given, without choosing
the order itself.

$C$ is the first block row of the estimated $\Gamma_i$, its first $l$ rows.
$A$ solves the shift relation between $\Gamma_i$ without its last block row
and $\Gamma_i$ without its first, by least squares
[3, Sec. 9.2.2, eq. (9.10), p. 299]. $B$, $D$ and the initial state $x_0$
then solve one least-squares problem over the whole record
[3, Sec. 9.2.4.3, eqs. (9.23)--(9.25), pp. 306--307], so the record need not
start at rest. The matrices are unique up to a similarity transformation.

### N4SID

`n4sid` identifies the combined model in forward innovation form

$$
x_{k+1} = A x_k + B u_k + K e_k, \qquad y_k = C x_k + D u_k + e_k,
\qquad \mathrm{E}[e_k e_k^\top] = R_e
$$

with $K$ the steady-state Kalman gain and $R_e$ the innovation covariance
[4, Sec. 3.1.2, pp. 60--63].

**The oblique projection.** The central quantity is the oblique projection
of the future outputs onto the past data along the future inputs,
$\mathcal{O}_i = Y_f /_{U_f} W_p$ [4, Theorem 12, eq. (4.24), p. 107]. When
the input is persistently exciting of order $2i$ and uncorrelated with the
noise, and as $j \to \infty$, it factors as $\Gamma_i \tilde{X}_i$, the
extended observability matrix times a Kalman filter state sequence, so its
rank is the order [4, Theorem 12, pp. 106--108]. With user weights $W_1$ and
$W_2$ and the SVD $W_1 \mathcal{O}_i W_2 = U_1 S_1 V_1^\top$ truncated to $n$
values, $\Gamma_i = W_1^{-1} U_1 S_1^{1/2}$ [4, eqs. (4.25), (4.29),
pp. 107--108]. In the LQ factor, $\mathcal{O}_i = L_{32} L_{22}^{+} [L_{21}\ L_{22}]$
in the coordinates of its orthonormal factor.

**The weightings.** Three choices of $W_1$ and $W_2$ recover published
algorithms [4, Table 4.1, p. 112; Sec. 4.3.1--4.3.3, pp. 112--115]:

| Weighting | $W_1$ | $W_2$ |
|-----------|-------|-------|
| N4SID | $I_{li}$ | $I_j$ |
| MOESP | $I_{li}$ | $\Pi_{U_f^\perp}$ |
| CVA | $[(Y_f / U_f^\perp)(Y_f / U_f^\perp)^\top]^{-1/2}$ | $\Pi_{U_f^\perp}$ |

With the MOESP weighting $\mathcal{O}_i \Pi_{U_f^\perp} = L_{32} Q_2^\top$, so
the weighted SVD is that of $L_{32}$ and gives the singular values `moesp`
returns [4, Sec. 6.1.2, pp. 167--168]. With the CVA weighting the singular
values are the cosines of the principal angles between the past data and
the future outputs, each with the future inputs projected out
[4, Sec. 4.3.3, p. 114]. Its $W_1$ exists only when
$(Y_f / U_f^\perp)(Y_f / U_f^\perp)^\top$ is invertible, and a noise-free
record makes it singular. The book states no threshold for that; ctrlpp
refuses the weighting when the smallest eigenvalue is at most $l i$ times
machine epsilon times the largest.

**The robust combined algorithm.** From $\Gamma_i$ the system matrices follow
in the steps of [4, Sec. 4.4.4, Fig. 4.8, p. 131], which ctrlpp computes from
the LQ factor as [4, Sec. 6.1.3, Fig. 6.1, p. 169] does:

1. Form the orthogonal projections $Z_i = Y_f / [W_p; U_f]$ and
   $Z_{i+1} = Y_f^- / [W_p^+; U_f^-]$, the same projection with the boundary
   between past and future moved one block row later.
2. Weight the oblique projection and take its SVD.
3. Choose the order from the singular values; in ctrlpp this is the
   caller's `NX`.
4. Take $\Gamma_i = W_1^{-1} U_1 S_1^{1/2}$ and $\Gamma_{i-1}$ as $\Gamma_i$
   without its last block row.
5. Solve for $A$ and $C$ by least squares in
   $$
   \begin{bmatrix} \Gamma_{i-1}^{+} Z_{i+1} \\ Y_{i|i} \end{bmatrix}
   = \begin{bmatrix} A \\ C \end{bmatrix} \Gamma_i^{+} Z_i + \mathcal{K} U_f
   + \begin{bmatrix} \rho_w \\ \rho_v \end{bmatrix},
   $$
   where $Y_{i|i}$ is the first block row of $Y_f$ and $\mathcal{K}$ collects
   the input terms. Then recompute $\Gamma_i$ and $\Gamma_{i-1}$ from $A$ and
   $C$.
6. With $A$ and $C$ fixed, $\mathcal{K}$ is linear in $B$ and $D$, and the
   residual of step 5 becomes the linear regression
   $\operatorname{vec} P = [\sum_k Q_k^\top \otimes N_k]
   \operatorname{vec}[D; B]$ [4, Sec. 4.4.3, eqs. (4.55)--(4.61),
   pp. 125--127]. ctrlpp solves it by a rank-revealing least squares on
   columns scaled to unit norm and refuses the record when the system is rank
   deficient at a relative threshold of $10\,\varepsilon N$, since $B$ and
   $D$ are then undetermined.
7. Take the covariance of the step-5 residuals as
   $[Q\ S;\ S^\top\ R]$ [4, Fig. 4.8 step 7, p. 131].

The book notes that the initial state can be added to a simulation-error fit
of $B$ and $D$ [4, Sec. 4.4.3, p. 127]. ctrlpp fits it after $B$ and $D$
instead: $x_0$ is the least-squares solution of $C A^k x_0 = y_k - \hat{y}_k$
over the whole record, with $\hat{y}_k$ the response of $(A, B, C, D)$ from
rest.

**The innovation model.** The forward innovation model of a state-space
model with noise covariances $Q$, $S$ and $R$ follows from its state
covariance $\Sigma = A \Sigma A^\top + Q$, the output covariance
$\Lambda_0 = C \Sigma C^\top + R$ and $G = A \Sigma C^\top + S$: the Kalman gain is
$K = (G - A P C^\top)(\Lambda_0 - C P C^\top)^{-1}$, with $P$ the stabilizing
solution of the forward Riccati equation
[4, Sec. 3.1.2, eqs. (3.5)--(3.10), pp. 61--62]. Writing
$X = \Sigma - P$, the state-error covariance, turns these into the filter
Riccati equation in $Q$, $S$ and $R$ directly:

$$
X = A X A^\top + Q - (A X C^\top + S)(C X C^\top + R)^{-1}(A X C^\top + S)^\top,
$$

$$
K = (A X C^\top + S)(C X C^\top + R)^{-1}, \qquad R_e = C X C^\top + R.
$$

This is the control Riccati equation for the pair $(A^\top, C^\top)$ with
cross weight $S$, so ctrlpp solves it with its discrete algebraic Riccati
solver and transposes the returned gain. The noise model is left empty, and
$(A, B, C, D)$ still returned, when $R$ is numerically singular against the
output's mean square, as on a noise-free record, or when the Riccati
solver refuses the equation.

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
[1, Sec. 16.4, p. 500]. The metrics `batch_arx`, `moesp` and `n4sid` return
score the model simulated over the identification record itself, one set per
output for the subspace routines;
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

[4] P. van Overschee and B. De Moor, "Subspace Identification for Linear
Systems: Theory, Implementation, Applications," Kluwer Academic Publishers,
1996.
