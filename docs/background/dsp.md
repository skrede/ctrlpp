# Digital Signal Processing

Digital signal processing (DSP) encompasses the mathematical tools and
algorithms for manipulating discrete-time signals. In control systems, DSP
techniques are used for noise filtering, derivative estimation, and signal
conditioning of sensor measurements before they enter the control loop.

This page covers the fundamental building blocks: the Z-transform, IIR and
FIR filters, the biquad structure, and the bilinear transform for converting
continuous-time filter designs to discrete time.

## Discrete-Time Signals

A discrete-time signal $x[n]$ is a sequence of values indexed by integer $n$.
The fundamental difference from continuous-time signals is that information
exists only at the sample instants $n T_s$, where $T_s$ is the sampling
period and $\omega_s = 2\pi/T_s$ is the sampling frequency in rad/s
[1, Sec. 1.1.1, p. 4; Sec. 7.1.1, p. 516]; in hertz it is $f_s = 1/T_s$.

The Nyquist-Shannon sampling theorem states that a band-limited signal can be
perfectly reconstructed from its samples if $f_s > 2 f_{\max}$, where
$f_{\max}$ is the highest frequency component
[1, Sec. 7.1.1, p. 518; Sec. 7.2, pp. 522--523].

## Z-Transform

The Z-transform maps a discrete-time signal to a complex-valued function of
$z$, analogous to the Laplace transform for continuous-time signals
[1, Sec. 10.0, p. 741; Sec. 10.9, Eq. (10.125), p. 790]:

$$
X(z) = \sum_{n=0}^{\infty} x[n] \, z^{-n}
$$

Key properties [1, Sec. 10.5, Eq. (10.71), p. 767; Eq. (10.72), p. 768; Eq. (10.81), p. 771]:

- **Linearity**: $a \cdot x_1[n] + b \cdot x_2[n] \longleftrightarrow a X_1(z) + b X_2(z)$
- **Time delay**: $x[n-k] \longleftrightarrow z^{-k} X(z)$, for a sequence that is zero for $n < 0$ [1, Sec. 10.9, Table 10.3, p. 793; Eqs. (10.146)--(10.148), p. 795]
- **Convolution**: $x_1[n] * x_2[n] \longleftrightarrow X_1(z) \cdot X_2(z)$, for sequences that are zero for $n < 0$ [1, Sec. 10.9, Eq. (10.138), p. 793]

The transfer function of a discrete linear system relates the Z-transforms of
output and input:

$$
H(z) = \frac{Y(z)}{X(z)}
$$

Stability requires all poles of $H(z)$ to lie strictly inside the unit circle
$|z| < 1$.

## IIR Filters

Infinite Impulse Response (IIR) filters use both feedforward (past inputs)
and feedback (past outputs) terms. A general IIR filter of order $N$ has
transfer function [1, Sec. 10.7.3, Eqs. (10.105)--(10.106), pp. 780--781; Sec. 2.4.2, pp. 121--123]:

$$
H(z) = \frac{\sum_{k=0}^{M} b_k z^{-k}}{1 + \sum_{k=1}^{N} a_k z^{-k}}
$$

with corresponding difference equation:

$$
y[n] = \sum_{k=0}^{M} b_k \, x[n-k] - \sum_{k=1}^{N} a_k \, y[n-k]
$$

IIR filters achieve steep frequency rolloff with few coefficients but can be
unstable if the poles move outside the unit circle due to coefficient
quantization or poor design.

## Biquad (Second-Order Section)

The biquad is the fundamental IIR building block. Its transfer function is
[2]:

$$
H(z) = \frac{b_0 + b_1 z^{-1} + b_2 z^{-2}}{1 + a_1 z^{-1} + a_2 z^{-2}}
$$

Five stored coefficients ($b_0, b_1, b_2, a_1, a_2$, with $a_0$ normalized to
1) define any second-order filter. The difference equation is:

$$
y[n] = b_0 \, x[n] + b_1 \, x[n-1] + b_2 \, x[n-2] - a_1 \, y[n-1] - a_2 \, y[n-2]
$$

### Direct Form II Transposed

The Direct Form II Transposed (DF2T) implementation uses only two state
variables per section [4, Sec. 6.4, Eq. (6.44)]. `biquad::process` implements
exactly these three updates:

$$
y[n] = b_0 \, x[n] + s_1[n]
$$

$$
s_1[n+1] = b_1 \, x[n] - a_1 \, y[n] + s_2[n]
$$

$$
s_2[n+1] = b_2 \, x[n] - a_2 \, y[n]
$$

### Common Biquad Types

Standard biquad coefficient formulas [2] cover low-pass, high-pass,
band-pass, notch and other responses. ctrlpp designs three of them:

- **Low-pass**: attenuates frequencies above cutoff $f_c$. The library's
  `low_pass` fixes $Q = 1/\sqrt{2}$ (second-order Butterworth); the quality
  factor is not a parameter
- **Notch (band-reject)**: rejects a specific frequency $f_0$, with $Q$
  setting the width of the notch
- **Dirty derivative**: a first-order differentiator with built-in low-pass
  rolloff, providing derivative estimation with noise attenuation

The library designs no high-pass or band-pass section; such a filter is
built from its own coefficients.

## Bilinear Transform

The bilinear (Tustin) transform maps a continuous-time transfer function
$H(s)$ to discrete time $H(z)$ via the substitution
[4, Sec. 7.2.2, Eq. (7.18), p. 504]:

$$
s = \frac{2}{T_s} \cdot \frac{z - 1}{z + 1}
$$

This mapping preserves stability (stable continuous poles map to stable
discrete poles) and maps the entire imaginary axis to the unit circle.

### Frequency Warping

The bilinear transform introduces a nonlinear frequency mapping between
analog frequency $\omega_a$ and digital frequency $\omega_d$
[4, Sec. 7.2.2, Eq. (7.26), p. 505]:

$$
\omega_a = \frac{2}{T_s} \tan\!\left(\frac{\omega_d T_s}{2}\right)
$$

Pre-warping compensates for this distortion: given a desired digital cutoff
frequency $\omega_d$, compute the pre-warped analog frequency $\omega_a$
and design the analog prototype at $\omega_a$.

Every ctrlpp design pre-warps. It forms its sections from
$\Omega = \tan(\pi f_c / f_s) = \omega_a T_s / 2$, the bilinear map divided
through so each coefficient is near unit scale, and stores $a_1$ and $a_2$ as
offsets from their limits $-2$ and $1$. The design is refused below a
coefficient-resolution floor where the stored coefficients cannot carry the
gap $1 + a_1 + a_2$; see [biquad](../api/dsp/biquad.md).

## FIR Filters

Finite Impulse Response (FIR) filters use only feedforward terms (no
feedback). An FIR filter of order $M$ computes
[4, Sec. 6.5.1, Eq. (6.46)]:

$$
y[n] = \sum_{k=0}^{M} h_k \, x[n-k]
$$

where $h_0, h_1, \ldots, h_M$ are the filter coefficients (impulse response).
`fir<Scalar, N>` holds $N = M + 1$ taps, `taps[k]` being $h_k$.

FIR advantages:
- **Always stable**: no poles, no risk of instability
- **Linear phase**: achievable with symmetric coefficients ($h_k = h_{M-k}$)
- **Simple design**: window method, Parks-McClellan algorithm

FIR disadvantages:
- **More coefficients needed**: for the same frequency selectivity as an
  IIR filter, typically 5--10 times more coefficients

## Cascading

Higher-order filters are built by cascading biquad sections in series
[4, Sec. 6.3.2, Eq. (6.30), pp. 390--391], [1, Sec. 10.8.1, p. 784]:

$$
H(z) = \prod_{i=1}^{L} H_i(z)
$$

A fourth-order Butterworth low-pass filter, for example, is two cascaded
second-order sections ($L = 2$). Cascading is numerically more robust than
implementing a single high-order transfer function. Each root of a high-order
polynomial depends on every one of its coefficients, and tightly clustered
roots are very sensitive to coefficient rounding; a cascade realizes each pole
pair, and each zero pair, independently of the others
[4, Sec. 6.8.1, pp. 422--423].

ctrlpp builds even-order cascades only, `make_butterworth<Order>` and
`make_chebyshev1<Order>`. A Butterworth section $k$ has
$1/Q_k = 2\cos\theta_k$ with $\theta_k = \pi(2k + 1)/(2\,\text{Order})$. A
Chebyshev Type I section holds the prototype poles
$-\sinh v \sin\theta_k \pm j \cosh v \cos\theta_k$, with
$v = \operatorname{asinh}(1/\varepsilon)/\text{Order}$ and
$\varepsilon = \sqrt{10^{r/10} - 1}$ for a ripple of $r$ dB. Both cascades
hold their sections from the lowest $Q$ to the highest, so the Chebyshev pair
$k = 0$, nearest the imaginary axis, comes last. The Chebyshev cascade's DC
gain is set to $1/\sqrt{1 + \varepsilon^2}$, so the passband peaks at 0 dB
[4, Sec. 7.3; App. B.1, Eq. (B.3); App. B.2, Eqs. (B.4), (B.5) and (B.7)--(B.9)].

## Frequency Response

The frequency response of a discrete filter is obtained by evaluating on the
unit circle $z = e^{j\omega T_s}$ [1, Sec. 10.1, p. 742; Sec. 5.3.1, p. 373; Sec. 5.3.4, p. 375]:

$$
H(e^{j\omega T_s}) = \frac{b_0 + b_1 e^{-j\omega T_s} + b_2 e^{-2j\omega T_s}}{1 + a_1 e^{-j\omega T_s} + a_2 e^{-2j\omega T_s}}
$$

The magnitude $|H(e^{j\omega T_s})|$ gives the gain at each frequency; the
phase $\angle H(e^{j\omega T_s})$ gives the phase shift. The frequency
response is periodic with period $f_s$, and for real coefficients its
magnitude is symmetric about $f_s/2$.

## References

[1] A. V. Oppenheim, A. S. Willsky, and S. H. Nawab, "Signals and Systems,"
2nd ed., Prentice Hall, 1997.

[2] R. Bristow-Johnson, "Cookbook Formulae for Audio EQ Biquad Filter
Coefficients," 2005.

[3] N. S. Nise, "Control Systems Engineering," 7th ed., Wiley, 2015.

[4] A. V. Oppenheim and R. W. Schafer, "Discrete-Time Signal Processing,"
3rd ed., Pearson, 2010.
