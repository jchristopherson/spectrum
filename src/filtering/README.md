## Filtering and Filter Design

This folder contains routines that filter signals and routines that design
filter coefficients. All are available through `use spectrum`.

| Source | Module | Contents |
| --- | --- | --- |
| [spectrum_filter.f90](spectrum_filter.f90) | `spectrum_filter` | Gaussian, total-variation, moving-average, sinc and general rational filters. |
| [spectrum_filter_design.f90](spectrum_filter_design.f90) | `spectrum_filter_design` | Windowed FIR and Butterworth IIR design, order estimation and frequency response. |

The filter types are selected with the constants `LOW_PASS_FILTER`,
`HIGH_PASS_FILTER`, `BAND_PASS_FILTER` and `BAND_STOP_FILTER`.

### Filters

| Routine | Description |
| --- | --- |
| `filter(b, a, x, delays)` | Applies the rational transfer function with numerator `b` and denominator `a`. The optional `delays` carries the filter state between calls. |
| `moving_average_filter(navg, x)` | Causal average of the current and previous `navg - 1` samples. |
| `sinc_filter(fc, fs, x, fc2, ftype)` | Ideal (brick-wall) filter applied by zeroing Fourier coefficients. `fc2` is required for band filters. |
| `gaussian_filter(x, alpha, k)` | Convolution with a `k`-point Gaussian kernel, where $\sigma = (k-1)/(2\alpha)$. An even `k` is increased by one; the kernel must not be longer than `x`. |
| `tv_filter(x, lambda, niter)` | Total-variation denoising, which preserves jumps. The default is 10 iterations. |

The general filter implements

$$
Y(z) = \frac{b_1 + b_2 z^{-1} + \dots + b_{n_b} z^{-(n_b-1)}}
{a_1 + a_2 z^{-1} + \dots + a_{n_a} z^{-(n_a-1)}} X(z).
$$

Coefficients are normalized by $a_1$, which must be non-zero. Use `a = [1.0d0]`
for an FIR filter.

#### General and Sinc Filtering

[filter_example.f90](../../examples/filter_example.f90) compares a 10-point
averaging FIR filter with a 20 Hz sinc filter on noisy data containing 5 Hz and
15 Hz components.

```fortran
b = 1.0d0 / winsize
a = 1.0d0
y = filter(b, a, x)
ys = sinc_filter(cutoff, fs, x)
```

![Moving-average and sinc filtered signals](../../images/filter_example_1.png)

#### Comparing the Filter Types

[filter_comparison_example.f90](../../examples/filter_comparison_example.f90)
applies each sinc filter type to mean-removed random data sampled at 1000 Hz,
with cutoffs of 100 Hz and 300 Hz.

```fortran
x = remove_mean(x)
xlp = sinc_filter(fc1, fs, x, ftype = LOW_PASS_FILTER)
xhp = sinc_filter(fc1, fs, x, ftype = HIGH_PASS_FILTER)
xbp = sinc_filter(fc1, fs, x, ftype = BAND_PASS_FILTER, fc2 = fc2)
xbs = sinc_filter(fc1, fs, x, ftype = BAND_STOP_FILTER, fc2 = fc2)

win%size = winsize
p = psd(win, x, fs = fs)
plp = psd(win, xlp, fs = fs)
```

![Power spectra of each filtered signal](../../images/filter_comparison.png)

#### Gaussian Smoothing

[gaussian_filter_example_2.f90](../../examples/gaussian_filter_example_2.f90)
smooths a noisy signal with `alpha = 3` and a 21-point kernel.

```fortran
y = gaussian_filter(x, 3.0d0, 21)
```

![Gaussian filtered signal](../../images/gaussian_filter_example_2.png)

#### Total-Variation Denoising

[tv_filter_example.f90](../../examples/tv_filter_example.f90) denoises the same
kind of signal. A larger `lambda` removes more noise and tends toward a
piecewise-constant result.

```fortran
y = tv_filter(x, 0.5d0)
```

![Total-variation filtered signal](../../images/tv_filter_example_1.png)

### Filter Design

| Routine | Description |
| --- | --- |
| `design_fir_filter(n, fc, fs, b, a, fc2, ftype, win)` | Windowed-sinc FIR design with any of the four filter types. An even tap count `n` is increased by one. The default window is Hamming. |
| `design_iir_filter(n, fc, fs, b, a, ftype)` | Order-`n` Butterworth design by the bilinear transform. Supports low-pass and high-pass. |
| `butterworth_filter_order(fp, fs, fstop, apass, astop, ftype)` | Minimum Butterworth order meeting a low-pass or high-pass specification. Returns 0 for an invalid specification. |
| `filter_frequency_response(b, a, f, fs)` | Complex response $H(f)$ at the frequencies `f`, in Hz. |

The design routines return coefficients in the form `filter` expects. If the
inputs are invalid, `b` and `a` are left unallocated.

FIR coefficients are exactly symmetric, giving linear phase: every frequency is
delayed by $(n_{taps}-1)/2$ samples. With `filter`, which is causal, the output
lags the input by that amount.

#### Choosing a Butterworth Order

For a passband edge of 50 Hz with at most 1 dB of attenuation, and at least
40 dB of attenuation beyond 100 Hz, at a sample rate of 1024 Hz:

```fortran
order = butterworth_filter_order(50.0d0, 1024.0d0, 100.0d0, 1.0d0, 40.0d0)
```

`design_iir_filter` places the 3 dB point at its `fc` argument, so passing the
passband edge as `fc` gives 3 dB of attenuation there rather than `apass`.
Choose `fc` somewhat above the passband edge to satisfy both limits.

#### FIR Design

[filter_design_example.f90](../../examples/filter_design_example.f90) designs a
31-tap low-pass filter (30 taps are requested) with a 50 Hz cutoff at a sample
rate of 1024 Hz. It filters a noisy signal containing 10 Hz and 125 Hz
components.

```fortran
call design_fir_filter(ntaps, cutoff_hz, sample_hz, b, a, ftype = LOW_PASS_FILTER)
xf = filter(b, a, x)
rsp = filter_frequency_response(b, a, f, sample_hz)
```

![FIR filtered time history](../../images/filter_design_example_1.png)
![FIR filtered spectrum](../../images/filter_design_example_2.png)
![FIR filter frequency response](../../images/filter_design_example_3.png)

#### IIR Design

[iir_filter_design_example.f90](../../examples/iir_filter_design_example.f90)
repeats the exercise with a fifth-order Butterworth filter. It achieves a smooth,
monotonic roll-off with far fewer coefficients than the FIR design, but its
phase is nonlinear.

```fortran
call design_iir_filter(order, cutoff_hz, sample_hz, b, a, ftype = LOW_PASS_FILTER)
xf = filter(b, a, x)
rsp = filter_frequency_response(b, a, f, sample_hz)
```

![IIR filtered time history](../../images/iir_filter_example_1.png)
![IIR filtered spectrum](../../images/iir_filter_example_2.png)
![IIR filter frequency response](../../images/iir_filter_example_3.png)
