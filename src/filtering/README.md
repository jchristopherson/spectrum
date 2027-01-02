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

[filter_example.f90](../../examples/filter_example.f90) cleans up a noisy square
wave with a 25-point moving average and a 25 Hz sinc filter. The moving average
turns the jumps into ramps, while the sharp sinc filter rings next to them.

```fortran
b = 1.0d0 / navg
a = 1.0d0
ma = filter(b, a, noisy)
sinc = sinc_filter(25.0d0, fs, noisy)
```

![Moving-average and sinc filters compared](../../images/filter_example_1.png)

#### Comparing the Filter Types

[filter_comparison_example.f90](../../examples/filter_comparison_example.f90)
applies each sinc filter type, with cutoffs of 100 Hz and 300 Hz, to a frequency
sweep from 0 to 500 Hz. Because each moment corresponds to one frequency, every
trace shows directly what its filter passes.

```fortran
xlp = sinc_filter(fc1, fs, x, ftype = LOW_PASS_FILTER)
xhp = sinc_filter(fc1, fs, x, ftype = HIGH_PASS_FILTER)
xbp = sinc_filter(fc1, fs, x, ftype = BAND_PASS_FILTER, fc2 = fc2)
xbs = sinc_filter(fc1, fs, x, ftype = BAND_STOP_FILTER, fc2 = fc2)
```

![A frequency sweep through each filter type](../../images/filter_comparison.png)

#### Gaussian Smoothing

[gaussian_filter_example_2.f90](../../examples/gaussian_filter_example_2.f90)
smooths peaks of different widths with 11, 41 and 161-point kernels. A wider
kernel removes more noise but flattens and broadens narrow peaks.

```fortran
y = gaussian_filter(noisy, alpha, 41)
```

![Gaussian filtering with three kernel sizes](../../images/gaussian_filter_example_2.png)

#### Total-Variation Denoising

[tv_filter_example.f90](../../examples/tv_filter_example.f90) denoises a signal
made of steps. Gaussian smoothing smears the edges, while TV filtering keeps
them. Too large a `lambda` also shrinks and distorts the steps.

```fortran
y = tv_filter(noisy, 1.5d0, niter)
```

![Total-variation and Gaussian filtering of steps](../../images/tv_filter_example_1.png)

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

[filter_design_example.f90](../../examples/filter_design_example.f90) designs
low-pass filters with a 50 Hz cutoff at a sample rate of 1024 Hz. It shows the
effect of the tap count and window on the response, removes a 125 Hz tone and
noise from a 10 Hz signal, and compensates for the filter's delay.

```fortran
call design_fir_filter(101, 50.0d0, 1024.0d0, b, a, ftype = LOW_PASS_FILTER)
y = filter(b, a, x)
h = filter_frequency_response(b, a, f, 1024.0d0)
```

![FIR taps, response, delay and spectra](../../images/filter_design_example_1.png)

#### IIR Design

[iir_filter_design_example.f90](../../examples/iir_filter_design_example.f90)
designs a Butterworth filter to the specification above, which needs order 8, and
chooses the cutoff so that the loss at 50 Hz is exactly 1 dB. It compares orders
2, 8 and 16: higher orders cut more sharply, but delay and ring more. Unlike the
FIR design, the delay varies with frequency.

```fortran
order = butterworth_filter_order(fpass, fs, fstop, apass, astop)
cutoff = fs / pi * atan(tan(pi * fpass / fs) / &
    (1.0d1**(apass / 1.0d1) - 1.0d0)**(0.5d0 / order))
call design_iir_filter(order, cutoff, fs, b, a, ftype = LOW_PASS_FILTER)
```

![Butterworth gain, delay, step response and output](../../images/iir_filter_example_1.png)
