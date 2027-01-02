## Core Routines

The core folder holds the building blocks used throughout the library, along
with the time-domain signal operations. Everything here is available through
`use spectrum`.

| Source | Module | Contents |
| --- | --- | --- |
| [spectrum_windows.f90](spectrum_windows.f90) | `spectrum_windows` | The abstract `window` type and the concrete window functions. |
| [spectrum_routines.f90](spectrum_routines.f90) | `spectrum_routines` | Segmenting, transform bookkeeping, phase unwrapping and simple array operations. |
| [spectrum_convolve.f90](spectrum_convolve.f90) | `spectrum_convolve` | FFT-based convolution and deconvolution. |
| [spectrum_diff.f90](spectrum_diff.f90) | `spectrum_diff` | Numerical differentiation of sampled data. |
| [spectrum_integrate.f90](spectrum_integrate.f90) | `spectrum_integrate` | Numerical integration of sampled data. |
| [spectrum_resample.f90](spectrum_resample.f90) | `spectrum_resample` | Integer-factor upsampling and downsampling. |

### Windows

A window tapers a signal segment before it is transformed, trading main-lobe
width (frequency resolution) against side-lobe height (spectral leakage). Every
window extends the abstract `window` type: set its `size` to $n$, then call
`evaluate(j)` with a zero-based sample index $j$.

| Type | Definition | Typical use |
| --- | --- | --- |
| `rectangular_window` | $w_j = 1$ | No tapering; transients, or signals exactly periodic in the segment. |
| `hann_window` | $\frac{1}{2}\left(1 - \cos\frac{2\pi j}{n}\right)$ | General-purpose choice. |
| `hamming_window` | $0.54 - 0.46\cos\frac{2\pi j}{n}$ | Lower first side lobe than Hann, but side lobes decay slowly. |
| `welch_window` | $1 - \left(\frac{j - n/2}{n/2}\right)^2$ | Parabolic taper. |
| `blackman_harris_window` | Four-term cosine sum | Very low side lobes with a wider main lobe. |
| `flat_top_window` | Five-term cosine sum | Accurate amplitude readings, at the cost of resolution. |

A custom window only needs to extend `window` and supply a `pure` `evaluate`
function. It then works with every routine that accepts a `class(window)`.

```fortran
module my_windows
    use iso_fortran_env, only : real64, int32
    use spectrum, only : window
    implicit none

    type, extends(window) :: triangular_window
    contains
        procedure :: evaluate => triangular_eval
    end type

contains
    pure function triangular_eval(this, bin) result(rst)
        class(triangular_window), intent(in) :: this
        integer(int32), intent(in) :: bin
        real(real64) :: rst

        rst = 1.0d0 - abs(2.0d0 * bin / this%size - 1.0d0)
    end function
end module
```

#### Comparing Windows

[window_example.f90](../../examples/window_example.f90) puts all six windows
side by side and shows what is traded when choosing one:

- **Main lobe width** sets how close two tones can be and still be separated.
- **Side lobe level** sets how much a strong tone hides weak ones.
- **Scalloping loss** is how much a tone's amplitude is under-read when it
  falls between two bins.

```fortran
type(hann_window) :: win
real(real64), allocatable :: w(:)
complex(real64), allocatable :: xf(:)
integer(int32) :: i

win%size = 256
w = [(win%evaluate(i), i = 0, win%size - 1)]

! Zero padding samples the frequency response between the bins.
xf = rfft(w, 64 * size(w))
level = 20.0d0 * log10(abs(xf) / abs(xf(1)))
```

![Comparison of the six windows](../../images/window_example_1.png)

#### Individual Windows

Each window also has its own example. All of them share
[window_plots.f90](../../examples/window_plots.f90), which draws the window's
shape, its effect on a signal, its frequency response, and the spectrum of a
strong tone beside one 50 dB weaker, compared with using no window.

##### [Rectangular](../../examples/rectangular_example.f90)

![Rectangular window](../../images/rectangular_example_1.png)

##### [Hann](../../examples/hann_example.f90)

![Hann window](../../images/hann_example_1.png)

##### [Hamming](../../examples/hamming_example.f90)

![Hamming window](../../images/hamming_example_1.png)

##### [Welch](../../examples/welch_example.f90)

![Welch window](../../images/welch_example_1.png)

##### [Blackman-Harris](../../examples/blackman_example.f90)

![Blackman-Harris window](../../images/blackman_example_1.png)

##### [Flat top](../../examples/flat_top_example.f90)

![Flat top window](../../images/flat_top_example_1.png)

Each window example opens an interactive plot by default, or saves a PNG if
given a file name:

```sh
hann_example hann.png
```

### Segmenting and Utility Routines

| Routine | Description |
| --- | --- |
| `compute_transform_length(n)` | Number of bins in the one-sided transform of an `n`-point signal: $n/2 + 1$ if `n` is even, otherwise $(n+1)/2$. |
| `frequency_bin_width(fs, n)` | Spacing between those bins for a sample rate `fs`. |
| `is_power_of_two(n)` | Tests whether `n` is an integer power of two. |
| `next_power_of_two(n)` | Returns the **exponent** $p$ of the smallest $2^p \ge n$ (for example, 7 for `n = 128`). |
| `compute_overlap_segment_count(n, winsize)` | Number of segments, with roughly 50% overlap, in an `n`-point signal. |
| `overlap(x, seg, winsize, buffer)` | Copies the one-based segment `seg` of `x` into `buffer`. |
| `unpack_real_transform(x, fac)` | Converts a packed `dfftf` result into complex one-sided form, optionally scaled. |
| `unwrap(x, tol)` | Removes $2\pi$ jumps from a phase array in place. The default tolerance is $\pi$. |
| `remove_mean(x)` | Returns `x` with its mean (DC component) removed. |
| `difference(x)` | Differences of adjacent elements. |
| `cumulative_sum(x)` | Running sum of the elements. |

#### Segmented Spectral Estimate by Hand

[overlap_example.f90](../../examples/overlap_example.f90) shows the steps inside
a Welch estimate: extract overlapping segments, window each, transform, and
average the squared magnitudes. The signal is 1.5 V at 50 Hz plus 0.75 V at
250 Hz. In practice, [`psd`](../spectral/README.md) does all of this in one call.

```fortran
win%size = winsize
w = [(win%evaluate(i), i = 0, winsize - 1)]
sumw = sum(w) / 2.0d0

noverlap = compute_overlap_segment_count(npts, winsize)
nxfrm = compute_transform_length(winsize)
allocate(pwr(nxfrm), source = 0.0d0)
do i = 1, noverlap
    call overlap(x, i, winsize, buffer)
    buffer = buffer * w
    xfrm = fft(cmplx(buffer, 0.0d0, real64)) / sumw
    pwr = pwr + abs(xfrm(1:nxfrm))**2
end do
pwr = pwr / noverlap
```

![Spectrum assembled from overlapped segments](../../images/overlap_example_1.png)

#### Removing the Mean

[remove_mean_example.f90](../../examples/remove_mean_example.f90) removes the
offset from uniformly distributed random data on $[0, 1)$, centering it about
zero.

```fortran
call random_number(x)
xm = remove_mean(x)
```

![Signal before and after mean removal](../../images/remove_mean_example.png)

### Convolution

`convolve(x, y, method)` multiplies the zero-padded transforms of two signals.

- `SPCTRM_FULL_CONVOLUTION` (default) returns all $N + M - 1$ samples.
- `SPCTRM_CENTRAL_CONVOLUTION` returns the central portion, with the length of
  the longer input.

`deconvolve(x, y, method)` divides the transforms instead, taking the same
options. Pass the longer signal first: if the second argument is longer than
the first, the two are exchanged. Bins where the divisor's transform is zero are
set to zero, and a divisor with near-zero values will amplify noise.

[gaussian_filter_example.f90](../../examples/gaussian_filter_example.f90) builds
a normalized Gaussian kernel and convolves it with a noisy signal. The same
operation is packaged as [`gaussian_filter`](../filtering/README.md).

```fortran
k = -(nkernel - 1) / 2
do i = 1, nkernel
    g(i) = exp(-0.5d0 * (2.0d0 * alpha * k / (nkernel - 1.0d0))**2)
    k = k + 1
end do
g = g / sum(g)

y = convolve(x, g, SPCTRM_CENTRAL_CONVOLUTION)
```

![Smoothing by convolution with a Gaussian kernel](../../images/gaussian_filter_example_1.png)

### Differentiation

Differentiation amplifies noise, so several estimators are provided.

| Routine | Method |
| --- | --- |
| `finite_difference(dt, x)` or `finite_difference(t, x)` | Central differences with one-sided end points, for uniform or non-uniform samples. |
| `stencil_diff_5(dt, x)` | Five-point first derivative; the two points at each end use lower-order differences. |
| `stencil_second_diff_5(dt, x)` | Five-point second derivative, with the same end treatment. |
| `filter_diff(dt, x, fc)` | Passes the signal through a second-order low-pass system with cutoff `fc` in Hz. Returns the filtered signal in column 1 and its derivative in column 2. |
| `tvr_derivative(dt, x, alpha, ...)` | Total-variation-regularized derivative, suited to noisy data with sharp changes in slope. |

`tvr_derivative` uses a sparse solver by default, whose storage grows linearly
with the signal length. Setting `use_sparse = .false.` selects a dense
formulation whose storage grows quadratically. The two are formulated
differently, so their `alpha` values are not directly comparable.

#### Total-Variation-Regularized Derivative

[tvr_diff_example.f90](../../examples/tvr_diff_example.f90) differentiates a
noisy triangular signal, whose true derivative is a step from $+1$ to $-1$.

```fortran
tvr = tvr_derivative(dt, x, 3.0d2, niter = niter)
fd = stencil_diff_5(dt, x)
```

The five-point stencil is dominated by amplified noise:

![Stencil derivative of a noisy signal](../../images/tvr_diff_example_1.png)

With the stencil hidden, the regularized estimate recovers the step:

![TVR derivative of a noisy signal](../../images/tvr_diff_example_2.png)

#### Filtered Derivative

[filtered_derivative_example.f90](../../examples/filtered_derivative_example.f90)
applies `filter_diff` to the same kind of signal. It is cheaper than TVR but
leaves more ripple and has a start-up transient.

```fortran
xf = filter_diff(dt, x, 0.025d0 / dt)
filtered_signal = xf(:, 1)
derivative = xf(:, 2)
```

![Filtered signal and its derivative](../../images/filtered_derivative_example.png)

### Integration

`integrate(dt, x, iv)` integrates uniformly sampled data with Adams-Bashforth
formulas, building up to fifth order over the first few samples. The initial
value `iv` defaults to zero.

[integrate_example.f90](../../examples/integrate_example.f90) integrates a noisy
$\cos 5t$ and compares the result with $0.2 \sin 5t$.

```fortran
x = integrate(dt, v)
```

![Numerical and analytical integrals](../../images/integrate_example.png)

### Resampling

`upsample(n, fs, x)` and `downsample(n, fs, x)` change the sample rate by the
integer factor `n`, where `fs` is the sample rate of the input `x`. Upsampling
inserts zeros and then low-pass filters. Downsampling low-pass filters to limit
aliasing and then keeps every `n`th sample.

[resample_example.f90](../../examples/resample_example.f90) upsamples a 5 Hz
sine wave by four and then downsamples that result by two.

```fortran
xu = upsample(4, fs1, x)
xd = downsample(2, 4.0d0 * fs1, xu)
```

![Original, upsampled and downsampled signals](../../images/resample_example.png)
