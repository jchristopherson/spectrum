# spectrum
Spectrum is a modern Fortran library for signal analysis, with a focus on
spectral methods.

## Build Status
[![CMake](https://github.com/jchristopherson/spectrum/actions/workflows/cmake.yml/badge.svg)](https://github.com/jchristopherson/spectrum/actions/workflows/cmake.yml)
[![Actions Status](https://github.com/jchristopherson/spectrum/workflows/fpm/badge.svg)](https://github.com/jchristopherson/spectrum/actions)

## Documentation
The [Fortran API documentation](https://jchristopherson.github.io/spectrum/)
contains detailed descriptions of the public routines and types.

## Capabilities
| Capability | Summary |
| --- | --- |
| Spectral estimation | Estimate power and cross-power spectral densities, periodograms, and cross-periodograms. |
| Fourier transforms | Compute real and complex FFTs, inverse transforms, and short-time Fourier transforms (STFTs). |
| Windowing | Apply rectangular, Hann, Hamming, Welch, Blackman-Harris, and flat-top windows. |
| Filtering | Apply low-, high-, band-pass, and band-stop filters, as well as Gaussian, total-variation, and moving-average filters. |
| Filter design | Design FIR and Butterworth IIR filters and evaluate their frequency response. |
| System analysis | Estimate SISO and MIMO transfer functions using H1 or H2 estimators. |
| Signal operations | Convolve or deconvolve signals, remove the mean, differentiate, integrate, and upsample or downsample data. |

## API Overview
Import the library's public API with `use spectrum`. Most routines operate on
one-dimensional `real(real64)` arrays; transform routines also accept and return
complex arrays. The central entry points are:

| API | Purpose |
| --- | --- |
| `psd`, `csd`, `periodogram`, `cross_periodogram` | Estimate auto- and cross-spectral density using a supplied window. |
| `rfft`, `irfft`, `fft`, `ifft`, `stft` | Compute real, complex, and short-time Fourier transforms. |
| `window`, `hann_window`, `hamming_window`, etc. | Configure and apply a window to signal segments. |
| `filter`, `sinc_filter`, `gaussian_filter`, `tv_filter`, `moving_average_filter` | Filter signal data using selectable filter families. |
| `design_fir_filter`, `design_iir_filter`, `filter_frequency_response` | Design filters and inspect their frequency response. |
| `siso_transfer_function`, `mimo_transfer_function` | Estimate transfer functions from measured input and output signals. |
| `convolve`, `deconvolve`, `finite_difference`, `integrate`, `upsample`, `downsample` | Perform common signal-processing and numerical operations. |

Window-based spectral and transfer-function routines take a window object,
whose `size` is set before use. Results are returned as allocatable arrays or,
for the STFT, an `stft_result` containing the transform and segment offsets.
See the [API documentation](https://jchristopherson.github.io/spectrum/) for
argument details and additional routines.

## Building Spectrum
This library can be built using [CMake](https://cmake.org/); see
[Running CMake](https://cmake.org/runningcmake/) for instructions.
When CMake fetches LINALG, its tests are not included in the Spectrum build.

[FPM](https://github.com/fortran-lang/fpm) can also be used to build this library using the provided fpm.toml.
```txt
fpm build
```
The SPECTRUM library can be used within your FPM project by adding the following to your fpm.toml file.
```toml
[dependencies]
spectrum = { git = "https://github.com/jchristopherson/spectrum" }
openmp = "*"
```
OpenMP is required by LINALG. Declare it in the top-level fpm project so
fpm enables the compiler and linker flags needed by the dependency.

### External Libraries
Spectrum depends on the following libraries:
- [BLAS](http://www.netlib.org/blas/)
- [LAPACK](http://www.netlib.org/lapack/)
- [LINALG v4.2.1](https://github.com/jchristopherson/linalg/tree/v4.2.1) (pinned by CMake and fpm)

## Examples

These excerpts focus on the signal-processing operations; the linked programs
include signal generation, declarations, and plotting. They use
`use iso_fortran_env` and `use spectrum`. The plots use
[fplot](https://github.com/jchristopherson/fplot); building the examples with
CMake requires `BUILD_SPECTRUM_EXAMPLES=ON`. See the
[examples directory](examples/) for additional programs.

### Comparing windows

Windows taper a signal segment before a transform, trading frequency resolution
against spectral leakage. This example compares Hann, Hamming, Blackman-Harris,
and Welch windows in both the sample and frequency domains. Window sample
indices passed to `evaluate` start at zero.

```fortran
type(hann_window) :: hannwin
real(real64) :: hw(64)
integer :: i

hannwin%size = 64
do i = 1, 64
    hw(i) = hannwin%evaluate(i - 1)
end do
```

[Complete window comparison](examples/window_example.f90)

![Window shapes](images/window_example_1a.png)
![Window frequency responses](images/window_example_1b.png)

### Power and cross-spectral density

Welch PSD estimation averages windowed segments to reveal the frequencies
carrying signal power. The example uses a Hann window on a signal with 50 Hz
and 250 Hz components. Its `psd` call omits `fs`, producing the power spectrum
shown below; pass `fs=sample_rate` to normalize by frequency resolution.

```fortran
win%size = winsize
pwr = psd(win, x)
df = frequency_bin_width(sample_rate, winsize)
freq = [(df * i, i = 0, size(pwr) - 1)]
```

[Complete PSD example](examples/psd_example.f90)

![Power spectrum with two frequency components](images/psd_example_1.png)

For two measured signals, `csd` estimates their complex cross spectrum; its
magnitude highlights shared frequency components, while the complex result
also retains phase information.

```fortran
win%size = winsize
cross_magnitude = abs(csd(win, x, y))
```

[Complete cross-spectrum example](examples/csd_example.f90)

![Cross-spectrum magnitude](images/csd_example_1.png)

### Filtering and comparing spectra

`sinc_filter` provides low-pass, high-pass, band-pass, and band-stop filters.
Here a mean-removed random signal is filtered at cutoffs of 100 Hz and
300 Hz, with a sample rate of 1000 Hz. Comparing PSDs shows which frequencies
each filter retains or suppresses.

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

[Complete filtering comparison](examples/filter_comparison_example.f90)

![Original and filtered power spectral densities](images/filter_comparison.png)

### Smoothing noisy signals

A Gaussian filter is useful for smoothing a noisy signal without explicitly
designing filter coefficients. The example uses `alpha=3` and a 21-sample
kernel; the plot compares the smoothed and original signals.

```fortran
y = gaussian_filter(x, 3.0d0, 21)
```

[Complete Gaussian filter example](examples/gaussian_filter_example_2.f90)

![Gaussian smoothing](images/gaussian_filter_example_2.png)

For a different smoothing approach, total-variation filtering can favor
piecewise-constant structure; the second argument controls regularization.

```fortran
y = tv_filter(x, 0.5d0)
```

[Complete total-variation filter example](examples/tv_filter_example.f90)

![Total-variation smoothing](images/tv_filter_example_1.png)

### Designing and applying filters

When coefficients are needed for repeated filtering or response inspection,
design a windowed FIR or Butterworth IIR filter. Both examples use a 50 Hz
low-pass cutoff with a 1024 Hz sample rate, then compare the original and
filtered signals and their spectra. `b` and `a` are the numerator and
denominator coefficients; `filter_frequency_response` evaluates the complex
response at the frequencies in `f`.

```fortran
call design_fir_filter(ntaps, cutoff_hz, sample_hz, b, a, ftype = LOW_PASS_FILTER)
xf = filter(b, a, x)
rsp = filter_frequency_response(b, a, f, sample_hz)
```

The FIR example requests 30 taps; the designer increases an even request to
31 taps.

[Complete FIR design example](examples/filter_design_example.f90)

![FIR filtering in the time domain](images/filter_design_example_1.png)
![Original and filtered FIR spectra](images/filter_design_example_2.png)
![FIR filter frequency response](images/filter_design_example_3.png)

For an IIR design, replace the design call with the filter order:

```fortran
call design_iir_filter(order, cutoff_hz, sample_hz, b, a, ftype = LOW_PASS_FILTER)
xf = filter(b, a, x)
rsp = filter_frequency_response(b, a, f, sample_hz)
```

[Complete IIR design example](examples/iir_filter_design_example.f90)

![IIR filtering in the time domain](images/iir_filter_example_1.png)
![Original and filtered IIR spectra](images/iir_filter_example_2.png)
![IIR filter frequency response](images/iir_filter_example_3.png)

### Single-input/single-output transfer function

Estimate a frequency response from an input and output measurement. The
example reads a chirp from a CSV file and compares the estimated magnitude
and phase with an analytical model. The first signal argument is the input;
the second is the output. The default estimator is H1.

```fortran
win%size = winsize
tf = siso_transfer_function(win, y, x)
mag = 20.0d0 * log10(abs(tf))
phase = atan2(aimag(tf), real(tf))
call unwrap(phase, pi / 2.0d0)
```

[Complete SISO example](examples/siso_tf_example.f90) (also requires
[fortran-csv-module](https://github.com/jacobwilliams/fortran-csv-module)).
Run it from the repository root so its relative `files/chirp.csv` path
resolves. The program does not check for a failed CSV read and unwraps the
computed phase twice instead of unwrapping the analytical phase.

![SISO time history](images/siso_tf_example_time_history.png)
![SISO magnitude and phase](images/siso_tf_example_bode.png)

### Multi-input/multi-output transfer estimates

For multiple channels, pass input and output arrays whose columns are
channels. The returned array is indexed by output, input, and frequency.
This example drives a coupled two-input, two-output system with independent
broadband signals. Each path is a different low-pass or high-pass filter.
The estimated magnitudes are plotted against the known filter responses, and
the program prints the relative RMS error of each complex response.

```fortran
win%size = winsize
tf = mimo_transfer_function(win, x, y)
df = frequency_bin_width(fs, winsize)
response_11 = abs(tf(1, 1, :))
```

[Complete MIMO example](examples/mimo_tf_example.f90)

The implementation estimates each input-output pair independently; it does not
invert a full input cross-spectral matrix. The independent inputs and multiple
averaged segments reduce cross-channel interference; correlated inputs can
bias these estimates. Run the program without arguments for an interactive
plot, or pass an output PNG filename to save the figure.

![Estimated and known responses for four coupled paths](images/mimo_coupled_response.png)

### Time-frequency analysis

The STFT computes a spectrum for each windowed segment, making it useful for
signals whose frequency content changes over time. In this example an
exponential chirp rises from 100 Hz to 1000 Hz. The result contains a
complex frequency-by-segment matrix and the one-based starting sample indices
of the segments.

```fortran
win%size = window_size
z = stft(win, x)
mag = abs(z%stft)
df = frequency_bin_width(fs, window_size)
segment_time = real(z%offsets - 1, real64) / fs
```

[Complete spectrogram example](examples/spectrogram_example.f90)

The excerpt converts the returned indices directly to segment start times;
the example's plotting code instead derives times from differences between
offsets.

![Spectrogram of an exponential chirp](images/spectrogram_example_1.png)

### Resampling

Upsample or downsample uniformly sampled data by an integer factor. Supply
the sample rate of the input to each operation: after upsampling by four, the
input to the downsampler has a sample rate of `4 * fs1`. The downsampler
filters before decimation to reduce aliasing.

```fortran
xu = upsample(4, fs1, x)
xd = downsample(2, 4.0d0 * fs1, xu)
```

[Complete resampling example](examples/resample_example.f90). Its
downsampling call passes the original rate rather than the upsampled rate;
the excerpt above uses the rate of `xu`.

![Original and resampled signals](images/resample_example.png)

### Differentiation and integration

Differentiation can amplify measurement noise. `filter_diff` returns the
filtered signal in its first column and its derivative in the second, using
the supplied cutoff frequency in Hz.

```fortran
xf = filter_diff(dt, x, 0.025d0 / dt)
filtered_signal = xf(:, 1)
derivative = xf(:, 2)
```

[Complete filtered derivative example](examples/filtered_derivative_example.f90)

![Filtered signal and derivative](images/filtered_derivative_example.png)

For integration, provide the sample interval and the signal. The initial
integral value defaults to zero and can be supplied with `iv`.

```fortran
x = integrate(dt, v)
```

[Complete integration example](examples/integrate_example.f90)

![Numerical integration](images/integrate_example.png)

## References
1. Welch, P.D. (1967). The Use of Fast Fourier Transform for the Estimation of Power Spectra: A Method Based on Time Averaging Over Short, Modified Periodograms. IEEE Transactions on Audio and Electroacoustics, AU-15 (2): 70-73.
2. Stoica, Petre, and Randolph Moses. Spectral Analysis of Signals. Upper Saddle River, NJ: Prentice Hall, 2005.
3. William H. Press, Saul A. Teukolsky, William T. Vetterling, and Brian P. Flannery. 2007. Numerical Recipes 3rd Edition: The Art of Scientific Computing (3rd. ed.). Cambridge University Press, USA.
4. Millioz, Fabien & Martin, Nadine. (2011). Circularity of the STFT and Spectral Kurtosis for Time-Frequency Segmentation in Gaussian Environment. Signal Processing, IEEE Transactions on. 59. 515 - 524. 10.1109/TSP.2010.2081986. 
5. Wikipedia Contributors. (2022, February 9). Welch’s method. Wikipedia; Wikimedia Foundation. https://en.wikipedia.org/wiki/Welch%27s_method
6. Spectral density. (2023, April 9). Wikipedia. https://en.wikipedia.org/wiki/Spectral_density#Cross-spectral_density
7. Wikipedia Contributors. (2019, April 12). Short-time Fourier transform. Wikipedia; Wikimedia Foundation. https://en.wikipedia.org/wiki/Short-time_Fourier_transform
8. Window function. (2020, December 12). Wikipedia. https://en.wikipedia.org/wiki/Window_function
9. Wikipedia Contributors. (2019, March 22). Gaussian filter. Wikipedia; Wikimedia Foundation. https://en.wikipedia.org/wiki/Gaussian_filter
10. Selesnick Andilker Bayram, I. (2010). Total Variation Filtering. https://eeweb.engineering.nyu.edu/iselesni/lecture_notes/TV_filtering.pdf
11. Unavane, T., & Panse. (2015). New Method for Online Frequency Response Function Estimation Using Circular Queue. INTERNATIONAL JOURNAL for RESEARCH in EMERGING SCIENCE and TECHNOLOGY, 2. https://ijrest.net/downloads/volume-2/issue-6/pid-ijrest-26201530.pdf

‌
