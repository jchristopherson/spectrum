# spectrum
Spectrum is a modern Fortran library for signal analysis, with a focus on
spectral methods.

## Build Status
[![CMake](https://github.com/jchristopherson/spectrum/actions/workflows/cmake.yml/badge.svg)](https://github.com/jchristopherson/spectrum/actions/workflows/cmake.yml)
[![Actions Status](https://github.com/jchristopherson/spectrum/workflows/fpm/badge.svg)](https://github.com/jchristopherson/spectrum/actions)

## Documentation
- [Fortran API documentation](https://jchristopherson.github.io/spectrum/):
  detailed descriptions of the public routines and types.
- [Source guide](src/README.md): how the code is organized, with explanations
  and worked examples for each part of the library.

## Capabilities
| Capability | Summary |
| --- | --- |
| [Windowing](src/core/README.md#windows) | Rectangular, Hann, Hamming, Welch, Blackman-Harris and flat-top windows, plus user-defined windows. |
| [Spectral estimation](src/spectral/README.md#spectral-estimators) | Power and cross-spectral densities, periodograms and cross-periodograms. |
| [Fourier transforms](src/spectral/README.md#fourier-transforms) | Real and complex FFTs, inverse transforms and the short-time Fourier transform. |
| [Filtering](src/filtering/README.md#filters) | Sinc (low-, high-, band-pass and band-stop), Gaussian, total-variation, moving-average and general FIR/IIR filtering. |
| [Filter design](src/filtering/README.md#filter-design) | FIR and Butterworth IIR design, order estimation and frequency response. |
| [System analysis](src/frf/README.md) | SISO and MIMO transfer function estimates using H1 or H2 estimators. |
| [Signal operations](src/core/README.md) | Convolution, deconvolution, mean removal, differentiation, integration and resampling. |
| [Controls](src/controls/README.md) | Continuous and discrete state-space and transfer function models, discretization, simulation, integral state feedback tuning and fixed-point stability. |
| [Modeling](src/modeling/README.md) | Curve fitting of frequency response functions and identification of differential equation models from measured data. |

## Getting Started
A common first task is finding the frequencies present in a sampled signal.
Welch's method splits the signal into overlapping segments, applies a window to
each, and averages their spectra. The segment length $N$ and sample rate $f_s$
set the frequency resolution:

$$
\Delta f = \frac{f_s}{N}.
$$

This program analyzes a signal made of a 50 Hz and a 250 Hz sine wave:

```fortran
program getting_started
    use iso_fortran_env, only : real64, int32
    use spectrum
    implicit none

    integer(int32), parameter :: npts = 4096
    integer(int32), parameter :: winsize = 512
    real(real64), parameter :: fs = 1024.0d0
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)

    integer(int32) :: i
    real(real64) :: t, x(npts), df
    real(real64), allocatable :: pwr(:)
    type(hann_window) :: win

    ! Sample the signal
    do i = 1, npts
        t = (i - 1) / fs
        x(i) = 1.5d0 * sin(2.0d0 * pi * 50.0d0 * t) + &
            0.75d0 * sin(2.0d0 * pi * 250.0d0 * t)
    end do

    ! Estimate the power spectrum
    win%size = winsize
    pwr = psd(win, x)
    df = frequency_bin_width(fs, winsize)

    ! Report the significant peaks
    do i = 2, size(pwr) - 1
        if (pwr(i) > 0.1d0 .and. pwr(i) > pwr(i-1) .and. &
            pwr(i) > pwr(i+1)) &
        then
            print "(A, F6.1, A, F6.4)", "f = ", (i - 1) * df, &
                " Hz, power = ", pwr(i)
        end if
    end do
end program
```

The output is:

```txt
f =   50.0 Hz, power = 2.2500
f =  250.0 Hz, power = 0.5625
```

The window object selects the taper and, through its `size`, the segment length.
`psd` returns the one-sided spectrum, so element `i` corresponds to the
frequency `(i - 1) * df`. Without a sample rate argument the peaks are the
squared amplitudes; call `psd(win, x, fs)` to obtain a spectral density.

## API Overview
Import the public API with `use spectrum`. Signals are `real(real64)` arrays,
transforms also use `complex(real64)` arrays, and results are returned as
allocatable arrays (or an `stft_result` for the STFT). Invalid input generally
produces an unallocated result.

| API | Purpose |
| --- | --- |
| `hann_window`, `hamming_window`, `welch_window`, etc. | Define the taper and segment length. |
| `psd`, `csd`, `periodogram`, `cross_periodogram` | Estimate auto- and cross-spectra. |
| `fft`, `ifft`, `rfft`, `irfft`, `stft` | Compute Fourier transforms. |
| `filter`, `sinc_filter`, `gaussian_filter`, `tv_filter`, `moving_average_filter` | Filter signals. |
| `design_fir_filter`, `design_iir_filter`, `butterworth_filter_order`, `filter_frequency_response` | Design and inspect filters. |
| `siso_transfer_function`, `mimo_transfer_function` | Estimate transfer functions. |
| `state_space`, `transfer_function`, `discrete_state_space`, `discrete_transfer_function` | Model linear systems. |
| `lti_solve`, `c2d`, `d2c` | Simulate and discretize models. |
| `integral_state_feedback_controller`, `controller_optimizer` | Design and tune controllers. |
| `determine_local_stability` | Classify the local stability of a fixed point. |
| `fit_frf`, `siso_model_fit_least_squares` | Fit models to measured data. |
| `convolve`, `deconvolve`, `remove_mean` | Condition and combine signals. |
| `finite_difference`, `tvr_derivative`, `filter_diff`, `integrate` | Differentiate and integrate. |
| `upsample`, `downsample` | Change the sample rate. |

## Building
Spectrum requires a Fortran 2018 compiler and can be built with
[CMake](https://cmake.org/) (3.24 or newer) or
[fpm](https://github.com/fortran-lang/fpm).

### CMake
```sh
cmake -S . -B build
cmake --build build
```

| Option | Purpose |
| --- | --- |
| `BUILD_SHARED_LIBS` | Build a shared instead of a static library. |
| `BUILD_TESTING` | Build the tests; run them with `ctest --test-dir build`. |
| `BUILD_SPECTRUM_EXAMPLES` | Build the example programs. |

To use Spectrum from another CMake project:

```cmake
include(FetchContent)
FetchContent_Declare(
    spectrum
    GIT_REPOSITORY "https://github.com/jchristopherson/spectrum"
)
FetchContent_MakeAvailable(spectrum)

target_link_libraries(my_program spectrum)
```

### fpm
```sh
fpm build
fpm test
```

To use Spectrum from another fpm project, add the following to its `fpm.toml`:

```toml
[dependencies]
spectrum = { git = "https://github.com/jchristopherson/spectrum" }
openmp = "*"
```

OpenMP is required by LINALG. Declare it in the top-level project so fpm enables
the compiler and linker flags that the dependency needs.

## Examples
The example programs are in [examples](examples/). Each guide below explains the
relevant code and walks through the examples with code excerpts and plots.

| Topic | Examples |
| --- | --- |
| [Windows and signal operations](src/core/README.md) | [Window comparison](examples/window_example.f90), [segmented spectra](examples/overlap_example.f90), [mean removal](examples/remove_mean_example.f90), [convolution](examples/gaussian_filter_example.f90), [TVR differentiation](examples/tvr_diff_example.f90), [filtered derivative](examples/filtered_derivative_example.f90), [integration](examples/integrate_example.f90), [resampling](examples/resample_example.f90) |
| [Spectral analysis](src/spectral/README.md) | [PSD](examples/psd_example.f90), [cross-spectrum](examples/csd_example.f90), [spectrogram](examples/spectrogram_example.f90) |
| [Filtering and design](src/filtering/README.md) | [Filtering](examples/filter_example.f90), [filter types](examples/filter_comparison_example.f90), [Gaussian](examples/gaussian_filter_example_2.f90), [total variation](examples/tv_filter_example.f90), [FIR design](examples/filter_design_example.f90), [IIR design](examples/iir_filter_design_example.f90) |
| [Transfer functions and frequency sweeps](src/frf/README.md) | [SISO](examples/siso_tf_example.f90), [MIMO](examples/mimo_tf_example.f90), [nonlinear Duffing sweep](examples/duffing_sweep_example.f90) |
| [Controls](src/controls/README.md) | [PID control](examples/pid_control_example.f90), [discrete models](examples/discrete_controls_example.f90), [integral state feedback](examples/integral_state_feedback_example.f90), [fixed-point stability](examples/stability_example.f90) |
| [Model fitting](src/modeling/README.md) | [FRF curve fit](examples/frf_fit_example.f90), [system identification](examples/system_id_example.f90) |

### Nonlinear frequency sweep

The [Duffing example](examples/duffing_sweep_example.f90) sweeps a forced
nonlinear oscillator upward and downward in frequency. The different jump
points show hysteresis; the plots also show the third harmonic. See the
[frequency response guide](src/frf/README.md#nonlinear-duffing-oscillator-example)
for the model and run instructions.

![Forward and reverse Duffing frequency sweeps](images/duffing_sweep_example.png)

Building the examples requires `BUILD_SPECTRUM_EXAMPLES=ON`. The plots use
[fplot](https://github.com/jchristopherson/fplot), which needs
[gnuplot](http://www.gnuplot.info/) at run time.

## External Libraries
Spectrum depends on the following libraries:
- [BLAS](http://www.netlib.org/blas/)
- [LAPACK](http://www.netlib.org/lapack/)
- [LINALG v4.2.1](https://github.com/jchristopherson/linalg/tree/v4.2.1) (pinned by CMake and fpm)
- [DIFFEQ v3.7.0](https://github.com/jchristopherson/diffeq/tree/v3.7.0) (pinned by CMake and fpm)
- [NONLIN v3.3.2](https://github.com/jchristopherson/nonlin/tree/v3.3.2) (pinned by CMake and fpm)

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
12. A. H. Nayfeh and B. Balachandran, "Applied Nonlinear Dynamics. Analytical, Computational, and Experimental Methods," New York: John WIley & Sons, Inc., 1995.
13. Jolicoeur, M.P., Roumy, J.G., Vanreusel, S., Dionne, D., Douville, H., Boulet, B., Michalska, H., Masson, P., & Berry, A. (2005). "Reduction of structure-borne noise in automobiles by multivariable feedback." 1397 - 1402. 10.1109/CCA.2005.1507327. 
14. Brunton, Steven & Proctor, Joshua & Kutz, J.. (2015). "Discovering governing equations from data: Sparse identification of nonlinear dynamical systems." Proceedings of the National Academy of Sciences. 113. 3932–3937. 10.1073/pnas.1517384113. 
