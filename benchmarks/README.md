# Spectral benchmarks

The `spectrum_spectral_benchmark` executable measures the public spectral
estimators and transforms, including the complex FFT wrappers. To build and run
it with the existing GNU Fortran preset on Windows:

```powershell
cmake --preset gfortran-benchmark -DBUILD_TESTING=OFF
cmake --build build\gfortran-benchmark --target spectrum_spectral_benchmark
.\build\gfortran-benchmark\benchmarks\spectrum_spectral_benchmark.exe
```

The benchmark is opt-in via `BUILD_SPECTRUM_BENCHMARKS`; it can also be enabled
with another CMake configuration. The executable writes CSV to standard
output. Redirect it to a file to retain iteration counts and checksums.

## Method

- Deterministic two-tone real signals are sampled at transform lengths 1024
  and 4096. Welch and STFT inputs contain 32 times as many samples as the
  window length, yielding 63 approximately half-overlapped segments.
  Single-segment estimators and transforms use one transform-length input.
- Estimators and STFT use both Hann and rectangular windows. The transforms
  use no window. The complex input uses the two real signals as its real and
  imaginary parts. Inverse transforms receive precomputed forward transforms.
  No sampling frequency or zero-padding argument is supplied.
- Each case is warmed up, then its iteration count is doubled until a batch
  takes at least 0.1 seconds. Five further batches are measured using
  `system_clock`; the reported time is the median batch time divided by the
  iteration count. Signal generation, precomputed inputs and validation are
  outside the timer. Public routine calls, their internal setup and allocation,
  and assignment of their results are included. Times are wall-clock
  microseconds per call, not per segment.
- Result sizes, finite values, selected known-frequency amplitudes and FFT
  round trips are checked outside the timer. The CSV checksum is the sum of
  output magnitudes from the final batch; window types produce different
  spectra, so their checksums need not match. These checks are not a
  replacement for the library's correctness tests.

## Baseline

Measured on 2027-01-01 on a shared Windows 10 Home 10.0.19045 64-bit machine,
Intel Core i7-4790K @ 4.00 GHz, GNU Fortran 15.2.0, CMake 3.27.9.
Library source revision: `768595e`; benchmark harness added separately.
The `gfortran-benchmark` preset used static libraries and `RelWithDebInfo`
(`-O2 -g -DNDEBUG`); tests and examples were disabled. This is one run
without CPU affinity or exclusive access, so repeat measurements before
interpreting small differences.

| Operation | Window | 1024-point (us/call) | 4096-point (us/call) |
| --- | --- | ---: | ---: |
| periodogram | Hann | 26.100 | 103.483 |
| periodogram | rectangular | 17.107 | 57.176 |
| cross_periodogram | Hann | 29.445 | 125.672 |
| cross_periodogram | rectangular | 19.613 | 79.011 |
| psd | Hann | 1087.106 | 4585.778 |
| psd | rectangular | 452.652 | 2225.130 |
| csd | Hann | 1430.698 | 6509.681 |
| csd | rectangular | 769.713 | 3863.088 |
| stft | Hann | 943.011 | 4554.697 |
| stft | rectangular | 320.356 | 2117.933 |
| rfft | none | 11.564 | 53.275 |
| irfft | none | 9.625 | 55.163 |
| fft | none | 23.878 | 114.636 |
| ifft | none | 23.654 | 93.067 |

## Window precomputation experiment

The segmented operations now evaluate window coefficients and their coherent
gain once per call, then reuse them for each segment. The cache is local to the
call and also supports user-defined windows. The single-segment periodogram
functions retain their existing path.

The following results compare the baseline above with one subsequent run of the
same benchmark, machine, compiler and build flags. Both runs were on the
shared machine without CPU affinity; the ratio is baseline time divided by
the new time, not a statistically controlled speedup estimate. Checksums
matched the baseline for every case.

| Operation | Window | Length | Before (us) | After (us) | Ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| psd | Hann | 1024 | 1087.106 | 436.545 | 2.49x |
| psd | rectangular | 1024 | 452.652 | 423.195 | 1.07x |
| csd | Hann | 1024 | 1430.698 | 794.307 | 1.80x |
| csd | rectangular | 1024 | 769.713 | 731.448 | 1.05x |
| stft | Hann | 1024 | 943.011 | 311.247 | 3.03x |
| stft | rectangular | 1024 | 320.356 | 291.485 | 1.10x |
| psd | Hann | 4096 | 4585.778 | 1987.800 | 2.31x |
| psd | rectangular | 4096 | 2225.130 | 1968.481 | 1.13x |
| csd | Hann | 4096 | 6509.681 | 4014.184 | 1.62x |
| csd | rectangular | 4096 | 3863.088 | 3774.028 | 1.02x |
| stft | Hann | 4096 | 4554.697 | 2014.848 | 2.26x |
| stft | rectangular | 4096 | 2117.933 | 2186.386 | 0.97x |

These measurements suggest that precomputation helps the Hann workloads;
small rectangular-window differences are not distinguishable from run-to-run
noise here. Single-segment costs, other window sizes and window types still
need separate measurements.

## Opportunities to investigate

- Each standalone real or complex transform initializes FFTPACK workspace
  on every call; the Welch and STFT loops already reuse their initialization
  within a call. Measure initialization and allocation separately before
  considering an explicit reusable workspace API.
- These results cover two even power-of-two lengths only. Add odd,
  non-power-of-two and zero-padded cases, other windows, segment counts and
  compilers before generalizing. Profile the actual application workloads,
  check correctness, and re-run the same benchmark before claiming a speedup.

# Filtering benchmarks

Build and run the filtering benchmark with the same opt-in CMake preset:

```powershell
cmake --preset gfortran-benchmark -DBUILD_TESTING=OFF
cmake --build build\gfortran-benchmark --target spectrum_filter_benchmark
.\build\gfortran-benchmark\benchmarks\spectrum_filter_benchmark.exe
```

Output is CSV: operation, length, parameter, iterations, median microseconds
per call, and checksum. The length is the signal or frequency-array length;
it is zero for coefficient design and order estimation. The parameter is the
FIR tap count, IIR order, moving-average or Gaussian window length, sinc cutoff
in Hz, or TV iteration count. It is zero for Butterworth order estimation.

## Filtering workload and validation

- Signals have 4096 or 16384 samples at 1024 Hz: a constant plus a 64 Hz
  sine and a 256 Hz cosine. Filter calls include allocation and assignment of
  the result, but not input generation or coefficient preparation.
- `filter_fir` uses a normalized 17- or 65-tap boxcar, with zero initial
  delays. `filter_iir` uses a previously designed fourth- or eighth-order
  100 Hz Butterworth low-pass. Moving averages use 17 or 65 samples.
  Gaussian filters use alpha 3 and kernels of 17 or 65 samples. Sinc uses a
  128 Hz low-pass. TV uses lambda 0.5 and 10 or 40 iterations.
- FIR design uses 17 or 65 taps and IIR design uses orders 4 or 8, both at
  100 Hz. Butterworth order uses passband 100 Hz, stopband 200 Hz, passband
  attenuation 1 dB, and stopband attenuation 40 dB. Response evaluates
  17- or 65-tap boxcars at 1024 or 4096 evenly spaced frequencies from
  zero to Nyquist. Output allocation is included for coefficient design and
  response calculation.
- As in the spectral benchmark, each case is warmed up and calibrated to a
  batch of at least 0.1 seconds; five batches are timed and the median per
  call is reported. Output shape, finiteness and checksums are checked outside
  the timer. FIR, IIR, moving-average and TV results are compared with
  independent direct calculations; Gaussian is checked at the ends and center
  against direct convolution, and sinc against the known retained frequencies.
  Design coefficients and response receive size, finiteness, symmetry where
  applicable, and DC-gain checks; the expected Butterworth order is checked.
  These checks do not replace the test suite.

## Filtering baseline

Measured on 2027-01-01 on the same Windows 10, i7-4790K, GNU Fortran 15.2.0
and CMake 3.27.9 environment described above. Library revision `d88ba1b`;
benchmark harness added separately. The static `gfortran-benchmark` build
used `RelWithDebInfo` (`-O2 -g -DNDEBUG`). One unpinned run on a shared
machine; times are wall-clock microseconds per call.

| Operation | Parameter | 4096 samples | 16384 samples |
| --- | ---: | ---: | ---: |
| filter_fir | 17 taps | 27.430 | 111.942 |
| filter_fir | 65 taps | 99.160 | 384.743 |
| filter_iir | order 4 | 19.194 | 76.878 |
| filter_iir | order 8 | 21.881 | 88.379 |
| moving_average | 17 samples | 29.142 | 116.329 |
| moving_average | 65 samples | 109.171 | 406.587 |
| gaussian | 17 samples | 1455.983 | 1583.308 |
| gaussian | 65 samples | 250.111 | 5695.666 |
| sinc | 128 Hz | 79.832 | 336.075 |
| tv | 10 iterations | 108.278 | 454.437 |
| tv | 40 iterations | 414.219 | 1788.780 |

| Operation | Parameter | Length | us/call |
| --- | ---: | ---: | ---: |
| design_fir | 17 taps | - | 0.339 |
| design_fir | 65 taps | - | 1.058 |
| design_iir | order 4 | - | 0.400 |
| design_iir | order 8 | - | 0.575 |
| butterworth_order | - | - | 0.114 |
| response | 17 taps | 1024 frequencies | 80.182 |
| response | 65 taps | 1024 frequencies | 222.512 |
| response | 17 taps | 4096 frequencies | 343.101 |
| response | 65 taps | 4096 frequencies | 870.072 |

## Profiling method

GNU gprof 2.46 produced no timing samples on this Windows setup. Instead, a
separate static `RelWithDebInfo` build used GNU Fortran `-O2 -g
-finstrument-functions` and the single-threaded Windows hooks in
`profile_hooks.c`. The hooks record inclusive and self
`QueryPerformanceCounter` ticks per instrumented function. They abort on
multiple threads and write CSV to `SPECTRUM_PROFILE_OUTPUT`. Self ticks
include time in uninstrumented library calls and instrumentation overhead;
entry/exit overhead and lack of inlining can distort proportions, especially
for frequently called short functions. Percentages below are fractions of
total recorded self ticks for each individual profile, **not** percentages of
unmodified-program CPU time. The baseline above is not instrumented.
The profile cases used 1000, 4000 and 500 repetitions for Gaussian
4096/17, 4096/65 and 16384/65, respectively; 5000 for moving average
16384/65; 500 for TV 16384/40; 5000 for sinc 16384/128; and 2000 for
response 4096/65.

To reproduce with MinGW GNU Fortran, GCC, Ninja and CMake on Windows:

```powershell
gcc -O2 -c benchmarks\profile_hooks.c -o build\filter-profile-hooks.o
$hook = (Resolve-Path build\filter-profile-hooks.o).Path
cmake -S . -B build\filter-profile -G Ninja `
  -DCMAKE_Fortran_COMPILER=gfortran -DCMAKE_BUILD_TYPE=RelWithDebInfo `
  '-DCMAKE_Fortran_FLAGS_RELWITHDEBINFO=-O2 -g -finstrument-functions' `
  "-DCMAKE_EXE_LINKER_FLAGS=`"$hook`"" -DBUILD_SHARED_LIBS=OFF `
  -DBUILD_TESTING=OFF -DBUILD_SPECTRUM_EXAMPLES=OFF `
  -DBUILD_SPECTRUM_BENCHMARKS=ON
cmake --build build\filter-profile --target spectrum_filter_benchmark
$env:SPECTRUM_PROFILE_OUTPUT = Join-Path (Get-Location) 'build\profile.csv'
.\build\filter-profile\benchmarks\spectrum_filter_benchmark.exe `
  --profile gaussian 4096 17 1000
```

The profile mode accepts only combinations in the matrix above, followed by
a positive repetition count. The profile includes one warm-up and two
out-of-timer correctness checks. The CSV's `rva` is relative to the loaded
executable's image base. To resolve it, add the `ImageBase` reported by
`objdump -p` to the hexadecimal RVA and find that address in `nm -n` output
for the same executable. Use a separate output filename per run:

```powershell
$exe = 'build\filter-profile\benchmarks\spectrum_filter_benchmark.exe'
objdump -p $exe | Select-String 'ImageBase'
nm -n $exe
```

## Filtering profile observations and opportunities

These are candidates for experiments, not measured speedups:

- Gaussian, 4096 samples with a 17-point kernel: FFTPACK's general `passf`
  and `passb` account for 54.8% and 28.3% of recorded self ticks. The current
  convolution transforms exactly 4112 = 16 x 257 points. The 65-point
  kernel instead gives 4160 = 64 x 5 x 13 points and is much faster in the
  baseline. The 16384/65 case transforms 16448 = 64 x 257 points and shows
  54.6% and 27.9% in those same passes. Experiment with a direct convolution
  for short kernels or a more FFT-friendly padded length, while preserving
  the exact full/central cropping and boundary semantics.
- Moving average, 16384 samples and 65 taps: 91.1% of recorded self ticks
  are in the generic rational `filter`. A running sum could reduce the work
  per sample, but requires tests for startup zero-padding and numerical drift.
- TV, 16384 samples and 40 iterations: `difference` accounts for 37.2% of
  recorded self ticks and is called twice per iteration; it returns an
  allocated array. Test eliminating intermediate arrays or fusing passes
  while preserving iteration ordering and boundary behavior.
- Sinc, 16384 samples: real-FFT initialization (`rffti1`) accounts for
  29.7% of recorded self ticks; forward/backward radix-4 passes account for
  another 25.7% and 33.5%. Investigate reusable FFT workspace for repeated
  same-length calls, accounting for ownership and thread safety.
- Frequency response, 4096 frequencies and 65 taps: 98.8% of recorded self
  ticks are in the response routine, including any uninstrumented math calls.
  Profile more deeply before deciding whether frequency-wise parallelism or
  another evaluation strategy helps.

The benchmark covers only the specified low-pass cases and selected sizes.
Check other filter types, lengths, kernels, compilers and application workloads
before generalizing. Retest numerical behavior and rerun uninstrumented
benchmarks before adopting an optimization.

# Convolution, differentiation and integration benchmarks

```powershell
cmake --preset gfortran-benchmark -DBUILD_TESTING=OFF
cmake --build build\gfortran-benchmark --target spectrum_core_benchmark
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:MKL_DYNAMIC = 'FALSE'
.\build\gfortran-benchmark\benchmarks\spectrum_core_benchmark.exe
```

The CSV columns are operation, signal length, parameter, timed batch
iterations, actual solver iterations, median microseconds per call and
checksum. The parameter is the kernel length for convolution and
deconvolution, the requested maximum iterations for TVR, and zero for
the other cases. Solver iterations are zero except for TVR. The `--profile
NAME LENGTH PARAMETER REPETITIONS` option runs one case from the matrix with
a fixed positive repetition count.

## Core workload and validation

- Convolution and deconvolution use signals of 1024 or 4096 samples, with
  9- or 33-element kernels `0.5**(j-1)` for one-based index `j`. Both full
  and central output modes are measured. Deconvolution inputs are constructed
  from a known signal and kernel, with trailing zeros chosen so the full
  convolution fits in the specified input length. The kernel's spectrum is
  bounded away from zero for these cases; ill-conditioned deconvolution is
  not measured.
- Differentiation and integration use 4096 or 16384 samples at `dt = 0.001`.
  The input is `sin(2*t)` for the two finite-difference overloads, both
  stencils and the filtered derivative; the time-array overload uses a
  deterministic nonuniform time grid. The filtered derivative uses a 15 Hz
  cutoff. Integration uses `cos(2*t)` with initial value 1.25.
- Sparse TVR uses 256 or 1024 samples, and dense TVR uses 32, 128 or 256
  samples, of
  `2*t + 3 + 0.05*sin(13*t)`, `dt = 0.001`, `alpha = 1`, `maxiter = 3`
  and `tol = 0`. Exactly three iterations are required. The smaller dense
  cases limit the quadratic storage and cubic dense linear algebra costs.
  These are bounded, fixed-iteration workloads, not measurements of
  convergence to a given accuracy.
- Inputs and references are built outside timing. A warm-up and calibration
  are followed by five timed batches of at least approximately 0.1 seconds;
  results are the median batch time divided by the batch iteration count.
  Public calls, internal setup, allocations and result assignment are
  included. The checksum is the sum of absolute output values.
- Output sizes and finiteness are checked after warm-up and each batch.
  Convolution is checked against direct summation, and deconvolution against
  the known original signal and expected zero padding, including central
  cropping. Finite differences and stencils are checked against analytical
  derivatives in their interiors; the filtered derivative is checked against
  a scalar predictor-corrector calculation, including its initial conditions;
  and integration is checked against the analytical integral. Both TVR paths
  check the reported iteration count and finiteness for the measured input,
  and separately check a linear signal with known derivative before timing.
  The maximum error allowed on that signal is `1e-5` for sparse and `0.1`
  for dense TVR. The different tolerances reflect the distinct formulations
  and the dense solver's boundary behavior at these settings. These checks do
  not replace the test suite or establish TVR convergence.

## Core baseline

Measured on 2027-01-01 on Windows 10 Home 10.0.19045 64-bit, Intel Core
i7-4790K @ 4.00 GHz, GNU Fortran 15.2.0 and CMake 3.27.9. Library revision
`8d9a1b6`; benchmark harness added separately. The static
`gfortran-benchmark` build used `RelWithDebInfo` (`-O2 -g -DNDEBUG`).
BLAS/LAPACK used Intel oneMKL 2026.2; the native sparse LU path was used
with `LINALG_ENABLE_MKL_PARDISO=OFF`. `OMP_NUM_THREADS=1`,
`MKL_NUM_THREADS=1`, and `MKL_DYNAMIC=FALSE` were set. This is one unpinned
run on a shared machine, so repeat measurements before interpreting small
differences. Times are wall-clock microseconds per call.

| Signal length | Kernel | Convolve full | Convolve central | Deconvolve full | Deconvolve central |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1024 | 9 | 92.925 | 91.658 | 104.351 | 106.412 |
| 1024 | 33 | 56.465 | 60.226 | 63.256 | 62.658 |
| 4096 | 9 | 278.698 | 284.190 | 321.785 | 324.198 |
| 4096 | 33 | 378.361 | 374.948 | 414.928 | 416.532 |

| Operation | 4096 samples | 16384 samples |
| --- | ---: | ---: |
| finite_uniform | 7.809 | 32.371 |
| finite_nonuniform | 7.856 | 32.106 |
| stencil_first | 7.792 | 31.586 |
| stencil_second | 7.799 | 32.001 |
| filter_diff | 44.652 | 180.118 |
| integrate | 6.993 | 28.693 |

| Operation | Samples | Solver iterations | us/call |
| --- | ---: | ---: | ---: |
| tvr_sparse | 256 | 3 | 186.523 |
| tvr_sparse | 1024 | 3 | 771.116 |

### Dense TVR baseline after correctness fixes

The original dense trial returned non-finite values. The corrected solver
initializes the integration matrix and allocates the transposed matrix-vector
result with the required N+1 elements. With those fixes applied to the
working tree following `8d9a1b6`, a separate run on the same machine and
configuration gave:

| Samples | Solver iterations | Batch iterations | us/call |
| ---: | ---: | ---: | ---: |
| 32 | 3 | 4096 | 45.577 |
| 128 | 3 | 256 | 760.950 |
| 256 | 3 | 32 | 5855.331 |

This is one unpinned run, not a before/after speedup measurement. Dense and
sparse TVR solve different objectives, so their times do not compare
equivalent estimates or accuracy. The dense implementation's matrix storage
and repeated dense solves are potential areas to investigate; any replacement
must preserve its formulation and be validated separately.

## Core profiling observations

The same Windows instrumentation described in the filtering profiling section
was used with `-O2 -g -finstrument-functions`, one thread and the same math
library configuration. Percentages are fractions of recorded self ticks in
each instrumented run, not uninstrumented CPU percentages. Hooks can inhibit
inlining and add significant overhead, especially for small, frequently
called functions. The timed baseline above is uninstrumented. Results below
are investigation leads, not measured speedups:

- Full convolution at 1024/9, with 15000 repetitions, recorded 40.9% of self
  ticks in FFTPACK `passf`, 20.7% in `passb`, and 16.0% in `cffti1`.
  The transform length is 1032 = 8 x 3 x 43, versus 1056 = 32 x 3 x 11 for
  1024/33. The shorter kernel is slower in this baseline. Investigate direct
  convolution for short kernels or padding to an FFT-friendly length, while
  preserving full and central output semantics.
- Sparse TVR at 1024 samples and three iterations, with 500 repetitions,
  recorded 40.5% of self ticks in `fill_sparse_system_row` and 30.2% in
  `second_difference_coefficient`; the latter was called about 46 million
  times in the instrumented run. This includes an extra linear-signal
  preflight and a warm-up. Instrumentation overhead can dominate these small
  calls, so compare specialized banded assembly or solver approaches using
  uninstrumented timings and numerical tests.
- Filtered differentiation at 16384 samples and 10000 repetitions made two
  instrumented `fcn` calls per time step. Its recorded self ticks were 81.7%
  in `filter_diff` and 17.7% in `fcn`, but instrumentation can change
  inlining and dominate the small helper. Verify any proposed loop or
  allocation changes in an uninstrumented build.
- Integration at 16384 samples and 20000 repetitions recorded 81.5% of self
  ticks in `integrate` and 18.2% in the benchmark's `execute` wrapper.
  This does not isolate allocation or arithmetic costs; profile with a
  lower-overhead tool before selecting an optimization.

To reproduce a single instrumented case, configure `build\filter-profile`
as in the filtering profiling section, then build this target and run it with
a separate output filename:

```powershell
cmake --build build\filter-profile --target spectrum_core_benchmark
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:MKL_DYNAMIC = 'FALSE'
$env:SPECTRUM_PROFILE_OUTPUT = Join-Path (Get-Location) 'build\core-profile.csv'
.\build\filter-profile\benchmarks\spectrum_core_benchmark.exe `
  --profile tvr_sparse 1024 3 500
```

The sparse and dense TVR formulations have different mathematical objectives
and alpha interpretations. More lengths, kernel shapes, boundary cases,
convergence settings, solver backends and compilers are needed before
generalizing these results.

# Frequency-response benchmarks

The frequency-response benchmark covers the SISO and MIMO H1/H2 transfer
estimators and the ODE-based `frf_sweep`. The rational
`filter_frequency_response` routine is already covered in the filtering
benchmark above.

```powershell
cmake --preset gfortran-benchmark -DBUILD_TESTING=OFF
cmake --build build\gfortran-benchmark --target spectrum_frf_benchmark
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:MKL_DYNAMIC = 'FALSE'
.\build\gfortran-benchmark\benchmarks\spectrum_frf_benchmark.exe
```

The CSV columns are operation, length, channels, timed batch iterations,
median microseconds per call and checksum. Length is the window length for
transfer estimators and the number of frequencies for sweeps. Channels is
the number of inputs and outputs for MIMO, and one for SISO and the sweep.
The `--profile NAME LENGTH CHANNELS REPETITIONS` option runs one case from
the matrix with a fixed positive repetition count.

## Frequency-response workload and validation

- Transfer estimates use Hann windows of 256 or 1024 samples, with signals
  eight times the window length. This yields 15 nominally 50%-overlapped
  segments and 129 or 513 output bins. MIMO cases have 2 or 4 input and
  output channels. Both H1 and H2 estimators are measured.
- The deterministic broadband signal uses the recurrence
  `seed = mod(16807*seed, 2147483647)`, starting at 1, scaled to `[-1, 1]`.
  Input channel `i` is `i*signal`, and output channel `j` is
  `(j+1)*signal`. These perfectly correlated channels permit checking every
  pair against its known gain, but are not a realistic test of independent
  MIMO source identification. The current MIMO routine computes pairwise
  estimators, not a spectral-matrix inverse.
- The sweep uses 8 or 32 linearly spaced frequencies from 1 to 4 rad/s,
  a zero initial state, and the default Tsitouras 5/4 integrator for the
  scalar equation `y' = -y + cos(omega*t)`. It discards two transient
  cycles and projects two cycles at 32 points per cycle. The final state is
  carried to the next frequency; each solve restarts time at zero.
- Inputs and references are built outside timing. Each case is warmed up and
  calibrated, followed by five timed batches of approximately 0.1 seconds;
  the result is the median batch time divided by the iteration count. Public
  calls, solver setup, internal allocations and result assignment are included.
  The checksum sums response magnitudes.
- Shapes and finite values are checked outside timing. Every transfer bin is
  checked against the exact channel gain with an absolute tolerance of
  `1e-8`. A separate quadrature-tone preflight checks the complex phase at
  bin 37 for each input/output pair. The sweep is checked within `5e-4`
  against the analytical ODE solution, projected at the same sample times,
  including transients and state continuation. These checks do not replace
  the test suite or establish accuracy for other signals, solver settings or
  models.

## Frequency-response baseline

Measured on 2027-01-01 on Windows 10 Home 10.0.19045 64-bit, Intel Core
i7-4790K @ 4.00 GHz, GNU Fortran 15.2.0 and CMake 3.27.9. Library revision
`945d8fb`; benchmark harness added separately. The static
`gfortran-benchmark` build used `RelWithDebInfo` (`-O2 -g -DNDEBUG`), oneMKL
2026.2 and native sparse LU. `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and
`MKL_DYNAMIC=FALSE` were set. This is one unpinned run on a shared machine;
repeat it before interpreting small differences. Times are wall-clock
microseconds per public call.

| Operation | Channels | Window 256 | Window 1024 |
| --- | ---: | ---: | ---: |
| siso_h1 | 1 | 71.666 | 320.155 |
| siso_h2 | 1 | 70.104 | 311.980 |
| mimo_h1 | 2 | 291.760 | 1307.477 |
| mimo_h2 | 2 | 295.454 | 1260.318 |
| mimo_h1 | 4 | 1210.071 | 5402.962 |
| mimo_h2 | 4 | 1228.096 | 5031.025 |

| Operation | Frequencies | us/call |
| --- | ---: | ---: |
| frf_sweep | 8 | 256.729 |
| frf_sweep | 32 | 982.786 |

## Frequency-response profiling observations

The Windows instrumentation and caveats described in the filtering profiling
section also apply here: these are percentages of recorded instrumented self
ticks, including time in uninstrumented calls and hook overhead, **not**
uninstrumented CPU percentages. Each run includes one warm-up and the
out-of-timer checks, including the transfer phase preflight. These are
investigation leads, not measured speedups:

- SISO H1 at window 1024, with 300 repetitions, recorded 32.0% of self
  ticks in FFTPACK `radf4` and 13.4% in Hann evaluation. Each call made one
  CSD and one PSD, totaling 45 forward real FFTs across 15 segments. Explore
  sharing transformed segments between the cross and power spectra.
- MIMO H1 and H2 at window 256 with four inputs and four outputs, with 100
  repetitions each, showed similar profiles: 26.6-27.1% of self ticks in
  `radf4` and 13.9-14.2% in Hann evaluation. Each transfer call made 16 CSD
  and 16 PSD calls. For H1, the input PSD is reused mathematically across
  outputs; for H2, the output PSD is reused across inputs. Hoisting those
  PSDs would reduce their count from 16 to 4 per call in this case. A broader
  experiment could reuse each channel's segment FFTs across pairs, subject to
  memory costs and preserving normalization, estimator conventions, and
  zero-denominator behavior. Validate accuracy before measuring any change.
- The 32-frequency sweep with 200 repetitions recorded 20.9% of self ticks
  in the ODE callback dispatcher, 16.8% in Tsitouras step attempts, and
  8.7% in the simple benchmark callback. Harmonic projection accounted for
  0.8%. Small-function hook overhead can substantially distort these shares;
  use a lower-overhead profiler and representative models before changing the
  solver, its tolerances or output sampling.

To reproduce a single instrumented case, configure `build\filter-profile` as
in the filtering profiling section, then run with a separate output filename:

```powershell
cmake --build build\filter-profile --target spectrum_frf_benchmark
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:MKL_DYNAMIC = 'FALSE'
$env:SPECTRUM_PROFILE_OUTPUT = Join-Path (Get-Location) 'build\frf-profile.csv'
.\build\filter-profile\benchmarks\spectrum_frf_benchmark.exe `
  --profile mimo_h1 256 4 100
```

These results cover only one window, highly correlated channel signals, and
one simple ODE. Different channel counts, noise, windows, `nfft`, solver
tolerances and realistic models may have different performance.

## Shared-transform investigation

An isolated experimental replacement was linked into the same benchmark; it
was **not** incorporated into the library. It evaluates the window and
initializes the FFT once per transfer call, transforms each input and output
once per segment, and accumulates the same pairwise H1/H2 cross and power
spectra. Only one segment's channel FFTs are held at a time. Consequently the
results include effects of window and FFT-plan reuse as well as FFT sharing;
they do not isolate the cost of each change.

For each segment, the current SISO implementation performs three forward
FFTs, versus two in the prototype. For a 4-input/4-output MIMO call the counts
are 48 versus 8. The prototype also needs temporary storage for the per-channel
spectra, in addition to the pairwise output and power accumulators.

The table gives the arithmetic mean of two uninstrumented benchmark runs per
version. Runs were ordered baseline, prototype, prototype, baseline on the
same machine and configuration as the frequency-response baseline above.
Each run reports the median of five calibrated batches. The machine was shared
and unpinned; these are exploratory measurements, not guaranteed speedups.

| Operation | Channels | Window | Baseline us | Prototype us | Ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| siso_h1 | 1 | 256 | 73.846 | 46.831 | 1.58x |
| siso_h2 | 1 | 256 | 70.741 | 47.767 | 1.48x |
| mimo_h1 | 2 | 256 | 291.205 | 100.799 | 2.89x |
| mimo_h2 | 2 | 256 | 281.750 | 108.653 | 2.59x |
| mimo_h1 | 4 | 256 | 1160.536 | 234.971 | 4.94x |
| mimo_h2 | 4 | 256 | 1132.869 | 251.077 | 4.51x |
| siso_h1 | 1 | 1024 | 318.610 | 214.613 | 1.48x |
| siso_h2 | 1 | 1024 | 300.664 | 228.419 | 1.32x |
| mimo_h1 | 2 | 1024 | 1219.001 | 482.293 | 2.53x |
| mimo_h2 | 2 | 1024 | 1211.668 | 463.216 | 2.62x |
| mimo_h1 | 4 | 1024 | 5056.667 | 1020.178 | 4.96x |
| mimo_h2 | 4 | 1024 | 4975.748 | 1065.374 | 4.67x |

The benchmark's gain and quadrature-phase checks passed for both versions.
A separate bounds-checked comparison used independent deterministic channels,
H1 and H2, Hann and Hamming windows of 31 and 32 samples, odd/even padded
FFTs, 3- and 713-sample signals, both 2-by-3 and 3-by-2 MIMO layouts, zero
inputs or outputs, and scales of `1e-153` and `1e150`. The maximum observed
`abs(prototype - original) / (1 + abs(original))` was zero for those cases.
This limited comparison does not prove equivalence for all inputs.

The investigation recommended factoring the existing spectral transform
logic into a shared implementation and adding permanent tests for arbitrary
windows, default and padded `nfft`, odd/even endpoint scaling, small
denominators, and unequal SISO signal lengths. It also identified the need to
preserve estimator direction, averaging order, zero-denominator behavior and
the existing pairwise MIMO semantics. The experimental source and comparison
driver were kept as session artifacts, not production-ready library code.

## Shared-transform implementation

The library now shares window caching and windowed real-transform scaling
between the periodogram routines and transfer estimators. Equal-length SISO
and MIMO calls transform each channel once per Welch segment and reuse those
FFTs for the pairwise cross spectra and H1/H2 power spectra. Only the current
segment's channel transforms are retained. The transfer estimators still use
the same pairwise formulas, averaging order and zero-denominator checks.

Unequal-length SISO calls retain their prior separate PSD/CSD overlap
schedules when those schedules are safe. If the cross-spectrum schedule would
read past the second signal, the call now reports an error instead. Invalid
signal/FFT sizes and windows with negligible coherent gain also cause
`error stop`; mismatched MIMO sample counts and empty channel dimensions
continue to return an unallocated result.

The table compares the two earlier baseline runs from the investigation above
with two subsequent runs of the implemented code, on the same machine and
configuration. Each entry is the arithmetic mean of two per-run five-batch
medians, in microseconds per call. The runs were not interleaved, and the
machine was shared and unpinned; repeat them before drawing firm conclusions.
The speedup column is baseline divided by implemented time.

| Operation | Channels | Window | Baseline us | Implemented us | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| siso_h1 | 1 | 256 | 73.846 | 47.152 | 1.57x |
| siso_h2 | 1 | 256 | 70.741 | 49.283 | 1.44x |
| mimo_h1 | 2 | 256 | 291.205 | 101.197 | 2.88x |
| mimo_h2 | 2 | 256 | 281.750 | 102.564 | 2.75x |
| mimo_h1 | 4 | 256 | 1160.536 | 227.437 | 5.10x |
| mimo_h2 | 4 | 256 | 1132.869 | 244.745 | 4.63x |
| siso_h1 | 1 | 1024 | 318.610 | 207.072 | 1.54x |
| siso_h2 | 1 | 1024 | 300.664 | 206.492 | 1.46x |
| mimo_h1 | 2 | 1024 | 1219.001 | 460.805 | 2.65x |
| mimo_h2 | 2 | 1024 | 1211.668 | 486.068 | 2.49x |
| mimo_h1 | 4 | 1024 | 5056.667 | 1073.875 | 4.71x |
| mimo_h2 | 4 | 1024 | 4975.748 | 1079.429 | 4.61x |

The release benchmark's gain and phase checks passed. Bounds-checked tests
also compare SISO and non-square MIMO estimates against separate PSD/CSD
calculations, including custom windows, odd/even and padded transforms,
strided inputs, unequal SISO lengths and zero or very small signals. The
shared periodogram transform is separately checked against `rfft`.

# Controls benchmarks

The `spectrum_controls_benchmark` executable measures the controls routines
for single-input, single-output plants of increasing state count.

```powershell
cmake --preset gfortran-benchmark -DBUILD_TESTING=OFF
cmake --build build\gfortran-benchmark --target spectrum_controls_benchmark
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:MKL_DYNAMIC = 'FALSE'
.\build\gfortran-benchmark\benchmarks\spectrum_controls_benchmark.exe
.\build\gfortran-benchmark\benchmarks\spectrum_controls_benchmark.exe `
  --profile ise 32 1
```

The full run takes about a minute.

## Controls workload and validation

- The plant is a set of lightly damped second-order modes (`states / 2`
  modes), transformed by a Householder reflector so that its matrices are
  dense. Its poles, transfer function, zero-order-hold equivalent and step
  response are therefore known exactly.
- `freq_response` uses 256 frequencies. `lti_solve` uses the default solver,
  101 output times over 5 seconds and a unit step. Discrete cases use a 0.05 s
  sample time.
- `ise` and `ise_discrete` evaluate `integral_squared_error` for an
  integral-only controller. `gradient_step` is `optimize` limited to one
  evaluation, which computes the cost and its gradient. `optimize` and
  `optimize_disc` are limited to 20 evaluations; their times are for that fixed
  budget, not for convergence.
- Polynomial transfer-function cases stop at 16 states because that form is
  ill-conditioned for larger systems. Tuning cases go up to 64 states.
- Checks outside the timer compare poles, zeros, responses, conversions and
  step responses with the modal solution, and ISE values with a numerical
  Parseval integral. Optimized gains must be stabilizing and must not increase
  the cost. Timing calibration matches the other benchmarks.

## Controls baseline

Measured on 2027-01-01 on the shared, unpinned i7-4790K machine described
above, with GNU Fortran 15.2.0, static `RelWithDebInfo` and one thread.
Library source revision: `047a039`; benchmark harness added separately. This
is one run; repeat it before drawing conclusions from small differences.
Times are microseconds per call.

| Operation | 4 states | 16 states | 64 states |
| --- | ---: | ---: | ---: |
| poles | 1.67 | 18.45 | 433.72 |
| zeros | 3.82 | 62.27 | 1222.19 |
| freq_response (256 points) | 177.68 | 1427.50 | 52503.20 |
| c2d_zoh | 3.26 | 33.49 | 600.17 |
| c2d_tustin | 1.61 | 9.24 | 530.70 |
| d2c_zoh | 16.93 | 223.10 | 7909.44 |
| d2c_tustin | 1.48 | 9.86 | 367.82 |
| lti_solve | 128.03 | 246.40 | 1294.92 |

| Operation | 4 states | 8 states | 16 states | 32 states |
| --- | ---: | ---: | ---: | ---: |
| ss_to_tf | 1.33 | 4.86 | 36.94 | - |
| tf_roots | 1.80 | 5.49 | 20.30 | - |
| ise | 12.25 | 139.88 | 7205.51 | 5122694.70 |
| ise_discrete | 12.57 | 143.96 | 7251.50 | 5137554.90 |
| gradient_step | 22.72 | 273.45 | 14433.80 | 10272216.90 |
| optimize | 422.00 | 5471.74 | 289958.20 | - |
| optimize_disc | 453.41 | 5568.44 | 289790.00 | - |

## Controls profiling observations

These use the instrumented build from the "Profiling method" section, with
`spectrum_controls_benchmark` as the target. Shares are of total recorded
self ticks, not uninstrumented CPU time. They include one-off setup and
validation, and intrinsic `matmul` time appears in the calling routine.

| Case | Largest self-tick shares |
| --- | --- |
| ise, 4 states | `solve_linear_real` 36%, eigenvalues 17% |
| ise, 16 states | `solve_linear_real` 87% |
| ise, 32 states | `solve_linear_real` 99.7% |
| optimize, 16 states | `solve_linear_real` 91%, `solve_gramian` 4% |
| freq_response, 4 | complex LU 46%, `ss_transfer_s` 34% |
| freq_response, 64 | complex LU 88%, `ss_transfer_s` 12% |
| d2c_zoh, 64 states | real LU 67%, `matrix_logarithm` 16% |
| c2d_tustin, 64 states | real LU 69% |
| c2d_zoh, 64 states | `matrix_exponential` 76%, real LU 16% |
| lti_solve, 64 states | `ss_eval_deriv` 57% |
| poles and zeros, 64 | `linalg` eigenvalue routines 97-99% |

(The 4-state ISE profile also contains about 36% validation time.)

Opportunities, in suggested order:

1. **Replace the Kronecker Lyapunov/Stein solver.** `solve_gramian` builds a
   dense system with `(states + outputs)**2` unknowns, so time grows as the
   sixth power and storage as the fourth. A Schur-based (Bartels-Stewart)
   solver is cubic, and the Schur factorization can be shared by the forward
   and adjoint equations of the gradient.
2. **Use LAPACK in `solve_linear_real` and `solve_linear_complex`.** Their
   elimination loops traverse rows, against Fortran's column-major storage. A
   single scratch comparison on diagonally dominant random systems gave 5.16 s
   for the current loop and 0.020 s for `dgesv` at 1089 unknowns (the 32-state
   ISE system), and 50.2 s against 0.100 s at 2000 unknowns. At 289 unknowns,
   `dgesv` was not faster (first-call overhead included). The smaller gains
   expected for conversions and frequency response have not been measured.
3. **Reduce `A` to Hessenberg form once for frequency sweeps.** Each
   frequency currently repeats model validation, complex allocations and a
   dense cubic factorization. After one reduction, each solve is quadratic.
4. **Compute gradients only for accepted line-search points.** The optimizer
   requests a gradient on every trial, so rejected trials pay for an unused
   adjoint solve. The benchmark does not count rejected trials.
5. **Smaller items:** zero-order-hold conversions could use a higher-order
   Pade approximant (fewer squarings) and an inverse scaling method that avoids
   repeated explicit inverses. `lti_solve`, eigenvalue and
   transfer-coefficient cases offer comparatively little without changing
   integrators or `linalg`.

These are investigation leads; apart from the scratch LU comparison, no
optimization had been measured when they were written. The tables and profile
above describe the code before the changes below.

## Controls optimization results

All five opportunities were implemented:

1. The Kronecker Lyapunov/Stein solver is replaced by a Bartels-Stewart solver
   on a balanced real Schur form (`dtrsyl` for the continuous equation, block
   substitution for the discrete one). One factorization serves the stability
   check, cost and adjoint equations.
2. `solve_linear_real` and `solve_linear_complex` call `dgesv` and `zgesv`.
3. Frequency response arrays with more than two points reduce `A` to
   Hessenberg form once.
4. The optimizer computes gradients only for accepted line-search points.
5. The matrix exponential uses Higham's adaptive-degree Pade method, and the
   logarithm uses the complex Schur form without explicit inverses.

Same machine, compiler, preset and single run conditions as the baseline.
Times are microseconds per call. Rows not listed (poles, zeros, transfer
function cases and `lti_solve`) were not targeted and did not change beyond
run-to-run noise.

| Operation | 4 states | 16 states | 64 states |
| --- | ---: | ---: | ---: |
| freq_response (256 points) | 106.44 | 355.32 | 2892.08 |
| c2d_zoh | 2.42 | 23.57 | 292.08 |
| c2d_tustin | 1.63 | 7.39 | 110.35 |
| d2c_zoh | 12.51 | 173.91 | 4560.52 |
| d2c_tustin | 1.32 | 8.36 | 115.54 |

| Operation | 4 states | 8 states | 16 states | 32 states | 64 states |
| --- | ---: | ---: | ---: | ---: | ---: |
| ise | 11.08 | 26.24 | 95.63 | 368.05 | 1791.18 |
| ise_discrete | 11.75 | 27.64 | 103.10 | 413.31 | 2035.92 |
| gradient_step | 15.84 | 36.49 | 140.37 | 513.15 | 2491.47 |
| optimize | 296.61 | 775.83 | 3120.88 | 10627.47 | 52191.05 |
| optimize_disc | 337.87 | 857.21 | 3267.24 | 11709.72 | 59739.00 |

At 32 states, `ise` is about 14,000 times faster and `gradient_step` about
20,000 times faster. At 64 states, `freq_response` is about 18 times faster.
Result checksums match the baseline to the nine printed digits, except for the
4-state `optimize_disc` case (relative difference 2.4e-9).

### Accuracy trade-off

The Schur-based gramian is less accurate than the former Kronecker solve for
extremely stiff loops. In `integral_state_feedback_example`, the unweighted ISE
has no finite minimizer and the optimizer reaches gains near 1e6. There the ISE
had a relative error of about 1e-5 when checked against exact rational
arithmetic (a `numpy` reconstruction of the Kronecker method gave 5e-7). One
step of iterative refinement reduced the error only to a few times 1e-6 in a
`scipy` experiment, so it was not adopted. The optimizer also stops at
different gains in this example; their exact ISE differs by 1.4e-6 relative.
With a control weight the example's printed results are unchanged.

## NONLIN optimizer

The hand-written BFGS optimizer was then replaced by the BFGS solver of NONLIN.
The measurements in this section were made with v3.3.0; spectrum now requires
v3.3.2. The analytic cost and gradient are unchanged, and so is the time per
evaluation (`ise` and `gradient_step` differ only by run-to-run noise).

The wrapper in `spectrum_controls_tuning.f90` handles the following:

- The first BFGS step is the negative gradient, so the scale of the cost sets
  its length. The initial cost is scaled to `1e4`. This was first needed for an
  absolute curvature threshold that v3.3.1 removed, but it is still used:
  without it, problems without a control weight end at much higher ISE values.
  Problems with a control weight would do as well or better without it.
- The evaluation limit is only tested between line searches, so the cost
  callback enforces it.
- Unusable gains return a large finite cost. v3.3.1 also accepts an infinite
  cost, but that changes the line search path, and the multistate tuning test
  then failed to converge.
- Convergence is judged by the wrapper, and the solver is restarted from the
  best gains while the cost still decreases meaningfully.
- The state shared with the callbacks is `volatile`. Without it, GNU Fortran
  15.2.0 at `-O2` and `-O3` reused stale values after the solver returned.

A comparison on the `integral_state_feedback_example` plant and stable random
modal plants with 4, 8 and 16 states, at control weights 0, 0.01 and 1 and
budgets of 20, 100 and 2000 evaluations, showed:

- With a control weight and a budget of 100 or more, costs agree with the
  former optimizer to within about 3e-4 relative, and to about seven digits at
  2000 evaluations. Times are similar or shorter.
- With a budget of 20 evaluations, either optimizer may be ahead. The new one
  is often behind.
- Without a control weight there is no finite minimizer, and results differ
  widely. At 2000 evaluations the new optimizer reaches much lower ISE values,
  with large gains, on the example and the 4- and 16-state plants, but a higher
  one on the 8-state plant (0.61 against 0.54). At 100 evaluations it is better
  on the example and the 16-state plant and worse on the other two.

The `optimize` benchmark is limited to 20 evaluations, so its times describe a
fixed amount of work and its results differ from the former optimizer.

| Operation (microseconds) | 4 states | 16 states | 64 states |
| --- | ---: | ---: | ---: |
| optimize, before | 299.67 | 3179.50 | 51874.60 |
| optimize, NONLIN | 322.83 | 2737.89 | 41268.35 |
| optimize_disc, before | 344.69 | 3262.06 | 60352.70 |
| optimize_disc, NONLIN | 341.80 | 2873.56 | 49556.03 |

These times are from one run and should not be read as a speed-up: the two
optimizers follow different paths. In the example the unweighted ISE now ends
near 6e-4 instead of 6e-2; the accuracy figures in the previous section were
measured with the former optimizer. The weighted results are unchanged.

## Model fitting benchmarks

The `spectrum_modeling_benchmark` executable measures FRF model evaluation,
`fit_frf` and `siso_model_fit_least_squares`.

```powershell
cmake --preset gfortran-benchmark -DBUILD_TESTING=OFF
cmake --build build\gfortran-benchmark --target spectrum_modeling_benchmark
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:MKL_DYNAMIC = 'FALSE'
.\build\gfortran-benchmark\benchmarks\spectrum_modeling_benchmark.exe
.\build\gfortran-benchmark\benchmarks\spectrum_modeling_benchmark.exe `
  --profile fit_frf 4096 8 50
```

- `frf_eval` evaluates a receptance model at 256, 1024 or 4096 frequencies
  with 2, 4 or 8 modes.
- `fit_frf` fits the same models to a response with 1% noise, starting from
  the automatic estimate. Modes are spread from 50 to 450 Hz with 2% damping.
- `system_id` fits the natural frequency and damping ratio of an oscillator
  to one noisy chirp record of 256, 1024 or 4096 samples.
- Every fitted parameter must be within 5% of the true value.
- The `evaluations` column counts residual evaluations, including those used
  for finite-difference Jacobians.

### Performance changes

The first implementation used NONLIN v3.3.1's bounded dogleg solver with
finite-difference Jacobians. A fit took 900 to 4800 evaluations (about 15 to
600 ms), and the 4096-point cases returned inaccurate parameters. The changes
were:

- An analytic Jacobian for the FRF models, which needs no residual
  evaluations.
- Initial peaks ranked by prominence. Noise on a densely sampled resonance was
  previously mistaken for several modes, which caused the 4096-point failures.
- NONLIN v3.3.2, which fixes the Levenberg-Marquardt step norm for problems
  with more equations than unknowns. Unbounded fits now use that solver.
- Stall detection: a fit stops, and reports convergence, once the residual
  norm has not improved for 10 iterations. Noise in finite-difference
  Jacobians can otherwise keep the dogleg solver running to its evaluation
  limit.

Measured on 2027-01-01 on the shared, unpinned i7-4790K machine described
above, with GNU Fortran 15.2.0, static `RelWithDebInfo` and one thread. Times
are milliseconds per fit from single runs. "Dogleg" is v3.3.1 with the analytic
Jacobian and prominence ranking, but no stall detection.

| Operation | Points | Modes | Dogleg evals | Dogleg ms | Final evals | Final ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| fit_frf | 256 | 2 | 501 | 13.5 | 10 | 0.53 |
| fit_frf | 256 | 8 | 501 | 47.7 | 12 | 2.10 |
| fit_frf | 1024 | 2 | 500 | 66.8 | 10 | 2.13 |
| fit_frf | 1024 | 8 | 500 | 206 | 12 | 8.12 |
| fit_frf | 4096 | 2 | 501 | 207 | 10 | 8.19 |
| fit_frf | 4096 | 8 | 501 | 936 | 12 | 40.8 |
| system_id | 256 | 2 | 764 | 1924 | 34 | 102 |
| system_id | 1024 | 2 | 807 | 3766 | 39 | 192 |
| system_id | 4096 | 2 | 802 | 7006 | 37 | 307 |

Bounded fits still use the dogleg solver. Stall detection alone reduced its
evaluations to 24 to 175 for `fit_frf` and 376 to 537 for `system_id` on the
same data without bounds.

Evaluating a model takes 6 us (256 frequencies, 2 modes) to 238 us (4096
frequencies, 8 modes).

### Profile observations

These use the instrumentation described in [Profiling method](#profiling-method)
and have the same caveats.

- `fit_frf`, 4096 points and 8 modes: 54% of self ticks are in NONLIN's
  Levenberg-Marquardt routine (including inlined factorization), 26% in the
  Jacobian, and 16% in the model and residual evaluation.
- `system_id`, 1024 samples: nearly all time is integration. Most is in diffeq
  and the model equations; spectrum's input interpolation is 7%.

Possible further improvements, not implemented:

- Evaluate the system identification finite-difference columns in parallel.
  This requires the model equations to be thread-safe.
- Supply a stiffer or lower-accuracy integrator through `integrator` when the
  default tolerances are more than the data warrants.