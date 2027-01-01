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