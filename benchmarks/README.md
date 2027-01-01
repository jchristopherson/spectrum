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