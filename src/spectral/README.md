## Spectral Analysis

This folder contains the spectral estimators and the real-signal Fourier
transforms. All are available through `use spectrum`.

| Source | Module | Contents |
| --- | --- | --- |
| [spectrum_periodogram.f90](spectrum_periodogram.f90) | `spectrum_periodogram` | Welch power and cross-spectral density estimates and single-segment periodograms. |
| [spectrum_fft.f90](spectrum_fft.f90) | `spectrum_fft` | Real forward and inverse transforms and the short-time Fourier transform. |

The complex transforms `fft` and `ifft` are described with
[FFTPACK](../fftpack/README.md).

### Spectral Estimators

| Routine | Result |
| --- | --- |
| `periodogram(win, x, fs, nfft)` | Power spectrum of a single segment. `win%size` must equal `size(x)`. |
| `cross_periodogram(win, x, y, fs, nfft)` | Complex cross spectrum of a single pair of segments. |
| `psd(win, x, fs, nfft)` | Welch power spectral density: the average periodogram of overlapping segments. |
| `csd(win, x, y, fs, nfft)` | Welch cross-spectral density, the average of $X Y^{*}$. |

Each returns one-sided results with `compute_transform_length(nfft)` bins, where
`nfft` defaults to the window size and must not be smaller than it. Bin $k$
(one-based) is at $(k - 1) \Delta f$, with $\Delta f$ given by
`frequency_bin_width(fs, nfft)`.

Welch's method splits the signal into $K$ segments with about 50% overlap and
averages them:

$$
P_k = \frac{1}{K} \sum_{i=1}^{K} \left| X_{k,i} \right|^2,
$$

where $X_{k,i}$ is the transform of windowed segment $i$, corrected for the
window's gain. For even segment lengths, a sinusoid of amplitude $A$ centered on
a bin produces a value of $A^2$ there. Supplying `fs` additionally divides by
$\Delta f$ to give a density; omit it to read amplitudes directly.

#### Power Spectral Density

[psd_example.f90](../../examples/psd_example.f90) analyzes 1.5 V at 50 Hz plus
0.75 V at 250 Hz, sampled at 2048 Hz. The peaks are $1.5^2 = 2.25$ and
$0.75^2 \approx 0.56$.

```fortran
win%size = winsize
pwr = psd(win, x)

df = frequency_bin_width(sample_rate, winsize)
freq = [(df * i, i = 0, size(pwr) - 1)]
```

![Power spectrum with two peaks](../../images/psd_example_1.png)

#### Cross-Spectral Density

[csd_example.f90](../../examples/csd_example.f90) compares two signals that both
contain 50 Hz and 250 Hz components. The magnitude of the cross spectrum
highlights shared frequencies, and the complex result retains their relative
phase.

```fortran
win%size = winsize
xfrm = abs(csd(win, x, y))
```

![Cross-spectrum magnitude](../../images/csd_example_1.png)

### Fourier Transforms

| Routine | Description |
| --- | --- |
| `rfft(x, n)` | Positive-frequency half of the transform of real data, optionally truncated or zero-padded to `n` points. |
| `irfft(x, n)` | Inverse of a one-sided transform. `n` truncates or pads the **input bins**, not the output. |
| `stft(win, x)` | Short-time Fourier transform. |

Neither transform is normalized. `irfft` infers the signal length from the
number of bins $M$: an odd $M$ gives $2(M-1)$ samples, and an even $M$ gives
$2M-1$ samples. Therefore `irfft(rfft(x)) / size(x)` recovers `x` when
`size(x)` is a multiple of 4, or is 3 more than a multiple of 4. Other lengths
do not round-trip.

```fortran
xf = rfft(x)
y = irfft(xf) / size(x)
```

### Time-Frequency Analysis

`stft` transforms successive windowed segments of a signal, showing how its
frequency content changes with time. The returned `stft_result` contains:

- `stft`: a complex matrix of frequency bins by segments, scaled so that
  magnitudes are signal amplitudes.
- `offsets`: the one-based index of the first sample in each segment.

#### Spectrogram

[spectrogram_example.f90](../../examples/spectrogram_example.f90) analyzes an
exponential chirp that sweeps from 100 Hz to 1000 Hz over 50 seconds.

```fortran
win%size = window_size
z = stft(win, x)

mag = abs(z%stft)
df = frequency_bin_width(fs, window_size)
segment_time = real(z%offsets - 1, real64) / fs     ! segment start times
```

![Spectrogram of an exponential chirp](../../images/spectrogram_example_1.png)
