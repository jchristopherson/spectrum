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

[psd_example.f90](../../examples/psd_example.f90) looks for structure hidden in
noise: two structural resonances and three weak shaft harmonics. It compares a
single periodogram of the whole record, which is sharp but scattered, with the
much smoother Welch estimate.

```fortran
long_window%size = size(x)
single = periodogram(long_window, x, fs)

short_window%size = 2048
welch = psd(short_window, x, fs)
```

```sh
psd_example psd.png
```

![Noisy time history above its periodogram and Welch PSD](../../images/psd_example_1.png)

#### Cross-Spectral Density

[csd_example.f90](../../examples/csd_example.f90) compares two sensors that see
the same vibration 3.9 ms apart, each with its own local interference. The cross
spectrum keeps what is shared, the coherence drops to zero at the local tones,
and the slope of the phase gives the delay.

```fortran
win%size = 1024
saa = psd(win, a, fs)
sbb = psd(win, b, fs)
sab = csd(win, a, b, fs)

coherence = abs(sab)**2 / (saa * sbb)
phase = atan2(aimag(sab), real(sab, real64))    ! 2 pi f tau for a delay tau
```

```sh
csd_example csd.png
```

![Time histories, cross-spectrum phase, coherence and spectra of two sensors](../../images/csd_example_1.png)

### Fourier Transforms

| Routine | Description |
| --- | --- |
| `rfft(x, n)` | Positive-frequency half of the transform of real data, optionally truncated or zero-padded to `n` points. |
| `irfft(x, n)` | Inverse of a one-sided transform, returning `n` samples. The bins are truncated or zero-padded to suit. |
| `stft(win, x)` | Short-time Fourier transform. |

Neither transform is normalized. Signals of different lengths can have the same
number of bins, so pass the original length to `irfft` to recover a signal:

```fortran
xf = rfft(x)
y = irfft(xf, size(x)) / size(x)
```

Without `n`, the length is chosen from the number of bins $M$: an odd $M$ gives
$2(M-1)$ samples, and an even $M$ gives $2M-1$ samples.

### Time-Frequency Analysis

`stft` transforms successive windowed segments of a signal, showing how its
frequency content changes with time. The returned `stft_result` contains:

- `stft`: a complex matrix of frequency bins by segments, scaled so that
  magnitudes are signal amplitudes.
- `offsets`: the one-based index of the first sample in each segment.

#### Spectrogram

[spectrogram_example.f90](../../examples/spectrogram_example.f90) analyzes a
synthetic street recording: a passing vehicle whose engine harmonics drop in
pitch (the Doppler effect), a warbling siren, bird-like chirps and two clicks.

```fortran
win%size = 512
z = stft(win, x)

level = abs(z%stft)
level = max(20.0d0 * log10(level / maxval(level) + tiny(1.0d0)), -60.0d0)
f = [(i * frequency_bin_width(fs, 512), i = 0, size(level, 1) - 1)]
s = (real(z%offsets - 1, real64) + 256.0d0) / fs    ! segment center times
```

```sh
spectrogram_example spectrogram.png
```

![Spectrogram showing a Doppler shift, siren, chirps and clicks](../../images/spectrogram_example_1.png)
