## Frequency Response Functions

This folder estimates the transfer (frequency response) functions of linear
systems from measured input and output signals.

| Source | Module | Contents |
| --- | --- | --- |
| [spectrum_tf.f90](spectrum_tf.f90) | `spectrum_tf` | `siso_transfer_function` and `mimo_transfer_function`. |

The estimates are built from the Welch [spectral estimators](../spectral/README.md),
so they take a [window](../core/README.md#windows) whose `size` sets the segment
length. An optional `nfft` zero-pads each segment.

### Estimators

With input $x$, output $y$, auto-spectra $S_{xx}$ and $S_{yy}$, and the cross
spectra $S_{yx}$ (the average of $Y X^{*}$) and $S_{xy}$ (the average of
$X Y^{*}$):

$$
H_1 = \frac{S_{yx}}{S_{xx}}, \qquad H_2 = \frac{S_{yy}}{S_{xy}}.
$$

| Flag | Best suited to |
| --- | --- |
| `SPCTRM_H1_ESTIMATOR` (default) | Noise on the output that is uncorrelated with the input. |
| `SPCTRM_H2_ESTIMATOR` | Noise on the input that is uncorrelated with the output. |

### Single-Input, Single-Output

`siso_transfer_function(win, x, y, etype, nfft)` takes the input `x` and output
`y`, and returns one complex value per frequency bin.

[siso_tf_example.f90](../../examples/siso_tf_example.f90) reads the chirp
response of a lightly damped second-order system from
[chirp.csv](../../files/chirp.csv) and compares the estimate with the
analytical model. It also uses
[fortran-csv-module](https://github.com/jacobwilliams/fortran-csv-module). Run
it from the repository root so the relative data path resolves.

```fortran
win%size = winsize
tf = siso_transfer_function(win, y, x)     ! here y is the input, x the output

df = frequency_bin_width(fs, winsize)
freq = [(df * i, i = 0, size(tf) - 1)]
mag = 20.0d0 * log10(abs(tf))
phase = atan2(aimag(tf), real(tf))
call unwrap(phase, pi / 2.0d0)
```

![Measured response time history](../../images/siso_tf_example_time_history.png)
![Estimated and analytical Bode plots](../../images/siso_tf_example_bode.png)

### Multiple-Input, Multiple-Output

`mimo_transfer_function(win, x, y, etype, nfft)` takes matrices with one channel
per column. The result is indexed as `(output, input, frequency)`.

[mimo_tf_example.f90](../../examples/mimo_tf_example.f90) drives a coupled
two-input, two-output system with independent broadband inputs. Each of the four
paths is a different first-order filter, so the estimates can be checked against
known responses.

```fortran
win%size = winsize
tf = mimo_transfer_function(win, x, y)

df = frequency_bin_width(fs, winsize)
freq = [(df * i, i = 0, size(tf, 3) - 1)]
expected(j, i, :) = filter_frequency_response(b(:, j, i), a(:, j, i), freq, fs)
```

![Estimated and known responses for the four paths](../../images/mimo_coupled_response.png)

Each input-output pair is estimated independently; the full input
cross-spectral matrix is not inverted. Use inputs that are uncorrelated with one
another, and records long enough to average many segments. Correlated inputs
will bias the estimates.

The example prints the relative RMS error of each path. It opens an interactive
plot by default, or saves a PNG if given a file name:

```sh
mimo_tf_example response.png
```
