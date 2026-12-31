## Frequency Response Functions

This folder estimates frequency responses from measured signals or by sweeping
an ODE/DAE model with harmonic forcing.

| Source | Module | Contents |
| --- | --- | --- |
| [spectrum_tf.f90](spectrum_tf.f90) | `spectrum_tf` | `siso_transfer_function` and `mimo_transfer_function`. |
| [spectrum_frequency_sweep.f90](spectrum_frequency_sweep.f90) | `spectrum_frequency_sweep` | `frf_sweep` and its settings and parameter types. |

The measured-signal estimates are built from the Welch [spectral estimators](../spectral/README.md),
so they take a [window](../core/README.md#windows) whose `size` sets the segment
length. An optional `nfft` zero-pads each segment.

### Model Frequency Sweep

`frf_sweep(model, omega, init, solver, settings, args, err)` solves at each
positive frequency in `omega` (rad/s), in monotonic order. The model callback
receives an `frf_sweep_parameters` object with its current `omega` through
diffeq's `args`; the callback must apply the forcing itself. Extend that type
to include additional parameters. The sweep updates a local copy, not the
caller's parameter object.

Each frequency starts at time zero with the previous solve's final state.
The first `transient_count` cycles are discarded; the next `cycle_count` cycles
are sampled uniformly for harmonic projection. At least three samples per
cycle are used even if `points_per_cycle` is set to two. The result is indexed
as `(frequency, state)` and uses `y(t) = real(response * exp(i*omega*t))`.
It is the output's complex amplitude, **not** normalized by the force.
The caller should choose enough transient cycles to reach the desired
steady state.

The default integrator is `tsitouras_54`; supply a compatible implicit solver
for mass-matrix models and DAEs. For a `ggl_container`, provide consistent
initial coordinates and velocities. The sweep recomputes its algebraic
multipliers at each frequency but does not project the physical state. The
caller is responsible for consistent initial conditions for other DAE models.
Each solver is restarted and its output buffer cleared for every frequency;
an event before the final requested sample is treated as a failed sweep.
With `err` present, failures return a `(0, 0)` result and a nonzero
`ode_callback_error`; otherwise they terminate execution.

#### Nonlinear Duffing oscillator example

[duffing_sweep_example.f90](../../examples/duffing_sweep_example.f90) sweeps
the hardening Duffing oscillator

$$
\ddot{x} + 0.08\dot{x} + x + x^3 = 0.3\cos(\omega t).
$$

It starts from rest and sweeps upward, then starts the downward sweep from the
final upward-sweep state. Each frequency uses the preceding final state, 100
transient cycles and five measurement cycles. The example calls `frf_sweep`
one frequency at a time: its result supplies the fundamental, while the
retained uniformly sampled solver output is projected onto `3*omega` to obtain
the third harmonic.

The plots show displacement amplitudes and phases in degrees for both
harmonics. The horizontal axis is the **excitation** frequency in rad/s; the
third harmonic itself is at three times that frequency. Phases use
`real(X_n*exp(i*n*omega*t))` and wrap at +/-180 degrees, so a phase wrap is not
necessarily a physical jump. Third-harmonic phase is less meaningful where its
amplitude is near zero. The two branches and their different jump frequencies
demonstrate hysteresis; these finite-duration sweeps do not trace unstable
solutions or guarantee steady state at every point.

Enable the CMake examples and build `duffing_sweep_example`. Run it with
gnuplot on the path to show an interactive plot, or provide a PNG output path:

```sh
cmake -S . -B build -DBUILD_SPECTRUM_EXAMPLES=ON
cmake --build build --target duffing_sweep_example
./build/examples/duffing_sweep_example duffing_sweep.png
```

![Duffing oscillator forward and reverse sweeps](../../images/duffing_sweep_example.png)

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
