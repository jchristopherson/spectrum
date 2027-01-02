## Frequency Response Functions

This folder provides frequency-response estimators for measured signals and
solvers for matrix-defined or time-domain models.

| Source | Module | Contents |
| --- | --- | --- |
| [spectrum_tf.f90](spectrum_tf.f90) | `spectrum_tf` | `siso_transfer_function` and `mimo_transfer_function`. |
| [spectrum_frequency_response.f90](spectrum_frequency_response.f90) | `spectrum_frequency_response` | `linear_frf` for matrix-defined linear systems. |
| [spectrum_frequency_sweep.f90](spectrum_frequency_sweep.f90) | `spectrum_frequency_sweep` | `frf_sweep` and its settings and parameter types. |

### Measured-Signal Estimators

The measured-signal estimators use Welch [spectral estimators](../spectral/README.md)
and a [window](../core/README.md#windows) whose `size` sets the segment length.
An optional `nfft` zero-pads each segment.

With input $x$, output $y$, auto-spectra $S_{xx}$ and $S_{yy}$, and cross spectra
$S_{yx}$ (the average of $Y X^{*}$) and $S_{xy}$ (the average of $X Y^{*}$):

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

[siso_tf_example.f90](../../examples/siso_tf_example.f90) shakes a simulated
structure with three resonances using random noise, and measures the response
with a noisy sensor. The H1 and H2 estimates are compared with the exact
response. The coherence shows where the estimates can be trusted, and the
Nyquist plot turns each resonance into a loop.

```fortran
win%size = segment
h1 = siso_transfer_function(win, x, y, SPCTRM_H1_ESTIMATOR)
h2 = siso_transfer_function(win, x, y, SPCTRM_H2_ESTIMATOR)

! 1 for a noise-free linear system, lower where noise dominates.
coherence = abs(csd(win, x, y))**2 / (psd(win, x) * psd(win, y))
```

![Magnitude, phase, coherence and Nyquist plots](../../images/siso_tf_example.png)

The noise is on the output, so H1 follows the exact response closely, while H2
is biased upwards wherever the response is weak. It opens an interactive plot
by default, or saves a PNG if given a file name:

```sh
siso_tf_example response.png
```

### Multiple-Input, Multiple-Output

`mimo_transfer_function(win, x, y, etype, nfft)` takes matrices with one channel
per column. The result is indexed as `(output, input, frequency)`.

[mimo_tf_example.f90](../../examples/mimo_tf_example.f90) shakes a simulated
structure with three modes at two points at once, using independent random
forces, and measures its motion at two points. All paths share the resonance
frequencies, but each has its own anti-resonances. The exact responses are
known, so the estimates can be checked.

```fortran
win%size = segment
tf = mimo_transfer_function(win, x, y)     ! (output, input, frequency)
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

### Matrix-Defined Linear Systems

`linear_frf(mass, damp, stiff, omega, frc, ranks, args)` solves

$$
\left(K - \omega^2 M + i\omega C\right)H(\omega) = F(\omega)
$$

at each frequency. The matrices are real and need not be symmetric. `omega` is
in rad/s; the returned array is indexed as `(frequency, degree of freedom)` and
contains the response to the supplied force. The optional `ranks` array reports
the numerical rank of each dynamic stiffness matrix. Rank-deficient systems
are solved in the least-squares sense. Invalid dimensions, non-finite inputs or
results, an unassociated forcing callback, or a failed LAPACK call terminate
execution with an error.

[linear_frf_example.f90](../../examples/linear_frf_example.f90) analyzes two
coupled masses (`m = [1, 0.7]`) connected to ground and to each other by springs.
The stiffness and damping matrices are

$$
K = \begin{bmatrix}28 & -8 \\ -8 & 13\end{bmatrix}, \qquad
C = \begin{bmatrix}0.20 & -0.08 \\ -0.08 & 0.18\end{bmatrix}.
$$

A unit harmonic force is applied to the first degree of freedom; the example
plots the magnitude and phase of both displacements. The two resonances make
the coupling and the different modal participation of each mass visible.

![Magnitude and phase of both responses in a coupled two-degree-of-freedom FRF](../../images/linear_frf_example.png)

Build the CMake example and run it with gnuplot on the path. It opens an
interactive plot by default or saves a PNG when given an output path:

```sh
cmake -S . -B build -DBUILD_SPECTRUM_EXAMPLES=ON
cmake --build build --target linear_frf_example
./build/examples/linear_frf_example response.png
```

For multiple degrees of freedom, the forcing callback fills one force value per
degree of freedom at each frequency.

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
