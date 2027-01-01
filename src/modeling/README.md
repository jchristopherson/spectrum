## Model Fitting

These routines estimate the parameters of dynamic system models from measured
data. They are available through `use spectrum`.

| Module | Contents |
| --- | --- |
| [spectrum_frf_fit.f90](spectrum_frf_fit.f90) | Modal models of receptance and accelerance frequency response functions, and `fit_frf`. |
| [spectrum_system_id.f90](spectrum_system_id.f90) | `siso_model_fit_least_squares`, which fits differential equation models to time histories. |
| [spectrum_regression.f90](spectrum_regression.f90) | The shared least-squares driver, solver settings, and fit statistics. |

The solvers come from [NONLIN](https://github.com/jchristopherson/nonlin).
Fits without bounds use its Levenberg-Marquardt solver; fits with bounds use
its trust-region (dogleg) solver. Either stops once the residual norm no longer
improves.

### Fitting a Frequency Response Function
A lightly damped structure with $n$ modes is modeled as

$$ H(\omega) = \sum_{i=1}^{n} \frac{A_i}{\omega_{n,i}^2 - \omega^2 +
2 j \zeta_i \omega_{n,i} \omega} $$

for receptance (displacement per force). The accelerance model is $-\omega^2$
times this. `fit_frf` returns the parameters as
$[A_1, \omega_{n,1}, \zeta_1, A_2, \ldots]$. The frequencies supplied to it,
and the natural frequencies it returns, are in radians per second.

```fortran
use spectrum
real(real64), allocatable :: omega(:), model(:)
complex(real64), allocatable :: measured(:), fitted(:)
type(regression_statistics) :: stats(9)     ! 3 parameters for each mode

! ... load omega [rad/s] and the measured complex FRF ...

model = fit_frf(SPCTRM_RECEPTANCE_MODEL, 3, omega, measured, stats = stats)
fitted = evaluate_receptance_frf_model(model, omega)
```

The initial estimate is taken from the resonant peaks, so usually only the
number of modes is needed. Optional arguments provide an initial estimate
(`init`), bounds (`minp`, `maxp`), solver settings (`controls`), convergence
information (`info`), and the confidence level (`alpha`).

[frf_fit_example.f90](../../examples/frf_fit_example.f90) fits three modes to
the simulated, noisy response of a three-mass system. It also compares the
fitted natural frequencies with the exact ones.

```text
Mode   Fitted [Hz]  95% CI [Hz]   Exact [Hz]   Damping ratio
   1      232.9281       0.0047     232.9225         0.00147
   2      749.6355       0.0211     749.6189         0.00470
   3      923.5779       0.0253     923.5669         0.00579
```

![Measured and fitted receptance FRF](../../images/frf_fit_example.png)

### System Identification
`siso_model_fit_least_squares` fits the parameters of any model that can be
written as a system of first-order differential equations. It integrates the
equations with each trial parameter set and minimizes the difference from the
measured output, over as many records as you supply.

The equations receive a `model_information` object through `args`. It holds the
current parameters (`model`), the measured input, which can be sampled at any
time (`excitation`), and your own data, if any (`user_info`).

```fortran
subroutine oscillator(t, y, dydt, args)
    real(real64), intent(in) :: t
    real(real64), intent(in) :: y(:)
    real(real64), intent(out) :: dydt(:)
    class(*), intent(in), optional :: args

    select type (args)
    class is (model_information)
        associate (wn => args%model(1), zeta => args%model(2))
            dydt(1) = y(2)
            dydt(2) = args%excitation%interpolate_value(t) - &
                2.0d0 * zeta * wn * y(2) - wn**2 * y(1)
        end associate
    end select
end subroutine
```

Each record holds its sample times, input, and measured output. The fit needs
the records, the initial state, and a starting guess, which it overwrites with
the result.

```fortran
type(dynamic_system_measurement) :: records(2)
type(regression_statistics) :: stats(2)
real(real64) :: p(2), initial_state(2)

! ... fill records(i)%t, records(i)%input and records(i)%output ...

initial_state = 0.0d0
p = [2.5d2, 1.0d-1]         ! initial guess for [wn, zeta]
call siso_model_fit_least_squares(oscillator, records, initial_state, p, &
    minp = [1.0d2, 1.0d-3], maxp = [5.0d2, 5.0d-1], stats = stats)
```

Pass a matrix with one row per record in place of `initial_state` if the
records start from different states. Further optional arguments select the
integrator (`integrator`) and the compared state (`ind`), weight the samples
(`weights`), and add equations the model must satisfy (`xc`, `yc`,
`constraints`).

[system_id_example.f90](../../examples/system_id_example.f90) identifies an
oscillator from a noisy step test and a noisy chirp test at the same time.

```text
Parameter          Actual      Fitted    95% CI (+/-)
wn [rad/s]      300.0000    300.0065        0.0291
zeta             0.05000     0.04998       0.00010
```

![Measured and fitted time histories](../../images/system_id_example.png)

### Running the Examples
Configure with `-DBUILD_SPECTRUM_EXAMPLES=ON`. Each example opens a plot
window, or writes a PNG if given a file name:

```text
frf_fit_example frf_fit.png
system_id_example system_id.png
```

Use a relative path or forward slashes in the file name.

### Tips
* Give a starting guess and bounds for system identification. Like any local
  optimizer, it can settle on the wrong minimum from a poor start.
* If you set `controls%finite_difference_step` for system identification, avoid
  very small values. The integrator's step selection makes the response
  slightly discontinuous in the parameters, so the default is `1e-4`.
* Check `info`, and compare the fitted model with the data, before relying on a
  result.
