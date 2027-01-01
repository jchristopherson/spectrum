## Controls

Continuous and discrete linear time-invariant (LTI) models, simulation, and
controller tuning. Everything here is available through `use spectrum`.

| Module | Contents |
| --- | --- |
| [spectrum_controls](spectrum_controls.f90) | `state_space`, `transfer_function` and `lti_solve`. |
| [spectrum_discrete_controls](spectrum_discrete_controls.f90) | `discrete_state_space`, `discrete_transfer_function`, `c2d`, `d2c` and `try_d2c`. |
| [spectrum_controls_tuning](spectrum_controls_tuning.f90) | `integral_state_feedback_controller` and `controller_optimizer`. |
| [spectrum_controls_core](spectrum_controls_core.f90) | Internal polynomial and matrix routines. |

Invalid input to these routines stops the program with an `error stop` message.

## Models

### Continuous time
`state_space` represents

$$ \dot{x} = Ax + Bu, \qquad y = Cx + Du. $$

It can be built from the four matrices, from the mass, damping and stiffness of
a second-order system (scalar or matrix), or as the closed loop of a plant under
PID control. Methods include `evaluate_derivatives`, `evaluate_output`,
`poles`, `zeros`, `evaluate_transfer_function` and `to_transfer_function`.

`transfer_function` represents $H(s) = N(s)/D(s)$. The `numerator` and
`denominator` coefficient arrays are in **ascending** powers of $s$. Transfer
functions can be multiplied, evaluated at $s$ or at an angular frequency, and
converted with `to_ccf_state_space` or `to_ocf_state_space` (controllable or
observable canonical form).

`lti_solve` integrates a state-space model with a user-supplied excitation
routine. The result holds time in the first column followed by one column per
output. The default integrator is an explicit Runge-Kutta method. For stiff
systems, such as loops with very high gains, pass an implicit integrator
through the `solver` argument.

### Discrete time
`discrete_state_space` represents

$$ x_{k+1} = Ax_k + Bu_k, \qquad y_k = Cx_k + Du_k, $$

and `discrete_transfer_function` represents a rational function of $z^{-1}$,
with coefficients in ascending powers of $z^{-1}$. Poles and zeros are returned
in the $z$ plane, and `evaluate` takes an angular frequency in rad/s.

`c2d` discretizes a continuous model using `SPCTRM_DISCRETIZE_ZOH` (zero-order
hold, the default) or `SPCTRM_DISCRETIZE_TUSTIN` (bilinear transform). `d2c`
reverses the conversion. The zero-order hold inverse requires that $A_d$ has no
eigenvalues on the nonpositive real axis; use `try_d2c` to test for success
without stopping the program.

## Controller tuning
`integral_state_feedback_controller` applies

$$ u = -Kx - K_i \xi, \qquad \dot{\xi} = y - r $$

to a continuous or discrete plant. It reports closed-loop stability, computes
the integral squared error (ISE) of the unit-step response without simulating,
and builds the augmented closed-loop model.

`controller_optimizer` minimizes the ISE over $K$ and $K_i$ with the BFGS solver
of [NONLIN](https://github.com/jchristopherson/nonlin) and an analytic
gradient. The starting gains must stabilize the loop. The ISE
alone can favor arbitrarily large gains; a positive `control_weight` adds a
penalty on the rate of change of $u$ to keep them practical.

## Examples
Build the examples with `BUILD_SPECTRUM_EXAMPLES=ON`. Each one opens interactive
plot windows when run without arguments, or writes PNG files when given output
paths. Use forward slashes in those paths. The plots require gnuplot.

### PID control
[pid_control_example](../../examples/pid_control_example.f90) closes a PID loop
with a filtered derivative around a mass-spring-damper, tracks a square wave,
and computes the closed-loop poles, zeros and frequency response. The gains
place the poles at -1400, -1600, -2200 and -3200 rad/s.

```fortran
plant = state_space(m, b, k)
plant%C = reshape([k * X, 0.0d0], [1, 2])
mdl = state_space(Kp, Ki, Kd, tau, plant)
sol = lti_solve(mdl, command_signal, [0.0d0, tmax], ic)
```

```sh
pid_control_example response.png bode.png
```

![Closed-loop output and square-wave command](../../images/pid_control_example_1.png)

![Closed-loop Bode magnitude and phase](../../images/pid_control_example_1_bode.png)

### Discrete models
[discrete_controls_example](../../examples/discrete_controls_example.f90)
discretizes a mass-spring-damper using both methods, converts to transfer
function form and back, and compares step and frequency responses with the
continuous system.

```fortran
zoh = c2d(continuous, ts, SPCTRM_DISCRETIZE_ZOH)
tustin = c2d(continuous, ts, SPCTRM_DISCRETIZE_TUSTIN)
tf_zoh = zoh%to_transfer_function()
recovered = d2c(zoh, SPCTRM_DISCRETIZE_ZOH)
```

```sh
discrete_controls_example discrete.png
```

![Discrete step response, frequency response, poles and zeros](../../images/discrete_controls_example.png)

### Integral state feedback
[integral_state_feedback_example](../../examples/integral_state_feedback_example.f90)
optimizes the gains for a second-order plant, first for the ISE alone and then
with `control_weight = 1`.

```fortran
ctrl = integral_state_feedback_controller(K, Ki)
call opt%optimize(plant, ctrl, fout)
mdl1 = ctrl%apply_to_state_space_plant(plant)
```

The ISE-only design has very large gains and a large initial control effort, and
the resulting stiff loop is simulated with a Rosenbrock integrator. Weighting the
control rate gives a much gentler input at the cost of a slower rise.

```sh
integral_state_feedback_example feedback.png
```

![Integral state feedback output and control effort](../../images/integral_state_feedback_example.png)
