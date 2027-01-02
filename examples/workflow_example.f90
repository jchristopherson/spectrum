! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! An end-to-end engineering workflow: from a raw test signal to a working
! controller.
!
! The problem: a positioning stage rings badly when commanded to move, and we
! do not know its dynamics.  We can only send it a command u(t) and read its
! position from a sensor that is noisy and has an offset.
!
! Each stage feeds the next:
!
!   Stage                              Main routines           Result
!   ---------------------------------  ----------------------  --------------
!   1  Measure and condition           remove_mean, psd        clean data
!   2  Estimate the frequency          siso_transfer_function, first model
!      response and fit a model        fit_frf
!   3  Refine the model in the time    siso_model_fit_         final model
!      domain and validate it          least_squares
!   4  Build a state-space model and   state_space, determine_ model to
!      check its stability             local_stability         design with
!   5  Optimize a controller on the    controller_optimizer,   working
!      model; run it on the hardware   lti_solve, filter_diff  controller
!
! The "hardware" is simulated here so the example can run anywhere.  Treat it
! as a black box: the workflow only sends it commands and reads its sensor.
! Two things make the problem realistic:
!
!   * The stage has two resonances, but we only model one.  The controller is
!     therefore tested against dynamics that it was not designed for.
!   * Velocity is not measured.  It is estimated from the noisy position.
!
! Units: time in seconds, position in mm, and the command u in arbitrary
! "actuator units" (a steady u = 1 moves the stage about 1 mm).
!
! The figure is read as follows; the panel titles carry the stage numbers.
!
!   1. Measured spectrum          | 2. Frequency response and fit
!   3. Validation                 | 4. Poles of the model
!   5. The move on the hardware   | Controller command
!
! Usage: workflow_example              (opens an interactive plot)
!        workflow_example plot.png     (writes the plot to a PNG file)
!
! The program is laid out as three small modules (the hardware, the model
! equation, and the reference command) followed by the main program, where
! the five stages appear in order.
module workflow_hardware
    ! The simulated positioning stage.  Only the routines in this module know
    ! what is really inside it; the workflow sees commands and measurements.
    ! On a real project this module would be replaced by your data acquisition
    ! system, and nothing in the main program's analysis would need to change.
    use iso_fortran_env, only : real64
    use spectrum, only : state_space, discrete_state_space, c2d, &
        SPCTRM_DISCRETIZE_ZOH
    use example_support, only : uniform_noise
    implicit none
    private
    public :: stage_hardware
    public :: dt

    ! The data acquisition and the controller run at 1 kHz
    real(real64), parameter :: dt = 1.0d-3

    ! The stage itself is "continuous": it is stepped ten times per sample
    integer, parameter :: substeps = 10

    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: offset = 0.3d0       ! sensor offset [mm]
    real(real64), parameter :: noise = 4.0d-3       ! noise half-width [mm]

    type stage_hardware
        type(discrete_state_space) :: plant
        real(real64) :: x(4) = 0.0d0        ! true state, starts at rest
    contains
        procedure :: power_on
        procedure :: read_sensor
        procedure :: hold
        procedure :: run_test
    end type

contains
    ! Builds the "true" stage, which the analysis is not allowed to peek at.
    ! It has two lightly damped resonances (3% of critical damping): 20 Hz
    ! (dominant) and 90 Hz (weak, 3% of the static motion).  The states are
    ! the position and velocity of each mode and the position is their sum.
    ! c2d converts the differential equations into an exact update from one
    ! small time step to the next.
    subroutine power_on(this)
        class(stage_hardware), intent(inout) :: this

        real(real64) :: a(4,4), b(4,1), c(1,4), d(1,1)
        real(real64) :: w1, w2

        w1 = 2.0d0 * pi * 20.0d0
        w2 = 2.0d0 * pi * 90.0d0
        a = 0.0d0
        a(1,2) = 1.0d0
        a(2,1) = -w1**2
        a(2,2) = -2.0d0 * 0.03d0 * w1
        a(3,4) = 1.0d0
        a(4,3) = -w2**2
        a(4,4) = -2.0d0 * 0.03d0 * w2
        b(:,1) = [0.0d0, w1**2, 0.0d0, 3.0d-2 * w2**2]
        c(1,:) = [1.0d0, 0.0d0, 1.0d0, 0.0d0]
        d = 0.0d0
        this%plant = c2d(state_space(a, b, c, d), dt / substeps, &
            SPCTRM_DISCRETIZE_ZOH)
        this%x = 0.0d0
    end subroutine

    ! The measured position [mm]: truth plus offset and noise
    function read_sensor(this) result(y)
        class(stage_hardware), intent(in) :: this
        real(real64) :: y

        real(real64) :: v(1)

        v = uniform_noise(1)
        y = this%x(1) + this%x(3) + offset + noise * v(1)
    end function

    ! Advances one sample period with a command that ramps linearly from u0 to
    ! u1.  A digital controller holds its output, i.e. u0 = u1.
    subroutine hold(this, u0, u1)
        class(stage_hardware), intent(inout) :: this
        real(real64), intent(in) :: u0, u1

        real(real64) :: u
        integer :: i

        do i = 1, substeps
            u = u0 + (u1 - u0) * (i - 0.5d0) / substeps
            this%x = this%plant%evaluate_next_state([u], this%x)
        end do
    end subroutine

    ! Plays a command record into the stage, starting at rest, and records
    ! the sensor.
    function run_test(this, u) result(y)
        class(stage_hardware), intent(inout) :: this
        real(real64), intent(in) :: u(:)
        real(real64), allocatable :: y(:)

        integer :: i

        allocate(y(size(u)))
        this%x = 0.0d0
        do i = 1, size(u)
            y(i) = this%read_sensor()
            if (i < size(u)) call this%hold(u(i), u(i+1))
        end do
    end function
end module

! ******************************************************************************
module workflow_model
    ! The model we choose to describe the stage: one damped resonance,
    !
    !     y'' + 2 zeta wn y' + wn**2 y = A u(t)
    !
    ! with three unknown parameters [A, wn, zeta]: the input gain, the natural
    ! frequency (rad/s), and the damping ratio.  The static (DC) gain is
    ! A / wn**2.  fit_frf returns the parameters in this same order.
    !
    ! The routine has the usual diffeq ODE interface, with the state written
    ! as [y, y'].  The fitting routine passes the current parameter guess and
    ! the measured command through args.
    use iso_fortran_env, only : real64
    use spectrum, only : model_information
    implicit none
contains
    subroutine one_mode(t, y, dydt, args)
        real(real64), intent(in) :: t
        real(real64), intent(in) :: y(:)
        real(real64), intent(out) :: dydt(:)
        class(*), intent(in), optional :: args

        real(real64) :: u

        select type (args)
        class is (model_information)
            u = args%excitation%interpolate_value(t)
            dydt(1) = y(2)
            dydt(2) = args%model(1) * u - args%model(2)**2 * y(1) - &
                2.0d0 * args%model(3) * args%model(2) * y(2)
        class default
            error stop "model_information expected"
        end select
    end subroutine
end module

! ******************************************************************************
module workflow_reference
    ! The reference command used to simulate the designed closed loop.
    use iso_fortran_env, only : real64
    implicit none
contains
    subroutine unit_step(t, r, args)
        real(real64), intent(in) :: t
        real(real64), intent(out), dimension(:) :: r
        class(*), intent(in), optional :: args

        r = 1.0d0       ! a 1 mm move commanded at t = 0
    end subroutine
end module

! ******************************************************************************
program workflow_example
    use iso_fortran_env, only : int32, real64
    use spectrum, only : hann_window, psd, siso_transfer_function, &
        frequency_bin_width, remove_mean, fit_frf, &
        evaluate_receptance_frf_model, SPCTRM_RECEPTANCE_MODEL, &
        dynamic_system_measurement, regression_statistics, model_information, &
        linear_interpolator, siso_model_fit_least_squares, state_space, &
        determine_local_stability, SPCTRM_HYPERBOLIC_FIXED_POINT_SINK, &
        integral_state_feedback_controller, controller_optimizer, lti_solve, &
        filter_diff
    use diffeq, only : ode_container, runge_kutta_45
    use fplot_core
    use example_support
    use workflow_hardware
    use workflow_model
    use workflow_reference
    implicit none

    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)

    ! Stage 1: a 40 s swept sine from 0.5 Hz to 150 Hz.  The spectral
    ! estimates average over segments of 4096 samples, which gives a frequency
    ! resolution of 1000 / 4096 = 0.24 Hz.
    integer(int32), parameter :: nsweep = 40000
    integer(int32), parameter :: segment = 4096
    real(real64), parameter :: f_start = 0.5d0, f_stop = 150.0d0

    ! Stage 3: 1 s tests
    integer(int32), parameter :: ntest = 1000

    ! Stage 5: 50 samples at rest, then 0.35 s of motion
    integer(int32), parameter :: nrest = 50, nloop = 400
    real(real64), parameter :: filter_cutoff = 100.0d0      ! Hz

    type(stage_hardware) :: stage

    ! Stages 1 and 2
    real(real64), allocatable :: t_sweep(:), u_sweep(:), y_sweep(:)
    real(real64), allocatable :: y_rest(:)
    real(real64), allocatable :: f(:), output_psd(:), rest_psd(:), omega(:)
    real(real64), allocatable :: frf_model(:)
    complex(real64), allocatable :: frf(:), frf_fitted(:)
    logical, allocatable :: band(:)
    type(hann_window) :: window

    ! Stage 3
    type(dynamic_system_measurement) :: step_test(1)
    type(regression_statistics) :: stats(3)
    real(real64) :: p(3), p_frf(3), t_test(ntest)
    real(real64) :: u_check(ntest), y_check(ntest), y_predicted(ntest)
    real(real64) :: y_frf_predicted(ntest)

    ! Stage 4
    type(state_space) :: model
    real(real64) :: a(2,2), b(2,1), c(1,2), d(1,1)
    complex(real64) :: poles(2)
    integer(int32) :: flag

    ! Stage 5
    type(integral_state_feedback_controller) :: controller
    type(controller_optimizer) :: optimizer
    real(real64) :: cost, t_loop(nloop), y_loop(nloop), u_loop(nloop)
    real(real64) :: y_open(nloop), ise_open, ise_closed
    real(real64), allocatable :: design(:,:)
    logical :: converged

    integer :: i

    call seed_generator(2027)
    call stage%power_on()

    ! ========================================================================
    ! Stage 1: measure and condition
    ! ========================================================================
    ! To learn how the stage responds at each frequency, we must excite each
    ! frequency.  A swept sine ("chirp") does this one frequency at a time:
    ! the instantaneous frequency rises linearly from f_start to f_stop.
    t_sweep = [(dt * i, i = 0, nsweep - 1)]
    u_sweep = sin(2.0d0 * pi * (f_start * t_sweep + &
        0.5d0 * (f_stop - f_start) / t_sweep(nsweep) * t_sweep**2))
    y_sweep = stage%run_test(u_sweep)

    ! Remove the sensor offset.  No low-pass filter is applied: the estimators
    ! used below average out the noise, and filtering only one of the two
    ! signals would add a phase lag that the model would then have to explain.
    y_sweep = remove_mean(y_sweep)

    ! Before trusting the data, compare the spectrum of the response with that
    ! of the sensor while the stage sits still (zero command).  Where the two
    ! curves are far apart the measurement is mostly signal; where they meet
    ! it is mostly noise.  See panel 1.
    y_rest = stage%run_test(spread(0.0d0, 1, nsweep))
    y_rest = remove_mean(y_rest)
    window%size = segment
    output_psd = psd(window, y_sweep, 1.0d0 / dt)
    rest_psd = psd(window, y_rest, 1.0d0 / dt)
    ! The frequency, in Hz, of each point in the spectrum
    f = [(i * frequency_bin_width(1.0d0 / dt, segment), i = 0, &
        size(output_psd) - 1)]

    ! ========================================================================
    ! Stage 2: frequency response and modal fit
    ! ========================================================================
    ! The frequency response function (FRF) is the complex ratio of output to
    ! input at each frequency: its magnitude is the gain and its angle is the
    ! phase lag.  The default "H1" estimator is the right choice when, as
    ! here, the noise is on the output.
    frf = siso_transfer_function(window, u_sweep, y_sweep)

    ! Fit one mode over the band of interest only.  The data show a second,
    ! small resonance near 90 Hz.  We deliberately leave it out: a simple
    ! model is easier to design with, and stage 5 checks that ignoring it was
    ! safe.  fit_frf works in rad/s and finds its own starting guess from the
    ! resonant peak.  A "receptance" model is a force-to-displacement FRF.
    band = f >= 2.0d0 .and. f <= 60.0d0
    omega = 2.0d0 * pi * pack(f, band)
    frf_model = fit_frf(SPCTRM_RECEPTANCE_MODEL, 1, omega, pack(frf, band))
    frf_fitted = evaluate_receptance_frf_model(frf_model, 2.0d0 * pi * f)
    p_frf = frf_model

    ! ========================================================================
    ! Stage 3: refine in the time domain, then validate
    ! ========================================================================
    t_test = [(dt * i, i = 0, ntest - 1)]

    ! The frequency-domain fit is good, but it relied on spectral averaging.
    ! As a cross-check, fit the differential equation directly to samples in
    ! time, using a different kind of test: a pulse.  The fitting routine
    ! repeatedly simulates one_mode and adjusts [A, wn, zeta] until the
    ! simulation matches the measurement.  The stage is at rest for the first
    ! 0.1 s (100 samples), which gives the sensor offset.
    step_test(1)%t = t_test
    step_test(1)%input = merge(1.0d0, 0.0d0, &
        t_test >= 0.1d0 .and. t_test < 0.55d0)
    step_test(1)%output = stage%run_test(step_test(1)%input)
    step_test(1)%output = step_test(1)%output - &
        sum(step_test(1)%output(:100)) / 100.0d0

    ! Start from the frequency domain result, and keep the search within a
    ! factor of two of it.  The [0, 0] is the initial state: at rest.
    p = p_frf
    call siso_model_fit_least_squares(one_mode, step_test, [0.0d0, 0.0d0], &
        p, minp = 0.5d0 * p_frf, maxp = 2.0d0 * p_frf, stats = stats)

    ! A model that matches its own fitting data proves little.  Validate both
    ! models against a command that neither fit has seen: a mix of 7 Hz and
    ! 23 Hz sine waves.  See panel 3 and the "validation fit" printed below.
    u_check = 0.6d0 * sin(2.0d0 * pi * 7.0d0 * t_test) + &
        0.4d0 * sin(2.0d0 * pi * 23.0d0 * t_test)
    u_check(:100) = 0.0d0
    y_check = stage%run_test(u_check)
    y_check = y_check - sum(y_check(:100)) / 100.0d0
    y_predicted = simulate(p, t_test, u_check)
    y_frf_predicted = simulate(p_frf, t_test, u_check)

    ! ========================================================================
    ! Stage 4: state-space model and stability
    ! ========================================================================
    ! Rewrite the fitted equation in the form used for control design,
    !
    !     x' = a x + b u,   y = c x + d u,   with states x = [y; y']
    !
    !     a = [  0        1         ]   b = [ 0 ]   c = [1 0]   d = 0
    !         [ -wn**2   -2 zeta wn ]       [ A ]
    !
    ! Note that reshape() fills a matrix column by column.
    a = reshape([0.0d0, -p(2)**2, 1.0d0, -2.0d0 * p(3) * p(2)], [2, 2])
    b = reshape([0.0d0, p(1)], [2, 1])
    c = reshape([1.0d0, 0.0d0], [1, 2])
    d = 0.0d0
    model = state_space(a, b, c, d)

    ! Sanity check: a physical stage left alone must come to rest, so all
    ! poles (eigenvalues of a) must have negative real parts: a "sink".  A
    ! complex pair means it oscillates on the way.  See panel 4.
    flag = determine_local_stability(a, poles)

    ! ========================================================================
    ! Stage 5: design on the model, run on the hardware
    ! ========================================================================
    ! The controller is state feedback with integral action:
    !
    !     u = -K x - Ki xi,   xi' = y - r
    !
    ! K = [position gain, velocity gain] adds stiffness and damping.  xi is
    ! the accumulated error between the position y and the target r; it drives
    ! the steady-state error to zero.
    !
    ! The optimizer chooses the gains that minimize the integral of the
    ! squared error for a step in r.  On its own that would demand ever larger
    ! commands, so control_weight also penalizes how fast u changes.  Increase
    ! it for a gentler, slower response; decrease it for a faster, more
    ! aggressive one.  The starting gains only need to give a stable loop.
    controller = integral_state_feedback_controller( &
        reshape([0.0d0, 1.0d-2], [1, 2]), reshape([5.0d0], [1, 1]))
    optimizer%control_weight = 3.0d-5
    call optimizer%optimize(model, controller, cost, converged)

    ! The response that the model predicts for a 1 mm move; the columns are
    ! [t, u, y].
    design = lti_solve(controller%apply_to_state_space_plant(model), &
        unit_step, [(dt * i, i = 0, nloop - nrest - 1)], [0.0d0, 0.0d0, 0.0d0])

    ! The moment of truth: run the controller on the hardware, with its noise,
    ! offset, unmodeled 90 Hz resonance, and estimated velocity.  For
    ! comparison, also give the uncontrolled stage the same 1 mm command.
    ! Time zero is the instant of the move.  See the bottom two panels.
    t_loop = [(dt * (i - nrest - 1), i = 1, nloop)]
    call run_closed_loop(stage, controller, y_loop, u_loop)
    y_open = stage%run_test(merge(1.0d0, 0.0d0, t_loop >= 0.0d0))
    y_open = y_open - sum(y_open(:nrest)) / nrest

    ! Integral squared error after the move: smaller is better.  Expect the
    ! hardware to overshoot more than the model predicted.  The design assumed
    ! a perfect, instantaneous measurement of both states and no 90 Hz mode;
    ! in reality the filter and the sampling delay the feedback.  The loop is
    ! still stable and far better than no control, and the comparison shows
    ! how much margin is left before pushing the design harder.
    ise_open = sum((y_open(nrest+1:) - 1.0d0)**2) * dt
    ise_closed = sum((y_loop(nrest+1:) - 1.0d0)**2) * dt

    ! ========================================================================
    ! Report
    ! ========================================================================
    print "(A)", "Identified model       fn [Hz]    zeta     DC gain"
    print "(A, F11.3, F9.4, F10.4)", "Frequency domain  ", &
        p_frf(2) / (2.0d0 * pi), p_frf(3), p_frf(1) / p_frf(2)**2
    print "(A, F11.3, F9.4, F10.4)", "Time domain       ", &
        p(2) / (2.0d0 * pi), p(3), p(1) / p(2)**2
    print "(A, F11.3, F9.4, F10.4)", "Truth (20 Hz mode)", 20.0d0, 0.03d0, &
        1.0d0
    print "(A, F0.1, A, F0.1, A)", "Validation fit: frequency domain model ", &
        fit_percent(y_check, y_frf_predicted), "%, refined model ", &
        fit_percent(y_check, y_predicted), "%"
    print "(A, L1)", "Model is a stable sink: ", &
        flag == SPCTRM_HYPERBOLIC_FIXED_POINT_SINK
    print "(A, L1)", "Optimizer converged: ", converged
    print "(A, 2(ES11.3), A, ES11.3)", "Gains K =", controller%K, &
        "  Ki =", controller%Ki
    print "(A, F0.4, A, F0.4)", &
        "Integral squared error on the hardware: open loop ", ise_open, &
        ", closed loop ", ise_closed
    print "(A, F0.3, A)", "Peak position, open loop:   ", maxval(y_open), " mm"
    print "(A, F0.3, A)", "Peak position, closed loop: ", maxval(y_loop), " mm"
    print "(A, F0.3)", "Peak command, closed loop:  ", maxval(abs(u_loop))

    call make_figure()

contains
    ! Simulates the one-mode model, starting at rest.
    function simulate(params, t, u) result(y)
        real(real64), intent(in) :: params(3)
        real(real64), intent(in) :: t(:)
        real(real64), intent(in) :: u(:)
        real(real64), allocatable :: y(:)

        type(ode_container) :: ode
        type(runge_kutta_45) :: integrator
        type(model_information) :: info
        type(linear_interpolator), target :: excitation
        real(real64), allocatable :: solution(:,:)

        call excitation%initialize(t, u)
        info%model = params
        info%excitation => excitation
        ode%fcn => one_mode
        call integrator%set_relative_tolerance(1.0d-8)
        call integrator%set_absolute_tolerance(1.0d-10)
        call integrator%solve(ode, t, [0.0d0, 0.0d0], args = info)
        solution = integrator%get_solution()    ! columns are [t, y, y']
        y = solution(:,2)
    end function

    ! The digital controller, one sample at a time: read the sensor, estimate
    ! position and velocity, compute the command, and hold it for one period.
    ! This is the part you would port to the real-time target.  The estimate
    ! comes from filter_diff, a second-order low-pass filter that also returns
    ! the derivative.  Its cutoff is a trade-off: lower rejects more noise but
    ! delays the signal, and delay in a feedback loop erodes stability.
    subroutine run_closed_loop(hardware, ctrl, position, command)
        type(stage_hardware), intent(inout) :: hardware
        type(integral_state_feedback_controller), intent(in) :: ctrl
        real(real64), intent(out) :: position(:)
        real(real64), intent(out) :: command(:)

        real(real64) :: history(size(position)), zero, r, xi
        real(real64), allocatable :: estimate(:,:)
        integer :: k

        hardware%x = 0.0d0
        xi = 0.0d0
        zero = 0.0d0
        do k = 1, size(position)
            history(k) = hardware%read_sensor()

            ! Learn the sensor offset while the stage is at rest
            if (k <= nrest) then
                zero = zero + history(k) / nrest
                command(k) = 0.0d0
            else
                ! filter_diff is causal, so applying it to the samples seen so
                ! far gives exactly what a real-time filter would give.  The
                ! columns are the filtered position and its derivative.
                estimate = filter_diff(dt, history(:k) - zero, filter_cutoff)
                r = 1.0d0
                command(k) = -ctrl%K(1,1) * estimate(k,1) - &
                    ctrl%K(1,2) * estimate(k,2) - ctrl%Ki(1,1) * xi
                xi = xi + dt * (estimate(k,1) - r)
            end if

            call hardware%hold(command(k), command(k))
        end do

        position = history - zero
    end subroutine

    ! Goodness of fit: 100% is a perfect prediction, and 0% is no better than
    ! guessing the average value.  Sensor noise keeps it below 100%.
    pure function fit_percent(y, prediction) result(rst)
        real(real64), intent(in) :: y(:)
        real(real64), intent(in) :: prediction(:)
        real(real64) :: rst

        rst = 100.0d0 * (1.0d0 - norm2(y - prediction) / &
            norm2(y - sum(y) / size(y)))
    end function

    subroutine make_figure()
        type(multiplot) :: figure
        type(plot_2d) :: panel(6)
        logical, allocatable :: shown(:)

        call start_figure(figure, 3, 2, 1200)

        ! Removing the offset empties the 0 Hz bin, and the sweep stops at
        ! 150 Hz, so the FRF is only meaningful between those limits
        shown = f >= 1.0d0 .and. f <= 148.0d0

        call setup_panel(panel(1), "1. Measured spectrum (swept sine)", &
            "Frequency [Hz]", "PSD [dB re 1 mm^2/Hz]", &
            x_limits = [0.0d0, 180.0d0], show_legend = .true.)
        call panel(1)%push(f, 10.0d0 * log10(output_psd), lw = 2.0, &
            name = "Response")
        call panel(1)%push(f, 10.0d0 * log10(rest_psd), lw = 1.0, &
            name = "Sensor at rest")

        call setup_panel(panel(2), "2. Frequency response and one-mode fit", &
            "Frequency [Hz]", "Magnitude [dB re 1 mm/unit]", &
            x_limits = [0.0d0, 150.0d0], y_limits = [-60.0d0, 30.0d0], &
            show_legend = .true.)
        call panel(2)%push(pack(f, shown), &
            20.0d0 * log10(abs(pack(frf, shown))), lw = 3.0, name = "Measured")
        call push_dashed(panel(2), pack(f, shown), &
            20.0d0 * log10(abs(pack(frf_fitted, shown))), &
            "Fitted (2-60 Hz)", CLR_BLACK)

        call setup_panel(panel(3), "3. Validation on an unseen command", &
            "Time [s]", "Position [mm]", x_limits = [0.0d0, 1.0d0], &
            y_limits = [-3.0d0, 4.5d0], show_legend = .true.)
        call panel(3)%push(t_test, y_check, lw = 3.0, name = "Measured")
        call push_dashed(panel(3), t_test, y_predicted, "Model", CLR_BLACK)

        call setup_panel(panel(4), "5. A 1 mm move on the hardware", &
            "Time [s]", "Position [mm]", x_limits = [-0.05d0, 0.35d0], &
            y_limits = [-0.2d0, 2.8d0], show_legend = .true.)
        call panel(4)%push(t_loop, y_open, lw = 2.0, name = "Open loop")
        call panel(4)%push(t_loop, y_loop, lw = 3.0, name = "Closed loop")
        call push_dashed(panel(4), design(:,1), design(:,3), &
            "Model prediction", CLR_BLACK)

        call setup_panel(panel(5), "Controller command", "Time [s]", "u", &
            x_limits = [-0.05d0, 0.35d0], y_limits = [0.0d0, 1.8d0], &
            show_legend = .true.)
        call panel(5)%push(t_loop, u_loop, lw = 2.0, name = "Hardware")
        call push_dashed(panel(5), design(:,1), design(:,2), &
            "Model prediction", CLR_BLACK)

        call setup_panel(panel(6), "4. Poles of the identified model", &
            "Real [rad/s]", "Imaginary [rad/s]", &
            x_limits = [-10.0d0, 2.0d0], y_limits = [-150.0d0, 150.0d0])
        call push_points(panel(6), real(poles, real64), aimag(poles), &
            "Poles", CLR_BLUE)

        ! Panels are placed column by column
        call figure%set(1, 1, panel(1))
        call figure%set(2, 1, panel(3))
        call figure%set(3, 1, panel(4))
        call figure%set(1, 2, panel(2))
        call figure%set(2, 2, panel(6))
        call figure%set(3, 2, panel(5))
        call finish_figure(figure)
    end subroutine
end program
