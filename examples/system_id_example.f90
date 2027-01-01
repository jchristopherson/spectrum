! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! System identification: estimating the parameters of a differential equation
! from measured time histories.
!
! The system is a second-order oscillator driven by a force per unit mass f(t):
!
!   x'' + 2 zeta wn x' + wn**2 x = f(t)
!
! We want to find the natural frequency wn and damping ratio zeta.  Two tests
! are "measured": a step input and a swept sine (chirp) input.  Noise is added
! to the response.  siso_model_fit_least_squares integrates the differential
! equation with each trial [wn, zeta], compares the result with both records,
! and adjusts the parameters until the differences are as small as possible.
!
! Usage: system_id_example              (opens an interactive plot)
!        system_id_example plot.png     (writes the plot to a PNG file)
module system_id_example_model
    use iso_fortran_env, only : real64
    use spectrum, only : model_information
    implicit none

contains
    ! The model is written as a first-order system for the integrator, with
    ! state y = [x, x'].  The routine has the usual diffeq ODE interface; the
    ! fitting routine passes a model_information object through args, which
    ! holds the current parameter estimate and the measured input.
    subroutine oscillator(t, y, dydt, args)
        real(real64), intent(in) :: t
        real(real64), intent(in) :: y(:)
        real(real64), intent(out) :: dydt(:)
        class(*), intent(in), optional :: args

        real(real64) :: wn, zeta, f

        select type (args)
        class is (model_information)
            wn = args%model(1)      ! parameter order matches the p array
            zeta = args%model(2)
            ! Linear interpolation of the measured input at any time t
            f = args%excitation%interpolate_value(t)
        class default
            error stop "model_information expected"
        end select

        dydt(1) = y(2)
        dydt(2) = f - 2.0d0 * zeta * wn * y(2) - wn**2 * y(1)
    end subroutine
end module

program system_id_example
    use iso_fortran_env, only : real64
    use spectrum, only : dynamic_system_measurement, regression_statistics, &
        model_information, linear_interpolator, siso_model_fit_least_squares
    use system_id_example_model, only : oscillator
    use diffeq, only : ode_container, runge_kutta_45
    use fplot_core
    implicit none

    ! Sampling: 1000 points at 1 kHz
    integer, parameter :: npts = 1000
    real(real64), parameter :: dt = 1.0d-3
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)

    ! The values used to generate the data, which the fit should recover
    real(real64), parameter :: wn_true = 3.0d2      ! rad/s
    real(real64), parameter :: zeta_true = 5.0d-2
    real(real64), parameter :: noise = 5.0d-3       ! noise std. deviation

    type(dynamic_system_measurement) :: records(2)
    type(regression_statistics) :: stats(2)
    real(real64) :: t(npts), p(2), ic(2)
    real(real64), allocatable :: fit1(:), fit2(:)

    ! Plotting
    type(multiplot) :: plt
    type(plot_2d) :: panel(2)
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd
    character(len = 512) :: output_file
    character(len = 24) :: titles(2)
    integer :: i, status, seed_size
    integer, allocatable :: seed(:)

    if (command_argument_count() > 1) &
        error stop "Usage: system_id_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) &
            error stop "Invalid PNG output path"
    end if

    call random_seed(size = seed_size)
    allocate(seed(seed_size), source = 54321)
    call random_seed(put = seed)

    ! ------------------------------------------------------------------------
    ! Step 1: create the "measurements".  Each record holds the sample times,
    ! the input, and the measured output.
    t = [(dt * (i - 1), i = 1, npts)]
    ic = 0.0d0      ! both tests start at rest

    ! Record 1: a step input
    call make_record(records(1), spread(1.0d4, 1, npts))

    ! Record 2: a chirp sweeping from 10 Hz to 100 Hz in one second
    call make_record(records(2), 1.0d4 * sin(2.0d0 * pi * &
        (10.0d0 * t + 45.0d0 * t**2)))

    ! ------------------------------------------------------------------------
    ! Step 2: fit.  Provide the equations, the data, the initial state, and a
    ! starting guess.  On return, p holds the fitted values.  The optional
    ! stats argument reports the uncertainty of each parameter.  Bounds
    ! (minp, maxp) keep the search within physically sensible values.
    p = [2.5d2, 1.0d-1]
    call siso_model_fit_least_squares(oscillator, records, ic, p, &
        minp = [1.0d2, 1.0d-3], maxp = [5.0d2, 5.0d-1], stats = stats)

    print "(A)", "Parameter          Actual      Fitted    95% CI (+/-)"
    print "(A, F12.4, F12.4, F14.4)", "wn [rad/s]  ", wn_true, p(1), &
        stats(1)%confidence_interval
    print "(A, F12.5, F12.5, F14.5)", "zeta        ", zeta_true, p(2), &
        stats(2)%confidence_interval

    ! ------------------------------------------------------------------------
    ! Step 3: simulate the fitted model and compare it with the data
    fit1 = simulate(p, records(1)%input)
    fit2 = simulate(p, records(2)%input)

    if (command_argument_count() == 1) then
        call plt%initialize(2, 1, term = GNUPLOT_TERMINAL_PNG, &
            width = 1000, height = 700, fname = trim(output_file))
    else
        call plt%initialize(2, 1, width = 1000, height = 700)
    end if
    titles = [character(len = 24) :: "Step input", "Chirp input"]
    do i = 1, 2
        call panel(i)%initialize()
        call panel(i)%set_title(trim(titles(i)))
        xaxis => panel(i)%get_x_axis()
        yaxis => panel(i)%get_y_axis()
        call xaxis%set_title("Time [s]")
        call yaxis%set_title("Response x")
        lgnd => panel(i)%get_legend()
        call lgnd%set_is_visible(i == 1)
    end do
    call panel(1)%push(t, records(1)%output, lw = 2.5, name = "Measured")
    call panel(1)%push(t, fit1, lw = 1.0, name = "Fitted")
    call panel(2)%push(t, records(2)%output, lw = 2.5, name = "Measured")
    call panel(2)%push(t, fit2, lw = 1.0, name = "Fitted")
    call plt%set(1, 1, panel(1))
    call plt%set(2, 1, panel(2))
    call plt%draw(persist = command_argument_count() == 0)

contains
    ! Integrates the model for the given parameters and input, returning x(t).
    function simulate(params, input) result(x)
        real(real64), intent(in) :: params(2)
        real(real64), intent(in) :: input(:)
        real(real64), allocatable :: x(:)

        type(ode_container) :: model
        type(runge_kutta_45) :: integrator
        type(model_information) :: info
        type(linear_interpolator), target :: excitation
        real(real64), allocatable :: solution(:,:)

        call excitation%initialize(t, input)
        info%model = params
        info%excitation => excitation
        model%fcn => oscillator
        call integrator%set_relative_tolerance(1.0d-8)
        call integrator%set_absolute_tolerance(1.0d-10)
        call integrator%solve(model, t, ic, args = info)
        solution = integrator%get_solution()    ! columns are [t, x, x']
        x = solution(:,2)
    end function

    ! Simulates the true system and adds Gaussian noise (Box-Muller method).
    subroutine make_record(record, input)
        type(dynamic_system_measurement), intent(out) :: record
        real(real64), intent(in) :: input(:)

        real(real64) :: u(2)
        integer :: k

        record%t = t
        record%input = input
        record%output = simulate([wn_true, zeta_true], input)
        do k = 1, size(record%output)
            call random_number(u)
            record%output(k) = record%output(k) + noise * &
                sqrt(-2.0d0 * log(1.0d0 - u(1))) * cos(2.0d0 * pi * u(2))
        end do
    end subroutine
end program
