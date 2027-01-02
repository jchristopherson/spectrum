! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
module spectrum_modeling_tests
    use iso_fortran_env, only : int32, real64
    use fortran_test_helper, only : assert
    use spectrum, only : fit_frf, evaluate_receptance_frf_model, &
        evaluate_accelerance_frf_model, SPCTRM_RECEPTANCE_MODEL, &
        SPCTRM_ACCELERANCE_MODEL, regression_statistics, fit_controls, &
        iteration_behavior, calculate_regression_statistics, &
        dynamic_system_measurement, model_information, linear_interpolator, &
        siso_model_fit_least_squares
    use diffeq, only : ode_container, runge_kutta_45
    implicit none

    real(real64), parameter :: twopi = 2.0d0 * acos(-1.0d0)
    real(real64), parameter :: wn_true = 3.0d2
    real(real64), parameter :: zeta_true = 5.0d-2

contains
! ------------------------------------------------------------------------------
function test_regression_statistics() result(rst)
    logical :: rst

    real(real64) :: r10(12), c2(2,2), p2(2), r2(3), c1(1,1), se
    type(regression_statistics), allocatable :: stats(:)

    rst = .true.

    ! 10 degrees of freedom; t(0.975, 10) = 2.228138852
    r10 = 1.0d0
    c2 = reshape([1.0d0, 0.0d0, 0.0d0, 4.0d0], [2, 2])
    se = sqrt(1.2d0)
    p2 = [2.228138851986d0 * se, 0.0d0]
    stats = calculate_regression_statistics(r10, p2, c2)
    call check(stats(1)%standard_error, se, 1.0d-12, "statistics SE")
    call check(stats(2)%standard_error, 2.0d0 * se, 1.0d-12, "statistics SE 2")
    call check(stats(1)%probability, 5.0d-2, 1.0d-9, "statistics p")
    call check(stats(2)%probability, 1.0d0, 1.0d-12, "statistics p zero")
    call check(stats(1)%confidence_interval, 2.228138851986d0 * se, 1.0d-9, &
        "statistics CI")

    ! Closed forms for 2 degrees of freedom: p = 1 - t / sqrt(2 + t^2) and
    ! t(1 - a/2) = (1 - a) sqrt(2 / (a (2 - a))).
    r2 = [1.0d0, -1.0d0, 0.0d0]
    c1 = 1.0d0
    stats = calculate_regression_statistics(r2, [0.25d0], c1, alpha = 0.1d0)
    call check(stats(1)%probability, 1.0d0 - 0.25d0 / sqrt(2.0625d0), &
        1.0d-12, "statistics p dof 2")
    call check(stats(1)%confidence_interval, &
        0.9d0 * sqrt(2.0d0 / (0.1d0 * 1.9d0)), 1.0d-9, "statistics CI dof 2")

contains
    subroutine check(x, y, tol, name)
        real(real64), intent(in) :: x, y, tol
        character(len=*), intent(in) :: name

        if (.not.assert(x, y, tol)) then
            rst = .false.
            print "(A)", "TEST FAILED: test_regression_statistics: " // name
        end if
    end subroutine
end function

! ------------------------------------------------------------------------------
function test_frf_models() result(rst)
    logical :: rst

    real(real64), parameter :: mdl(6) = [2.0d0, 10.0d0, 0.1d0, &
        3.0d0, 40.0d0, 0.02d0]
    real(real64) :: w(3)
    complex(real64) :: h(3), expected

    rst = .true.
    w = [0.0d0, 10.0d0, 55.0d0]
    h = evaluate_receptance_frf_model(mdl, w)
    if (abs(h(1) - (2.0d0 / 1.0d2 + 3.0d0 / 1.6d3)) > 1.0d-14) rst = .false.
    expected = 2.0d0 / cmplx(0.0d0, 20.0d0, real64) + &
        3.0d0 / cmplx(1500.0d0, 16.0d0, real64)
    if (abs(h(2) - expected) > 1.0d-14) rst = .false.
    if (abs(evaluate_receptance_frf_model(mdl, w(3)) - h(3)) > 1.0d-14) &
        rst = .false.
    if (any(abs(evaluate_accelerance_frf_model(mdl, w) + w**2 * h) > &
        1.0d-12)) rst = .false.
    if (abs(evaluate_accelerance_frf_model(mdl, w(2)) + 1.0d2 * h(2)) > &
        1.0d-12) rst = .false.
    if (.not.rst) print "(A)", "TEST FAILED: test_frf_models"
end function

! ------------------------------------------------------------------------------
function test_fit_frf() result(rst)
    logical :: rst

    integer(int32), parameter :: npts = 400
    real(real64), parameter :: truth(9) = [ &
        1.0d0, twopi * 40.0d0, 0.03d0, &
        2.0d0, twopi * 110.0d0, 0.02d0, &
        1.5d0, twopi * 230.0d0, 0.01d0]
    integer(int32) :: i, mt
    real(real64) :: freq(npts), lower(9), upper(9), guess(9)
    real(real64), allocatable :: p(:)
    complex(real64) :: rsp(npts), noisy(npts)
    type(regression_statistics) :: stats(9)
    type(iteration_behavior) :: info
    type(fit_controls) :: controls

    rst = .true.
    do i = 1, npts
        freq(i) = twopi * (5.0d0 + 0.75d0 * (i - 1))
    end do

    ! Noise-free data is recovered exactly for either model type.
    do mt = SPCTRM_RECEPTANCE_MODEL, SPCTRM_ACCELERANCE_MODEL
        rsp = response(mt, truth)
        p = fit_frf(mt, 3, freq, rsp, stats = stats, info = info)
        call check(p, 1.0d-6, "exact data")
        if (info%fcn_count < 1) call fail("iteration information")
        if (any(stats%standard_error > 1.0d-3 * abs(truth))) &
            call fail("standard errors")
    end do

    ! Noisy data
    rsp = response(SPCTRM_RECEPTANCE_MODEL, truth)
    do i = 1, npts
        noisy(i) = rsp(i) * (1.0d0 + 0.02d0 * sin(12.9898d0 * i) * &
            exp(cmplx(0.0d0, 78.233d0 * i, real64)))
    end do
    controls%max_evaluations = 1000
    p = fit_frf(SPCTRM_RECEPTANCE_MODEL, 3, freq, noisy, stats = stats, &
        controls = controls)
    call check(p, 2.0d-2, "noisy data")
    if (any(stats%confidence_interval <= 0.0d0)) call fail("intervals")

    ! Noisy data, with and without bounds, must converge well within the
    ! evaluation limit.
    p = fit_frf(SPCTRM_RECEPTANCE_MODEL, 3, freq, noisy, info = info)
    call check(p, 2.0d-2, "noisy data convergence")
    if (info%fcn_count > 100) call fail("unbounded evaluations")
    p = fit_frf(SPCTRM_RECEPTANCE_MODEL, 3, freq, noisy, &
        minp = 0.5d0 * truth, maxp = 1.5d0 * truth, init = 1.1d0 * truth, &
        info = info)
    call check(p, 2.0d-2, "noisy bounded fit")
    if (info%fcn_count > 250) call fail("bounded evaluations")

    ! Noise on densely sampled resonances must not be taken for extra modes.
    block
        integer(int32), parameter :: ndense = 4096
        real(real64) :: w(ndense), mdl(12)
        complex(real64) :: h(ndense)

        do i = 1, 4
            mdl(3*i-2) = 1.0d0 + 0.5d0 * i
            mdl(3*i-1) = twopi * (50.0d0 + 1.0d2 * (i - 0.5d0))
            mdl(3*i) = 2.0d-2
        end do
        do i = 1, ndense
            w(i) = twopi * (5.0d0 + 495.0d0 * (i - 1) / (ndense - 1))
        end do
        h = evaluate_receptance_frf_model(mdl, w)
        do i = 1, ndense
            h(i) = h(i) * (1.0d0 + 1.0d-2 * sin(12.9898d0 * i) * &
                exp(cmplx(0.0d0, 78.233d0 * i, real64)))
        end do
        p = fit_frf(SPCTRM_RECEPTANCE_MODEL, 4, w, h)
        if (any(abs(p - mdl) > 5.0d-2 * mdl)) call fail("dense noisy data")
    end block

    ! Bounds and an initial estimate
    lower = 0.5d0 * truth
    upper = 1.5d0 * truth
    guess = 1.1d0 * truth
    p = fit_frf(SPCTRM_RECEPTANCE_MODEL, 3, freq, rsp, minp = lower, &
        maxp = upper, init = guess)
    call check(p, 1.0d-4, "bounded fit")
    if (any(p < lower) .or. any(p > upper)) call fail("bounds violated")

    ! Active bounds are respected.
    upper(3) = 0.02d0
    p = fit_frf(SPCTRM_RECEPTANCE_MODEL, 3, freq, rsp, maxp = upper)
    if (any(p > upper)) call fail("active bound")

    ! More modes than peaks must still return finite parameters.
    rsp = response(SPCTRM_RECEPTANCE_MODEL, truth(1:3))
    p = fit_frf(SPCTRM_RECEPTANCE_MODEL, 3, freq, rsp)
    if (.not.all(abs(p) < huge(1.0d0))) call fail("missing peaks")

contains
    function response(mtype, mdl) result(h)
        integer(int32), intent(in) :: mtype
        real(real64), intent(in) :: mdl(:)
        complex(real64) :: h(npts)

        if (mtype == SPCTRM_RECEPTANCE_MODEL) then
            h = evaluate_receptance_frf_model(mdl, freq)
        else
            h = evaluate_accelerance_frf_model(mdl, freq)
        end if
    end function

    subroutine check(x, tol, name)
        real(real64), intent(in) :: x(:), tol
        character(len=*), intent(in) :: name

        if (size(x) /= size(truth)) then
            call fail(name)
        else if (any(abs(x - truth) > tol * abs(truth))) then
            call fail(name)
        end if
    end subroutine

    subroutine fail(name)
        character(len=*), intent(in) :: name

        rst = .false.
        print "(A)", "TEST FAILED: test_fit_frf: " // name
    end subroutine
end function

! ------------------------------------------------------------------------------
function test_linear_interpolator() result(rst)
    logical :: rst

    type(linear_interpolator) :: interp
    integer(int32) :: i
    real(real64) :: x(5), y(5), t(7), expected(7)

    rst = .true.
    ! Irregular spacing exercises the search used when direct indexing misses.
    x = [0.0d0, 0.1d0, 0.2d0, 3.0d0, 10.0d0]
    y = [1.0d0, 2.0d0, 0.0d0, 28.0d0, 14.0d0]
    call interp%initialize(x, y)
    t = [-1.0d0, 0.05d0, 0.15d0, 0.2d0, 1.6d0, 6.5d0, 12.0d0]
    expected = [1.0d0, 1.5d0, 1.0d0, 0.0d0, 14.0d0, 21.0d0, 14.0d0]
    do i = 1, size(t)
        if (abs(interp%interpolate_value(t(i)) - expected(i)) > 1.0d-12) &
            rst = .false.
    end do
    if (.not.rst) print "(A)", "TEST FAILED: test_linear_interpolator"
end function

! ------------------------------------------------------------------------------
subroutine oscillator(t, x, dxdt, args)
    real(real64), intent(in) :: t
    real(real64), intent(in) :: x(:)
    real(real64), intent(out) :: dxdt(:)
    class(*), intent(in), optional :: args

    real(real64) :: wn, zeta, f

    select type (args)
    class is (model_information)
        wn = args%model(1)
        zeta = args%model(2)
        f = args%excitation%interpolate_value(t)
    end select
    dxdt(1) = x(2)
    dxdt(2) = f - wn * (2.0d0 * zeta * x(2) + wn * x(1))
end subroutine

! ------------------------------------------------------------------------------
subroutine parameter_constraints(xg, fg, xc, p, fc, args)
    real(real64), intent(in), dimension(:) :: xg, fg, xc, p
    real(real64), intent(out), dimension(:) :: fc
    class(*), intent(in), optional :: args

    fc = p(1:size(fc))
end subroutine

! ------------------------------------------------------------------------------
subroutine simulate(ic, amplitude, data, chirp)
    real(real64), intent(in) :: ic(2), amplitude
    type(dynamic_system_measurement), intent(out) :: data
    logical, intent(in), optional :: chirp

    integer(int32), parameter :: npts = 1000
    integer(int32) :: i
    type(ode_container) :: mdl
    type(runge_kutta_45) :: integrator
    type(model_information) :: info
    type(linear_interpolator), target :: interp
    real(real64), allocatable :: sol(:,:)

    data%t = [(1.0d-3 * i, i = 0, npts - 1)]
    allocate(data%input(npts), source = amplitude)
    if (present(chirp)) then
        if (chirp) data%input = amplitude * sin(twopi * &
            (10.0d0 * data%t + 45.0d0 * data%t**2))
    end if
    call interp%initialize(data%t, data%input)
    info%model = [wn_true, zeta_true]
    info%excitation => interp
    mdl%fcn => oscillator
    call integrator%set_relative_tolerance(1.0d-10)
    call integrator%set_absolute_tolerance(1.0d-12)
    call integrator%solve(mdl, data%t, ic, args = info)
    sol = integrator%get_solution()
    data%output = sol(:,2)
end subroutine

! ------------------------------------------------------------------------------
function test_siso_model_fit() result(rst)
    logical :: rst

    real(real64) :: p(2), ic(2), ics(2,2), cov(2,2), xc(2), yc(2)
    real(real64) :: weights(2002)
    type(dynamic_system_measurement) :: data(2)
    type(regression_statistics) :: stats(2)
    type(iteration_behavior) :: info
    integer(int32) :: i, k

    rst = .true.

    ! Two records sharing an initial condition
    ic = 0.0d0
    call simulate(ic, 1.0d4, data(1))
    call simulate(ic, 5.0d3, data(2))
    p = [2.5d2, 1.0d-1]
    call siso_model_fit_least_squares(oscillator, data, ic, p, &
        stats = stats, cov = cov, info = info)
    call check(p, "shared initial condition")
    if (any(stats%standard_error < 0.0d0) .or. cov(1,1) <= 0.0d0 .or. &
        info%fcn_count < 3) call fail("statistics")

    ! Bounds and heavily weighted constraints
    xc = 0.0d0
    yc = [wn_true, zeta_true]
    weights = 1.0d0
    weights(2001:) = 1.0d8
    p = [2.5d2, 1.0d-1]
    call siso_model_fit_least_squares(oscillator, data, ic, p, &
        minp = [1.0d2, 1.0d-3], maxp = [5.0d2, 2.0d-1], xc = xc, yc = yc, &
        constraints = parameter_constraints, weights = weights)
    call check(p, "constrained")

    ! Individual initial conditions
    ics(1,:) = 0.0d0
    ics(2,:) = [1.0d-1, 1.0d0]
    call simulate(ics(2,:), 1.0d4, data(2))
    p = [2.5d2, 1.0d-1]
    call siso_model_fit_least_squares(oscillator, data, ics, p)
    call check(p, "individual initial conditions")

    ! Noisy records with different inputs.  Finite-difference steps that are
    ! too small for an adaptive integrator stall this fit well short of the
    ! solution.
    call simulate(ic, 1.0d4, data(1))
    call simulate(ic, 1.0d4, data(2), chirp = .true.)
    do i = 1, 2
        do k = 1, size(data(i)%output)
            data(i)%output(k) = data(i)%output(k) + 5.0d-3 * &
                sin(12.9898d0 * k + 78.233d0 * i)
        end do
    end do
    p = [2.5d2, 1.0d-1]
    call siso_model_fit_least_squares(oscillator, data, ic, p)
    call check(p, "noisy step and chirp records")

contains
    subroutine check(x, name)
        real(real64), intent(in) :: x(2)
        character(len=*), intent(in) :: name

        if (.not.assert(x(1), wn_true, 1.0d-2 * wn_true) .or. &
            .not.assert(x(2), zeta_true, 1.0d-2 * zeta_true)) call fail(name)
    end subroutine

    subroutine fail(name)
        character(len=*), intent(in) :: name

        rst = .false.
        print "(A)", "TEST FAILED: test_siso_model_fit: " // name
    end subroutine
end function

! ------------------------------------------------------------------------------
end module
