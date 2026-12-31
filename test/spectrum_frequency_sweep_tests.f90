! MIT License
!
! Copyright (c) 2023-2026 Jason Christopherson
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The above copyright notice and this permission notice shall be included in all
! copies or substantial portions of the Software.
!
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
! SOFTWARE.
module spectrum_frequency_sweep_tests
    use iso_fortran_env, only : real64
    use diffeq, only : ode_container, ode_callback_error, ggl_container, bdf, tsitouras_54
    use diffeq_errors, only : DIFFEQ_INVALID_INPUT_ERROR, DIFFEQ_INVALID_OPERATION_ERROR, &
        DIFFEQ_ITERATION_COUNT_EXCEEDED_ERROR
    use spectrum, only : frf_sweep, frf_sweep_parameters, frf_sweep_settings
    implicit none
    private
    public :: test_frf_sweep, test_frf_sweep_errors, test_frf_sweep_ggl

    real(real64), parameter :: twopi = 4.0d0 * acos(0.0d0)

    type, extends(frf_sweep_parameters) :: test_parameters
        real(real64) :: amplitudes(2) = [2.0d0, -0.75d0]
        real(real64) :: rates(2) = [0.2d0, 0.6d0]
    end type

contains
    function test_frf_sweep() result(ok)
        logical :: ok
        type(ode_container) :: model
        type(tsitouras_54) :: solver
        type(ode_callback_error) :: err
        type(frf_sweep_settings) :: settings
        type(test_parameters) :: params
        real(real64) :: frequencies(3), state(2), t, dt
        complex(real64) :: expected, steady
        complex(real64), allocatable :: response(:,:)
        integer :: i, j, k, samples, points

        model%fcn => oscillator_rhs
        frequencies = [3.0d0, 1.5d0, 0.8d0]
        state = [1.0d0, -0.4d0]
        params%omega = -10.0d0
        settings%transient_count = 1
        settings%cycle_count = 2
        settings%points_per_cycle = 9
        call solver%set_absolute_tolerance(1.0d-10)
        call solver%set_relative_tolerance(1.0d-10)
        response = frf_sweep(model, frequencies, state, solver, settings, params, err)
        ok = err%error_flag == 0 .and. allocated(response)
        if (.not.ok) then
            print *, "TEST FAILED: frf_sweep solve", err%error_flag
            return
        end if
        if (any(shape(response) /= [3, 2]) .or. params%omega /= -10.0d0) then
            ok = .false.
            print *, "TEST FAILED: frf_sweep shape or caller parameters"
            return
        end if

        points = settings%points_per_cycle
        samples = settings%cycle_count * points
        do i = 1, size(frequencies)
            dt = twopi / (frequencies(i) * points)
            do k = 1, 2
                steady = params%amplitudes(k) / cmplx(params%rates(k), frequencies(i), real64)
                expected = cmplx(0.0d0, 0.0d0, real64)
                do j = 0, samples - 1
                    t = (settings%transient_count * points + j) * dt
                    expected = expected + &
                        (real(steady * exp(cmplx(0.0d0, frequencies(i) * t, real64)), real64) + &
                        (state(k) - real(steady, real64)) * exp(-params%rates(k) * t)) * &
                        exp(cmplx(0.0d0, -frequencies(i) * t, real64))
                end do
                expected = 2.0d0 * expected / samples
                if (abs(response(i,k) - expected) > 2.0d-7) then
                    ok = .false.
                    print *, "TEST FAILED: frf_sweep projection or continuation", i, k, response(i,k), expected
                    return
                end if
                t = (settings%transient_count + settings%cycle_count) * twopi / frequencies(i)
                state(k) = real(steady, real64) + &
                    (state(k) - real(steady, real64)) * exp(-params%rates(k) * t)
            end do
        end do

        ! The base parameter and default solver paths also support two requested points.
        model%fcn => sine_rhs
        settings%points_per_cycle = 2
        response = frf_sweep(model, [2.0d0], [0.0d0], settings=settings, err=err)
        if (err%error_flag /= 0 .or. .not.allocated(response)) then
            ok = .false.
            print *, "TEST FAILED: frf_sweep default solver", err%error_flag
            return
        end if
        if (abs(response(1,1) - cmplx(0.0d0, -1.0d0, real64)) > 5.0d-4) then
            ok = .false.
            print *, "TEST FAILED: frf_sweep two-point projection", response(1,1)
        end if
    end function

    function test_frf_sweep_errors() result(ok)
        logical :: ok
        type(ode_container) :: model
        type(tsitouras_54) :: solver
        type(ode_callback_error) :: err
        type(frf_sweep_settings) :: settings
        complex(real64), allocatable :: response(:,:)

        ok = .false.
        model%fcn => sine_rhs
        response = frf_sweep(model, [1.0d0, 3.0d0, 2.0d0], [0.0d0], err=err)
        if (err%error_flag /= DIFFEQ_INVALID_INPUT_ERROR .or. size(response) /= 0) goto 900
        response = frf_sweep(model, [0.0d0], [0.0d0], err=err)
        if (err%error_flag /= DIFFEQ_INVALID_INPUT_ERROR .or. size(response) /= 0) goto 900
        settings%points_per_cycle = 1
        response = frf_sweep(model, [1.0d0], [0.0d0], settings=settings, err=err)
        if (err%error_flag /= DIFFEQ_INVALID_INPUT_ERROR .or. size(response) /= 0) goto 900
        settings%points_per_cycle = 3
        call solver%set_step_limit(0)
        response = frf_sweep(model, [1.0d0], [0.0d0], solver, settings, err=err)
        if (err%error_flag /= DIFFEQ_ITERATION_COUNT_EXCEEDED_ERROR .or. size(response) /= 0) goto 900
        model%fcn => null()
        model%fcn_aware => failing_rhs
        response = frf_sweep(model, [1.0d0, 2.0d0], [0.0d0], settings=settings, err=err)
        if (err%error_flag /= 1234 .or. size(response) /= 0) goto 900
        model%fcn_aware => null()
        model%fcn => sine_rhs
        model%event_function => stop_near_end
        call model%set_event_equation_count(1)
        settings%points_per_cycle = 10
        response = frf_sweep(model, [1.0d0], [0.0d0], settings=settings, err=err)
        if (err%error_flag /= DIFFEQ_INVALID_OPERATION_ERROR .or. size(response) /= 0) goto 900
        ok = .true.
        return
900     print *, "TEST FAILED: frf_sweep error reporting", err%error_flag
    end function

    function test_frf_sweep_ggl() result(ok)
        logical :: ok
        type(ggl_container) :: model
        type(bdf) :: solver
        type(ode_callback_error) :: err
        type(frf_sweep_settings) :: settings
        complex(real64), allocatable :: response(:,:)
        complex(real64) :: expected
        real(real64) :: frequencies(2)
        integer :: i

        model = ggl_container(2, 1)
        model%fcn => constrained_force
        model%constraints => constraint
        model%constraint_jacobian => constraint_jacobian
        model%constraint_curvature => constraint_curvature
        response = frf_sweep(model, [1.0d0], [0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0], err=err)
        if (err%error_flag /= DIFFEQ_INVALID_OPERATION_ERROR .or. size(response) /= 0) then
            ok = .false.
            print *, "TEST FAILED: frf_sweep GGL default solver guard", err%error_flag
            return
        end if
        call solver%set_absolute_tolerance(1.0d-8)
        call solver%set_relative_tolerance(1.0d-8)
        settings%transient_count = 6
        settings%cycle_count = 2
        settings%points_per_cycle = 40
        frequencies = [1.0d0, 2.0d0]
        response = frf_sweep(model, frequencies, [0.0d0, 0.0d0, 0.0d0, 0.0d0, 100.0d0, 100.0d0], &
            solver, settings, err=err)
        ok = err%error_flag == 0 .and. allocated(response)
        if (.not.ok) then
            print *, "TEST FAILED: frf_sweep GGL solve", err%error_flag
            return
        end if
        if (any(shape(response) /= [2, 6])) then
            ok = .false.
            print *, "TEST FAILED: frf_sweep GGL shape"
            return
        end if
        do i = 1, size(frequencies)
            expected = 1.0d0 / cmplx(1.0d0 - frequencies(i)**2, 2.0d0 * frequencies(i), real64)
            if (abs(response(i,1) - expected) > 1.0d-4 .or. &
                abs(response(i,2)) > 1.0d-5 .or. &
                abs(response(i,5) - cmplx(2.0d0, 0.0d0, real64)) > 1.0d-4) then
                ok = .false.
                print *, "TEST FAILED: frf_sweep GGL response", i, response(i,1), response(i,5)
                return
            end if
        end do
    end function

    subroutine oscillator_rhs(t, y, dydt, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: dydt(:)
        class(*), intent(in), optional :: args
        if (.not.present(args)) error stop "missing sweep parameters"
        select type (p => args)
        type is (test_parameters)
            dydt = -p%rates * y + p%amplitudes * cos(p%omega * t)
        class default
            error stop "wrong sweep parameter type"
        end select
    end subroutine

    subroutine failing_rhs(t, y, dydt, err, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: dydt(:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (.not.present(args)) error stop "missing sweep parameters"
        err = ode_callback_error()
        select type (p => args)
        class is (frf_sweep_parameters)
            if (p%omega > 1.5d0) then
                err = ode_callback_error(1234, .false.)
            else
                dydt(1) = p%omega * cos(p%omega * t)
            end if
        class default
            error stop "wrong sweep parameter type"
        end select
    end subroutine

    subroutine stop_near_end(t, y, value, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: value(:)
        class(*), intent(in), optional :: args
        value(1) = t - (3.0d0 * twopi - twopi / 20.0d0)
    end subroutine

    subroutine sine_rhs(t, y, dydt, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: dydt(:)
        class(*), intent(in), optional :: args
        if (.not.present(args)) error stop "missing sweep parameters"
        select type (p => args)
        class is (frf_sweep_parameters)
            dydt(1) = p%omega * cos(p%omega * t)
        class default
            error stop "wrong sweep parameter type"
        end select
    end subroutine

    subroutine constrained_force(t, y, force, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: force(:)
        class(*), intent(in), optional :: args
        if (.not.present(args)) error stop "missing sweep parameters"
        select type (p => args)
        class is (frf_sweep_parameters)
            force = [-y(1) - 2.0d0 * y(3) + cos(p%omega * t), 2.0d0 * cos(p%omega * t)]
        class default
            error stop "wrong sweep parameter type"
        end select
    end subroutine

    subroutine constraint(t, q, g, args)
        real(real64), intent(in) :: t, q(:)
        real(real64), intent(out) :: g(:)
        class(*), intent(in), optional :: args
        g(1) = q(2)
    end subroutine

    subroutine constraint_jacobian(t, q, jac, args)
        real(real64), intent(in) :: t, q(:)
        real(real64), intent(out) :: jac(:,:)
        class(*), intent(in), optional :: args
        jac(1,:) = [0.0d0, 1.0d0]
    end subroutine

    subroutine constraint_curvature(t, q, direction, v, curvature, args)
        real(real64), intent(in) :: t, q(:), direction(:), v(:)
        real(real64), intent(out) :: curvature(:)
        class(*), intent(in), optional :: args
        curvature = 0.0d0
    end subroutine
end module
