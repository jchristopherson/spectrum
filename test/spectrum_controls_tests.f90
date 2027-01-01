! MIT License
!
! Copyright (c) 2022-2027 Jason Christopherson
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
!
module spectrum_controls_tests
    !! Tests of the controls component.
    use iso_fortran_env, only : int32, real64
    use spectrum, only : determine_local_stability, &
        SPCTRM_HYPERBOLIC_FIXED_POINT_SINK, &
        SPCTRM_HYPERBOLIC_FIXED_POINT_SOURCE, &
        SPCTRM_HYPERBOLIC_FIXED_POINT_SADDLE, &
        SPCTRM_NONHYPERBOLIC_FIXED_POINT_UNSTABLE, &
        SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE, &
        SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER
    use spectrum, only : state_space, transfer_function, operator(*), lti_solve
    use spectrum, only : ss_excitation, discrete_state_space
    use spectrum, only : discrete_transfer_function, c2d, d2c, try_d2c
    use spectrum, only : SPCTRM_DISCRETIZE_ZOH, SPCTRM_DISCRETIZE_TUSTIN
    use spectrum, only : integral_state_feedback_controller
    use spectrum, only : controller_optimizer
    implicit none
    private
    public :: test_transfer_function
    public :: test_state_space_models
    public :: test_pid_model
    public :: test_lti_solve
    public :: test_discrete_models
    public :: test_controller_tuning
    public :: test_controls_numerics
    public :: test_local_stability

contains
! ------------------------------------------------------------------------------
    function test_transfer_function() result(ok)
        !! Tests evaluation, multiplication, roots, and canonical forms.
        logical :: ok
            !! True if the test passes.

        type(transfer_function) :: h, g, p
        type(state_space) :: ccf, ocf
        complex(real64) :: s, expected
        complex(real64), allocatable, dimension(:) :: r
        complex(real64), allocatable, dimension(:,:) :: m

        ok = .true.
        ! h = (s + 3) / (s**2 + 3 s + 2), g = 2 / (s + 4)
        h = transfer_function([3.0d0, 1.0d0], [2.0d0, 3.0d0, 1.0d0])
        g = transfer_function([2.0d0], [4.0d0, 1.0d0])
        s = (0.5d0, 1.5d0)
        expected = (s + 3.0d0) / (s**2 + 3.0d0 * s + 2.0d0)
        call check(ok, close_c(h%evaluate(s), expected), "tf evaluate")
        p = h * g
        call check(ok, close_c(p%evaluate(s), &
            expected * 2.0d0 / (s + 4.0d0)), "tf product")
        p = [0.0d0, 1.0d0] * h * 2.0d0
        call check(ok, close_c(p%evaluate(s), 2.0d0 * s * expected), &
            "polynomial and scalar product")
        call check(ok, close_c(h%evaluate(2.0d0), &
            h%evaluate((0.0d0, 2.0d0))), "tf evaluate at omega")

        r = h%poles()
        call check(ok, same_set(r, [(-1.0d0, 0.0d0), (-2.0d0, 0.0d0)]), &
            "tf poles")
        r = h%zeros()
        call check(ok, same_set(r, [(-3.0d0, 0.0d0)]), "tf zeros")

        ! Biproper system exercises the feedthrough term of both forms
        p = transfer_function([1.0d0, 2.0d0, 3.0d0], [2.0d0, 3.0d0, 2.0d0])
        ccf = p%to_ccf_state_space()
        ocf = p%to_ocf_state_space()
        expected = p%evaluate(s)
        m = ccf%evaluate_transfer_function(s)
        call check(ok, close_c(m(1,1), expected), "controllable form")
        m = ocf%evaluate_transfer_function(s)
        call check(ok, close_c(m(1,1), expected), "observable form")
        g = ocf%to_transfer_function()
        call check(ok, close_c(g%evaluate(s), expected), "ss to tf")
    end function

! ------------------------------------------------------------------------------
    function test_state_space_models() result(ok)
        !! Tests the mechanical constructors, poles, and zeros.
        logical :: ok
            !! True if the test passes.

        type(state_space) :: mdl, mdl2
        type(transfer_function) :: h
        complex(real64), allocatable, dimension(:) :: r
        real(real64) :: wn, zeta, wd

        ok = .true.
        mdl = state_space(2.0d0, 0.8d0, 50.0d0)
        mdl2 = state_space(reshape([2.0d0], [1, 1]), &
            reshape([0.8d0], [1, 1]), reshape([50.0d0], [1, 1]))
        call check(ok, maxval(abs(mdl%A - mdl2%A)) < 1.0d-14 .and. &
            maxval(abs(mdl%B - mdl2%B)) < 1.0d-14, "mbk constructors")
        wn = sqrt(25.0d0)
        zeta = 0.8d0 / (2.0d0 * sqrt(100.0d0))
        wd = wn * sqrt(1.0d0 - zeta**2)
        r = mdl%poles()
        call check(ok, same_set(r, [cmplx(-zeta * wn, wd, real64), &
            cmplx(-zeta * wn, -wd, real64)]), "ss poles")

        ! A zero at the origin must be retained
        h = transfer_function([0.0d0, 1.0d0], [2.0d0, 3.0d0, 1.0d0])
        mdl = h%to_ccf_state_space()
        r = mdl%zeros()
        call check(ok, same_set(r, [(0.0d0, 0.0d0)]), "zero at the origin")

        ! Relative degree two has no finite zeros
        h = transfer_function([1.0d0], [2.0d0, 3.0d0, 1.0d0])
        mdl = h%to_ccf_state_space()
        r = mdl%zeros()
        call check(ok, size(r) == 0, "no finite zeros")
    end function

! ------------------------------------------------------------------------------
    function test_pid_model() result(ok)
        !! Compares the closed-loop PID model, including plant feedthrough,
        !! against \( CG / (1 + CG) \).
        logical :: ok
            !! True if the test passes.

        real(real64), parameter :: kp = 2.0d0
        real(real64), parameter :: ki = 1.5d0
        real(real64), parameter :: kd = 0.1d0
        real(real64), parameter :: tau = 0.05d0

        type(state_space) :: plant, cl
        type(transfer_function) :: g
        complex(real64) :: s, c, expected
        complex(real64), allocatable, dimension(:,:) :: m
        integer :: i

        ok = .true.
        g = transfer_function([1.0d0, 0.5d0, 0.2d0], [4.0d0, 1.0d0, 1.0d0])
        plant = g%to_ccf_state_space()
        cl = state_space(kp, ki, kd, tau, plant)
        do i = 1, 3
            s = cmplx(0.1d0 * i, 2.0d0 * i - 1.0d0, real64)
            c = kp + ki / s + kd * s / (tau * s + 1.0d0)
            expected = c * g%evaluate(s)
            expected = expected / (1.0d0 + expected)
            m = cl%evaluate_transfer_function(s)
            call check(ok, close_c(m(1,1), expected), "pid closed loop")
        end do
    end function

! ------------------------------------------------------------------------------
    function test_lti_solve() result(ok)
        !! Integrates a first-order system and compares with the analytic
        !! step response.
        logical :: ok
            !! True if the test passes.

        type(state_space) :: mdl
        procedure(ss_excitation), pointer :: u
        real(real64), allocatable, dimension(:,:) :: sol
        real(real64) :: amplitude
        real(real64) :: t(11)
        integer :: i

        ok = .true.
        mdl = state_space(reshape([-2.0d0], [1, 1]), &
            reshape([2.0d0], [1, 1]), reshape([1.0d0], [1, 1]), &
            reshape([0.5d0], [1, 1]))
        u => scaled_step
        amplitude = 3.0d0
        t = [(0.2d0 * (i - 1), i = 1, size(t))]
        sol = lti_solve(mdl, u, t, [0.0d0], args = amplitude)
        call check(ok, size(sol, 1) == size(t), "lti_solve size")
        if (.not.ok) return
        call check(ok, maxval(abs(sol(:,2) - &
            amplitude * (1.5d0 - exp(-2.0d0 * t)))) < 1.0d-4, &
            "lti_solve response")
    end function

! ------------------------------------------------------------------------------
    function test_discrete_models() result(ok)
        !! Tests discretization, its inverse, and discrete transfer functions.
        logical :: ok
            !! True if the test passes.

        real(real64), parameter :: ts = 0.1d0
        integer, parameter :: methods(2) = [SPCTRM_DISCRETIZE_ZOH, &
            SPCTRM_DISCRETIZE_TUSTIN]

        type(state_space) :: sys, back, first
        type(discrete_state_space) :: dsys, canonical
        type(discrete_transfer_function) :: h, h2
        type(transfer_function) :: g
        complex(real64) :: z, s
        complex(real64), allocatable, dimension(:) :: r
        complex(real64), allocatable, dimension(:,:) :: m0, m1
        logical :: success
        integer :: i

        ok = .true.
        first = state_space(reshape([-2.0d0], [1, 1]), &
            reshape([1.0d0], [1, 1]), reshape([1.0d0], [1, 1]), &
            reshape([0.0d0], [1, 1]))
        dsys = c2d(first, ts)
        call check(ok, abs(dsys%A(1,1) - exp(-0.2d0)) < 1.0d-14 .and. &
            abs(dsys%B(1,1) - (1.0d0 - exp(-0.2d0)) / 2.0d0) < 1.0d-14, &
            "zoh discretization")

        ! Tustin satisfies H_d(z) = H(2 (z - 1) / (Ts (z + 1)))
        g = transfer_function([1.0d0, 0.5d0, 0.2d0], [4.0d0, 1.0d0, 1.0d0])
        sys = g%to_ccf_state_space()
        dsys = c2d(sys, ts, SPCTRM_DISCRETIZE_TUSTIN)
        h = dsys%to_transfer_function()
        z = exp((0.0d0, 0.3d0))
        s = (2.0d0 / ts) * (z - 1.0d0) / (z + 1.0d0)
        call check(ok, close_c(h%evaluate(3.0d0), g%evaluate(s)), &
            "tustin discretization")

        do i = 1, size(methods)
            dsys = c2d(sys, ts, methods(i))
            back = d2c(dsys, methods(i))
            call check(ok, maxval(abs(back%A - sys%A)) < 1.0d-9 .and. &
                maxval(abs(back%B - sys%B)) < 1.0d-9 .and. &
                maxval(abs(back%D - sys%D)) < 1.0d-9, "d2c round trip")
        end do

        canonical = discrete_state_space(reshape([-0.5d0], [1, 1]), &
            reshape([1.0d0], [1, 1]), reshape([1.0d0], [1, 1]), &
            reshape([0.0d0], [1, 1]), ts)
        call try_d2c(canonical, SPCTRM_DISCRETIZE_ZOH, back, success)
        call check(ok, .not.success, "d2c rejects negative real poles")

        ! A numerator longer than the denominator represents a pure delay
        h = discrete_transfer_function([0.0d0, 0.0d0, 1.0d0], &
            [1.0d0, -0.5d0], ts)
        do i = 1, 2
            if (i == 1) then
                canonical = h%to_ccf_state_space()
            else
                canonical = h%to_ocf_state_space()
            end if
            h2 = canonical%to_transfer_function()
            call check(ok, close_c(h%evaluate(4.0d0), h2%evaluate(4.0d0)), &
                "discrete canonical form")
        end do
        r = h%poles()
        call check(ok, same_set(r, [(0.5d0, 0.0d0), (0.0d0, 0.0d0)]), &
            "discrete poles")

        ! Zeros agree between the state-space and transfer function forms
        h = discrete_transfer_function([1.0d0, -0.2d0], &
            [1.0d0, -0.9d0, 0.2d0], ts)
        canonical = h%to_ccf_state_space()
        r = canonical%zeros()
        call check(ok, same_set(r, h%zeros()), "discrete zeros")
    end function

! ------------------------------------------------------------------------------
    function test_controller_tuning() result(ok)
        !! Tests the closed-loop ISE against simulation and verifies that the
        !! optimizer locates a stationary point of the cost.
        logical :: ok
            !! True if the test passes.

        real(real64), parameter :: ts = 0.05d0

        type(state_space) :: plant, loop
        type(discrete_state_space) :: dplant, dloop
        type(integral_state_feedback_controller) :: ctrl
        type(controller_optimizer) :: opt
        procedure(ss_excitation), pointer :: u
        real(real64), allocatable, dimension(:,:) :: sol
        real(real64), allocatable, dimension(:) :: x, y
        real(real64) :: t(2), ise, total, initial
        integer :: i
        logical :: converged

        ok = .true.
        plant = state_space(reshape([0.0d0, -2.0d0, 1.0d0, -3.0d0], [2, 2]), &
            reshape([0.0d0, 1.0d0], [2, 1]), &
            reshape([1.0d0, 0.0d0], [1, 2]), reshape([0.2d0], [1, 1]))
        ctrl = integral_state_feedback_controller( &
            reshape([2.0d0, 1.0d0], [1, 2]), reshape([1.0d0], [1, 1]))

        ! Continuous ISE compared with simulation
        ise = ctrl%integral_squared_error(plant)
        loop = ctrl%apply_to_state_space_plant(plant)
        u => scaled_step
        t = [0.0d0, 40.0d0]
        sol = lti_solve(loop, u, t, [0.0d0, 0.0d0, 0.0d0])
        total = 0.0d0
        do i = 2, size(sol, 1)
            total = total + 0.5d0 * (sol(i,1) - sol(i-1,1)) * &
                ((sol(i,3) - 1.0d0)**2 + (sol(i-1,3) - 1.0d0)**2)
        end do
        call check(ok, abs(total - ise) < 1.0d-2 * ise, "continuous ise")

        ! Discrete ISE compared with the difference equation
        dplant = c2d(plant, ts)
        ise = ctrl%integral_squared_error(dplant)
        dloop = ctrl%apply_to_discrete_state_space_plant(dplant)
        x = [0.0d0, 0.0d0, 0.0d0]
        total = 0.0d0
        do i = 1, 2000
            y = dloop%evaluate_output([1.0d0], x)
            total = total + ts * (y(2) - 1.0d0)**2
            x = dloop%evaluate_next_state([1.0d0], x)
        end do
        call check(ok, abs(total - ise) < 1.0d-8 * ise, "discrete ise")

        ! Optimization with a control weight, for both plant types
        opt%control_weight = 0.5d0
        opt%tolerance = 1.0d-9
        initial = cost_at(opt, ctrl, plant)
        call opt%optimize(plant, ctrl, total, converged)
        call check(ok, converged .and. total < initial .and. &
            ctrl%is_stable(plant), "continuous optimization")
        call check(ok, abs(total - cost_at(opt, ctrl, plant)) < &
            1.0d-8 * total, "continuous optimized cost")
        call check(ok, stationary(opt, ctrl, plant), "continuous gradient")

        ctrl = integral_state_feedback_controller( &
            reshape([2.0d0, 1.0d0], [1, 2]), reshape([1.0d0], [1, 1]))
        call opt%optimize(dplant, ctrl, total, converged)
        call check(ok, converged .and. ctrl%is_stable(dplant), &
            "discrete optimization")
        call check(ok, abs(total - cost_at_discrete(opt, ctrl, dplant)) < &
            1.0d-8 * total, "discrete optimized cost")
        call check(ok, stationary_discrete(opt, ctrl, dplant), &
            "discrete gradient")

        ! An unstable loop has an infinite ISE
        ctrl = integral_state_feedback_controller( &
            reshape([-10.0d0, 0.0d0], [1, 2]), reshape([1.0d0], [1, 1]))
        call check(ok, .not.ctrl%is_stable(plant) .and. &
            ctrl%integral_squared_error(plant) > huge(1.0d0), "unstable ise")
    end function

! ------------------------------------------------------------------------------
    function test_controls_numerics() result(ok)
        !! Tests the factorization-based algorithms with coupled multi-state
        !! models having complex pole pairs.
        logical :: ok
            !! True if the test passes.

        real(real64), parameter :: ts = 0.1d0
        real(real64), parameter :: dt = 2.0d-3
        real(real64), parameter :: w = 50.0d0
        real(real64), parameter :: poles(5) = [1.0d0, 5.0d0, 2.0d1, 1.0d2, &
            5.0d2]
        integer, parameter :: n = 6

        type(state_space) :: plant, mimo, loop, back, sys
        type(discrete_state_space) :: dplant, dloop, dsys
        type(transfer_function) :: g
        type(integral_state_feedback_controller) :: ctrl, work
        type(controller_optimizer) :: opt
        real(real64) :: a(n,n), q(n,n), v(n), b(n,2), c(2,n), omega(5), &
            ise, total, cost, x(n + 1), y(2), previous
        complex(real64) :: s(5), expected
        complex(real64), allocatable, dimension(:,:) :: m
        complex(real64), allocatable, dimension(:,:,:) :: ms
        integer :: i, j
        logical :: converged

        ok = .true.

        ! Three lightly coupled modes, mixed by a Householder reflection
        a = 0.0d0
        call set_mode(a, 1, 1.0d0, 2.0d0)
        call set_mode(a, 3, 2.0d0, 5.0d0)
        call set_mode(a, 5, 0.8d0, 1.0d0)
        v = [(real(i, real64), i = 1, n)]
        do j = 1, n
            q(:,j) = -2.0d0 * v * v(j) / dot_product(v, v)
            q(j,j) = q(j,j) + 1.0d0
        end do
        a = matmul(q, matmul(a, q))
        b = 0.0d0
        b([2, 4, 6], 1) = 1.0d0
        b([1, 4, 5], 2) = [1.0d0, -0.5d0, 0.3d0]
        b = matmul(q, b)
        c = transpose(b)
        plant = state_space(a, b(:,1:1), c(1:1,:), &
            reshape([0.1d0], [1, 1]))
        mimo = state_space(a, b, c, reshape([0.1d0, 0.0d0, 0.0d0, 0.2d0], &
            [2, 2]))
        ctrl = integral_state_feedback_controller( &
            reshape([(0.0d0, i = 1, n)], [1, n]), reshape([0.5d0], [1, 1]))

        ! Array frequency responses agree with pointwise evaluation
        s = [(cmplx(0.1d0 * i, 1.5d0 * i - 2.0d0, real64), i = 1, size(s))]
        omega = [(1.3d0 * i, i = 1, size(omega))]
        ms = mimo%evaluate_transfer_function(s)
        do i = 1, size(s)
            m = mimo%evaluate_transfer_function(s(i))
            call check(ok, maxval(abs(ms(:,:,i) - m)) < 1.0d-12, &
                "array response")
        end do
        ms = mimo%evaluate_transfer_function(omega)
        do i = 1, size(omega)
            m = mimo%evaluate_transfer_function(omega(i))
            call check(ok, maxval(abs(ms(:,:,i) - m)) < 1.0d-12, &
                "array response at omega")
        end do

        ! A badly scaled companion form compared with its factored response
        g = transfer_function([1.0d0], [poles(1), 1.0d0])
        do i = 2, size(poles)
            g = g * transfer_function([1.0d0], [poles(i), 1.0d0])
        end do
        sys = g%to_ccf_state_space()
        ms = sys%evaluate_transfer_function(omega)
        do i = 1, size(omega)
            expected = 1.0d0 / &
                product(cmplx(poles, omega(i), real64))
            call check(ok, abs(ms(1,1,i) - expected) < &
                1.0d-9 * abs(expected), "companion array response")
        end do

        ! An exponential requiring repeated squaring
        sys = state_space(reshape([0.0d0, -w, w, 0.0d0], [2, 2]), &
            reshape([0.0d0, 1.0d0], [2, 1]), &
            reshape([1.0d0, 0.0d0], [1, 2]), reshape([0.0d0], [1, 1]))
        dsys = c2d(sys, 1.0d0)
        call check(ok, maxval(abs(dsys%A - reshape( &
            [cos(w), -sin(w), sin(w), cos(w)], [2, 2]))) < 1.0d-11, &
            "large norm exponential")

        ! Conversion round trip of a dense model
        back = d2c(c2d(mimo, ts))
        call check(ok, maxval(abs(back%A - mimo%A)) < 1.0d-10 .and. &
            maxval(abs(back%B - mimo%B)) < 1.0d-10, "dense d2c round trip")

        ! Continuous ISE compared with an exactly sampled closed-loop response
        ise = ctrl%integral_squared_error(plant)
        loop = ctrl%apply_to_state_space_plant(plant)
        dloop = c2d(loop, dt)
        x = 0.0d0
        total = 0.0d0
        previous = 0.0d0
        do i = 0, 30000
            y = dloop%evaluate_output([1.0d0], x)
            if (i > 0) total = total + &
                0.5d0 * dt * (previous + (y(2) - 1.0d0)**2)
            previous = (y(2) - 1.0d0)**2
            x = dloop%evaluate_next_state([1.0d0], x)
        end do
        call check(ok, abs(total - ise) < 1.0d-4 * ise, &
            "multistate continuous ise")

        ! Discrete ISE compared with the difference equation
        dplant = c2d(plant, ts)
        ise = ctrl%integral_squared_error(dplant)
        dloop = ctrl%apply_to_discrete_state_space_plant(dplant)
        x = 0.0d0
        total = 0.0d0
        do i = 1, 3000
            y = dloop%evaluate_output([1.0d0], x)
            total = total + ts * (y(2) - 1.0d0)**2
            x = dloop%evaluate_next_state([1.0d0], x)
        end do
        call check(ok, abs(total - ise) < 1.0d-8 * ise, &
            "multistate discrete ise")

        ! Both adjoint gradients locate stationary points
        opt%control_weight = 0.5d0
        opt%tolerance = 1.0d-9
        work = ctrl
        call opt%optimize(plant, work, cost, converged)
        call check(ok, converged, "multistate optimization")
        call check(ok, multistate_stationary(opt, work, plant), &
            "multistate gradient")
        work = ctrl
        call opt%optimize(dplant, work, cost, converged)
        call check(ok, converged, "multistate discrete optimization")
        call check(ok, multistate_stationary_discrete(opt, work, dplant), &
            "multistate discrete gradient")
    end function

! ------------------------------------------------------------------------------
    pure subroutine set_mode(a, i, damping, frequency)
        !! Inserts a complex pole pair into a block diagonal matrix.
        real(real64), intent(inout), dimension(:,:) :: a
            !! The matrix.
        integer, intent(in) :: i
            !! The first row of the block.
        real(real64), intent(in) :: damping
            !! The negated real part of the poles.
        real(real64), intent(in) :: frequency
            !! The imaginary part of the poles.

        a(i:i+1, i:i+1) = reshape( &
            [-damping, -frequency, frequency, -damping], [2, 2])
    end subroutine

! ------------------------------------------------------------------------------
    function multistate_stationary(opt, ctrl, plant) result(rst)
        !! Checks that a central difference gradient of the continuous cost
        !! vanishes for all gains.
        type(controller_optimizer), intent(in) :: opt
            !! The optimizer settings.
        type(integral_state_feedback_controller), intent(in) :: ctrl
            !! The optimized controller.
        type(state_space), intent(in) :: plant
            !! The plant.
        logical :: rst
            !! True if stationary.

        real(real64), parameter :: h = 1.0d-5

        type(integral_state_feedback_controller) :: lo, hi
        integer :: j

        rst = .true.
        do j = 1, size(ctrl%K) + 1
            lo = ctrl
            hi = ctrl
            call perturb_multistate(lo, j, -h)
            call perturb_multistate(hi, j, h)
            rst = rst .and. abs(cost_at(opt, hi, plant) - &
                cost_at(opt, lo, plant)) / (2.0d0 * h) < 1.0d-4
        end do
    end function

! ------------------------------------------------------------------------------
    function multistate_stationary_discrete(opt, ctrl, plant) result(rst)
        !! Checks that a central difference gradient of the discrete cost
        !! vanishes for all gains.
        type(controller_optimizer), intent(in) :: opt
            !! The optimizer settings.
        type(integral_state_feedback_controller), intent(in) :: ctrl
            !! The optimized controller.
        type(discrete_state_space), intent(in) :: plant
            !! The plant.
        logical :: rst
            !! True if stationary.

        real(real64), parameter :: h = 1.0d-5

        type(controller_optimizer) :: single
        type(integral_state_feedback_controller) :: work
        real(real64) :: f(2)
        integer :: i, j

        single = opt
        single%max_evaluations = 1
        rst = .true.
        do j = 1, size(ctrl%K) + 1
            do i = 1, 2
                work = ctrl
                call perturb_multistate(work, j, merge(-h, h, i == 1))
                call single%optimize(plant, work, f(i))
            end do
            rst = rst .and. abs(f(2) - f(1)) / (2.0d0 * h) < 1.0d-4
        end do
    end function

! ------------------------------------------------------------------------------
    subroutine perturb_multistate(ctrl, j, delta)
        !! Perturbs one gain of a single-input, single-output controller.
        type(integral_state_feedback_controller), intent(inout) :: ctrl
            !! The controller.
        integer, intent(in) :: j
            !! The gain index; the integral gain follows the state gains.
        real(real64), intent(in) :: delta
            !! The perturbation.

        if (j <= size(ctrl%K)) then
            ctrl%K(1,j) = ctrl%K(1,j) + delta
        else
            ctrl%Ki(1,1) = ctrl%Ki(1,1) + delta
        end if
    end subroutine

! ------------------------------------------------------------------------------
    function cost_at(opt, ctrl, plant) result(rst)
        !! Evaluates the optimizer cost without updating the gains by allowing
        !! only a single function evaluation.
        type(controller_optimizer), intent(in) :: opt
            !! The optimizer settings.
        type(integral_state_feedback_controller), intent(in) :: ctrl
            !! The controller.
        type(state_space), intent(in) :: plant
            !! The plant.
        real(real64) :: rst
            !! The cost.

        type(controller_optimizer) :: single
        type(integral_state_feedback_controller) :: work

        single = opt
        single%max_evaluations = 1
        work = ctrl
        call single%optimize(plant, work, rst)
    end function

! ------------------------------------------------------------------------------
    function cost_at_discrete(opt, ctrl, plant) result(rst)
        !! Evaluates the discrete optimizer cost without updating the gains.
        type(controller_optimizer), intent(in) :: opt
            !! The optimizer settings.
        type(integral_state_feedback_controller), intent(in) :: ctrl
            !! The controller.
        type(discrete_state_space), intent(in) :: plant
            !! The plant.
        real(real64) :: rst
            !! The cost.

        type(controller_optimizer) :: single
        type(integral_state_feedback_controller) :: work

        single = opt
        single%max_evaluations = 1
        work = ctrl
        call single%optimize(plant, work, rst)
    end function

! ------------------------------------------------------------------------------
    function stationary(opt, ctrl, plant) result(rst)
        !! Checks that a central difference gradient of the cost vanishes.
        type(controller_optimizer), intent(in) :: opt
            !! The optimizer settings.
        type(integral_state_feedback_controller), intent(in) :: ctrl
            !! The optimized controller.
        type(state_space), intent(in) :: plant
            !! The plant.
        logical :: rst
            !! True if stationary.

        real(real64), parameter :: h = 1.0d-5

        type(integral_state_feedback_controller) :: lo, hi
        integer :: j

        rst = .true.
        do j = 1, 3
            lo = ctrl
            hi = ctrl
            call perturb(lo, j, -h)
            call perturb(hi, j, h)
            rst = rst .and. abs(cost_at(opt, hi, plant) - &
                cost_at(opt, lo, plant)) / (2.0d0 * h) < 1.0d-4
        end do
    end function

! ------------------------------------------------------------------------------
    function stationary_discrete(opt, ctrl, plant) result(rst)
        !! Checks that a central difference gradient of the discrete cost
        !! vanishes.
        type(controller_optimizer), intent(in) :: opt
            !! The optimizer settings.
        type(integral_state_feedback_controller), intent(in) :: ctrl
            !! The optimized controller.
        type(discrete_state_space), intent(in) :: plant
            !! The plant.
        logical :: rst
            !! True if stationary.

        real(real64), parameter :: h = 1.0d-5

        type(controller_optimizer) :: single
        type(integral_state_feedback_controller) :: work
        real(real64) :: f(2)
        integer :: i, j

        single = opt
        single%max_evaluations = 1
        rst = .true.
        do j = 1, 3
            do i = 1, 2
                work = ctrl
                call perturb(work, j, merge(-h, h, i == 1))
                call single%optimize(plant, work, f(i))
            end do
            rst = rst .and. abs(f(2) - f(1)) / (2.0d0 * h) < 1.0d-4
        end do
    end function

! ------------------------------------------------------------------------------
    subroutine perturb(ctrl, j, delta)
        !! Perturbs one of the three gains of the test controller.
        type(integral_state_feedback_controller), intent(inout) :: ctrl
            !! The controller.
        integer, intent(in) :: j
            !! The gain index.
        real(real64), intent(in) :: delta
            !! The perturbation.

        if (j <= 2) then
            ctrl%K(1,j) = ctrl%K(1,j) + delta
        else
            ctrl%Ki(1,1) = ctrl%Ki(1,1) + delta
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine scaled_step(t, u, args)
        !! A step excitation scaled by an optional amplitude.
        real(real64), intent(in) :: t
            !! The time.
        real(real64), intent(out), dimension(:) :: u
            !! The excitation.
        class(*), intent(in), optional :: args
            !! The optional real amplitude.

        u = 1.0d0
        if (present(args)) then
            select type (args)
            type is (real(real64))
                u = args
            end select
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check(ok, condition, name)
        !! Records and reports a failed check.
        logical, intent(inout) :: ok
            !! The overall test status.
        logical, intent(in) :: condition
            !! The check result.
        character(len = *), intent(in) :: name
            !! The check name.

        if (.not.condition) then
            ok = .false.
            print *, "TEST FAILED: controls - " // name
        end if
    end subroutine

! ------------------------------------------------------------------------------
    pure function close_c(x, y) result(rst)
        !! Compares complex values with a relative tolerance.
        complex(real64), intent(in) :: x
            !! The computed value.
        complex(real64), intent(in) :: y
            !! The expected value.
        logical :: rst
            !! True if close.

        rst = abs(x - y) <= 1.0d-9 * max(1.0d0, abs(y))
    end function

! ------------------------------------------------------------------------------
    pure function same_set(x, y) result(rst)
        !! Compares two unordered sets of roots.
        complex(real64), intent(in), dimension(:) :: x
            !! The computed values.
        complex(real64), intent(in), dimension(:) :: y
            !! The expected values.
        logical :: rst
            !! True if every expected value is matched.

        integer :: i

        rst = size(x) == size(y)
        if (.not.rst) return
        do i = 1, size(y)
            rst = rst .and. any(abs(x - y(i)) < 1.0d-8)
        end do
    end function

! ------------------------------------------------------------------------------
    function test_local_stability() result(ok)
        !! Tests every fixed-point classification, the returned eigenvalues,
        !! the scale of the zero tolerance, and the tol argument.
        logical :: ok
            !! True if the test passes.

        real(real64) :: a(2, 2), d(3, 3)
        complex(real64) :: ev(2)

        ok = .true.

        ! Damped Duffing oscillator, x" + 0.1 x' + x - 5 x**3 = 0, at x = 0
        ! and at x = sqrt(1/5)
        a = matrix(0.0d0, 1.0d0, -1.0d0, -0.1d0)
        call expect(a, SPCTRM_HYPERBOLIC_FIXED_POINT_SINK, "sink")
        a = matrix(0.0d0, 1.0d0, 2.0d0, -0.1d0)
        call expect(a, SPCTRM_HYPERBOLIC_FIXED_POINT_SADDLE, "saddle")
        a = matrix(0.0d0, 1.0d0, -1.0d0, 0.5d0)
        call expect(a, SPCTRM_HYPERBOLIC_FIXED_POINT_SOURCE, "source")

        ! Centers, including large and small natural frequencies
        a = matrix(1.0d0, 2.0d0, -5.0d0, -1.0d0)
        call expect(a, SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER, "center")
        a = matrix(3.0d7, 5.0d7, -2.0d7, -3.0d7)
        call expect(a, SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER, "fast center")
        a = matrix(0.0d0, 1.0d-20, -1.0d-20, 0.0d0)
        call expect(a, SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER, "slow center")
        a = matrix(-1.0d-20, 0.0d0, 0.0d0, -2.0d-20)
        call expect(a, SPCTRM_HYPERBOLIC_FIXED_POINT_SINK, "slow sink")

        ! Zero eigenvalues are never centers
        a = matrix(0.0d0, 1.0d0, 0.0d0, -2.0d0)
        call expect(a, SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE, &
            "free mass")
        a = matrix(0.0d0, 1.0d0, 0.0d0, 0.0d0)
        call expect(a, SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE, &
            "double integrator")
        a = 0.0d0
        call expect(a, SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE, &
            "zero matrix")
        a = matrix(1.0d0, 0.0d0, 0.0d0, 0.0d0)
        call expect(a, SPCTRM_NONHYPERBOLIC_FIXED_POINT_UNSTABLE, "unstable")

        ! A center pair together with a decaying mode
        d = 0.0d0
        d(1, 2) = 1.0d0
        d(2, 1) = -4.0d0
        d(3, 3) = -1.0d0
        if (determine_local_stability(d) /= &
            SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE) then
            ok = .false.
            print "(A)", "TEST: local stability, mixed center"
        end if

        ! Eigenvalues are returned, and tol overrides the default
        a = matrix(-1.0d-3, 2.0d0, -2.0d0, -1.0d-3)
        if (determine_local_stability(a, ev = ev) /= &
            SPCTRM_HYPERBOLIC_FIXED_POINT_SINK .or. .not.same_set(ev, &
            [cmplx(-1.0d-3, 2.0d0, real64), &
            cmplx(-1.0d-3, -2.0d0, real64)])) then
            ok = .false.
            print "(A)", "TEST: local stability, eigenvalues"
        end if
        if (determine_local_stability(a, tol = 1.0d-2) /= &
            SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER) then
            ok = .false.
            print "(A)", "TEST: local stability, tol"
        end if

    contains
        pure function matrix(a11, a12, a21, a22) result(rst)
            !! Builds a 2-by-2 matrix from its entries listed by row.
            real(real64), intent(in) :: a11
            real(real64), intent(in) :: a12
            real(real64), intent(in) :: a21
            real(real64), intent(in) :: a22
            real(real64) :: rst(2, 2)

            rst = reshape([a11, a21, a12, a22], [2, 2])
        end function

        subroutine expect(mat, flag, name)
            !! Checks the classification of one matrix.
            real(real64), intent(in) :: mat(:,:)
            integer(int32), intent(in) :: flag
            character(len=*), intent(in) :: name

            if (determine_local_stability(mat) /= flag) then
                ok = .false.
                print "(A)", "TEST: local stability, " // name
            end if
        end subroutine
    end function

! ------------------------------------------------------------------------------
end module
