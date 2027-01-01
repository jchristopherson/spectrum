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
module controls_benchmark_signals
    !! The excitation used by the controls benchmark.
    use iso_fortran_env, only : real64
    implicit none
contains
    subroutine unit_step(t, u, args)
        !! Returns a unit step applied at t = 0.
        real(real64), intent(in) :: t
            !! The current simulation time.
        real(real64), intent(out), dimension(:) :: u
            !! The excitation.
        class(*), intent(in), optional :: args
            !! Unused.

        u = 1.0d0
    end subroutine
end module

program controls_benchmark
    !! Benchmarks the controls routines using dense systems with known
    !! responses.  The system is a set of second-order modes, subjected to an
    !! orthogonal similarity transform so that its matrices are dense.
    !! Invalid arguments, timer failures, or incorrect results cause error
    !! stop.  The benchmark README describes the workloads, checks, and output.
    use iso_fortran_env, only : int64, real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use spectrum, only : state_space, transfer_function, discrete_state_space, &
        c2d, d2c, lti_solve, integral_state_feedback_controller, &
        controller_optimizer, SPCTRM_DISCRETIZE_ZOH, &
        SPCTRM_DISCRETIZE_TUSTIN
    use controls_benchmark_signals
    implicit none

    integer, parameter :: sample_count = 5
    integer, parameter :: frequency_count = 256
    integer, parameter :: time_count = 101
    real(real64), parameter :: minimum_seconds = 0.1d0
    real(real64), parameter :: sample_time = 0.05d0
    real(real64), parameter :: end_time = 5.0d0
    real(real64), parameter :: pi = acos(-1.0d0)
    character(len=14), parameter :: names(15) = [character(len=14) :: &
        'poles', 'zeros', 'freq_response', 'ss_to_tf', 'tf_roots', &
        'c2d_zoh', 'c2d_tustin', 'd2c_zoh', 'd2c_tustin', 'lti_solve', &
        'ise', 'ise_discrete', 'gradient_step', 'optimize', 'optimize_disc']
    character(len=*), parameter :: output_format = &
        '(a,",",i0,",",i0,",",f14.3,",",es16.8)'

    type(state_space) :: plant, model_result
    type(discrete_state_space) :: discrete_plant, discrete_result
    type(transfer_function) :: tf, tf_result
    type(integral_state_feedback_controller) :: initial_ctrl, ctrl
    type(controller_optimizer) :: optimizer
    integer :: op, n
    real(real64) :: checksum, cost, reference_cost, initial_cost, dc_gain
    real(real64), allocatable :: omega(:), times(:), solution(:,:)
    real(real64), allocatable :: sigma(:), wd(:)
    complex(real64), allocatable :: roots(:), response(:,:,:)

    if (command_argument_count() == 0) then
        print '(a)', 'operation,states,iterations,median_us,checksum'
        call benchmark_all()
    else
        call profile_from_arguments()
    end if

contains
! ------------------------------------------------------------------------------
    subroutine benchmark_all()
        !! Runs every case of the documented workload matrix.
        integer :: i, j
        integer, parameter :: sizes(6) = [4, 8, 16, 32, 64, 128]

        do i = 1, size(names)
            do j = 1, size(sizes)
                if (valid_case(i, sizes(j))) call run_case(i, sizes(j), 0)
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine profile_from_arguments()
        !! Runs --profile NAME STATES REPETITIONS for a matrix case.  Invalid
        !! arguments or a nonpositive repetition count cause error stop.
        character(len=64) :: arg, operation_name
        integer :: case_id, states, repetitions, ios, i

        if (command_argument_count() /= 4) &
            error stop 'Invalid profile arguments'
        call get_command_argument(1, arg)
        if (trim(arg) /= '--profile') error stop 'Expected --profile'
        call get_command_argument(2, operation_name)
        case_id = 0
        do i = 1, size(names)
            if (trim(operation_name) == names(i)) case_id = i
        end do
        call get_command_argument(3, arg)
        read(arg, *, iostat=ios) states
        if (ios /= 0) error stop 'Invalid state count'
        call get_command_argument(4, arg)
        read(arg, *, iostat=ios) repetitions
        if (ios /= 0) error stop 'Invalid repetition count'
        if (.not.valid_case(case_id, states) .or. repetitions < 1) &
            error stop 'Profile case is not in the matrix'
        call run_case(case_id, states, repetitions)
    end subroutine

! ------------------------------------------------------------------------------
    logical function valid_case(case_id, states) result(valid)
        !! Identifies the supported state counts of each operation.
        integer, intent(in) :: case_id
            !! One-based index into names.
        integer, intent(in) :: states
            !! The plant state count.

        valid = .false.
        select case (case_id)
        case (1:3, 6:10)
            valid = any(states == [4, 16, 64])
        case (4:5)
            valid = any(states == [4, 8, 16])
        case (11:15)
            valid = any(states == [4, 8, 16, 32, 64])
        end select
    end function

! ------------------------------------------------------------------------------
    subroutine run_case(case_id, states, repetitions)
        !! Prepares, validates and times a case, or runs fixed profile repeats.
        integer, intent(in) :: case_id
            !! Index into names.
        integer, intent(in) :: states
            !! The plant state count.
        integer, intent(in) :: repetitions
            !! Positive for profiling; zero selects calibrated benchmarking.

        integer :: i, j, iteration, iterations, sample
        integer(int64) :: start, finish, rate
        real(real64) :: elapsed, samples(sample_count), tmp

        op = case_id
        n = states
        call prepare_case()
        call execute()
        call check_result()
        if (repetitions > 0) then
            do iteration = 1, repetitions
                call execute()
            end do
            call check_result()
            print '(a,1x,i0,1x,i0,1x,es16.8)', trim(names(op)), n, &
                repetitions, checksum
            return
        end if

        call system_clock(count_rate=rate)
        if (rate <= 0) error stop 'SYSTEM_CLOCK is unavailable'
        iterations = 1
        do
            call system_clock(start)
            do iteration = 1, iterations
                call execute()
            end do
            call system_clock(finish)
            elapsed = real(finish - start, real64) / real(rate, real64)
            if (elapsed >= minimum_seconds) exit
            if (iterations > huge(iterations) / 2) &
                error stop 'Timer calibration failed'
            iterations = 2 * iterations
        end do
        do sample = 1, sample_count
            call system_clock(start)
            do iteration = 1, iterations
                call execute()
            end do
            call system_clock(finish)
            samples(sample) = real(finish - start, real64) / &
                real(rate, real64) / iterations
            call check_result()
        end do
        do i = 2, sample_count
            tmp = samples(i)
            j = i - 1
            do while (j >= 1)
                if (samples(j) <= tmp) exit
                samples(j+1) = samples(j)
                j = j - 1
            end do
            samples(j+1) = tmp
        end do
        write(*, output_format) trim(names(op)), n, iterations, &
            samples(3) * 1.0d6, checksum
    end subroutine

! ------------------------------------------------------------------------------
    subroutine prepare_case()
        !! Builds the plant, the excitation data, and the reference values.
        integer :: i
        real(real64), allocatable :: a(:,:), b(:,:), c(:,:), d(:,:), q(:,:), &
            v(:), k(:,:), ki(:,:)

        if (allocated(sigma)) deallocate(sigma, wd)
        allocate(sigma(n/2), wd(n/2), a(n,n), b(n,1), c(1,n), d(1,1), v(n))
        a = 0.0d0
        b = 0.0d0
        c = 0.0d0
        d = 0.0d0
        do i = 1, n / 2
            sigma(i) = 0.5d0 + 0.5d0 * real(i - 1, real64) / real(n, real64)
            wd(i) = 1.0d0 + 9.0d0 * real(i - 1, real64) / real(n/2, real64)
            a(2*i-1, 2*i-1) = -sigma(i)
            a(2*i-1, 2*i) = wd(i)
            a(2*i, 2*i-1) = -wd(i)
            a(2*i, 2*i) = -sigma(i)
            b(2*i, 1) = 1.0d0
            c(1, 2*i-1) = 1.0d0
        end do

        ! A Householder reflector, Q, densifies the modal form.
        do i = 1, n
            v(i) = sin(real(i, real64))
        end do
        v = v / norm2(v)
        q = -2.0d0 * spread(v, 2, n) * spread(v, 1, n)
        do i = 1, n
            q(i,i) = q(i,i) + 1.0d0
        end do
        a = matmul(q, matmul(a, q))
        b = matmul(q, b)
        c = matmul(c, q)
        plant = state_space(a, b, c, d)
        dc_gain = real(modal_response((0.0d0, 0.0d0)), real64)

        if (allocated(omega)) deallocate(omega, times)
        allocate(omega(frequency_count), times(time_count))
        do i = 1, frequency_count
            omega(i) = 0.1d0 + 12.0d0 * real(i - 1, real64) / &
                real(frequency_count - 1, real64)
        end do
        do i = 1, time_count
            times(i) = end_time * real(i - 1, real64) / &
                real(time_count - 1, real64)
        end do

        select case (op)
        case (5)
            tf = plant%to_transfer_function()
        case (8)
            discrete_plant = c2d(plant, sample_time, SPCTRM_DISCRETIZE_ZOH)
        case (9)
            discrete_plant = c2d(plant, sample_time, SPCTRM_DISCRETIZE_TUSTIN)
        case (11:15)
            allocate(k(1,n), ki(1,1))
            k = 0.0d0
            ki = 0.1d0 / dc_gain
            initial_ctrl = integral_state_feedback_controller(k, ki)
            if (op == 12 .or. op == 15) then
                discrete_plant = c2d(plant, sample_time, SPCTRM_DISCRETIZE_ZOH)
                reference_cost = discrete_parseval_ise(ki(1,1))
                initial_cost = initial_ctrl%integral_squared_error( &
                    discrete_plant)
            else
                reference_cost = parseval_ise(ki(1,1))
                initial_cost = initial_ctrl%integral_squared_error(plant)
            end if
            optimizer%tolerance = 1.0d-10
            ! One evaluation runs only the initial cost and gradient.
            optimizer%max_evaluations = 20
            if (op == 13) optimizer%max_evaluations = 1
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine execute()
        !! Calls the selected public routine, including result assignment.
        select case (op)
        case (1)
            roots = plant%poles()
        case (2)
            roots = plant%zeros()
        case (3)
            response = plant%evaluate_transfer_function(omega)
        case (4)
            tf_result = plant%to_transfer_function()
        case (5)
            roots = tf%poles()
        case (6)
            discrete_result = c2d(plant, sample_time, SPCTRM_DISCRETIZE_ZOH)
        case (7)
            discrete_result = c2d(plant, sample_time, SPCTRM_DISCRETIZE_TUSTIN)
        case (8)
            model_result = d2c(discrete_plant, SPCTRM_DISCRETIZE_ZOH)
        case (9)
            model_result = d2c(discrete_plant, SPCTRM_DISCRETIZE_TUSTIN)
        case (10)
            solution = lti_solve(plant, unit_step, times, &
                spread(0.0d0, 1, n))
        case (11)
            cost = initial_ctrl%integral_squared_error(plant)
        case (12)
            cost = initial_ctrl%integral_squared_error(discrete_plant)
        case (13:14)
            ctrl = initial_ctrl
            call optimizer%optimize(plant, ctrl, cost)
        case (15)
            ctrl = initial_ctrl
            call optimizer%optimize(discrete_plant, ctrl, cost)
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_result()
        !! Validates the results against analytical or independent references.
        !! Invalid results cause error stop; success sets the checksum.
        integer :: i, j
        real(real64) :: error, t
        complex(real64) :: s, h, expected

        select case (op)
        case (1, 5)
            if (size(roots) /= n) error stop 'Incorrect pole count'
            error = 0.0d0
            do i = 1, n / 2
                s = cmplx(-sigma(i), wd(i), real64)
                error = max(error, minval(abs(roots - s)))
                error = max(error, minval(abs(roots - conjg(s))))
            end do
            if (op == 1 .and. error > 1.0d-8) error stop 'Pole mismatch'
            if (op == 5 .and. error > 1.0d-2) error stop 'TF pole mismatch'
            checksum = sum(abs(roots))
        case (2)
            if (size(roots) /= n - 2) error stop 'Incorrect zero count'
            do i = 1, size(roots)
                if (abs(modal_response(roots(i))) > 1.0d-7 * &
                    modal_magnitude(roots(i))) error stop 'Zero mismatch'
            end do
            checksum = sum(abs(roots))
        case (3)
            if (any(shape(response) /= [1, 1, frequency_count])) &
                error stop 'Incorrect response shape'
            do i = 1, frequency_count
                expected = modal_response(cmplx(0.0d0, omega(i), real64))
                if (abs(response(1,1,i) - expected) > &
                    1.0d-9 * max(1.0d0, abs(expected))) &
                    error stop 'Frequency response mismatch'
            end do
            checksum = sum(abs(response))
        case (4)
            call check_transfer_function(tf_result)
        case (6:7)
            do i = 1, 4
                s = exp(cmplx(0.0d0, 0.1d0 * i, real64))
                h = discrete_response(discrete_result, s)
                if (op == 6) then
                    expected = zoh_response(s)
                else
                    expected = modal_response(2.0d0 / sample_time * &
                        (s - 1.0d0) / (s + 1.0d0))
                end if
                if (abs(h - expected) > 1.0d-8 * max(1.0d0, abs(expected))) &
                    error stop 'Discretization mismatch'
            end do
            checksum = sum(abs(discrete_result%A))
        case (8:9)
            error = max(maxval(abs(model_result%A - plant%A)), &
                maxval(abs(model_result%B - plant%B)), &
                maxval(abs(model_result%C - plant%C)))
            if (error > 1.0d-8) error stop 'Continuous conversion mismatch'
            checksum = sum(abs(model_result%A))
        case (10)
            if (any(shape(solution) /= [time_count, 2])) &
                error stop 'Incorrect solution shape'
            do j = 1, time_count
                t = solution(j,1)
                if (abs(solution(j,2) - step_response(t)) > 2.0d-3) &
                    error stop 'Step response mismatch'
            end do
            checksum = sum(abs(solution(:,2)))
        case (11:12)
            if (abs(cost - reference_cost) > 1.0d-4 * reference_cost) &
                error stop 'ISE mismatch'
            checksum = cost
        case (13)
            if (abs(cost - reference_cost) > 1.0d-4 * reference_cost) &
                error stop 'Initial cost mismatch'
            checksum = cost
        case (14:15)
            if (.not.ieee_is_finite(cost) .or. cost > initial_cost) &
                error stop 'The optimizer failed to reduce the cost'
            if (op == 14) then
                if (.not.ctrl%is_stable(plant)) error stop 'Unstable gains'
            else
                if (.not.ctrl%is_stable(discrete_plant)) &
                    error stop 'Unstable gains'
            end if
            checksum = cost
        end select
        if (.not.ieee_is_finite(checksum) .or. checksum <= 0.0d0) &
            error stop 'Invalid checksum'
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_transfer_function(g)
        !! Compares a transfer function with the modal response.
        type(transfer_function), intent(in) :: g
            !! The transfer function.

        integer :: i
        complex(real64) :: s, expected

        do i = 1, 4
            s = cmplx(0.0d0, 2.0d0 * i, real64)
            expected = modal_response(s)
            if (abs(g%evaluate(s) - expected) > &
                1.0d-5 * max(1.0d0, abs(expected))) &
                error stop 'Transfer function mismatch'
        end do
        checksum = sum(abs(g%denominator))
    end subroutine

! ------------------------------------------------------------------------------
    pure function modal_response(s) result(rst)
        !! Evaluates the exact transfer function as a sum of modes.
        complex(real64), intent(in) :: s
            !! The Laplace variable.
        complex(real64) :: rst
            !! The response.

        integer :: i

        rst = (0.0d0, 0.0d0)
        do i = 1, n / 2
            rst = rst + wd(i) / ((s + sigma(i))**2 + wd(i)**2)
        end do
    end function

! ------------------------------------------------------------------------------
    pure function modal_magnitude(s) result(rst)
        !! Sums the modal magnitudes, which scale the zero residual.
        complex(real64), intent(in) :: s
            !! The Laplace variable.
        real(real64) :: rst
            !! The sum of magnitudes.

        integer :: i

        rst = 0.0d0
        do i = 1, n / 2
            rst = rst + abs(wd(i) / ((s + sigma(i))**2 + wd(i)**2))
        end do
    end function

! ------------------------------------------------------------------------------
    pure function zoh_response(z) result(rst)
        !! Evaluates the exact zero-order hold discrete response, mode by mode.
        complex(real64), intent(in) :: z
            !! The z-domain variable.
        complex(real64) :: rst
            !! The response.

        integer :: i
        complex(real64) :: p, residue

        ! Each mode is 2 Re{ r / (s - p) } with p = -sigma + j wd.
        rst = (0.0d0, 0.0d0)
        do i = 1, n / 2
            p = cmplx(-sigma(i), wd(i), real64)
            residue = cmplx(0.0d0, -0.5d0, real64)
            rst = rst + residue / p * (exp(p * sample_time) - 1.0d0) / &
                (z - exp(p * sample_time)) + &
                conjg(residue / p) * (exp(conjg(p) * sample_time) - 1.0d0) / &
                (z - exp(conjg(p) * sample_time))
        end do
    end function

! ------------------------------------------------------------------------------
    pure function step_response(t) result(rst)
        !! Evaluates the exact continuous unit step response.
        real(real64), intent(in) :: t
            !! The time.
        real(real64) :: rst
            !! The output.

        integer :: i

        rst = 0.0d0
        do i = 1, n / 2
            rst = rst + wd(i) / (sigma(i)**2 + wd(i)**2) * (1.0d0 - &
                exp(-sigma(i) * t) * (cos(wd(i) * t) + &
                sigma(i) / wd(i) * sin(wd(i) * t)))
        end do
    end function

! ------------------------------------------------------------------------------
    function discrete_response(sys, z) result(rst)
        !! Evaluates a discrete SISO model at z using its state-space form.
        type(discrete_state_space), intent(in) :: sys
            !! The discrete model.
        complex(real64), intent(in) :: z
            !! The z-domain variable.
        complex(real64) :: rst
            !! The response.

        type(state_space) :: shim
        complex(real64), allocatable :: h(:,:)

        shim = state_space(sys%A, sys%B, sys%C, sys%D)
        h = shim%evaluate_transfer_function(z)
        rst = h(1,1)
    end function

! ------------------------------------------------------------------------------
    function parseval_ise(gain) result(rst)
        !! Computes the ISE of the integral-only loop by integrating
        !! |1/(jw + Ki H(jw))|**2 over frequency (Parseval's theorem).
        real(real64), intent(in) :: gain
            !! The integral gain.
        real(real64) :: rst
            !! The ISE.

        integer, parameter :: points = 200000
        integer :: i
        real(real64), parameter :: scale = 0.1d0
        real(real64) :: theta, w, step
        complex(real64) :: s

        step = 0.5d0 * pi / points
        rst = 0.0d0
        do i = 1, points
            theta = (i - 0.5d0) * step
            w = scale * tan(theta)
            s = cmplx(0.0d0, w, real64)
            rst = rst + step * scale / cos(theta)**2 / &
                abs(s + gain * modal_response(s))**2
        end do
        rst = rst / pi
    end function

! ------------------------------------------------------------------------------
    function discrete_parseval_ise(gain) result(rst)
        !! Computes the discrete ISE of the integral-only loop from
        !! Ts |1/(z - 1 + Ki Ts H(z))|**2 integrated around the unit circle.
        real(real64), intent(in) :: gain
            !! The integral gain.
        real(real64) :: rst
            !! The ISE.

        integer, parameter :: points = 200000
        integer :: i
        real(real64) :: theta, step
        complex(real64) :: z

        step = pi / points
        rst = 0.0d0
        do i = 1, points
            theta = (i - 0.5d0) * step
            z = exp(cmplx(0.0d0, theta, real64))
            rst = rst + step / abs(z - 1.0d0 + gain * sample_time * &
                zoh_response(z))**2
        end do
        rst = sample_time * rst / pi
    end function
end program
