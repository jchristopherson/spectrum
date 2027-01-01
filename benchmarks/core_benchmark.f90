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
!
program core_benchmark
    !! Benchmarks convolution and sampled-data calculus, or profiles one case.
    !! Invalid arguments, timer failures, or incorrect results cause error stop.
    !! See the benchmark README for workload, validation, and output details.
    use iso_fortran_env, only : int32, int64, real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use spectrum, only : convolve, deconvolve, SPCTRM_FULL_CONVOLUTION, &
        SPCTRM_CENTRAL_CONVOLUTION, finite_difference, stencil_diff_5, &
        stencil_second_diff_5, filter_diff, tvr_derivative, integrate
    implicit none

    integer, parameter :: sample_count = 5
    real(real64), parameter :: minimum_seconds = 0.1d0
    real(real64), parameter :: dt = 1.0d-3, cutoff = 15.0d0
    character(len=24), parameter :: names(12) = [character(len=24) :: &
        'convolve_full', 'convolve_central', 'deconvolve_full', &
        'deconvolve_central', 'finite_uniform', 'finite_nonuniform', &
        'stencil_first', 'stencil_second', 'filter_diff', 'integrate', &
        'tvr_sparse', 'tvr_dense']
    character(len=*), parameter :: output_format = &
        '(a,",",i0,",",i0,",",i0,",",i0,",",f12.3,",",es16.8)'
    integer :: op, n, parameter_value, solver_iterations
    real(real64) :: checksum
    real(real64), allocatable, dimension(:) :: x, t, kernel, expected, result
    real(real64), allocatable, dimension(:,:) :: filtered

    if (command_argument_count() == 0) then
        print '(a)', 'operation,length,parameter,iterations,' // &
            'solver_iterations,median_us,checksum'
        call benchmark_all()
    else
        call profile_from_arguments()
    end if

contains
! ------------------------------------------------------------------------------
    subroutine benchmark_all()
        !! Runs the documented convolution and calculus workload matrix.
        integer :: i, j, k
        integer, parameter :: convolution_lengths(2) = [1024, 4096]
        integer, parameter :: kernel_lengths(2) = [9, 33]
        integer, parameter :: calculus_lengths(2) = [4096, 16384]
        integer, parameter :: sparse_lengths(2) = [256, 1024]
        integer, parameter :: dense_lengths(3) = [32, 128, 256]

        do i = 1, 2
            do j = 1, 2
                do k = 1, 4
                    call run_case( &
                        k, &
                        convolution_lengths(i), &
                        kernel_lengths(j), &
                        0 &
                    )
                end do
            end do
        end do
        do i = 1, 2
            do k = 5, 10
                call run_case(k, calculus_lengths(i), 0, 0)
            end do
            call run_case(11, sparse_lengths(i), 3, 0)
        end do
        do i = 1, size(dense_lengths)
            call run_case(12, dense_lengths(i), 3, 0)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine profile_from_arguments()
        !! Runs --profile NAME LENGTH PARAMETER REPETITIONS for one matrix case.
        !! Invalid arguments or a nonpositive repetition count cause error stop.
        character(len=64) :: arg, operation_name
        integer :: case_id, length_arg, parameter_arg, repetitions, ios, i

        if (command_argument_count() /= 5) &
            error stop 'Invalid profile arguments'
        call get_command_argument(1, arg)
        if (trim(arg) /= '--profile') error stop 'Expected --profile'
        call get_command_argument(2, operation_name)
        case_id = 0
        do i = 1, size(names)
            if (trim(operation_name) == names(i)) case_id = i
        end do
        call get_command_argument(3, arg)
        read(arg, *, iostat=ios) length_arg
        if (ios /= 0) error stop 'Invalid length'
        call get_command_argument(4, arg)
        read(arg, *, iostat=ios) parameter_arg
        if (ios /= 0) error stop 'Invalid parameter'
        call get_command_argument(5, arg)
        read(arg, *, iostat=ios) repetitions
        if (ios /= 0) error stop 'Invalid repetition count'
        if (.not. valid_case(case_id, length_arg, parameter_arg) .or. &
            repetitions < 1) error stop 'Profile case is not in the matrix'
        call run_case(case_id, length_arg, parameter_arg, repetitions)
    end subroutine

! ------------------------------------------------------------------------------
    logical function valid_case(case_id, length_arg, parameter_arg) &
        result(valid)
        !! Returns whether the case belongs to the documented workload matrix.
        integer, intent(in) :: case_id
            !! One-based index into names.
        integer, intent(in) :: length_arg
            !! Signal length.
        integer, intent(in) :: parameter_arg
            !! Kernel length, TVR iteration count, or zero.

        valid = .false.
        select case (case_id)
        case (1:4)
            valid = (length_arg == 1024 .or. length_arg == 4096) .and. &
                (parameter_arg == 9 .or. parameter_arg == 33)
        case (5:10)
            valid = (length_arg == 4096 .or. length_arg == 16384) .and. &
                parameter_arg == 0
        case (11)
            valid = (length_arg == 256 .or. length_arg == 1024) .and. &
                parameter_arg == 3
        case (12)
            valid = (length_arg == 32 .or. length_arg == 128 .or. &
                length_arg == 256) .and. parameter_arg == 3
        end select
    end function

! ------------------------------------------------------------------------------
    subroutine run_case(case_id, length_arg, parameter_arg, repetitions)
        !! Prepares, validates and times a case, or runs fixed profile repeats.
        !! A failed timer, calibration or output check causes error stop.
        integer, intent(in) :: case_id
            !! Index into names.
        integer, intent(in) :: length_arg
            !! Signal length.
        integer, intent(in) :: parameter_arg
            !! Kernel length, TVR iteration count, or zero.
        integer, intent(in) :: repetitions
            !! Positive for profiling; zero selects calibrated benchmarking.
        integer :: i, iteration, iterations, sample, j
        integer(int64) :: start, finish, rate
        real(real64) :: elapsed, times(sample_count), tmp

        op = case_id
        n = length_arg
        parameter_value = parameter_arg
        solver_iterations = 0
        call prepare_case()
        call execute()
        call check_result()
        if (repetitions > 0) then
            do iteration = 1, repetitions
                call execute()
            end do
            call check_result()
            print '(a,1x,i0,1x,i0,1x,es16.8)', trim(names(op)), &
                repetitions, solver_iterations, checksum
        else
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
                times(sample) = real(finish - start, real64) / &
                    real(rate, real64) / iterations
                call check_result()
            end do
            do i = 2, sample_count
                tmp = times(i)
                j = i - 1
                do while (j >= 1)
                    if (times(j) <= tmp) exit
                    times(j+1) = times(j)
                    j = j - 1
                end do
                times(j+1) = tmp
            end do
            write(*, output_format) trim(names(op)), n, parameter_value, &
                iterations, solver_iterations, times(3) * 1.0d6, checksum
        end if
        deallocate(x, t)
        if (allocated(kernel)) deallocate(kernel)
        if (allocated(expected)) deallocate(expected)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine prepare_case()
        !! Creates deterministic inputs and independent convolution references.
        integer :: i, j, m, source_length, full_length, check_iterations
        real(real64), allocatable, dimension(:) :: source, full, check

        allocate(x(n), t(n))
        do i = 1, n
            t(i) = dt * (i - 1)
        end do
        if (op <= 4) then
            m = parameter_value
            full_length = n + m - 1
            allocate(kernel(m), full(full_length), source(n))
            do i = 1, m
                kernel(i) = 0.5d0**(i - 1)
            end do
            do i = 1, n
                source(i) = 1.0d0 + sin(0.013d0 * i) + 0.25d0 * cos(0.031d0 * i)
            end do
            if (op >= 3) source(n-m+2:n) = 0.0d0
            full = 0.0d0
            do i = 1, n
                do j = 1, m
                    full(i+j-1) = full(i+j-1) + source(i) * kernel(j)
                end do
            end do
            if (op <= 2) then
                x = source
                if (op == 1) then
                    expected = full
                else
                    expected = full((m+1)/2:(m+1)/2+n-1)
                end if
            else
                source_length = n - m + 1
                x = full(:n)
                full = 0.0d0
                full(:source_length) = source(:source_length)
                if (op == 3) then
                    expected = full
                else
                    expected = full((m+1)/2:(m+1)/2+n-1)
                end if
            end if
        else if (op == 6) then
            do i = 1, n
                t(i) = t(i) + 0.1d0 * dt * sin(0.01d0 * i)
            end do
            x = sin(2.0d0 * t)
        else if (op == 10) then
            x = cos(2.0d0 * t)
        else if (op == 11 .or. op == 12) then
            x = 2.0d0 * t + 3.0d0 + 0.05d0 * sin(13.0d0 * t)
            check = tvr_derivative(dt, 2.0d0 * t + 3.0d0, 1.0d0, &
                maxiter=parameter_value, tol=0.0d0, use_sparse=op == 11, &
                niter=check_iterations)
            if (.not. allocated(check)) error stop 'Missing TVR check result'
            if (size(check) /= n .or. check_iterations /= parameter_value) &
                error stop 'Incorrect TVR check result'
            if (.not. all(ieee_is_finite(check))) &
                error stop 'Non-finite TVR check result'
            if (op == 11 .and. maxval(abs(check - 2.0d0)) > 1.0d-5) &
                error stop 'TVR linear-signal check failed'
            if (op == 12 .and. maxval(abs(check - 2.0d0)) > 0.1d0) &
                error stop 'Dense TVR linear-signal check failed'
        else
            x = sin(2.0d0 * t)
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine execute()
        !! Runs the selected public routine, including result assignment.
        select case (op)
        case (1)
            result = convolve(x, kernel, SPCTRM_FULL_CONVOLUTION)
        case (2)
            result = convolve(x, kernel, SPCTRM_CENTRAL_CONVOLUTION)
        case (3)
            result = deconvolve(x, kernel, SPCTRM_FULL_CONVOLUTION)
        case (4)
            result = deconvolve(x, kernel, SPCTRM_CENTRAL_CONVOLUTION)
        case (5)
            result = finite_difference(dt, x)
        case (6)
            result = finite_difference(t, x)
        case (7)
            result = stencil_diff_5(dt, x)
        case (8)
            result = stencil_second_diff_5(dt, x)
        case (9)
            filtered = filter_diff(dt, x, cutoff)
        case (10)
            result = integrate(dt, x, 1.25d0)
        case (11, 12)
            result = tvr_derivative(dt, x, 1.0d0, maxiter=parameter_value, &
                tol=0.0d0, use_sparse=op == 11, niter=solver_iterations)
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_result()
        !! Checks shapes, finite values, analytical references, and iterations.
        !! Calls error stop if any check fails; updates checksum on success.
        integer :: i
        real(real64) :: current_y, current_v, predicted_y, predicted_v
        real(real64) :: previous_y, previous_v, wn, damping, vdot

        if (op == 9) then
            if (.not. allocated(filtered)) error stop 'Missing filtered result'
            if (size(filtered, 1) /= n .or. size(filtered, 2) /= 2) &
                error stop 'Incorrect filtered result size'
            if (.not. all(ieee_is_finite(filtered))) &
                error stop 'Non-finite filtered result'
            wn = 2.0d0 * acos(-1.0d0) * cutoff
            damping = sqrt(2.0d0) * wn
            current_y = x(1)
            current_v = (x(2) - x(1)) / dt
            if (abs(filtered(1,1) - current_y) > 1.0d-9 .or. &
                abs(filtered(1,2) - current_v) > 1.0d-9) &
                error stop 'Filtered derivative initial condition mismatch'
            do i = 2, n
                previous_y = current_y
                previous_v = current_v
                vdot = wn**2 * (x(i-1) - previous_y) - damping * previous_v
                predicted_y = previous_y + dt * previous_v
                predicted_v = previous_v + dt * vdot
                current_y = previous_y + dt * predicted_v
                current_v = previous_v + dt * &
                    (wn**2 * (x(i) - predicted_y) - damping * predicted_v)
                if (abs(filtered(i,1) - current_y) > 1.0d-9 .or. &
                    abs(filtered(i,2) - current_v) > 1.0d-9) &
                    error stop 'Filtered derivative reference mismatch'
            end do
            checksum = sum(abs(filtered))
        else
            if (.not. allocated(result)) error stop 'Missing result'
            if (op <= 4) then
                if (size(result) /= size(expected)) &
                    error stop 'Incorrect convolution result size'
            else
                if (size(result) /= n) &
                    error stop 'Incorrect calculus result size'
            end if
            if (.not. all(ieee_is_finite(result))) &
                error stop 'Non-finite result'
            select case (op)
            case (1:4)
                if (maxval(abs(result - expected)) > 1.0d-8) &
                    error stop 'Convolution reference mismatch'
            case (5, 6)
                if (maxval(abs(result(2:n-1) - 2.0d0 * cos(2.0d0 * &
                    t(2:n-1)))) > 1.0d-4) &
                    error stop 'Finite-difference reference mismatch'
            case (7)
                if (maxval(abs(result(3:n-2) - 2.0d0 * cos(2.0d0 * &
                    t(3:n-2)))) > 1.0d-6) &
                    error stop 'First stencil reference mismatch'
            case (8)
                if (maxval(abs(result(3:n-2) + 4.0d0 * sin(2.0d0 * &
                    t(3:n-2)))) > 1.0d-6) &
                    error stop 'Second stencil reference mismatch'
            case (10)
                if (maxval(abs(result - 1.25d0 - 0.5d0 * sin(2.0d0 * t))) &
                    > 5.0d-6) error stop 'Integration reference mismatch'
            case (11, 12)
                if (solver_iterations /= parameter_value) &
                    error stop 'Unexpected TVR iteration count'
            end select
            checksum = sum(abs(result))
        end if
        if (.not. ieee_is_finite(checksum) .or. checksum <= 0.0d0) &
            error stop 'Invalid checksum'
    end subroutine
end program
