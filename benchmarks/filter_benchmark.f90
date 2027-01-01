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
program filter_benchmark
    !! Measures public filtering and design routines, or runs one profile case.
    !! Invalid arguments, a failed timer, or an invalid result cause error stop.
    !! See the benchmark README for workload and output details.
    use iso_fortran_env, only : int32, int64, real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use spectrum, only : filter, moving_average_filter, gaussian_filter, &
        sinc_filter, tv_filter, design_fir_filter, design_iir_filter, &
        butterworth_filter_order, filter_frequency_response
    implicit none

    integer, parameter :: sample_count = 5
    real(real64), parameter :: minimum_seconds = 0.1d0
    real(real64), parameter :: fs = 1024.0d0, pi = acos(-1.0d0)
    character(len=24), parameter :: names(10) = [character(len=24) :: &
        'filter_fir', 'filter_iir', 'moving_average', 'gaussian', 'sinc', &
        'tv', 'design_fir', 'design_iir', 'butterworth_order', 'response']
    character(len=*), parameter :: output_format = &
        '(a,",",i0,",",i0,",",i0,",",f12.3,",",es16.8)'
    integer :: op, n, parameter_value, order_result
    real(real64) :: checksum
    real(real64), allocatable, dimension(:) :: x, b, a, frequencies, result
    real(real64), allocatable, dimension(:) :: design_b, design_a
    complex(real64), allocatable, dimension(:) :: response

    if (command_argument_count() /= 0) then
        call profile_from_arguments()
    else
        print '(a)', 'operation,length,parameter,iterations,median_us,checksum'
        call benchmark_all()
    end if

contains
! ------------------------------------------------------------------------------
    subroutine benchmark_all()
        !! Runs the documented matrix of filtering and design cases.
        integer :: i, j, k
        integer, parameter :: lengths(2) = [4096, 16384]
        integer, parameter :: kernel_sizes(2) = [17, 65]
        integer, parameter :: orders(2) = [4, 8]
        integer, parameter :: tv_iterations(2) = [10, 40]

        do i = 1, 2
            do j = 1, 2
                do k = 1, 4
                    if (k == 2) then
                        call run_case(k, lengths(i), orders(j), 0)
                    else
                        call run_case(k, lengths(i), kernel_sizes(j), 0)
                    end if
                end do
                call run_case(6, lengths(i), tv_iterations(j), 0)
            end do
            call run_case(5, lengths(i), 128, 0)
        end do
        do i = 1, 2
            call run_case(7, 0, kernel_sizes(i), 0)
            call run_case(8, 0, orders(i), 0)
        end do
        call run_case(9, 0, 0, 0)
        do i = 1, 2
            do j = 1, 2
                call run_case(10, lengths(i) / 4, kernel_sizes(j), 0)
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine profile_from_arguments()
        !! Parses --profile NAME LENGTH PARAMETER REPETITIONS and runs one case.
        !! Each argument must be a case from the documented benchmark matrix;
        !! repetitions must be positive. Invalid input causes error stop.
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
        !! Identifies supported profile cases from the benchmark matrix.
        integer, intent(in) :: case_id
            !! One-based index into names.
        integer, intent(in) :: length_arg
            !! Signal or frequency count; zero for scalar design cases.
        integer, intent(in) :: parameter_arg
            !! Case-specific kernel size, order, cutoff or iteration count.
        logical :: signal_length

        signal_length = length_arg == 4096 .or. length_arg == 16384
        valid = .false.
        select case (case_id)
        case (1, 3, 4)
            valid = signal_length .and. &
                (parameter_arg == 17 .or. parameter_arg == 65)
        case (2)
            valid = signal_length .and. &
                (parameter_arg == 4 .or. parameter_arg == 8)
        case (5)
            valid = signal_length .and. parameter_arg == 128
        case (6)
            valid = signal_length .and. &
                (parameter_arg == 10 .or. parameter_arg == 40)
        case (7)
            valid = length_arg == 0 .and. &
                (parameter_arg == 17 .or. parameter_arg == 65)
        case (8)
            valid = length_arg == 0 .and. &
                (parameter_arg == 4 .or. parameter_arg == 8)
        case (9)
            valid = length_arg == 0 .and. parameter_arg == 0
        case (10)
            valid = (length_arg == 1024 .or. length_arg == 4096) .and. &
                (parameter_arg == 17 .or. parameter_arg == 65)
        end select
    end function

! ------------------------------------------------------------------------------
    subroutine run_case(case_id, length_arg, parameter_arg, repetitions)
        !! Prepares a case, validates it and measures batches or profiles calls.
        !! A failed clock, calibration or correctness check causes error stop.
        integer, intent(in) :: case_id
            !! Index into names.
        integer, intent(in) :: length_arg
            !! Signal or frequency count, or zero for coefficient design.
        integer, intent(in) :: parameter_arg
            !! Workload parameter described by valid_case.
        integer, intent(in) :: repetitions
            !! Positive for profiling; zero selects calibrated benchmarking.
        integer :: i, iteration, iterations, sample, j
        integer(int64) :: start, finish, rate
        real(real64) :: elapsed, times(sample_count), tmp

        op = case_id
        n = length_arg
        parameter_value = parameter_arg
        call prepare_case()
        call execute()
        call check_result()
        if (repetitions > 0) then
            do iteration = 1, repetitions
                call execute()
            end do
            call check_result()
            print '(a,1x,i0,1x,es16.8)', trim(names(op)), repetitions, checksum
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
                iterations, times(3) * 1.0d6, checksum
        end if
        if (allocated(x)) deallocate(x)
        if (allocated(b)) deallocate(b)
        if (allocated(a)) deallocate(a)
        if (allocated(frequencies)) deallocate(frequencies)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine prepare_case()
        !! Constructs deterministic signals and coefficients outside timing.
        !! Stops if the requested filter coefficients cannot be designed.
        integer :: i

        if (op <= 6) then
            allocate(x(n))
            do i = 1, n
                x(i) = 1.0d0 + sin(2.0d0 * pi * 64 * (i - 1) / fs) + &
                    0.25d0 * cos(2.0d0 * pi * 256 * (i - 1) / fs)
            end do
        end if
        if (op == 1 .or. op == 10) then
            allocate(b(parameter_value), a(1))
            b = 1.0d0 / parameter_value
            a = 1.0d0
        else if (op == 2) then
            call design_iir_filter(int(parameter_value, int32), &
                100.0d0, fs, b, a)
            if (.not. allocated(a) .or. .not. allocated(b)) &
                error stop 'IIR setup failed'
        end if
        if (op == 10) then
            allocate(frequencies(n))
            do i = 1, n
                frequencies(i) = 0.5d0 * fs * (i - 1) / (n - 1)
            end do
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine execute()
        !! Executes the selected operation, including its output allocation.
        select case (op)
        case (1, 2)
            result = filter(b, a, x)
        case (3)
            result = moving_average_filter(int(parameter_value, int32), x)
        case (4)
            result = gaussian_filter(x, 3.0d0, int(parameter_value, int32))
        case (5)
            result = sinc_filter(128.0d0, fs, x)
        case (6)
            result = tv_filter(x, 0.5d0, int(parameter_value, int32))
        case (7)
            call design_fir_filter(int(parameter_value, int32), &
                100.0d0, fs, design_b, design_a)
        case (8)
            call design_iir_filter(int(parameter_value, int32), &
                100.0d0, fs, design_b, design_a)
        case (9)
            order_result = butterworth_filter_order( &
                100.0d0, fs, 200.0d0, 1.0d0, 40.0d0)
        case (10)
            response = filter_frequency_response(b, a, frequencies, fs)
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_result()
        !! Validates outputs and computes a checksum outside the timed region.
        !! Stops for missing, incorrectly sized, non-finite or incorrect output.
        integer :: i, j, index, half
        real(real64) :: expected, weight, weight_sum, tolerance
        real(real64), allocatable, dimension(:) :: reference, z, next_z

        tolerance = 1.0d-9
        select case (op)
        case (1:6)
            if (.not. allocated(result)) error stop 'Missing filter output'
            if (size(result) /= n) error stop 'Incorrect filter output size'
            if (.not. all(ieee_is_finite(result))) &
                error stop 'Non-finite filter output'
            if (op <= 3) then
                allocate(reference(n), source=0.0d0)
                if (op == 3) then
                    do i = 1, n
                        do j = 1, min(i, parameter_value)
                            reference(i) = reference(i) + x(i-j+1) / &
                                parameter_value
                        end do
                    end do
                else
                    do i = 1, n
                        do j = 1, min(i, size(b))
                            reference(i) = reference(i) + b(j) * x(i-j+1)
                        end do
                        do j = 2, min(i, size(a))
                            reference(i) = reference(i) - &
                                a(j) * reference(i-j+1)
                        end do
                        reference(i) = reference(i) / a(1)
                    end do
                end if
                if (maxval(abs(result - reference)) > tolerance) &
                    error stop 'Filter reference mismatch'
            else if (op == 4) then
                half = (parameter_value - 1) / 2
                weight_sum = 0.0d0
                do j = -half, half
                    weight_sum = weight_sum + exp(-0.5d0 * &
                        (6.0d0 * j / (parameter_value - 1))**2)
                end do
                do i = 1, 3
                    select case (i)
                    case (1)
                        index = 1
                    case (2)
                        index = n / 2
                    case (3)
                        index = n
                    end select
                    expected = 0.0d0
                    do j = -half, half
                        if (index - j < 1 .or. index - j > n) cycle
                        weight = exp(-0.5d0 * &
                            (6.0d0 * j / (parameter_value - 1))**2)
                        expected = expected + weight * x(index-j) / weight_sum
                    end do
                    if (abs(result(index) - expected) > tolerance) &
                        error stop 'Gaussian reference mismatch'
                end do
            else if (op == 5) then
                do i = 1, n
                    expected = 1.0d0 + sin(2.0d0 * pi * 64 * (i - 1) / fs)
                    if (abs(result(i) - expected) > tolerance) &
                        error stop 'Sinc frequency rejection failed'
                end do
            else if (op == 6) then
                allocate(reference(n), z(n - 1), next_z(n - 1))
                z = 0.0d0
                do j = 1, parameter_value
                    reference(1) = x(1) + z(1)
                    do i = 2, n - 1
                        reference(i) = x(i) + z(i) - z(i - 1)
                    end do
                    reference(n) = x(n) - z(n - 1)
                    do i = 1, n - 1
                        next_z(i) = max(-0.25d0, min(0.25d0, z(i) + &
                            (reference(i+1) - reference(i)) / 4.0d0))
                    end do
                    z = next_z
                end do
                if (maxval(abs(result - reference)) > tolerance) &
                    error stop 'Total-variation reference mismatch'
            end if
            checksum = sum(abs(result))
        case (7, 8)
            if (.not. allocated(design_b) .or. .not. allocated(design_a)) &
                error stop 'Missing designed coefficients'
            if (op == 7) then
                if (size(design_b) /= parameter_value .or. &
                    size(design_a) /= 1) error stop 'Incorrect FIR size'
                if (maxval(abs(design_b - design_b(size(design_b):1:-1))) &
                    > tolerance) error stop 'FIR coefficients not symmetric'
            else
                if (size(design_b) /= parameter_value + 1 .or. &
                    size(design_a) /= parameter_value + 1) &
                    error stop 'Incorrect IIR size'
            end if
            if (.not. all(ieee_is_finite(design_b)) .or. &
                .not. all(ieee_is_finite(design_a))) &
                error stop 'Non-finite designed coefficients'
            if (abs(sum(design_b) / sum(design_a) - 1.0d0) > tolerance) &
                error stop 'Incorrect designed DC gain'
            checksum = sum(abs(design_b)) + sum(abs(design_a))
        case (9)
            if (order_result /= 7) error stop 'Incorrect Butterworth order'
            checksum = real(order_result, real64)
        case (10)
            if (.not. allocated(response)) error stop 'Missing response'
            if (size(response) /= n) error stop 'Incorrect response size'
            if (.not. all(ieee_is_finite(real(response, real64))) .or. &
                .not. all(ieee_is_finite(aimag(response)))) &
                error stop 'Non-finite response'
            if (abs(response(1) - cmplx(1.0d0, 0.0d0, real64)) > tolerance) &
                error stop 'Incorrect response DC gain'
            checksum = sum(abs(response))
        end select
        if (.not. ieee_is_finite(checksum) .or. checksum <= 0.0d0) &
            error stop 'Invalid checksum'
    end subroutine
end program
