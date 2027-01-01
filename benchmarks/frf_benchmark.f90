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
program frf_benchmark
    !! Benchmarks transfer estimators and an ODE frequency sweep.
    !! Invalid arguments, timer failures, or incorrect results cause error stop.
    !! The benchmark README describes the workloads, checks, and output.
    use iso_fortran_env, only : int32, int64, real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use spectrum, only : hann_window, siso_transfer_function, &
        mimo_transfer_function, SPCTRM_H1_ESTIMATOR, SPCTRM_H2_ESTIMATOR, &
        frf_sweep, frf_sweep_settings, frf_sweep_parameters, ode_container
    implicit none

    integer, parameter :: sample_count = 5
    real(real64), parameter :: minimum_seconds = 0.1d0
    real(real64), parameter :: twopi = 2.0d0 * acos(-1.0d0)
    character(len=12), parameter :: names(5) = [character(len=12) :: &
        'siso_h1', 'siso_h2', 'mimo_h1', 'mimo_h2', 'frf_sweep']
    character(len=*), parameter :: output_format = &
        '(a,",",i0,",",i0,",",i0,",",f12.3,",",es16.8)'
    type(hann_window) :: win
    type(ode_container) :: model
    type(frf_sweep_settings) :: settings
    integer :: op, n, channels
    integer(int32) :: estimator
    real(real64) :: checksum
    real(real64), allocatable :: x(:,:), y(:,:), omega(:)
    complex(real64), allocatable :: siso(:), mimo(:,:,:), sweep(:,:)
    complex(real64), allocatable :: expected_sweep(:)

    if (command_argument_count() == 0) then
        print '(a)', 'operation,length,channels,iterations,median_us,checksum'
        call benchmark_all()
    else
        call profile_from_arguments()
    end if

contains
! ------------------------------------------------------------------------------
    subroutine benchmark_all()
        !! Runs the documented transfer-estimator and sweep workload matrix.
        integer :: i, j, k
        integer, parameter :: lengths(2) = [256, 1024]
        integer, parameter :: channel_counts(2) = [2, 4]
        integer, parameter :: frequency_counts(2) = [8, 32]

        do i = 1, size(lengths)
            do k = 1, 2
                call run_case(k, lengths(i), 1, 0)
            end do
            do j = 1, size(channel_counts)
                do k = 3, 4
                    call run_case(k, lengths(i), channel_counts(j), 0)
                end do
            end do
        end do
        do i = 1, size(frequency_counts)
            call run_case(5, frequency_counts(i), 1, 0)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine profile_from_arguments()
        !! Runs --profile NAME LENGTH CHANNELS REPETITIONS for a matrix case.
        !! Invalid arguments or a nonpositive repetition count cause error stop.
        character(len=64) :: arg, operation_name
        integer :: case_id, length_arg, channel_arg, repetitions, ios, i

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
        read(arg, *, iostat=ios) channel_arg
        if (ios /= 0) error stop 'Invalid channel count'
        call get_command_argument(5, arg)
        read(arg, *, iostat=ios) repetitions
        if (ios /= 0) error stop 'Invalid repetition count'
        if (.not.valid_case(case_id, length_arg, channel_arg) .or. &
            repetitions < 1) error stop 'Profile case is not in the matrix'
        call run_case(case_id, length_arg, channel_arg, repetitions)
    end subroutine

! ------------------------------------------------------------------------------
    logical function valid_case(case_id, length_arg, channel_arg) result(valid)
        !! Identifies supported profile cases from the benchmark matrix.
        integer, intent(in) :: case_id
            !! One-based index into names.
        integer, intent(in) :: length_arg
            !! Window length for transfer estimates or frequency count.
        integer, intent(in) :: channel_arg
            !! Input and output channel count, or one for a sweep.

        valid = .false.
        select case (case_id)
        case (1:2)
            valid = (length_arg == 256 .or. length_arg == 1024) .and. &
                channel_arg == 1
        case (3:4)
            valid = (length_arg == 256 .or. length_arg == 1024) .and. &
                (channel_arg == 2 .or. channel_arg == 4)
        case (5)
            valid = (length_arg == 8 .or. length_arg == 32) .and. &
                channel_arg == 1
        end select
    end function

! ------------------------------------------------------------------------------
    subroutine run_case(case_id, length_arg, channel_arg, repetitions)
        !! Prepares, validates and times a case, or runs fixed profile repeats.
        !! A failed timer, calibration or correctness check causes error stop.
        integer, intent(in) :: case_id
            !! Index into names.
        integer, intent(in) :: length_arg
            !! Window length for transfer estimates or frequency count.
        integer, intent(in) :: channel_arg
            !! Input and output channel count, or one for a sweep.
        integer, intent(in) :: repetitions
            !! Positive for profiling; zero selects calibrated benchmarking.
        integer :: i, iteration, iterations, sample, j
        integer(int64) :: start, finish, rate
        real(real64) :: elapsed, times(sample_count), tmp

        op = case_id
        n = length_arg
        channels = channel_arg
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
            write(*, output_format) trim(names(op)), n, channels, iterations, &
                times(3) * 1.0d6, checksum
        end if
        if (allocated(x)) deallocate(x, y)
        if (allocated(omega)) deallocate(omega, expected_sweep)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine prepare_case()
        !! Creates deterministic inputs and analytical response references.
        integer :: i, j, k, samples
        integer(int64) :: seed
        real(real64) :: base, state, time, period
        complex(real64) :: steady

        if (op <= 4) then
            win%size = n
            estimator = SPCTRM_H1_ESTIMATOR
            if (op == 2 .or. op == 4) estimator = SPCTRM_H2_ESTIMATOR
            allocate(x(8*n, channels), y(8*n, channels))
            seed = 1_int64
            do i = 1, 8*n
                seed = mod(16807_int64 * seed, 2147483647_int64)
                base = 2.0d0 * real(seed, real64) / 2147483647.0d0 - 1.0d0
                do j = 1, channels
                    x(i,j) = real(j, real64) * base
                    y(i,j) = real(j + 1, real64) * base
                end do
            end do
            call check_phase()
        else
            model%fcn => oscillator_rhs
            settings%transient_count = 2
            settings%cycle_count = 2
            settings%points_per_cycle = 32
            allocate(omega(n), expected_sweep(n))
            samples = settings%cycle_count * settings%points_per_cycle
            state = 0.0d0
            do i = 1, n
                omega(i) = 1.0d0 + 3.0d0 * real(i - 1, real64) / &
                    real(n - 1, real64)
                period = twopi / omega(i)
                steady = 1.0d0 / cmplx(1.0d0, omega(i), real64)
                expected_sweep(i) = (0.0d0, 0.0d0)
                do k = 0, samples - 1
                    time = period * (real(settings%transient_count, real64) + &
                        real(k, real64) / settings%points_per_cycle)
                    base = real(steady * exp(cmplx(0.0d0, omega(i) * time, &
                        real64)), real64) + (state - real(steady, real64)) * &
                        exp(-time)
                    expected_sweep(i) = expected_sweep(i) + base * &
                        exp(cmplx(0.0d0, -omega(i) * time, real64))
                end do
                expected_sweep(i) = 2.0d0 * expected_sweep(i) / samples
                time = period * (settings%transient_count + &
                    settings%cycle_count)
                state = real(steady, real64) + &
                    (state - real(steady, real64)) * exp(-time)
            end do
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_phase()
        !! Checks the transfer phase of a quadrature tone before timing.
        !! An incorrect response shape, value or phase causes error stop.
        integer :: i, j
        real(real64) :: angle
        real(real64), allocatable :: phase_x(:,:), phase_y(:,:)
        complex(real64), allocatable :: response_1d(:), response_3d(:,:,:)

        allocate(phase_x(8*n, channels), phase_y(8*n, channels))
        do i = 1, 8*n
            angle = twopi * 37 * real(i - 1, real64) / n
            do j = 1, channels
                phase_x(i,j) = real(j, real64) * sin(angle)
                phase_y(i,j) = real(j + 1, real64) * cos(angle)
            end do
        end do
        if (op <= 2) then
            response_1d = siso_transfer_function( &
                win, phase_x(:,1), phase_y(:,1), estimator &
            )
            if (.not.allocated(response_1d)) error stop 'Missing phase result'
            if (size(response_1d) /= n / 2 + 1) &
                error stop 'Incorrect phase result shape'
            if (.not.ieee_is_finite(abs(response_1d(38)))) &
                error stop 'Non-finite SISO phase'
            if (abs(response_1d(38) - cmplx(0.0d0, 2.0d0, real64)) > &
                1.0d-8) error stop 'SISO phase mismatch'
        else
            response_3d = mimo_transfer_function( &
                win, phase_x, phase_y, estimator &
            )
            if (.not.allocated(response_3d)) error stop 'Missing phase result'
            if (any(shape(response_3d) /= [channels, channels, n / 2 + 1])) &
                error stop 'Incorrect phase result shape'
            do j = 1, channels
                do i = 1, channels
                    if (.not.ieee_is_finite(abs(response_3d(j,i,38)))) &
                        error stop 'Non-finite MIMO phase'
                    if (abs(response_3d(j,i,38) - cmplx(0.0d0, &
                        real(j + 1, real64) / real(i, real64), real64)) > &
                        1.0d-8) error stop 'MIMO phase mismatch'
                end do
            end do
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine execute()
        !! Calls the selected public routine, including result assignment.
        select case (op)
        case (1:2)
            siso = siso_transfer_function(win, x(:,1), y(:,1), estimator)
        case (3:4)
            mimo = mimo_transfer_function(win, x, y, estimator)
        case (5)
            sweep = frf_sweep(model, omega, [0.0d0], settings=settings)
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_result()
        !! Validates response shapes, finiteness and analytical references.
        !! Invalid results cause error stop; a successful check sets checksum.
        integer :: i, j
        real(real64) :: gain

        select case (op)
        case (1:2)
            if (.not.allocated(siso)) error stop 'Missing SISO response'
            if (size(siso) /= n / 2 + 1) error stop 'Incorrect SISO shape'
            if (.not.all(ieee_is_finite(abs(siso)))) &
                error stop 'Non-finite SISO response'
            if (maxval(abs(siso - 2.0d0)) > 1.0d-8) &
                error stop 'SISO gain mismatch'
            checksum = sum(abs(siso))
        case (3:4)
            if (.not.allocated(mimo)) error stop 'Missing MIMO response'
            if (any(shape(mimo) /= [channels, channels, n / 2 + 1])) &
                error stop 'Incorrect MIMO shape'
            if (.not.all(ieee_is_finite(abs(mimo)))) &
                error stop 'Non-finite MIMO response'
            do j = 1, channels
                do i = 1, channels
                    gain = real(j + 1, real64) / real(i, real64)
                    if (maxval(abs(mimo(j,i,:) - gain)) > 1.0d-8) &
                        error stop 'MIMO gain mismatch'
                end do
            end do
            checksum = sum(abs(mimo))
        case (5)
            if (.not.allocated(sweep)) error stop 'Missing sweep response'
            if (any(shape(sweep) /= [n, 1])) error stop 'Incorrect sweep shape'
            if (.not.all(ieee_is_finite(abs(sweep)))) &
                error stop 'Non-finite sweep response'
            if (maxval(abs(sweep(:,1) - expected_sweep)) > 5.0d-4) &
                error stop 'Sweep analytical reference mismatch'
            checksum = sum(abs(sweep))
        end select
        if (.not.ieee_is_finite(checksum) .or. checksum <= 0.0d0) &
            error stop 'Invalid checksum'
    end subroutine

! ------------------------------------------------------------------------------
    subroutine oscillator_rhs(t, state, derivative, args)
        !! Evaluates y' = -y + cos(omega*t) for the frequency sweep.
        !! Missing or incompatible sweep parameters cause error stop.
        real(real64), intent(in) :: t
            !! Time in seconds.
        real(real64), intent(in), dimension(:) :: state
            !! Current one-element ODE state.
        real(real64), intent(out), dimension(:) :: derivative
            !! One-element state derivative.
        class(*), intent(in), optional :: args
            !! Sweep parameters containing the current frequency in rad/s.

        if (.not.present(args)) error stop 'Missing sweep parameters'
        select type (p => args)
        class is (frf_sweep_parameters)
            derivative(1) = -state(1) + cos(p%omega * t)
        class default
            error stop 'Invalid sweep parameters'
        end select
    end subroutine
end program
