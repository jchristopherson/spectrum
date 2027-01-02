! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
module modeling_benchmark_model
    !! The differential equation used by the modeling benchmark.
    use iso_fortran_env, only : real64
    use spectrum, only : model_information
    implicit none
contains
    subroutine oscillator(t, y, dydt, args)
        !! A second-order oscillator with parameters [wn, zeta].
        real(real64), intent(in) :: t
            !! The time.
        real(real64), intent(in) :: y(:)
            !! The state [x, x'].
        real(real64), intent(out) :: dydt(:)
            !! The state derivative.
        class(*), intent(in), optional :: args
            !! The model_information supplied by the fitting routine.

        select type (args)
        class is (model_information)
            associate (wn => args%model(1), zeta => args%model(2))
                dydt(1) = y(2)
                dydt(2) = args%excitation%interpolate_value(t) - &
                    wn * (2.0d0 * zeta * y(2) + wn * y(1))
            end associate
        end select
    end subroutine
end module

program modeling_benchmark
    !! Benchmarks the model fitting routines on synthetic, noisy data with
    !! known parameters.  Invalid arguments, timer failures, or incorrect
    !! results cause error stop.  The benchmark README describes the
    !! workloads, checks, and output.
    use iso_fortran_env, only : int64, real64
    use spectrum, only : fit_frf, evaluate_receptance_frf_model, &
        SPCTRM_RECEPTANCE_MODEL, iteration_behavior, &
        dynamic_system_measurement, model_information, linear_interpolator, &
        siso_model_fit_least_squares
    use diffeq, only : ode_container, runge_kutta_45
    use modeling_benchmark_model
    implicit none

    integer, parameter :: sample_count = 5
    real(real64), parameter :: minimum_seconds = 0.1d0
    real(real64), parameter :: twopi = 2.0d0 * acos(-1.0d0)
    real(real64), parameter :: oscillator_truth(2) = [3.0d2, 5.0d-2]
    character(len=9), parameter :: names(3) = [character(len=9) :: &
        'frf_eval', 'fit_frf', 'system_id']
    character(len=*), parameter :: output_format = &
        '(a,",",i0,",",i0,",",i0,",",i0,",",f14.3,",",es16.8)'

    integer :: op, points, modes, evaluations
    real(real64) :: checksum
    real(real64), allocatable :: omega(:), truth(:)
    complex(real64), allocatable :: response(:)
    type(dynamic_system_measurement) :: record(1)

    if (command_argument_count() == 0) then
        print '(a)', &
            'operation,points,modes,evaluations,iterations,median_us,checksum'
        call benchmark_all()
    else
        call profile_from_arguments()
    end if

contains
! ------------------------------------------------------------------------------
    subroutine benchmark_all()
        !! Runs every case of the documented workload matrix.
        integer :: i, j, k
        integer, parameter :: sizes(3) = [256, 1024, 4096]
        integer, parameter :: orders(3) = [2, 4, 8]

        do i = 1, size(names)
            do j = 1, size(sizes)
                do k = 1, size(orders)
                    if (valid_case(i, sizes(j), orders(k))) &
                        call run_case(i, sizes(j), orders(k), 0)
                end do
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine profile_from_arguments()
        !! Runs --profile NAME POINTS MODES REPETITIONS for a matrix case.
        !! Invalid arguments cause error stop.
        character(len=64) :: arg
        integer :: case_id, npts, nmodes, repetitions, ios, i

        if (command_argument_count() /= 5) &
            error stop 'Invalid profile arguments'
        call get_command_argument(1, arg)
        if (trim(arg) /= '--profile') error stop 'Expected --profile'
        call get_command_argument(2, arg)
        case_id = 0
        do i = 1, size(names)
            if (trim(arg) == names(i)) case_id = i
        end do
        call get_command_argument(3, arg)
        read(arg, *, iostat=ios) npts
        if (ios /= 0) error stop 'Invalid point count'
        call get_command_argument(4, arg)
        read(arg, *, iostat=ios) nmodes
        if (ios /= 0) error stop 'Invalid mode count'
        call get_command_argument(5, arg)
        read(arg, *, iostat=ios) repetitions
        if (ios /= 0) error stop 'Invalid repetition count'
        if (.not.valid_case(case_id, npts, nmodes) .or. repetitions < 1) &
            error stop 'Profile case is not in the matrix'
        call run_case(case_id, npts, nmodes, repetitions)
    end subroutine

! ------------------------------------------------------------------------------
    logical function valid_case(case_id, npts, nmodes) result(valid)
        !! Identifies the supported sizes of each operation.
        integer, intent(in) :: case_id
            !! One-based index into names.
        integer, intent(in) :: npts
            !! The number of frequencies or samples.
        integer, intent(in) :: nmodes
            !! The number of modes.

        valid = case_id >= 1 .and. any(npts == [256, 1024, 4096])
        if (case_id == 3) then
            valid = valid .and. nmodes == 2
        else
            valid = valid .and. any(nmodes == [2, 4, 8])
        end if
    end function

! ------------------------------------------------------------------------------
    subroutine run_case(case_id, npts, nmodes, repetitions)
        !! Prepares, validates and times a case, or runs fixed profile repeats.
        integer, intent(in) :: case_id
            !! Index into names.
        integer, intent(in) :: npts
            !! The number of frequencies or samples.
        integer, intent(in) :: nmodes
            !! The number of modes; a single oscillator has two parameters.
        integer, intent(in) :: repetitions
            !! Positive for profiling; zero selects calibrated benchmarking.

        integer :: i, j, iteration, iterations, sample
        integer(int64) :: start, finish, rate
        real(real64) :: elapsed, samples(sample_count), tmp

        op = case_id
        points = npts
        modes = nmodes
        if (op == 3) then
            call prepare_system_id()
        else
            call prepare_frf()
        end if
        call execute()
        if (repetitions > 0) then
            do iteration = 1, repetitions
                call execute()
            end do
            print '(a,1x,i0,1x,i0,1x,i0,1x,es16.8)', trim(names(op)), points, &
                modes, evaluations, checksum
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
        end do
        do i = 1, sample_count - 1
            do j = i + 1, sample_count
                if (samples(j) < samples(i)) then
                    tmp = samples(i)
                    samples(i) = samples(j)
                    samples(j) = tmp
                end if
            end do
        end do
        print output_format, trim(names(op)), points, modes, evaluations, &
            iterations, 1.0d6 * samples((sample_count + 1) / 2), checksum
    end subroutine

! ------------------------------------------------------------------------------
    subroutine prepare_frf()
        !! Creates modes spread over 50 to 450 Hz and a response with 1% noise.
        integer :: i

        if (allocated(truth)) deallocate(truth, omega)
        allocate(truth(3 * modes), omega(points))
        do i = 1, modes
            truth(3*i-2) = 1.0d0 + 0.5d0 * i
            truth(3*i-1) = twopi * (50.0d0 + 4.0d2 * (i - 0.5d0) / modes)
            truth(3*i) = 2.0d-2
        end do
        do i = 1, points
            omega(i) = twopi * (5.0d0 + 495.0d0 * (i - 1) / (points - 1))
        end do
        response = evaluate_receptance_frf_model(truth, omega)
        do i = 1, points
            response(i) = response(i) * (1.0d0 + 1.0d-2 * &
                sin(12.9898d0 * i) * exp(cmplx(0.0d0, 78.233d0 * i, real64)))
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine prepare_system_id()
        !! Simulates one second of the oscillator driven by a 10 to 100 Hz
        !! chirp and adds noise.
        type(ode_container) :: system
        type(runge_kutta_45) :: integrator
        type(model_information) :: info
        type(linear_interpolator), target :: excitation
        real(real64), allocatable :: solution(:,:)
        integer :: i

        record(1)%t = [(real(i - 1, real64) / (points - 1), i = 1, points)]
        record(1)%input = 1.0d4 * sin(twopi * (10.0d0 * record(1)%t + &
            45.0d0 * record(1)%t**2))
        call excitation%initialize(record(1)%t, record(1)%input)
        info%model = oscillator_truth
        info%excitation => excitation
        system%fcn => oscillator
        call integrator%set_relative_tolerance(1.0d-10)
        call integrator%set_absolute_tolerance(1.0d-12)
        call integrator%solve(system, record(1)%t, [0.0d0, 0.0d0], args = info)
        solution = integrator%get_solution()
        record(1)%output = solution(:,2)
        do i = 1, points
            record(1)%output(i) = record(1)%output(i) + 5.0d-3 * &
                sin(12.9898d0 * i)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine execute()
        !! Runs the operation once and checks the result.
        real(real64), allocatable :: p(:)
        real(real64) :: q(2)
        complex(real64), allocatable :: h(:)
        type(iteration_behavior) :: info

        evaluations = 0
        select case (op)
        case (1)
            h = evaluate_receptance_frf_model(truth, omega)
            checksum = sum(abs(h))
            if (.not.(checksum > 0.0d0)) error stop 'Invalid FRF evaluation'
        case (2)
            p = fit_frf(SPCTRM_RECEPTANCE_MODEL, modes, omega, response, &
                info = info)
            evaluations = info%fcn_count
            checksum = sum(p)
            if (any(abs(p - truth) > 5.0d-2 * abs(truth))) &
                error stop 'Inaccurate FRF fit'
        case (3)
            q = [2.5d2, 1.0d-1]
            call siso_model_fit_least_squares(oscillator, record, &
                [0.0d0, 0.0d0], q, info = info)
            evaluations = info%fcn_count
            checksum = sum(q)
            if (any(abs(q - oscillator_truth) > &
                5.0d-2 * oscillator_truth)) error stop 'Inaccurate system ID'
        end select
    end subroutine
end program
