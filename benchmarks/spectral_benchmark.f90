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
program spectral_benchmark
    !! Measures public spectral operations and writes per-call timings as CSV.
    !! Inputs, timing methodology, validation and output are described in the
    !! benchmark README. Invalid results or an unavailable timer cause
    !! error stop.
    use iso_fortran_env, only : int32, int64, real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use spectrum, only : window, hann_window, rectangular_window, &
        psd, csd, periodogram, cross_periodogram, stft, stft_result, &
        rfft, irfft, fft, ifft, compute_overlap_segment_count
    implicit none

    integer, parameter :: sample_count = 5
    real(real64), parameter :: minimum_seconds = 0.1d0
    real(real64), parameter :: pi = acos(-1.0d0)
    character(len=19), parameter :: names(9) = [character(len=19) :: &
        'periodogram', 'cross_periodogram', 'psd', 'csd', 'stft', &
        'rfft', 'irfft', 'fft', 'ifft']
    character(len=*), parameter :: output_format = &
        '(a,",",a,",",i0,",",i0,",",i0,",",i0,",",f12.3,' // &
        '",",es16.8)'
    type(hann_window) :: hann
    type(rectangular_window) :: rectangular
    class(window), pointer :: current_win
    integer :: workload, operation, op
    integer(int32) :: n, signal_length, segments
    real(real64) :: checksum
    real(real64), allocatable, dimension(:) :: x, y, real_result
    complex(real64), allocatable, dimension(:) :: complex_input, real_spectrum
    complex(real64), allocatable, dimension(:) :: complex_spectrum
    complex(real64), allocatable, dimension(:) :: complex_result
    type(stft_result) :: time_frequency

    print '(a)', 'operation,window,signal_length,transform_length,' // &
        'segments,iterations,median_us,checksum'
    do workload = 1, 2
        select case (workload)
        case (1)
            hann%size = 1024
        case (2)
            hann%size = 4096
        end select
        rectangular%size = hann%size
        do operation = 1, size(names)
            call run_case(operation, hann, 'hann')
            if (operation <= 5) then
                call run_case(operation, rectangular, 'rectangular')
            end if
        end do
    end do

contains

! ------------------------------------------------------------------------------
    subroutine run_case(operation_id, win, window_name)
        !! Warms up, calibrates, validates and times one operation and window.
        !! Stops on an unavailable clock, failed calibration or invalid result.
        integer, intent(in) :: operation_id
            !! Index of the operation in names, from 1 through size(names).
        class(window), intent(in), target :: win
            !! Window to use; its positive size is the transform length.
        character(len=*), intent(in) :: window_name
            !! CSV label for a windowed operation.
        integer :: i, iteration, iterations, sample, j
        integer(int64) :: start, finish, rate
        real(real64) :: elapsed, times(sample_count), tmp

        op = operation_id
        current_win => win
        n = win%size
        signal_length = 32 * n
        allocate(x(signal_length), y(signal_length), complex_input(n))
        do i = 1, signal_length
            x(i) = sin(2.0d0 * pi * 37 * (i - 1) / n) + &
                0.25d0 * cos(2.0d0 * pi * 83 * (i - 1) / n)
            y(i) = 0.5d0 * x(i) + cos(2.0d0 * pi * 19 * (i - 1) / n)
        end do
        complex_input = cmplx(x(:n), y(:n), real64)
        real_spectrum = rfft(x(:n))
        complex_spectrum = fft(complex_input)
        segments = 1
        if (op >= 3 .and. op <= 5) then
            segments = compute_overlap_segment_count(signal_length, n)
        else
            signal_length = n
        end if

        call system_clock(count_rate=rate)
        if (rate <= 0) error stop 'SYSTEM_CLOCK is unavailable'
        call execute()
        call check_result()
        iterations = 1
        do
            call system_clock(start)
            do iteration = 1, iterations
                call execute()
            end do
            call system_clock(finish)
            elapsed = real(finish - start, real64) / real(rate, real64)
            if (elapsed >= minimum_seconds) exit
            if (iterations > huge(iterations) / 2) then
                error stop 'Timer calibration failed'
            end if
            iterations = iterations * 2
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
        if (op <= 5) then
            write(*, output_format) trim(names(op)), window_name, &
                signal_length, n, &
                segments, iterations, times((sample_count + 1) / 2) * 1.0d6, &
                checksum
        else
            write(*, output_format) trim(names(op)), 'none', signal_length, &
                n, segments, iterations, &
                times((sample_count + 1) / 2) * 1.0d6, checksum
        end if
        deallocate(x, y, complex_input, real_spectrum, complex_spectrum)
        nullify(current_win)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine execute()
        !! Runs the selected operation on the prepared inputs.
        select case (op)
        case (1)
            real_result = periodogram(current_win, x(:n))
        case (2)
            complex_result = cross_periodogram(current_win, x(:n), y(:n))
        case (3)
            real_result = psd(current_win, x)
        case (4)
            complex_result = csd(current_win, x, y)
        case (5)
            time_frequency = stft(current_win, x)
        case (6)
            complex_result = rfft(x(:n))
        case (7)
            real_result = irfft(real_spectrum, n)
        case (8)
            complex_result = fft(complex_input)
        case (9)
            complex_result = ifft(complex_spectrum)
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_result()
        !! Checks the result and sets checksum outside the timed region.
        !! Calls error stop if allocation, shape, values or known signal
        !! amplitudes and FFT round trips are invalid.
        select case (op)
        case (1, 3, 7)
            if (.not. allocated(real_result)) error stop 'Missing real result'
            if (op == 7) then
                if (size(real_result) /= n) &
                    error stop 'Incorrect inverse real transform size'
                if (maxval(abs(real_result / n - x(:n))) > 1.0d-10) &
                    error stop 'Real FFT round trip failed'
            else
                if (size(real_result) /= n / 2 + 1) &
                    error stop 'Incorrect spectrum size'
                if (abs(real_result(38) - 1.0d0) > 1.0d-10) &
                    error stop 'Incorrect power at signal frequency'
            end if
            if (.not. all(ieee_is_finite(real_result))) &
                error stop 'Non-finite real result'
            checksum = sum(abs(real_result))
        case (5)
            if (.not. allocated(time_frequency%stft)) error stop 'Missing STFT'
            if (.not. allocated(time_frequency%offsets)) &
                error stop 'Missing STFT offsets'
            if (size(time_frequency%stft, 1) /= n / 2 + 1 .or. &
                size(time_frequency%stft, 2) /= segments .or. &
                size(time_frequency%offsets) /= segments) &
                error stop 'Incorrect STFT size'
            if (.not. all(ieee_is_finite(real(time_frequency%stft, &
                real64))) .or. &
                .not. all(ieee_is_finite(aimag(time_frequency%stft)))) &
                error stop 'Non-finite STFT'
            if (maxval(abs(abs(time_frequency%stft(38,:)) - 1.0d0)) > &
                1.0d-10) error stop 'Incorrect STFT amplitude'
            checksum = sum(abs(time_frequency%stft))
        case default
            if (.not. allocated(complex_result)) &
                error stop 'Missing complex result'
            if (op <= 6) then
                if (size(complex_result) /= n / 2 + 1) &
                    error stop 'Incorrect spectrum size'
            else
                if (size(complex_result) /= n) &
                    error stop 'Incorrect complex transform size'
            end if
            if (.not. all(ieee_is_finite(real(complex_result, real64))) .or. &
                .not. all(ieee_is_finite(aimag(complex_result)))) &
                error stop 'Non-finite complex result'
            if (op == 2 .or. op == 4) then
                if (abs(complex_result(38) - cmplx(0.5d0, 0.0d0, real64)) > &
                    1.0d-10) error stop 'Incorrect cross power at frequency'
            else if (op == 6) then
                if (abs(abs(complex_result(38)) - n / 2.0d0) > 1.0d-10) &
                    error stop 'Incorrect real FFT amplitude'
            end if
            if (op == 9) then
                if (maxval(abs(complex_result / n - complex_input)) > 1.0d-10) &
                    error stop 'Complex FFT round trip failed'
            end if
            checksum = sum(abs(complex_result))
        end select
        if (.not. ieee_is_finite(checksum) .or. checksum <= 0.0d0) &
            error stop 'Invalid checksum'
    end subroutine
end program
