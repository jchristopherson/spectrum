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
program example
    use iso_fortran_env
    use spectrum
    use fplot_core
    implicit none

    ! Parameters
    integer(int32), parameter :: n = 131072
    integer(int32), parameter :: winsize = 1024
    integer(int32), parameter :: nin = 2
    integer(int32), parameter :: nout = 2
    real(real64), parameter :: fs = 1024.0d0
    real(real64), parameter :: cutoff(nout, nin) = reshape( &
        [60.0d0, 160.0d0, 180.0d0, 90.0d0], [nout, nin])
    real(real64), parameter :: gain(nout, nin) = reshape( &
        [0.9d0, 0.6d0, 0.7d0, 1.0d0], [nout, nin])
    integer(int32), parameter :: filter_type(nout, nin) = reshape( &
        [LOW_PASS_FILTER, HIGH_PASS_FILTER, HIGH_PASS_FILTER, LOW_PASS_FILTER], [nout, nin])

    ! Local Variables
    integer(int32) :: i, j, seed_size, status
    integer, allocatable :: seed(:)
    character(len = 512) :: output_file
    real(real64) :: x(n, nin), y(n, nout), freq(winsize / 2 + 1), df, rel_error
    real(real64) :: b(2, nout, nin), a(2, nout, nin)
    real(real64), allocatable :: btmp(:), atmp(:)
    complex(real64), allocatable :: tf(:,:,:), expected(:,:,:)
    type(hamming_window) :: win

    type(multiplot) :: plt
    type(plot_2d) :: panel(nout, nin)
    type(plot_data_2d) :: computed(nout, nin), exact(nout, nin)
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd
    character(len = 64) :: title

    ! Independent broadband inputs make all four paths observable.
    call random_seed(size = seed_size)
    allocate(seed(seed_size), source = 12345)
    call random_seed(put = seed)
    call random_number(x)
    x = 2.0d0 * x - 1.0d0

    ! Each output is the sum of two different first-order filter responses.
    y = 0.0d0
    do j = 1, nout
        do i = 1, nin
            call design_iir_filter(1, cutoff(j, i), fs, btmp, atmp, ftype = filter_type(j, i))
            b(:, j, i) = gain(j, i) * btmp
            a(:, j, i) = atmp
            y(:, j) = y(:, j) + filter(b(:, j, i), a(:, j, i), x(:, i))
        end do
    end do

    win%size = winsize
    tf = mimo_transfer_function(win, x, y)
    df = frequency_bin_width(fs, winsize)
    freq = (/ (df * i, i = 0, size(tf, 3) - 1) /)

    allocate(expected(nout, nin, size(freq)))
    do j = 1, nout
        do i = 1, nin
            expected(j, i, :) = filter_frequency_response(b(:, j, i), a(:, j, i), freq, fs)
            rel_error = sqrt(sum(abs(tf(j, i, :) - expected(j, i, :))**2) / &
                sum(abs(expected(j, i, :))**2))
            print "(A, I0, I0, A, F6.3)", "H", j, i, " relative RMS error: ", rel_error
        end do
    end do

    if (command_argument_count() > 1) error stop "Usage: mimo_tf_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) error stop "Invalid PNG output path"
        call plt%initialize(2, 2, term = GNUPLOT_TERMINAL_PNG, width = 1100, height = 800, &
            fname = trim(output_file))
    else
        call plt%initialize(2, 2, width = 1100, height = 800)
    end if
    do j = 1, nout
        do i = 1, nin
            call panel(j, i)%initialize()
            write(title, '("H", I0, I0, ": input ", I0, " to output ", I0)') j, i, i, j
            call panel(j, i)%set_title(trim(title))
            xaxis => panel(j, i)%get_x_axis()
            yaxis => panel(j, i)%get_y_axis()
            lgnd => panel(j, i)%get_legend()
            call xaxis%set_title("Frequency [Hz]")
            call yaxis%set_title("Magnitude")
            call xaxis%set_autoscale(.false.)
            call xaxis%set_limits(0.0d0, fs / 2.0d0)
            call yaxis%set_autoscale(.false.)
            call yaxis%set_limits(0.0d0, 1.2d0)
            call lgnd%set_is_visible(.true.)

            call computed(j, i)%define_data(freq, abs(tf(j, i, :)))
            call computed(j, i)%set_name("Estimated")
            call computed(j, i)%set_line_width(1.5)
            call panel(j, i)%push(computed(j, i))
            call exact(j, i)%define_data(freq, abs(expected(j, i, :)))
            call exact(j, i)%set_name("Known response")
            call exact(j, i)%set_line_style(LINE_DASHED)
            call exact(j, i)%set_line_width(2.0)
            call panel(j, i)%push(exact(j, i))
            call plt%set(j, i, panel(j, i))
        end do
    end do
    call plt%draw(persist = command_argument_count() == 0)
end program
