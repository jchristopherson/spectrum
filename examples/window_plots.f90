! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Shared plotting code for the window examples.  Each example only chooses a
! window; plot_window then draws four views of it:
!   1. its shape,
!   2. what it does to a signal that does not fit a whole number of cycles into
!      the record,
!   3. its frequency response, whose main lobe and side lobes decide how well
!      it separates tones, and
!   4. the spectrum of a strong tone next to a much weaker one, compared with
!      using no window at all.
module window_plots
    use iso_fortran_env, only : int32, real64
    use spectrum, only : window, rectangular_window, rfft
    use fplot_core
    implicit none
    private
    public :: get_output_file
    public :: window_values
    public :: window_response
    public :: tone_spectrum
    public :: amplitude_reading
    public :: plot_window

    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    integer(int32), parameter :: npts = 256         ! window length
    real(real64), parameter :: strong_bin = 30.5d0  ! halfway between two bins
    real(real64), parameter :: weak_bin = 46.0d0
    real(real64), parameter :: weak_amplitude = 3.0d-3  ! -50 dB

contains
! ------------------------------------------------------------------------------
    ! Returns the PNG path given on the command line, or an empty string to
    ! request an interactive plot.
    function get_output_file() result(rst)
        character(len = :), allocatable :: rst

        character(len = 512) :: buffer
        integer :: status

        if (command_argument_count() > 1) &
            error stop "Usage: <example> [output.png]"
        rst = ""
        if (command_argument_count() == 0) return
        call get_command_argument(1, buffer, status = status)
        if (status /= 0 .or. len_trim(buffer) == 0) &
            error stop "Invalid PNG output path"
        rst = trim(buffer)
    end function

! ------------------------------------------------------------------------------
    ! Samples a window.  Windows are evaluated with zero-based indices.
    function window_values(win) result(rst)
        class(window), intent(in) :: win
        real(real64), allocatable :: rst(:)

        integer(int32) :: i

        rst = [(win%evaluate(i), i = 0, win%size - 1)]
    end function

! ------------------------------------------------------------------------------
    ! Computes the magnitude response of a window in dB relative to its peak.
    ! The horizontal axis is the offset from a tone, measured in bins.
    subroutine window_response(w, span, offset, level)
        real(real64), intent(in) :: w(:)
        real(real64), intent(in) :: span        ! plot from -span to +span bins
        real(real64), allocatable, intent(out) :: offset(:)
        real(real64), allocatable, intent(out) :: level(:)

        integer(int32), parameter :: padding = 64
        integer(int32) :: i, m
        real(real64), allocatable :: half(:)
        complex(real64), allocatable :: xf(:)

        ! Zero padding samples the response between the bins.
        xf = rfft(w, padding * size(w))
        m = int(span * padding) + 1
        half = 20.0d0 * log10(abs(xf(1:m)) / abs(xf(1)) + 1.0d-12)

        ! The response is symmetric, so mirror the positive side.
        offset = [(real(i, real64) / padding, i = 1 - m, m - 1)]
        level = [half(m:2:-1), half]
    end subroutine

! ------------------------------------------------------------------------------
    ! Computes the windowed spectrum of x in dB, scaled so that a tone of
    ! amplitude 1 reads 0 dB.  The horizontal axis is in bins.
    subroutine tone_spectrum(w, x, bins, level)
        real(real64), intent(in) :: w(:)
        real(real64), intent(in) :: x(:)
        real(real64), allocatable, intent(out) :: bins(:)
        real(real64), allocatable, intent(out) :: level(:)

        integer(int32), parameter :: padding = 16
        integer(int32) :: i
        complex(real64), allocatable :: xf(:)

        xf = rfft(w * x, padding * size(x))
        bins = [(real(i, real64) / padding, i = 0, size(xf) - 1)]
        level = 20.0d0 * log10(2.0d0 * abs(xf) / sum(w) + 1.0d-12)
    end subroutine

! ------------------------------------------------------------------------------
    ! The amplitude, in dB, read from the largest bin when a unit tone lies
    ! "offset" bins (0 to 1) above a bin center.  0 dB is a perfect reading.
    function amplitude_reading(w, offset) result(rst)
        real(real64), intent(in) :: w(:)
        real(real64), intent(in) :: offset
        real(real64) :: rst

        integer(int32) :: i
        complex(real64) :: below, above
        real(real64) :: angle

        below = (0.0d0, 0.0d0)
        above = (0.0d0, 0.0d0)
        do i = 1, size(w)
            angle = 2.0d0 * pi * (i - 1) / size(w)
            below = below + w(i) * exp(cmplx(0.0d0, -angle * offset, real64))
            above = above + &
                w(i) * exp(cmplx(0.0d0, -angle * (1.0d0 - offset), real64))
        end do
        rst = 20.0d0 * log10(max(abs(below), abs(above)) / sum(w))
    end function

! ------------------------------------------------------------------------------
    ! Draws the four views of a window.  The window size is set here.
    subroutine plot_window(win, name)
        class(window), intent(inout) :: win
        character(len = *), intent(in) :: name

        type(rectangular_window) :: none
        type(multiplot) :: figure
        type(plot_2d) :: shape_plot, signal_plot, response_plot, tone_plot
        class(plot_axis), pointer :: xaxis, yaxis
        class(legend), pointer :: lgnd
        real(real64), allocatable :: w(:), n(:), x(:), offset(:), level(:), &
            bins(:)
        character(len = :), allocatable :: output_file
        character(len = 80) :: title
        integer(int32) :: i

        output_file = get_output_file()
        win%size = npts
        none%size = npts
        w = window_values(win)
        n = [(real(i, real64), i = 0, npts - 1)]

        if (len(output_file) > 0) then
            call figure%initialize(2, 2, term = GNUPLOT_TERMINAL_PNG, &
                width = 1200, height = 850, fname = output_file)
        else
            call figure%initialize(2, 2, width = 1200, height = 850)
        end if

        ! Shape
        call shape_plot%initialize()
        call shape_plot%set_title(name // " window")
        xaxis => shape_plot%get_x_axis()
        yaxis => shape_plot%get_y_axis()
        call xaxis%set_title("Sample")
        call xaxis%set_autoscale(.false.)
        call xaxis%set_limits(0.0d0, real(npts, real64))
        call yaxis%set_title("Weight")
        call yaxis%set_autoscale(.false.)
        call yaxis%set_limits(-0.2d0, 1.2d0)
        call shape_plot%push(n, w, lc = color(30, 100, 180), lw = 3.0)

        ! Effect on a signal with 5.5 cycles in the record
        x = cos(2.0d0 * pi * 5.5d0 * n / npts)
        call signal_plot%initialize()
        call signal_plot%set_title("What happens at the ends of the record")
        xaxis => signal_plot%get_x_axis()
        yaxis => signal_plot%get_y_axis()
        call xaxis%set_title("Sample")
        call xaxis%set_autoscale(.false.)
        call xaxis%set_limits(0.0d0, real(npts, real64))
        call yaxis%set_title("Amplitude")
        call yaxis%set_autoscale(.false.)
        call yaxis%set_limits(-1.2d0, 1.8d0)
        lgnd => signal_plot%get_legend()
        call lgnd%set_is_visible(.true.)
        call signal_plot%push(n, x, name = "Signal", &
            lc = color(160, 160, 160), lw = 1.5)
        call signal_plot%push(n, w * x, name = "Windowed", &
            lc = color(200, 30, 60), lw = 2.5)

        ! Frequency response
        call window_response(w, 16.0d0, offset, level)
        call response_plot%initialize()
        call response_plot%set_title("Frequency response: main and side lobes")
        xaxis => response_plot%get_x_axis()
        yaxis => response_plot%get_y_axis()
        call xaxis%set_title("Offset [bins]")
        call xaxis%set_autoscale(.false.)
        call xaxis%set_limits(-1.6d1, 1.6d1)
        call yaxis%set_title("Magnitude [dB]")
        call yaxis%set_autoscale(.false.)
        call yaxis%set_limits(-1.4d2, 5.0d0)
        call response_plot%push(offset, level, lc = color(30, 100, 180), &
            lw = 1.5)

        ! Strong tone beside a weak one
        x = cos(2.0d0 * pi * strong_bin * n / npts) + &
            weak_amplitude * cos(2.0d0 * pi * weak_bin * n / npts)
        write(title, "(A, F5.2, A)") "Two tones; strong one reads ", &
            amplitude_reading(w, strong_bin - floor(strong_bin)), &
            " dB (true: 0)"
        call tone_plot%initialize()
        call tone_plot%set_title(trim(title))
        xaxis => tone_plot%get_x_axis()
        yaxis => tone_plot%get_y_axis()
        call xaxis%set_title("Frequency [bins]")
        call xaxis%set_autoscale(.false.)
        call xaxis%set_limits(0.0d0, 8.0d1)
        call yaxis%set_title("Amplitude [dB]")
        call yaxis%set_autoscale(.false.)
        call yaxis%set_limits(-1.2d2, 3.5d1)
        lgnd => tone_plot%get_legend()
        call lgnd%set_is_visible(.true.)
        call tone_spectrum(window_values(none), x, bins, level)
        call tone_plot%push(bins, level, name = "No window", &
            lc = color(170, 170, 170), lw = 1.0)
        call tone_spectrum(w, x, bins, level)
        call tone_plot%push(bins, level, name = name, &
            lc = color(200, 30, 60), lw = 2.0)

        ! fplot fills the grid column by column.
        call figure%set(1, 1, shape_plot)
        call figure%set(2, 1, signal_plot)
        call figure%set(1, 2, response_plot)
        call figure%set(2, 2, tone_plot)
        call figure%draw(persist = len(output_file) == 0)
    end subroutine
end module
