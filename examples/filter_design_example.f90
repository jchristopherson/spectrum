! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Designing FIR low-pass filters.
!
! An FIR filter is a weighted average of recent samples; the weights are called
! "taps".  Two things are explored here:
!   - more taps give a sharper transition between passing and blocking, and
!   - the design window trades that sharpness for how deeply the stopband is
!     suppressed.
!
! A symmetric FIR filter delays every frequency equally, by half of its length.
! The output therefore keeps its shape, and the delay is easy to remove.
!
! Usage: filter_design_example              (opens an interactive plot)
!        filter_design_example plot.png     (writes the plot to a PNG file)
program filter_design_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 1024.0d0        ! sample rate [Hz]
    real(real64), parameter :: cutoff = 50.0d0      ! [Hz]
    integer(int32), parameter :: npts = 4096
    integer(int32), parameter :: short_taps = 31
    integer(int32), parameter :: long_taps = 101
    integer(int32), parameter :: delay = (long_taps - 1) / 2

    ! Local Variables
    integer(int32) :: i
    real(real64), allocatable :: t(:), x(:), y(:), slow(:), f(:), &
        b_short(:), b_long(:), b_rect(:), a(:), px(:), py(:)
    type(rectangular_window) :: rect
    type(hann_window) :: psd_window
    type(color) :: gray, black, blue, orange, red

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: tap_plot, response_plot, time_plot, spectrum_plot

    gray = color(170, 170, 170)
    black = color(0, 0, 0)
    blue = color(0, 114, 189)
    orange = color(217, 83, 25)
    red = color(200, 30, 60)

    ! ------------------------------------------------------------------------
    ! Design three filters.  The default window is Hamming.
    call design_fir_filter(short_taps, cutoff, fs, b_short, a, &
        ftype = LOW_PASS_FILTER)
    call design_fir_filter(long_taps, cutoff, fs, b_long, a, &
        ftype = LOW_PASS_FILTER)
    call design_fir_filter(long_taps, cutoff, fs, b_rect, a, &
        ftype = LOW_PASS_FILTER, win = rect)

    ! ------------------------------------------------------------------------
    ! A 10 Hz signal to keep, a 125 Hz tone to remove, and broadband noise.
    t = [(i / fs, i = 0, npts - 1)]
    slow = sin(2.0d0 * pi * 1.0d1 * t)
    call seed_generator(37)
    x = slow + 0.5d0 * sin(2.0d0 * pi * 1.25d2 * t) + &
        0.4d0 * uniform_noise(npts)
    y = filter(b_long, a, x)

    ! Power spectral density before and after.
    psd_window%size = 512
    px = psd(psd_window, x, fs = fs)
    py = psd(psd_window, y, fs = fs)

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    ! The taps are centered on zero so that both lengths line up.
    call setup_panel(tap_plot, "Taps (filter weights)", &
        "Tap relative to center", "Weight", x_limits = [-5.0d1, 5.0d1], &
        show_legend = .true.)
    call tap_plot%push(centered(b_long), b_long, name = "101 taps", &
        lc = blue, lw = 2.5)
    call tap_plot%push(centered(b_short), b_short, name = "31 taps", &
        lc = orange, lw = 2.5)

    f = linspace(0.0d0, 2.0d2, 1000)
    call setup_panel(response_plot, "Frequency response", "Frequency [Hz]", &
        "Gain [dB]", y_limits = [-1.0d2, 4.0d1], show_legend = .true.)
    call response_plot%push(f, response_db(b_rect), &
        name = "101 taps, rectangular", lc = gray, lw = 1.5)
    call response_plot%push(f, response_db(b_short), &
        name = "31 taps, Hamming", lc = orange, lw = 2.5)
    call response_plot%push(f, response_db(b_long), &
        name = "101 taps, Hamming", lc = blue, lw = 2.5)

    ! Shifting the output back by the delay lines it up with the input.
    call setup_panel(time_plot, "101 taps: output and its delay", &
        "Time [s]", "x", x_limits = [0.2d0, 0.5d0], &
        y_limits = [-2.0d0, 3.2d0], show_legend = .true.)
    call time_plot%push(t, x, name = "Input", lc = gray, lw = 1.0)
    call time_plot%push(t, y, name = "Output (50 samples late)", &
        lc = orange, lw = 2.5)
    call time_plot%push(t(1:npts-delay), y(delay+1:), &
        name = "Output, delay removed", lc = blue, lw = 4.0)
    call push_dashed(time_plot, t, slow, "10 Hz part", black)

    f = [(i * frequency_bin_width(fs, psd_window%size), i = 0, size(px) - 1)]
    call setup_panel(spectrum_plot, "Spectrum before and after", &
        "Frequency [Hz]", "PSD [dB]", x_limits = [0.0d0, 3.0d2], &
        y_limits = [-1.2d2, 1.0d1], show_legend = .true.)
    call spectrum_plot%push(f, 10.0d0 * log10(px), name = "Input", lc = gray, &
        lw = 2.0)
    call spectrum_plot%push(f, 10.0d0 * log10(py), name = "Output", &
        lc = red, lw = 2.5)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, tap_plot)
    call figure%set(2, 1, time_plot)
    call figure%set(1, 2, response_plot)
    call figure%set(2, 2, spectrum_plot)
    call finish_figure(figure)

contains
    ! Tap numbers counted from the center of the filter.
    function centered(b) result(rst)
        real(real64), intent(in) :: b(:)
        real(real64), allocatable :: rst(:)

        integer(int32) :: j

        rst = [(real(j - (size(b) + 1) / 2, real64), j = 1, size(b))]
    end function

    ! Gain of an FIR filter in dB at the frequencies f.
    function response_db(b) result(rst)
        real(real64), intent(in) :: b(:)
        real(real64), allocatable :: rst(:)

        rst = 20.0d0 * log10(abs(filter_frequency_response(b, [1.0d0], f, &
            fs)) + 1.0d-12)
    end function
end program
