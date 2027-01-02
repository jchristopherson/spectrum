! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Two very different low-pass filters.
!
! A noisy square wave is cleaned up with
!   - a moving average, applied with the general filter routine, and
!   - sinc_filter, which removes every frequency above its cutoff outright.
!
! The moving average leaves some noise and rounds the corners into ramps.  The
! sinc filter is perfectly sharp in frequency, but pays for it with ripples
! next to every jump (the Gibbs effect).
!
! Usage: filter_example              (opens an interactive plot)
!        filter_example plot.png     (writes the plot to a PNG file)
program filter_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 1000.0d0        ! sample rate [Hz]
    integer(int32), parameter :: npts = 1000        ! 1 s of data
    integer(int32), parameter :: navg = 25          ! moving average length
    real(real64), parameter :: cutoff = 25.0d0      ! sinc cutoff [Hz]

    ! Local Variables
    integer(int32) :: i
    real(real64) :: a(1), b(navg)
    real(real64), allocatable :: t(:), clean(:), noisy(:), ma(:), sinc(:), &
        f(:), gain(:), step(:)
    type(color) :: gray, black, blue, red

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: signal_plot, filtered_plot, response_plot, step_plot

    gray = color(170, 170, 170)
    black = color(0, 0, 0)
    blue = color(0, 114, 189)
    red = color(200, 30, 60)

    ! ------------------------------------------------------------------------
    ! A 3 Hz square wave buried in noise.
    t = [(i / fs, i = 0, npts - 1)]
    clean = sign(1.0d0, sin(2.0d0 * pi * 3.0d0 * (t + 0.5d0 / fs)))
    call seed_generator(17)
    noisy = clean + 0.6d0 * uniform_noise(npts)

    ! A moving average is an FIR filter with equal weights and a = [1].
    b = 1.0d0 / navg
    a = 1.0d0
    ma = filter(b, a, noisy)

    ! The ideal (brick-wall) low-pass filter.
    sinc = sinc_filter(cutoff, fs, noisy)

    ! ------------------------------------------------------------------------
    ! Gain against frequency.  The sinc filter passes or blocks completely.
    f = linspace(0.0d0, 1.5d2, 600)
    gain = abs(filter_frequency_response(b, a, f, fs))

    ! Response to a single step halfway through the record.
    step = [(merge(1.0d0, 0.0d0, i >= npts / 2), i = 0, npts - 1)]

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    call setup_panel(signal_plot, "Noisy square wave", "Time [s]", "x", &
        y_limits = [-2.0d0, 2.6d0], show_legend = .true.)
    call signal_plot%push(t, noisy, name = "Measured", lc = gray, lw = 1.0)
    call signal_plot%push(t, clean, name = "Clean", lc = black, lw = 2.0)

    call setup_panel(filtered_plot, "Filtered", "Time [s]", "x", &
        y_limits = [-1.6d0, 2.4d0], show_legend = .true.)
    call filtered_plot%push(t, ma, name = "Moving average", lc = blue, &
        lw = 2.5)
    call filtered_plot%push(t, sinc, name = "Sinc", lc = red, lw = 2.0)
    call push_dashed(filtered_plot, t, clean, "Clean", black)

    call setup_panel(response_plot, "Gain against frequency", &
        "Frequency [Hz]", "Gain", y_limits = [0.0d0, 1.4d0], &
        show_legend = .true.)
    call response_plot%push(f, gain, name = "Moving average", lc = blue, &
        lw = 2.5)
    call response_plot%push( &
        [0.0d0, cutoff, cutoff, 1.5d2], [1.0d0, 1.0d0, 0.0d0, 0.0d0], &
        name = "Sinc", lc = red, lw = 2.5)

    call setup_panel(step_plot, "Step response", "Time [s]", "x", &
        x_limits = [0.4d0, 0.6d0], y_limits = [-0.2d0, 1.5d0], &
        show_legend = .true.)
    call step_plot%push(t, filter(b, a, step), name = "Moving average", &
        lc = blue, lw = 2.5)
    call step_plot%push(t, sinc_filter(cutoff, fs, step), name = "Sinc", &
        lc = red, lw = 2.5)
    call push_dashed(step_plot, t, step, "Input", black)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, signal_plot)
    call figure%set(2, 1, filtered_plot)
    call figure%set(1, 2, response_plot)
    call figure%set(2, 2, step_plot)
    call finish_figure(figure)
end program
