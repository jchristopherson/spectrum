! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Designing a Butterworth (IIR) low-pass filter to a specification.
!
! Requirement, at a sample rate of 1024 Hz:
!   - lose no more than 1 dB up to 50 Hz (the "passband"), and
!   - attenuate by at least 40 dB from 100 Hz upwards (the "stopband").
!
! butterworth_filter_order finds the smallest order able to do this.  The
! requirement is drawn on the response plot so that you can check it.  Higher
! orders cut more sharply, but delay the signal more and ring more after a
! sudden change.
!
! Usage: iir_filter_design_example              (opens an interactive plot)
!        iir_filter_design_example plot.png     (writes the plot to a PNG file)
program iir_filter_design_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 1024.0d0        ! sample rate [Hz]
    real(real64), parameter :: fpass = 50.0d0       ! passband edge [Hz]
    real(real64), parameter :: fstop = 100.0d0      ! stopband edge [Hz]
    real(real64), parameter :: apass = 1.0d0        ! allowed loss [dB]
    real(real64), parameter :: astop = 40.0d0       ! required rejection [dB]
    integer(int32), parameter :: npts = 1024
    integer(int32), parameter :: nfreq = 1000

    ! Local Variables
    integer(int32) :: i, k, order, orders(3)
    real(real64) :: cutoff, df
    real(real64), allocatable :: t(:), x(:), slow(:), f(:), b(:), a(:), &
        phase(:), delay_ms(:), step(:)
    complex(real64), allocatable :: h(:)
    type(color) :: gray, black, blue, red
    type(color) :: colors(3)
    character(len = 32) :: label, title

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: response_plot, delay_plot, step_plot, time_plot

    gray = color(170, 170, 170)
    black = color(0, 0, 0)
    blue = color(0, 114, 189)
    red = color(200, 30, 60)
    colors = [color(237, 177, 32), color(0, 114, 189), color(126, 47, 142)]

    ! ------------------------------------------------------------------------
    ! Find the order that meets the specification.
    order = butterworth_filter_order(fpass, fs, fstop, apass, astop)
    print "(A, I0)", "Required order: ", order
    orders = [2, order, 2 * order]

    ! design_iir_filter places the -3 dB point at the cutoff it is given.  Pick
    ! it so that the loss at fpass is exactly apass.  The tangents account for
    ! the "frequency warping" of the digital design.
    cutoff = fs / pi * atan(tan(pi * fpass / fs) / &
        (1.0d1**(apass / 1.0d1) - 1.0d0)**(0.5d0 / order))
    print "(A, F6.2, A)", "Cutoff: ", cutoff, " Hz"

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    call setup_panel(response_plot, "Gain, with the requirement dashed", &
        "Frequency [Hz]", "Gain [dB]", x_limits = [0.0d0, 2.0d2], &
        y_limits = [-8.0d1, 4.0d1], show_legend = .true.)
    call push_dashed(response_plot, [0.0d0, fpass, fpass], &
        [-apass, -apass, -8.0d1], "Passband limit", black)
    call push_dashed(response_plot, [fstop, fstop, 2.0d2], &
        [4.0d1, -astop, -astop], "Stopband limit", red)

    call setup_panel(delay_plot, "Delay grows with order", &
        "Frequency [Hz]", "Group delay [ms]", x_limits = [0.0d0, 1.5d2], &
        show_legend = .true.)
    call setup_panel(step_plot, "Step response", "Time [s]", "x", &
        x_limits = [0.0d0, 0.15d0], y_limits = [0.0d0, 1.6d0], &
        show_legend = .true.)

    f = linspace(0.0d0, 2.0d2, nfreq)
    df = f(2) - f(1)
    t = [(i / fs, i = 0, npts - 1)]
    step = spread(1.0d0, 1, npts)
    do k = 1, size(orders)
        call design_iir_filter(orders(k), cutoff, fs, b, a, &
            ftype = LOW_PASS_FILTER)
        h = filter_frequency_response(b, a, f, fs)
        write(label, "(A, I0)") "Order ", orders(k)
        call response_plot%push(f, 20.0d0 * log10(abs(h) + 1.0d-12), &
            name = trim(label), lc = colors(k), lw = 2.5)

        ! Group delay is minus the slope of the unwrapped phase.
        phase = atan2(aimag(h), real(h, real64))
        call unwrap(phase)
        delay_ms = -1.0d3 * (phase(2:) - phase(:nfreq-1)) / (2.0d0 * pi * df)
        call delay_plot%push(f(2:), delay_ms, name = trim(label), &
            lc = colors(k), lw = 2.5)

        call step_plot%push(t, filter(b, a, step), name = trim(label), &
            lc = colors(k), lw = 2.5)
    end do

    ! ------------------------------------------------------------------------
    ! Apply the required filter to a noisy signal.
    call design_iir_filter(order, cutoff, fs, b, a, ftype = LOW_PASS_FILTER)
    print "(A, *(ES14.6))", "b = ", b
    print "(A, *(ES14.6))", "a = ", a

    slow = sin(2.0d0 * pi * 1.0d1 * t)
    call seed_generator(41)
    x = slow + 0.5d0 * sin(2.0d0 * pi * 1.25d2 * t) + &
        0.4d0 * uniform_noise(npts)

    write(title, "(A, I0, A)") "Order ", order, " applied"
    call setup_panel(time_plot, trim(title), "Time [s]", "x", &
        x_limits = [0.0d0, 0.4d0], y_limits = [-2.0d0, 3.0d0], &
        show_legend = .true.)
    call time_plot%push(t, x, name = "Input", lc = gray, lw = 1.0)
    call time_plot%push(t, filter(b, a, x), name = "Output", lc = blue, &
        lw = 3.0)
    call push_dashed(time_plot, t, slow, "10 Hz part", black)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, response_plot)
    call figure%set(2, 1, delay_plot)
    call figure%set(1, 2, step_plot)
    call figure%set(2, 2, time_plot)
    call finish_figure(figure)
end program
