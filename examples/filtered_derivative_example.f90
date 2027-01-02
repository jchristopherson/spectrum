! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Differentiating with a second-order filter.
!
! filter_diff passes a signal through a second-order low-pass system, which
! provides a smoothed signal and its derivative together.  It is cheap and can
! run as data arrives.  The cutoff frequency is the only choice to make:
!   - low: smooth, but the result lags behind and loses amplitude,
!   - high: follows quickly, but lets noise through.
!
! The test signal is a decaying oscillation.  Plotting velocity against position
! (the "phase portrait") turns it into a spiral.
!
! Usage: filtered_derivative_example              (opens an interactive plot)
!        filtered_derivative_example plot.png     (writes the plot to a PNG)
program filtered_derivative_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    integer(int32), parameter :: npts = 2000        ! 4 s of data
    real(real64), parameter :: dt = 2.0d-3
    real(real64), parameter :: decay = 0.6d0        ! [1/s]
    real(real64), parameter :: wd = 2.0d0 * pi * 1.5d0   ! [rad/s]
    real(real64), parameter :: cutoffs(3) = [3.0d0, 1.0d1, 4.0d1]   ! [Hz]
    character(len = *), parameter :: labels(3) = [character(len = 12) :: &
        "fc = 3 Hz", "fc = 10 Hz", "fc = 40 Hz"]

    ! Local Variables
    integer(int32) :: i, k
    real(real64), allocatable :: t(:), x(:), v(:), measured(:), xf(:,:)
    type(color) :: gray, black, red
    type(color) :: colors(3)

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: signal_plot, difference_plot, filter_plot, phase_plot

    gray = color(170, 170, 170)
    black = color(0, 0, 0)
    red = color(200, 30, 60)
    colors = [color(0, 114, 189), color(46, 160, 67), color(237, 177, 32)]

    ! ------------------------------------------------------------------------
    ! The true position and velocity, and a noisy position measurement.
    t = [(i * dt, i = 0, npts - 1)]
    x = exp(-decay * t) * cos(wd * t)
    v = -exp(-decay * t) * (decay * cos(wd * t) + wd * sin(wd * t))
    call seed_generator(9)
    measured = x + 2.0d-2 * uniform_noise(npts)

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    call setup_panel(signal_plot, "Measured position", "Time [s]", "x", &
        y_limits = [-1.2d0, 1.6d0])
    call signal_plot%push(t, measured, lc = color(0, 114, 189), lw = 1.5)

    call setup_panel(difference_plot, "Finite difference", "Time [s]", &
        "dx/dt", y_limits = [-1.6d1, 2.2d1], show_legend = .true.)
    call difference_plot%push(t, stencil_diff_5(dt, measured), &
        name = "Stencil", lc = gray, lw = 1.0)
    call difference_plot%push(t, v, name = "True", lc = black, lw = 2.0)

    call setup_panel(filter_plot, "Derivative at three cutoffs", &
        "Time [s]", "dx/dt", x_limits = [0.0d0, 2.0d0], &
        y_limits = [-1.0d1, 1.6d1], show_legend = .true.)

    call setup_panel(phase_plot, "Phase portrait, fc = 10 Hz", "x", "dx/dt", &
        x_limits = [-1.2d0, 1.2d0], y_limits = [-1.0d1, 1.4d1], &
        show_legend = .true.)
    call push_dashed(phase_plot, x, v, "True", black)

    ! Draw the noisiest result first so that it does not hide the others.
    do k = size(cutoffs), 1, -1
        ! Column 1 is the filtered signal and column 2 is its derivative.
        xf = filter_diff(dt, measured, cutoffs(k))
        call filter_plot%push(t, xf(:,2), name = trim(labels(k)), &
            lc = colors(k), lw = 2.0)
        if (k == 2) then
            ! Skip the first 0.2 s while the filter is still starting up.
            call phase_plot%push(xf(101:,1), xf(101:,2), name = "Filtered", &
                lc = red, lw = 2.0)
        end if
    end do
    call push_dashed(filter_plot, t, v, "True", black)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, signal_plot)
    call figure%set(2, 1, difference_plot)
    call figure%set(1, 2, filter_plot)
    call figure%set(2, 2, phase_plot)
    call finish_figure(figure)
end program
