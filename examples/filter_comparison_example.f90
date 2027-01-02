! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! The four sinc filter types, seen with a frequency sweep.
!
! The input is a "chirp": a sine wave whose frequency climbs steadily from 0 to
! 500 Hz.  Each moment in time therefore corresponds to one frequency, so the
! shape of each filtered signal directly shows which frequencies its filter
! passes.  The horizontal axes are labeled with the frequency of the chirp at
! that moment.
!
! Usage: filter_comparison_example              (opens an interactive plot)
!        filter_comparison_example plot.png     (writes the plot to a PNG)
program filter_comparison_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 4000.0d0        ! sample rate [Hz]
    integer(int32), parameter :: npts = 8000        ! 2 s of data
    real(real64), parameter :: sweep_rate = 250.0d0 ! [Hz/s]
    real(real64), parameter :: fc1 = 100.0d0        ! first cutoff [Hz]
    real(real64), parameter :: fc2 = 300.0d0        ! second cutoff [Hz]

    ! Local Variables
    integer(int32) :: i
    real(real64), allocatable :: t(:), f(:), x(:)

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: panels(5)

    ! ------------------------------------------------------------------------
    ! The phase is the integral of the frequency, sweep_rate * t.
    t = [(i / fs, i = 0, npts - 1)]
    x = sin(pi * sweep_rate * t**2)
    f = sweep_rate * t

    ! ------------------------------------------------------------------------
    ! Filter the sweep four ways and plot each result.  The band filters need
    ! the second cutoff, fc2.
    call start_figure(figure, 5, 1, 1300)

    call add_panel(1, "Input sweep", x, color(100, 100, 100))
    call add_panel(2, "Low pass: below 100 Hz", &
        sinc_filter(fc1, fs, x, ftype = LOW_PASS_FILTER), color(0, 114, 189))
    call add_panel(3, "High pass: above 100 Hz", &
        sinc_filter(fc1, fs, x, ftype = HIGH_PASS_FILTER), color(217, 83, 25))
    call add_panel(4, "Band pass: 100 to 300 Hz", &
        sinc_filter(fc1, fs, x, ftype = BAND_PASS_FILTER, fc2 = fc2), &
        color(46, 160, 67))
    call add_panel(5, "Band stop: all but 100 to 300 Hz", &
        sinc_filter(fc1, fs, x, ftype = BAND_STOP_FILTER, fc2 = fc2), &
        color(126, 47, 142))

    call finish_figure(figure)

contains
    ! Plots one signal against the sweep frequency.
    subroutine add_panel(row, title, y, lc)
        integer(int32), intent(in) :: row
        character(len = *), intent(in) :: title
        real(real64), intent(in) :: y(:)
        type(color), intent(in) :: lc

        call setup_panel(panels(row), title, "Sweep frequency [Hz]", "x", &
            x_limits = [0.0d0, 5.0d2], y_limits = [-1.4d0, 1.4d0])
        call panels(row)%push(f, y, lc = lc, lw = 1.0)
        call figure%set(row, 1, panels(row))
    end subroutine
end program
