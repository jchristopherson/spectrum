! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Why remove the mean before a spectral analysis?
!
! Sensors often put out a small vibration on top of a large constant offset.
! The window spreads that offset into the neighboring frequencies, where it can
! completely hide slow components.  Subtracting the mean first uncovers them.
! Here a slow 0.75 Hz sway rides on a 5 V offset.
!
! Usage: remove_mean_example              (opens an interactive plot)
!        remove_mean_example plot.png     (writes the plot to a PNG file)
program remove_mean_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 100.0d0         ! sample rate [Hz]
    integer(int32), parameter :: npts = 400         ! 4 s of data
    integer(int32), parameter :: padding = 8

    ! Local Variables
    integer(int32) :: i
    real(real64), allocatable :: t(:), x(:), xm(:), w(:), f(:)
    type(hann_window) :: win
    type(color) :: gray, blue, red

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: raw_plot, centered_plot, raw_spectrum, centered_spectrum

    gray = color(140, 140, 140)
    blue = color(0, 114, 189)
    red = color(200, 30, 60)

    ! ------------------------------------------------------------------------
    ! A 5 V offset, a small 0.75 Hz sway, a 6 Hz vibration and a little noise.
    call seed_generator(7)
    t = [(i / fs, i = 0, npts - 1)]
    x = 5.0d0 + 5.0d-2 * sin(2.0d0 * pi * 0.75d0 * t) + &
        3.0d-1 * sin(2.0d0 * pi * 6.0d0 * t) + 2.0d-2 * uniform_noise(npts)

    ! Remove the offset.
    xm = remove_mean(x)

    ! Zero padding samples the spectrum between the bins, which shows the
    ! whole shape of the leakage.
    win%size = npts
    w = [(win%evaluate(i), i = 0, npts - 1)]
    f = [(i * fs / (padding * npts), i = 0, padding * npts / 2)]

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    call setup_panel(raw_plot, "As measured", "Time [s]", "x [V]", &
        y_limits = [0.0d0, 7.0d0], show_legend = .true.)
    call raw_plot%push(t, x, name = "Signal", lc = blue, lw = 2.0)
    call push_dashed(raw_plot, t, spread(sum(x) / npts, 1, npts), "Mean", red)

    call setup_panel(centered_plot, "Mean removed", "Time [s]", "x [V]", &
        y_limits = [-0.6d0, 0.6d0])
    call centered_plot%push(t, xm, lc = blue, lw = 2.0)

    call setup_panel(raw_spectrum, "Spectrum as measured: the sway is buried", &
        "Frequency [Hz]", "Amplitude [dB]", x_limits = [0.0d0, 1.0d1], &
        y_limits = [-6.0d1, 3.0d1])
    call raw_spectrum%push(f, amplitude_db(x), lc = gray, lw = 2.0)

    call setup_panel(centered_spectrum, &
        "Mean removed: 0.75 Hz sway appears", "Frequency [Hz]", &
        "Amplitude [dB]", x_limits = [0.0d0, 1.0d1], &
        y_limits = [-6.0d1, 3.0d1])
    call centered_spectrum%push(f, amplitude_db(xm), lc = red, lw = 2.0)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, raw_plot)
    call figure%set(2, 1, centered_plot)
    call figure%set(1, 2, raw_spectrum)
    call figure%set(2, 2, centered_spectrum)
    call finish_figure(figure)

contains
    ! Windowed amplitude spectrum in dB (0 dB is a 1 V tone).
    function amplitude_db(v) result(rst)
        real(real64), intent(in) :: v(:)
        real(real64), allocatable :: rst(:)

        complex(real64), allocatable :: xf(:)

        xf = rfft(w * v, padding * size(v))
        rst = 20.0d0 * log10(2.0d0 * abs(xf) / sum(w) + 1.0d-12)
    end function
end program
