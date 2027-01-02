! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Changing the sample rate.
!
! Downsampling: keeping every 4th sample is not enough.  Anything above half of
! the new sample rate "aliases", showing up as a frequency that was never
! there.  downsample filters those frequencies out first.
!
! Upsampling: upsample fills in the values between the samples, reconstructing
! a smooth signal from points that look quite coarse.
!
! Usage: resample_example              (opens an interactive plot)
!        resample_example plot.png     (writes the plot to a PNG file)
program resample_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 2000.0d0        ! original rate [Hz]
    real(real64), parameter :: coarse_fs = 80.0d0   ! rate to upsample from
    integer(int32), parameter :: npts = 2000        ! 1 s of data
    integer(int32), parameter :: ndown = 4
    integer(int32), parameter :: nup = 8

    ! Local Variables
    integer(int32) :: i
    real(real64), allocatable :: t(:), x(:), naive(:), filtered(:), td(:), &
        tc(:), xc(:), tu(:), xu(:)
    type(color) :: gray, black, blue, red

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: original_plot, alias_plot, upsample_plot, time_plot

    gray = color(160, 160, 160)
    black = color(0, 0, 0)
    blue = color(0, 114, 189)
    red = color(200, 30, 60)

    ! ------------------------------------------------------------------------
    ! Downsampling from 2000 Hz to 500 Hz.  The 400 Hz tone is above the new
    ! limit of 250 Hz.
    t = [(i / fs, i = 0, npts - 1)]
    x = sin(2.0d0 * pi * 3.0d1 * t) + 0.6d0 * sin(2.0d0 * pi * 4.0d2 * t)
    naive = x(1::ndown)
    filtered = downsample(ndown, fs, x)
    td = t(1::ndown)

    ! ------------------------------------------------------------------------
    ! Upsampling by 8 a signal sampled at only 80 Hz.
    tc = [(i / coarse_fs, i = 0, int(coarse_fs) - 1)]
    xc = coarse_signal(tc)
    xu = upsample(nup, coarse_fs, xc)
    tu = [(i / (nup * coarse_fs), i = 0, size(xu) - 1)]
    print "(A, ES10.2)", "Largest upsampling error: ", &
        maxval(abs(xu - coarse_signal(tu)))

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    call setup_panel(original_plot, "Original spectrum, fs = 2000 Hz", &
        "Frequency [Hz]", "Amplitude", x_limits = [0.0d0, 5.0d2], &
        y_limits = [0.0d0, 1.3d0], show_legend = .true.)
    call original_plot%push(frequencies(x, fs), amplitudes(x), &
        name = "Original", lc = blue, lw = 2.5)
    call push_dashed(original_plot, [2.5d2, 2.5d2], [0.0d0, 1.3d0], &
        "New limit", red)

    call setup_panel(alias_plot, "Downsampled to 500 Hz", "Frequency [Hz]", &
        "Amplitude", x_limits = [0.0d0, 2.5d2], y_limits = [0.0d0, 1.3d0], &
        show_legend = .true.)
    call alias_plot%push(frequencies(naive, fs / ndown), amplitudes(naive), &
        name = "Every 4th sample: false 100 Hz tone", lc = red, lw = 4.0)
    call alias_plot%push(frequencies(filtered, fs / ndown), &
        amplitudes(filtered), name = "downsample", lc = blue, lw = 2.0)

    call setup_panel(time_plot, "Downsampled waveforms", "Time [s]", "x", &
        x_limits = [0.0d0, 0.1d0], y_limits = [-1.8d0, 2.6d0], &
        show_legend = .true.)
    call time_plot%push(td, naive, name = "Every 4th sample", lc = red, &
        lw = 1.5)
    call time_plot%push(td, filtered, name = "downsample", lc = blue, &
        lw = 3.0)

    call setup_panel(upsample_plot, "Upsampled by 8", "Time [s]", "x", &
        x_limits = [0.0d0, 0.3d0], y_limits = [-1.8d0, 2.6d0], &
        show_legend = .true.)
    call upsample_plot%push(tc, xc, name = "Samples joined by lines", &
        lc = gray, lw = 1.0)
    call upsample_plot%push(tu, xu, name = "upsample", lc = blue, lw = 2.5)
    call push_points(upsample_plot, tc, xc, "Samples", black)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, original_plot)
    call figure%set(2, 1, alias_plot)
    call figure%set(1, 2, upsample_plot)
    call figure%set(2, 2, time_plot)
    call finish_figure(figure)

contains
    ! Both tones complete a whole number of cycles in one second, which suits
    ! the Fourier-based resampling exactly.
    elemental function coarse_signal(s) result(rst)
        real(real64), intent(in) :: s
        real(real64) :: rst

        rst = sin(2.0d0 * pi * 11.0d0 * s) + &
            0.5d0 * sin(2.0d0 * pi * 27.0d0 * s)
    end function

    ! Bin frequencies of the one-sided spectrum of v.
    function frequencies(v, rate) result(rst)
        real(real64), intent(in) :: v(:)
        real(real64), intent(in) :: rate
        real(real64), allocatable :: rst(:)

        integer(int32) :: j

        rst = [(j * rate / size(v), j = 0, size(v) / 2)]
    end function

    ! One-sided amplitude spectrum.
    function amplitudes(v) result(rst)
        real(real64), intent(in) :: v(:)
        real(real64), allocatable :: rst(:)

        rst = 2.0d0 * abs(rfft(v, size(v))) / size(v)
    end function
end program
