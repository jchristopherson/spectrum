! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Welch's method, built by hand.
!
! A noisy record holds two strong tones and one weak one.  The spectrum of any
! single short segment is so noisy that the weak tone cannot be picked out.
! Averaging the spectra of many overlapping, windowed segments smooths the
! noise and reveals it.  The library's psd routine does all of this in a single
! call; this example shows the steps inside.
!
! Usage: overlap_example              (opens an interactive plot)
!        overlap_example plot.png     (writes the plot to a PNG file)
program overlap_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 2048.0d0        ! sample rate [Hz]
    integer(int32), parameter :: npts = 16384       ! 8 s of data
    integer(int32), parameter :: winsize = 1024

    ! Local Variables
    integer(int32) :: i, k, nxfrm, nsegments
    real(real64) :: sumw, df
    real(real64), allocatable :: t(:), x(:), w(:), buffer(:), f(:), pwr(:), &
        segment_power(:,:), average(:,:), count(:), spread_k(:), envelope(:)
    complex(real64), allocatable :: xfrm(:)
    logical, allocatable :: noise_only(:)
    type(hamming_window) :: win
    type(color) :: gray, blue, orange, red
    character(len = 32) :: label

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: segment_plot, window_plot, spectrum_plot, scatter_plot

    gray = color(160, 160, 160)
    blue = color(0, 114, 189)
    orange = color(217, 83, 25)
    red = color(200, 30, 60)

    ! ------------------------------------------------------------------------
    ! Build the signal: 1.5 V at 50 Hz, 0.75 V at 250 Hz, a weak 0.05 V tone
    ! at 400 Hz, and noise.
    call seed_generator(11)
    t = [(i / fs, i = 0, npts - 1)]
    x = 1.5d0 * sin(2.0d0 * pi * 5.0d1 * t) + &
        7.5d-1 * sin(2.0d0 * pi * 2.5d2 * t) + &
        5.0d-2 * sin(2.0d0 * pi * 4.0d2 * t) + 5.0d-1 * uniform_noise(npts)

    ! ------------------------------------------------------------------------
    ! Welch's method.
    win%size = winsize
    w = [(win%evaluate(i), i = 0, winsize - 1)]

    ! Dividing by this makes a tone of amplitude A read as A.
    sumw = sum(w) / 2.0d0

    nsegments = compute_overlap_segment_count(npts, winsize)
    nxfrm = compute_transform_length(winsize)
    allocate(buffer(winsize), segment_power(nxfrm, nsegments), &
        average(nxfrm, nsegments))
    do k = 1, nsegments
        ! Cut out segment k, taper it and transform it.
        call overlap(x, k, winsize, buffer)
        buffer = buffer * w
        xfrm = fft(cmplx(buffer, 0.0d0, real64)) / sumw

        ! Keep the one-sided power spectrum, and the average so far.
        segment_power(:,k) = abs(xfrm(1:nxfrm))**2
        average(:,k) = sum(segment_power(:,1:k), dim = 2) / k
    end do
    pwr = average(:,nsegments)

    df = frequency_bin_width(fs, winsize)
    f = [(df * i, i = 0, nxfrm - 1)]

    ! How ragged is the noise floor after averaging k segments?  Measure the
    ! relative standard deviation in a band that holds only noise.
    noise_only = f > 5.0d2
    count = [(real(k, real64), k = 1, nsegments)]
    allocate(spread_k(nsegments))
    do k = 1, nsegments
        spread_k(k) = relative_deviation(pack(average(:,k), noise_only))
    end do

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    ! The first five segments, each outlined by its window.
    call setup_panel(segment_plot, "Segments overlap by half", "Time [s]", &
        "x [V]", x_limits = [0.0d0, 1.5d0], y_limits = [-3.5d0, 3.5d0])
    call segment_plot%push(t(1:3072), x(1:3072), lc = gray, lw = 1.0)
    envelope = 3.0d0 * w
    do k = 1, 5
        i = (k - 1) * winsize / 2 + 1
        call segment_plot%push(t(i:i+winsize-1), envelope, &
            lc = merge(blue, orange, mod(k, 2) == 1), lw = 3.0)
    end do

    ! One segment before and after windowing.
    call setup_panel(window_plot, "Each segment is tapered", "Time [s]", &
        "x [V]", y_limits = [-3.0d0, 4.5d0], show_legend = .true.)
    call overlap(x, 3, winsize, buffer)
    call window_plot%push(t(winsize+1:2*winsize), buffer, name = "Segment 3", &
        lc = gray, lw = 1.0)
    call window_plot%push(t(winsize+1:2*winsize), buffer * w, &
        name = "Windowed", lc = blue, lw = 1.5)

    ! The spectrum from one segment against the average.
    call setup_panel(spectrum_plot, "Averaging reveals the 400 Hz tone", &
        "Frequency [Hz]", "Power [dB]", x_limits = [0.0d0, 6.0d2], &
        y_limits = [-6.0d1, 3.0d1], show_legend = .true.)
    call spectrum_plot%push(f, 10.0d0 * log10(segment_power(:,1)), &
        name = "One segment", lc = gray, lw = 1.0)
    write(label, "(I0, A)") nsegments, " segments"
    call spectrum_plot%push(f, 10.0d0 * log10(pwr), name = trim(label), &
        lc = red, lw = 2.0)

    ! The scatter falls roughly as one over the square root of the count.
    call setup_panel(scatter_plot, "Noise floor scatter", &
        "Segments averaged", "Standard deviation / mean", &
        x_limits = [1.0d0, real(nsegments, real64)], &
        y_limits = [0.0d0, 1.2d0], show_legend = .true.)
    call push_dashed(scatter_plot, count, 1.0d0 / sqrt(count), &
        "1 / sqrt(segments)", gray)
    call scatter_plot%push(count, spread_k, name = "Measured", lc = blue, &
        lw = 3.0)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, segment_plot)
    call figure%set(2, 1, window_plot)
    call figure%set(1, 2, spectrum_plot)
    call figure%set(2, 2, scatter_plot)
    call finish_figure(figure)

contains
    ! Standard deviation divided by the mean.
    pure function relative_deviation(v) result(rst)
        real(real64), intent(in) :: v(:)
        real(real64) :: rst

        real(real64) :: mu

        mu = sum(v) / size(v)
        rst = sqrt(sum((v - mu)**2) / (size(v) - 1)) / mu
    end function
end program
