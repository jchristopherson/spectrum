! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Convolution and deconvolution.
!
! Convolving a signal with a kernel places a scaled copy of the kernel at every
! sample.  Two uses are shown:
!   1. A kernel with three spikes creates echoes.  Because that kernel is known,
!      deconvolve can remove the echoes again and recover the original.
!   2. A bell-shaped (Gaussian) kernel smooths away noise.  The library's
!      gaussian_filter routine packages this.
!
! Usage: gaussian_filter_example              (opens an interactive plot)
!        gaussian_filter_example plot.png     (writes the plot to a PNG file)
program gaussian_filter_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    integer(int32), parameter :: npts = 1000
    integer(int32), parameter :: necho = 241        ! echo kernel length
    integer(int32), parameter :: nkernel = 31       ! Gaussian kernel length
    real(real64), parameter :: fs = 1000.0d0        ! sample rate [Hz]
    real(real64), parameter :: alpha = 3.0d0        ! Gaussian width parameter

    ! Local Variables
    integer(int32) :: i
    real(real64), allocatable :: t(:), te(:), clean(:), echo(:), echoed(:), &
        recovered(:), g(:), noisy(:), smooth(:)
    type(color) :: gray, blue, orange, green

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: clean_plot, echo_plot, recover_plot, smooth_plot

    gray = color(160, 160, 160)
    blue = color(0, 114, 189)
    orange = color(217, 83, 25)
    green = color(46, 160, 67)

    ! ------------------------------------------------------------------------
    ! The original signal: a square pulse, a triangle and a short click.
    t = [(i / fs, i = 0, npts - 1)]
    allocate(clean(npts), source = 0.0d0)
    where (t >= 0.05d0 .and. t < 0.11d0) clean = 1.0d0
    where (abs(t - 0.40d0) < 0.05d0) clean = 1.0d0 - abs(t - 0.40d0) / 0.05d0
    where (abs(t - 0.70d0) < 0.004d0) clean = 1.5d0

    ! The direct sound, an echo after 120 ms and a weaker one after 240 ms.
    allocate(echo(necho), source = 0.0d0)
    echo(1) = 1.0d0
    echo(121) = 0.6d0
    echo(241) = 0.35d0

    ! A full convolution returns npts + necho - 1 samples.
    echoed = convolve(clean, echo)
    te = [(i / fs, i = 0, size(echoed) - 1)]

    ! Undo the echoes.  Only the first npts samples belong to the original.
    recovered = deconvolve(echoed, echo)
    recovered = recovered(1:npts)
    print "(A, ES10.2)", "Largest deconvolution error: ", &
        maxval(abs(recovered - clean))

    ! ------------------------------------------------------------------------
    ! Smooth a noisy copy with a Gaussian kernel whose weights sum to one.
    call seed_generator(3)
    noisy = clean + 0.25d0 * uniform_noise(npts)
    g = [(exp(-0.5d0 * (2.0d0 * alpha * (i - (nkernel - 1) / 2) / &
        (nkernel - 1.0d0))**2), i = 0, nkernel - 1)]
    g = g / sum(g)
    smooth = convolve(noisy, g, SPCTRM_CENTRAL_CONVOLUTION)

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    call setup_panel(clean_plot, "Original", "Time [s]", "x", &
        x_limits = [0.0d0, 1.25d0], y_limits = [-0.2d0, 2.2d0])
    call clean_plot%push(t, clean, lc = blue, lw = 2.5)

    call setup_panel(echo_plot, "convolve: two echoes added", "Time [s]", &
        "x", x_limits = [0.0d0, 1.25d0], y_limits = [-0.2d0, 2.2d0])
    call echo_plot%push(te, echoed, lc = orange, lw = 2.5)

    call setup_panel(recover_plot, "deconvolve: echoes removed", "Time [s]", &
        "x", x_limits = [0.0d0, 1.25d0], y_limits = [-0.2d0, 2.2d0], &
        show_legend = .true.)
    call recover_plot%push(t, recovered, name = "Recovered", lc = green, &
        lw = 4.0)
    call push_dashed(recover_plot, t, clean, "Original", color(0, 0, 0))

    call setup_panel(smooth_plot, "convolve with a Gaussian: smoothing", &
        "Time [s]", "x", x_limits = [0.0d0, 1.0d0], &
        y_limits = [-0.5d0, 2.4d0], show_legend = .true.)
    call smooth_plot%push(t, noisy, name = "Noisy", lc = gray, lw = 1.0)
    call smooth_plot%push(t, smooth, name = "Smoothed", lc = blue, lw = 2.5)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, clean_plot)
    call figure%set(2, 1, echo_plot)
    call figure%set(1, 2, recover_plot)
    call figure%set(2, 2, smooth_plot)
    call finish_figure(figure)
end program
