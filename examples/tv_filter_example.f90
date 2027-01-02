! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Total-variation (TV) denoising keeps edges sharp.
!
! The data jump between constant levels, like a switching sensor or one row of
! pixels from an image.  A Gaussian filter removes noise by averaging
! neighbors, which also smears every edge.  The TV filter instead penalizes the
! total amount of up-and-down movement, which flattens noise but allows
! genuine jumps.
!
! The weight, lambda, sets how strongly movement is penalized.  If it is too
! large, small real steps are lost too.
!
! Usage: tv_filter_example              (opens an interactive plot)
!        tv_filter_example plot.png     (writes the plot to a PNG file)
program tv_filter_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    integer(int32), parameter :: npts = 1000
    integer(int32), parameter :: niter = 500

    ! Local Variables
    integer(int32) :: i
    real(real64), allocatable :: s(:), clean(:), noisy(:)
    type(color) :: black, gray

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: data_plot, gaussian_plot, tv_plot, strong_plot

    black = color(0, 0, 0)
    gray = color(150, 150, 150)

    ! ------------------------------------------------------------------------
    ! A staircase of levels, including a narrow pulse and a small step.
    s = [(real(i, real64), i = 0, npts - 1)]
    allocate(clean(npts), source = 0.0d0)
    where (s >= 100) clean = 2.0d0
    where (s >= 250) clean = 1.0d0
    where (s >= 400) clean = 3.0d0
    where (s >= 440) clean = 0.5d0
    where (s >= 650) clean = 1.0d0
    where (s >= 800) clean = 2.5d0

    call seed_generator(31)
    noisy = clean + 0.4d0 * uniform_noise(npts)

    ! ------------------------------------------------------------------------
    ! Plot.  The first argument of add_result is the panel to fill.
    call start_figure(figure, 2, 2, 850)

    call setup_panel(data_plot, "Noisy data", "Sample", "Value", &
        y_limits = [-0.8d0, 4.5d0], show_legend = .true.)
    call data_plot%push(s, noisy, name = "Measured", lc = gray, lw = 1.0)
    call data_plot%push(s, clean, name = "True", lc = black, lw = 2.0)

    call add_result(gaussian_plot, "Gaussian filter: edges smeared", &
        gaussian_filter(noisy, 3.0d0, 51), color(217, 83, 25))
    call add_result(tv_plot, "TV filter, lambda = 1.5: edges kept", &
        tv_filter(noisy, 1.5d0, niter), color(0, 114, 189))
    call add_result(strong_plot, "TV filter, lambda = 30: too strong", &
        tv_filter(noisy, 3.0d1, 10 * niter), color(200, 30, 60))

    ! fplot fills the grid column by column.
    call figure%set(1, 1, data_plot)
    call figure%set(2, 1, gaussian_plot)
    call figure%set(1, 2, tv_plot)
    call figure%set(2, 2, strong_plot)
    call finish_figure(figure)

contains
    ! Plots a filtered signal against the truth, and reports its error.
    subroutine add_result(plt, title, y, lc)
        type(plot_2d), intent(inout) :: plt
        character(len = *), intent(in) :: title
        real(real64), intent(in) :: y(:)
        type(color), intent(in) :: lc

        print "(A, A, F6.3)", title, " | RMS error ", &
            sqrt(sum((y - clean)**2) / npts)
        call setup_panel(plt, title, "Sample", "Value", &
            y_limits = [-0.8d0, 4.5d0], show_legend = .true.)
        call plt%push(s, y, name = "Filtered", lc = lc, lw = 3.0)
        call push_dashed(plt, s, clean, "True", black)
    end subroutine
end program
