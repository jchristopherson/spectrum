! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Choosing the size of a Gaussian filter.
!
! The data look like an instrument trace: four peaks of very different widths,
! buried in noise.  A short kernel leaves noise behind.  A long kernel removes
! the noise but also flattens and widens the narrow peaks.  The best size
! depends on the width of the features that must survive.
!
! Usage: gaussian_filter_example_2              (opens an interactive plot)
!        gaussian_filter_example_2 plot.png     (writes the plot to a PNG)
program gaussian_filter_example_2
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    integer(int32), parameter :: npts = 1000
    real(real64), parameter :: alpha = 3.0d0    ! kernel spans +/- 3 sigma
    integer(int32), parameter :: sizes(3) = [11, 41, 161]

    ! Local Variables
    integer(int32) :: i, k
    real(real64), allocatable :: s(:), clean(:), noisy(:), y(:)
    type(color) :: black, gray
    type(color) :: colors(3)
    character(len = 80) :: title

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: data_plot, panels(3)

    black = color(0, 0, 0)
    gray = color(150, 150, 150)
    colors = [color(0, 114, 189), color(46, 160, 67), color(200, 30, 60)]

    ! ------------------------------------------------------------------------
    ! Peaks with widths (standard deviations) of 3, 10, 30 and 60 samples.
    s = [(real(i, real64), i = 0, npts - 1)]
    clean = peak(s, 150.0d0, 3.0d0, 1.0d0) + &
        peak(s, 320.0d0, 10.0d0, 0.8d0) + &
        peak(s, 530.0d0, 30.0d0, 0.9d0) + &
        peak(s, 790.0d0, 60.0d0, 0.6d0)
    call seed_generator(29)
    noisy = clean + 0.15d0 * uniform_noise(npts)

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    call setup_panel(data_plot, "Noisy data", "Sample", "Value", &
        y_limits = [-0.3d0, 1.4d0], show_legend = .true.)
    call data_plot%push(s, noisy, name = "Measured", lc = gray, lw = 1.0)
    call data_plot%push(s, clean, name = "True", lc = black, lw = 2.0)

    ! Apply gaussian_filter with each kernel size.
    do k = 1, size(sizes)
        y = gaussian_filter(noisy, alpha, sizes(k))
        write(title, "(I0, A, F5.3)") sizes(k), "-point kernel, RMS error ", &
            sqrt(sum((y - clean)**2) / npts)
        call setup_panel(panels(k), trim(title), "Sample", "Value", &
            y_limits = [-0.3d0, 1.4d0], show_legend = .true.)
        call panels(k)%push(s, y, name = "Filtered", lc = colors(k), lw = 3.0)
        call push_dashed(panels(k), s, clean, "True", black)
    end do

    ! fplot fills the grid column by column.
    call figure%set(1, 1, data_plot)
    call figure%set(2, 1, panels(1))
    call figure%set(1, 2, panels(2))
    call figure%set(2, 2, panels(3))
    call finish_figure(figure)

contains
    ! A bell-shaped peak.
    elemental function peak(position, center, width, height) result(rst)
        real(real64), intent(in) :: position
        real(real64), intent(in) :: center
        real(real64), intent(in) :: width
        real(real64), intent(in) :: height
        real(real64) :: rst

        rst = height * exp(-0.5d0 * ((position - center) / width)**2)
    end function
end program
