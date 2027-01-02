! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Comparing the windows.  Every window is a compromise, and this example shows
! the three things being traded:
!   - main lobe width: how close two tones can be and still be told apart,
!   - side lobe level: how much a strong tone hides weak ones, and
!   - scalloping loss: how much a tone's amplitude is under-read when it falls
!     between two bins.
!
! Usage: window_example              (opens an interactive plot)
!        window_example plot.png     (writes the plot to a PNG file)
program window_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use window_plots, only : get_output_file, window_values, window_response, &
        amplitude_reading
    use fplot_core
    implicit none

    ! Parameters
    integer(int32), parameter :: npts = 256
    integer(int32), parameter :: noffsets = 101

    ! Local Variables
    integer(int32) :: i, k
    real(real64) :: n(npts), d(noffsets), reading(noffsets)
    real(real64), allocatable :: w(:), offset(:), level(:)
    character(len = :), allocatable :: output_file
    character(len = 16) :: names(6)
    type(color) :: colors(6)
    class(window), allocatable :: win

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: shape_plot, lobe_plot, side_plot, scallop_plot
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd

    output_file = get_output_file()
    names = [character(len = 16) :: "Rectangular", "Hann", "Hamming", &
        "Welch", "Blackman-Harris", "Flat top"]
    colors = [color(140, 140, 140), color(0, 114, 189), color(217, 83, 25), &
        color(237, 177, 32), color(126, 47, 142), color(46, 160, 67)]
    n = [(real(i, real64), i = 0, npts - 1)]
    d = [(real(i, real64) / (noffsets - 1), i = 0, noffsets - 1)]

    if (len(output_file) > 0) then
        call figure%initialize(2, 2, term = GNUPLOT_TERMINAL_PNG, &
            width = 1200, height = 850, fname = output_file)
    else
        call figure%initialize(2, 2, width = 1200, height = 850)
    end if

    call setup(shape_plot, "Shapes", "Sample", "Weight", 0.0d0, 2.56d2, &
        -0.2d0, 2.1d0)      ! head room for the legend
    call setup(lobe_plot, "Main lobe: resolution", "Offset [bins]", &
        "Magnitude [dB]", 0.0d0, 6.0d0, -6.0d1, 3.0d0)
    call setup(side_plot, "Side lobe envelope: leakage", "Offset [bins]", &
        "Magnitude [dB]", 0.0d0, 4.0d1, -1.4d2, 5.0d0)
    call setup(scallop_plot, "Amplitude error between bins", &
        "Tone position between two bins", "Reading [dB]", 0.0d0, 1.0d0, &
        -8.0d0, 0.5d0)
    lgnd => shape_plot%get_legend()
    call lgnd%set_is_visible(.true.)
    lgnd => scallop_plot%get_legend()
    call lgnd%set_is_visible(.true.)
    call lgnd%set_horizontal_position(LEGEND_CENTER)
    call lgnd%set_vertical_position(LEGEND_BOTTOM)

    do k = 1, size(names)
        select case (k)
        case (1)
            win = rectangular_window(npts)
        case (2)
            win = hann_window(npts)
        case (3)
            win = hamming_window(npts)
        case (4)
            win = welch_window(npts)
        case (5)
            win = blackman_harris_window(npts)
        case (6)
            win = flat_top_window(npts)
        end select
        w = window_values(win)

        call shape_plot%push(n, w, name = trim(names(k)), lc = colors(k), &
            lw = 2.0)

        call window_response(w, 4.0d1, offset, level)
        i = size(offset) / 2 + 1        ! first non-negative offset
        call lobe_plot%push(offset(i:), level(i:), lc = colors(k), lw = 2.0)
        call side_plot%push(offset(i:), envelope(level(i:)), lc = colors(k), &
            lw = 2.0)

        do i = 1, noffsets
            reading(i) = amplitude_reading(w, d(i))
        end do
        call scallop_plot%push(d, reading, name = trim(names(k)), &
            lc = colors(k), lw = 2.5)
    end do

    ! fplot fills the grid column by column.
    call figure%set(1, 1, shape_plot)
    call figure%set(2, 1, side_plot)
    call figure%set(1, 2, lobe_plot)
    call figure%set(2, 2, scallop_plot)
    call figure%draw(persist = len(output_file) == 0)

contains
    ! Applies the titles and axis limits of one panel.
    subroutine setup(plt, title, x_title, y_title, xmin, xmax, ymin, ymax)
        type(plot_2d), intent(inout) :: plt
        character(len = *), intent(in) :: title
        character(len = *), intent(in) :: x_title
        character(len = *), intent(in) :: y_title
        real(real64), intent(in) :: xmin
        real(real64), intent(in) :: xmax
        real(real64), intent(in) :: ymin
        real(real64), intent(in) :: ymax

        call plt%initialize()
        call plt%set_title(title)
        xaxis => plt%get_x_axis()
        yaxis => plt%get_y_axis()
        call xaxis%set_title(x_title)
        call xaxis%set_autoscale(.false.)
        call xaxis%set_limits(xmin, xmax)
        call yaxis%set_title(y_title)
        call yaxis%set_autoscale(.false.)
        call yaxis%set_limits(ymin, ymax)
    end subroutine

    ! The largest value within one bin of each point.  This hides the nulls
    ! between side lobes so that the windows can be compared.
    function envelope(y) result(rst)
        real(real64), intent(in) :: y(:)
        real(real64) :: rst(size(y))

        integer(int32), parameter :: half_bin = 32    ! response samples
        integer(int32) :: j

        do j = 1, size(y)
            rst(j) = maxval(y(max(1, j - half_bin):min(size(y), j + half_bin)))
        end do
    end function
end program
