! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Small helpers shared by the examples, so that each example can concentrate on
! the library routine it demonstrates.  None of this is part of the library.
!
! Every example that uses this module is run the same way:
!     <example>               opens an interactive plot
!     <example> plot.png      writes the plot to a PNG file
module example_support
    use iso_fortran_env, only : int32, real64
    use fplot_core
    implicit none
    private
    public :: get_output_file
    public :: start_figure
    public :: finish_figure
    public :: setup_panel
    public :: push_dashed
    public :: push_points
    public :: seed_generator
    public :: uniform_noise

contains
! ------------------------------------------------------------------------------
    ! Returns the PNG path given on the command line, or an empty string to
    ! request an interactive plot.
    function get_output_file() result(rst)
        character(len = :), allocatable :: rst

        character(len = 512) :: buffer
        integer :: status

        if (command_argument_count() > 1) &
            error stop "Usage: <example> [output.png]"
        rst = ""
        if (command_argument_count() == 0) return
        call get_command_argument(1, buffer, status = status)
        if (status /= 0 .or. len_trim(buffer) == 0) &
            error stop "Invalid PNG output path"
        rst = trim(buffer)
    end function

! ------------------------------------------------------------------------------
    ! Creates a grid of rows-by-columns panels, 1200 pixels wide.
    subroutine start_figure(figure, rows, columns, height)
        type(multiplot), intent(inout) :: figure
        integer(int32), intent(in) :: rows
        integer(int32), intent(in) :: columns
        integer(int32), intent(in) :: height

        character(len = :), allocatable :: output_file

        output_file = get_output_file()
        if (len(output_file) > 0) then
            call figure%initialize(rows, columns, &
                term = GNUPLOT_TERMINAL_PNG, width = 1200, height = height, &
                fname = output_file)
        else
            call figure%initialize(rows, columns, width = 1200, &
                height = height)
        end if
    end subroutine

! ------------------------------------------------------------------------------
    ! Draws the figure.  An interactive window is kept open.
    subroutine finish_figure(figure)
        type(multiplot), intent(inout) :: figure

        call figure%draw(persist = command_argument_count() == 0)
    end subroutine

! ------------------------------------------------------------------------------
    ! Initializes one panel: titles, optional axis limits and optional legend.
    subroutine setup_panel(plt, title, x_title, y_title, x_limits, y_limits, &
            show_legend)
        type(plot_2d), intent(inout) :: plt
        character(len = *), intent(in) :: title
        character(len = *), intent(in) :: x_title
        character(len = *), intent(in) :: y_title
        real(real64), intent(in), optional :: x_limits(2)
        real(real64), intent(in), optional :: y_limits(2)
        logical, intent(in), optional :: show_legend

        class(plot_axis), pointer :: xaxis, yaxis
        class(legend), pointer :: lgnd

        call plt%initialize()
        call plt%set_title(title)
        xaxis => plt%get_x_axis()
        yaxis => plt%get_y_axis()
        call xaxis%set_title(x_title)
        call yaxis%set_title(y_title)
        if (present(x_limits)) then
            call xaxis%set_autoscale(.false.)
            call xaxis%set_limits(x_limits(1), x_limits(2))
        end if
        if (present(y_limits)) then
            call yaxis%set_autoscale(.false.)
            call yaxis%set_limits(y_limits(1), y_limits(2))
        end if
        if (present(show_legend)) then
            lgnd => plt%get_legend()
            call lgnd%set_is_visible(show_legend)
        end if
    end subroutine

! ------------------------------------------------------------------------------
    ! Adds a dashed line, used for reference ("true" or "ideal") curves.
    subroutine push_dashed(plt, x, y, name, lc)
        type(plot_2d), intent(inout) :: plt
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: y(:)
        character(len = *), intent(in) :: name
        type(color), intent(in) :: lc

        type(plot_data_2d) :: data

        call data%define_data(x, y)
        call data%set_name(name)
        call data%set_line_color(lc)
        call data%set_line_width(2.0)
        call data%set_line_style(LINE_DASHED)
        call plt%push(data)
    end subroutine

! ------------------------------------------------------------------------------
    ! Adds unconnected points, used for individual samples.
    subroutine push_points(plt, x, y, name, lc)
        type(plot_2d), intent(inout) :: plt
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: y(:)
        character(len = *), intent(in) :: name
        type(color), intent(in) :: lc

        type(plot_data_2d) :: data

        call data%define_data(x, y)
        call data%set_name(name)
        call data%set_line_color(lc)
        call data%set_draw_line(.false.)
        call data%set_draw_markers(.true.)
        call data%set_marker_style(MARKER_FILLED_CIRCLE)
        call data%set_marker_scaling(1.0)
        call plt%push(data)
    end subroutine

! ------------------------------------------------------------------------------
    ! Makes the random number sequence repeatable.
    subroutine seed_generator(value)
        integer, intent(in) :: value

        integer :: m
        integer, allocatable :: seed(:)

        call random_seed(size = m)
        seed = spread(value, 1, m)
        call random_seed(put = seed)
    end subroutine

! ------------------------------------------------------------------------------
    ! White noise, uniformly distributed between -1 and 1.
    function uniform_noise(m) result(rst)
        integer(int32), intent(in) :: m
        real(real64), allocatable :: rst(:)

        allocate(rst(m))
        call random_number(rst)
        rst = 2.0d0 * rst - 1.0d0
    end function
end module
