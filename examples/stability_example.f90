! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Local stability of fixed points.
!
! A fixed (equilibrium) point of x' = f(x) is a state where the system can rest,
! f(x) = 0.  Close to that point the system behaves like the linear system
! d' = A d, where d is the deviation from the point and A is the Jacobian of f.
! determine_local_stability classifies the point from the eigenvalues of A.
!
! The first part classifies several dynamics matrices.  The second part finds
! the character of every equilibrium of a damped pendulum,
!
!   theta'' = -(g / L) sin(theta) - c theta',
!
! and draws trajectories in the (theta, theta') plane to show what those
! classifications mean: trajectories spiral into sinks and are deflected away
! from saddles.
!
! Usage: stability_example              (opens an interactive plot)
!        stability_example plot.png     (writes the plot to a PNG file)
module stability_example_model
    use iso_fortran_env, only : real64
    implicit none

    real(real64), parameter :: gravity = 9.81d0     ! m/s^2
    real(real64), parameter :: length = 1.0d0       ! m
    real(real64), parameter :: damping = 5.0d-1     ! 1/s

contains
    ! The pendulum as a first-order system with state y = [theta, theta'], using
    ! the usual diffeq ODE interface.
    subroutine pendulum(t, y, dydt, args)
        real(real64), intent(in) :: t
        real(real64), intent(in) :: y(:)
        real(real64), intent(out) :: dydt(:)
        class(*), intent(in), optional :: args

        dydt(1) = y(2)
        dydt(2) = -(gravity / length) * sin(y(1)) - damping * y(2)
    end subroutine
end module

program stability_example
    use iso_fortran_env, only : int32, real64
    use spectrum, only : determine_local_stability, &
        SPCTRM_HYPERBOLIC_FIXED_POINT_SINK, &
        SPCTRM_HYPERBOLIC_FIXED_POINT_SOURCE, &
        SPCTRM_HYPERBOLIC_FIXED_POINT_SADDLE, &
        SPCTRM_NONHYPERBOLIC_FIXED_POINT_UNSTABLE, &
        SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE, &
        SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER
    use stability_example_model
    use diffeq, only : ode_container, runge_kutta_45
    use fplot_core
    implicit none

    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: w2 = gravity / length
    integer, parameter :: npts = 801        ! points per trajectory
    real(real64), parameter :: duration = 8.0d0

    ! Plotting
    type(multiplot) :: figure
    type(plot_2d) :: plt
    type(plot_data_2d) :: sinks, saddles
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd
    character(len = 512) :: output_file
    real(real64) :: t(npts), theta_sink(3), theta_saddle(2)
    integer :: i, k, nsink, nsaddle, status

    if (command_argument_count() > 1) &
        error stop "Usage: stability_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) &
            error stop "Invalid PNG output path"
    end if

    ! ------------------------------------------------------------------------
    ! Part 1: classify some linearized systems.  Fortran fills matrices by
    ! column, so reshape([a11, a21, a12, a22], [2, 2]) builds
    ! [a11 a12; a21 a22].
    call report("Damped pendulum, hanging (theta = 0)", &
        reshape([0.0d0, -w2, 1.0d0, -damping], [2, 2]))
    call report("Damped pendulum, inverted (theta = pi)", &
        reshape([0.0d0, w2, 1.0d0, -damping], [2, 2]))
    call report("Undamped pendulum, hanging", &
        reshape([0.0d0, -w2, 1.0d0, 0.0d0], [2, 2]))
    call report("Negatively damped pendulum (energy added), hanging", &
        reshape([0.0d0, -w2, 1.0d0, damping], [2, 2]))
    call report("Free mass with viscous damping, x'' = -2 x'", &
        reshape([0.0d0, 0.0d0, 1.0d0, -2.0d0], [2, 2]))

    ! ------------------------------------------------------------------------
    ! Part 2: classify the pendulum's equilibria, theta = k pi with theta' = 0.
    ! The Jacobian is [0 1; -(g/L) cos(theta) -c].
    nsink = 0
    nsaddle = 0
    do k = -2, 2
        select case (determine_local_stability(reshape( &
            [0.0d0, -w2 * cos(k * pi), 1.0d0, -damping], [2, 2])))
        case (SPCTRM_HYPERBOLIC_FIXED_POINT_SINK)
            nsink = nsink + 1
            theta_sink(nsink) = k
        case (SPCTRM_HYPERBOLIC_FIXED_POINT_SADDLE)
            nsaddle = nsaddle + 1
            theta_saddle(nsaddle) = k
        end select
    end do

    ! ------------------------------------------------------------------------
    ! Part 3: draw the phase portrait.  Angles are plotted in multiples of pi.
    if (command_argument_count() == 1) then
        call figure%initialize(1, 1, term = GNUPLOT_TERMINAL_PNG, &
            width = 1000, height = 700, fname = trim(output_file))
    else
        call figure%initialize(1, 1, width = 1000, height = 700)
    end if
    call plt%initialize()
    call plt%set_title("Damped pendulum phase portrait")
    xaxis => plt%get_x_axis()
    yaxis => plt%get_y_axis()
    ! gnuplot's enhanced text syntax draws Greek letters from the Symbol font:
    ! {/Symbol q} is theta and {/Symbol p} is pi.
    call xaxis%set_title("{/Symbol q} / {/Symbol p}")
    call yaxis%set_title("{/Symbol q}' [rad/s]")
    call xaxis%set_autoscale(.false.)
    call xaxis%set_limits(-2.2d0, 2.2d0)
    lgnd => plt%get_legend()
    call lgnd%set_is_visible(.true.)

    ! Start trajectories along the top left and bottom right of the plane.  The
    ! pendulum is symmetric, so the two sets mirror each other.
    t = [(duration * (i - 1) / (npts - 1), i = 1, npts)]
    do k = 1, 6
        call add_trajectory([-2.2d0 * pi, 1.5d0 * k])
        call add_trajectory([2.2d0 * pi, -1.5d0 * k])
    end do

    call sinks%define_data(theta_sink(:nsink), spread(0.0d0, 1, nsink))
    call sinks%set_name("Sinks (stable)")
    call sinks%set_draw_line(.false.)
    call sinks%set_draw_markers(.true.)
    call sinks%set_marker_style(MARKER_FILLED_CIRCLE)
    call sinks%set_marker_scaling(1.5)
    call plt%push(sinks)

    call saddles%define_data(theta_saddle(:nsaddle), spread(0.0d0, 1, nsaddle))
    call saddles%set_name("Saddles (unstable)")
    call saddles%set_draw_line(.false.)
    call saddles%set_draw_markers(.true.)
    call saddles%set_marker_style(MARKER_EMPTY_SQUARE)
    call saddles%set_marker_scaling(1.5)
    call plt%push(saddles)

    call figure%set(1, 1, plt)
    call figure%draw(persist = command_argument_count() == 0)

contains
    ! Prints the eigenvalues and classification of a 2-by-2 dynamics matrix.
    subroutine report(label, a)
        character(len = *), intent(in) :: label
        real(real64), intent(in) :: a(2, 2)

        complex(real64) :: ev(2)
        integer(int32) :: flag
        integer :: j

        flag = determine_local_stability(a, ev = ev)
        print "(A)", label
        do j = 1, size(ev)
            print "(4X, A, I0, A, 2F10.4)", "lambda_", j, " (real, imag):", &
                real(ev(j), real64), aimag(ev(j))
        end do
        print "(4X, A, A, /)", "Classification: ", stability_name(flag)
    end subroutine

    ! Converts a classification constant into readable text.
    function stability_name(flag) result(name)
        integer(int32), intent(in) :: flag
        character(len = :), allocatable :: name

        select case (flag)
        case (SPCTRM_HYPERBOLIC_FIXED_POINT_SINK)
            name = "Hyperbolic sink (stable)"
        case (SPCTRM_HYPERBOLIC_FIXED_POINT_SOURCE)
            name = "Hyperbolic source (unstable)"
        case (SPCTRM_HYPERBOLIC_FIXED_POINT_SADDLE)
            name = "Hyperbolic saddle (unstable)"
        case (SPCTRM_NONHYPERBOLIC_FIXED_POINT_UNSTABLE)
            name = "Nonhyperbolic (unstable)"
        case (SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE)
            name = "Nonhyperbolic, neutrally stable (inconclusive)"
        case (SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER)
            name = "Nonhyperbolic center (stable oscillation)"
        case default
            name = "Unknown"
        end select
    end function

    ! Integrates the nonlinear pendulum from x0 and adds its path to the plot.
    subroutine add_trajectory(x0)
        real(real64), intent(in) :: x0(2)

        type(ode_container) :: model
        type(runge_kutta_45) :: integrator
        real(real64), allocatable :: sol(:,:)

        model%fcn => pendulum
        call integrator%set_relative_tolerance(1.0d-8)
        call integrator%set_absolute_tolerance(1.0d-10)
        call integrator%solve(model, t, x0)
        sol = integrator%get_solution()     ! columns are [t, theta, theta']
        call plt%push(sol(:,2) / pi, sol(:,3), lc = CLR_BLUE, lw = 1.0)
    end subroutine
end program
