! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Differentiating noisy data with total-variation regularization (TVR).
!
! A machine axis speeds up, cruises, stops, reverses and stops again.  Only a
! noisy position measurement is available, and the velocity is wanted.  A
! finite difference multiplies the noise by 1 / dt.  TVR finds a derivative
! whose changes are penalized, which removes the noise while keeping the
! sudden jumps that ordinary smoothing would blur.
!
! The regularization weight, alpha, controls the trade-off: too small leaves
! noise, too large flattens real features.
!
! Usage: tvr_diff_example              (opens an interactive plot)
!        tvr_diff_example plot.png     (writes the plot to a PNG file)
program tvr_diff_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    integer(int32), parameter :: npts = 1000
    real(real64), parameter :: dt = 1.0d-3
    real(real64), parameter :: alphas(3) = [3.0d0, 1.0d2, 3.0d3]
    character(len = *), parameter :: labels(3) = [character(len = 12) :: &
        "alpha = 3", "alpha = 100", "alpha = 3000"]

    ! Local Variables
    integer(int32) :: i, k, niter
    real(real64), allocatable :: t(:), velocity(:), position(:), measured(:), &
        difference_estimate(:), estimate(:)
    type(color) :: gray, black, blue, orange, green, red

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: position_plot, difference_plot, tvr_plot, alpha_plot

    gray = color(160, 160, 160)
    black = color(0, 0, 0)
    blue = color(0, 114, 189)
    orange = color(217, 83, 25)
    green = color(46, 160, 67)
    red = color(200, 30, 60)

    ! ------------------------------------------------------------------------
    ! The true velocity profile, and the position that it produces.
    t = [(i * dt, i = 0, npts - 1)]
    allocate(velocity(npts), source = 0.0d0)
    where (t >= 0.1d0 .and. t < 0.3d0) velocity = 1.0d1 * (t - 0.1d0)
    where (t >= 0.3d0 .and. t < 0.45d0) velocity = 2.0d0
    where (t >= 0.6d0 .and. t < 0.8d0) velocity = -1.5d0
    position = integrate(dt, velocity)

    ! The measurement has a small amount of noise.
    call seed_generator(5)
    measured = position + 5.0d-3 * uniform_noise(npts)

    ! A five-point finite difference, for comparison.
    difference_estimate = stencil_diff_5(dt, measured)

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 850)

    call setup_panel(position_plot, "Measured position", "Time [s]", &
        "Position")
    call position_plot%push(t, measured, lc = blue, lw = 2.0)

    call setup_panel(difference_plot, "Finite difference: mostly noise", &
        "Time [s]", "Velocity", y_limits = [-6.0d0, 7.0d0], &
        show_legend = .true.)
    call difference_plot%push(t, difference_estimate, name = "Stencil", &
        lc = gray, lw = 1.0)
    call difference_plot%push(t, velocity, name = "True", lc = black, &
        lw = 2.0)

    call setup_panel(tvr_plot, "TVR derivative", "Time [s]", "Velocity", &
        y_limits = [-2.5d0, 3.5d0], show_legend = .true.)
    call setup_panel(alpha_plot, "Choosing alpha", "Time [s]", "Velocity", &
        y_limits = [-2.5d0, 3.5d0], show_legend = .true.)

    ! Compute the TVR derivative for each alpha.  The middle one works best.
    do k = 1, size(alphas)
        estimate = tvr_derivative(dt, measured, alphas(k), niter = niter)
        print "(A, A, I0, A, F6.3)", trim(labels(k)), ": ", niter, &
            " iterations, RMS error ", &
            sqrt(sum((estimate - velocity)**2) / npts)
        select case (k)
        case (1)
            call alpha_plot%push(t, estimate, name = trim(labels(k)), &
                lc = orange, lw = 1.5)
        case (2)
            call alpha_plot%push(t, estimate, name = trim(labels(k)), &
                lc = green, lw = 2.5)
            call tvr_plot%push(t, estimate, name = "TVR", lc = red, lw = 3.0)
        case (3)
            call alpha_plot%push(t, estimate, name = trim(labels(k)), &
                lc = blue, lw = 2.0)
        end select
    end do
    call push_dashed(tvr_plot, t, velocity, "True", black)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, position_plot)
    call figure%set(2, 1, difference_plot)
    call figure%set(1, 2, tvr_plot)
    call figure%set(2, 2, alpha_plot)
    call finish_figure(figure)
end program
