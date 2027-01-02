! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Drawing a heart from accelerometer data.
!
! A pen traces a heart shape while two accelerometers record its motion.
! Integrating each acceleration once gives velocity, and again gives position.
!
! Real accelerometers have a small constant error (a bias).  Integrated twice,
! a bias grows with time squared, and the drawing drifts badly.  The pen ends
! where it started, so its true average acceleration is zero; removing the mean
! of the measurement therefore removes the bias.
!
! Usage: integrate_example              (opens an interactive plot)
!        integrate_example plot.png     (writes the plot to a PNG file)
program integrate_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    use example_support
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    integer(int32), parameter :: npts = 2000

    ! Local Variables
    integer(int32) :: i
    real(real64) :: dt
    real(real64), allocatable :: t(:), x(:), y(:), vx(:), ax(:), ay(:), &
        vx_raw(:), x_raw(:), y_raw(:), vx_fix(:), x_fix(:), y_fix(:)
    type(color) :: black, blue, orange, red

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: accel_plot, velocity_plot, raw_plot, fixed_plot

    black = color(0, 0, 0)
    blue = color(0, 114, 189)
    orange = color(217, 83, 25)
    red = color(200, 30, 60)

    ! ------------------------------------------------------------------------
    ! The true motion.  The pen starts at (0, 5) and is momentarily at rest.
    dt = 2.0d0 * pi / (npts - 1)
    t = [(i * dt, i = 0, npts - 1)]
    x = 1.2d1 * sin(t) - 4.0d0 * sin(3.0d0 * t)
    y = 1.3d1 * cos(t) - 5.0d0 * cos(2.0d0 * t) - &
        2.0d0 * cos(3.0d0 * t) - cos(4.0d0 * t)
    vx = 1.2d1 * cos(t) - 1.2d1 * cos(3.0d0 * t)

    ! The measured accelerations: the exact second derivatives, plus a bias
    ! and random noise.
    call seed_generator(21)
    ax = -1.2d1 * sin(t) + 3.6d1 * sin(3.0d0 * t) + &
        0.8d0 + 2.0d0 * uniform_noise(npts)
    ay = -1.3d1 * cos(t) + 2.0d1 * cos(2.0d0 * t) + &
        1.8d1 * cos(3.0d0 * t) + 1.6d1 * cos(4.0d0 * t) - &
        0.6d0 + 2.0d0 * uniform_noise(npts)

    ! ------------------------------------------------------------------------
    ! Integrate twice.  The last argument is the initial value.
    vx_raw = integrate(dt, ax, 0.0d0)
    x_raw = integrate(dt, vx_raw, 0.0d0)
    y_raw = integrate(dt, integrate(dt, ay, 0.0d0), 5.0d0)

    ! The same again after removing the bias.
    vx_fix = integrate(dt, remove_mean(ax), 0.0d0)
    x_fix = integrate(dt, vx_fix, 0.0d0)
    y_fix = integrate(dt, integrate(dt, remove_mean(ay), 0.0d0), 5.0d0)

    ! ------------------------------------------------------------------------
    ! Plot.
    call start_figure(figure, 2, 2, 900)

    call setup_panel(accel_plot, "Measured acceleration", "Time [s]", &
        "Acceleration", x_limits = [0.0d0, 2.0d0 * pi], &
        y_limits = [-8.0d1, 1.1d2], show_legend = .true.)
    call accel_plot%push(t, ax, name = "a_x", lc = blue, lw = 1.0)
    call accel_plot%push(t, ay, name = "a_y", lc = orange, lw = 1.0)

    call setup_panel(velocity_plot, "Integrated once: x velocity", &
        "Time [s]", "Velocity", x_limits = [0.0d0, 2.0d0 * pi], &
        y_limits = [-3.0d1, 4.5d1], show_legend = .true.)
    call velocity_plot%push(t, vx_raw, name = "Bias left in", lc = red, &
        lw = 2.0)
    call velocity_plot%push(t, vx_fix, name = "Bias removed", lc = blue, &
        lw = 3.0)
    call push_dashed(velocity_plot, t, vx, "True", black)

    call setup_panel(raw_plot, "Integrated twice: drift", "x", "y", &
        x_limits = [-2.5d1, 4.0d1], y_limits = [-3.0d1, 2.5d1], &
        show_legend = .true.)
    call raw_plot%push(x_raw, y_raw, name = "Bias left in", lc = red, &
        lw = 3.0)
    call push_dashed(raw_plot, x, y, "True", black)

    call setup_panel(fixed_plot, "Integrated twice: bias removed", "x", "y", &
        x_limits = [-2.5d1, 2.5d1], y_limits = [-2.0d1, 2.4d1], &
        show_legend = .true.)
    call fixed_plot%push(x_fix, y_fix, name = "Recovered", lc = red, lw = 4.0)
    call push_dashed(fixed_plot, x, y, "True", black)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, accel_plot)
    call figure%set(2, 1, velocity_plot)
    call figure%set(1, 2, raw_plot)
    call figure%set(2, 2, fixed_plot)
    call finish_figure(figure)
end program
