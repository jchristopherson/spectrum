! MIT License
!
! Copyright (c) 2022-2027 Jason Christopherson
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The above copyright notice and this permission notice shall be included in all
! copies or substantial portions of the Software.
!
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
! SOFTWARE.
!
program discrete_controls_example
    !! Discretizes a mass-spring-damper, converts to and from transfer function
    !! form, and compares time and frequency responses.
    !!
    !! A digital controller only sees a system at discrete instants, t = k Ts.
    !! This example shows how to:
    !!
    !! 1. Discretize a continuous model with two common methods: zero-order
    !!    hold (ZOH), which is exact when the input is held constant between
    !!    samples, and Tustin (bilinear), which is popular for filter and
    !!    controller design.
    !! 2. Convert a state-space model into a transfer function in z**(-1).
    !! 3. Convert back to continuous time and check the round-trip error.
    !! 4. Step a discrete model through time and compare with the exact answer.
    !! 5. Compare frequency responses up to the Nyquist frequency, 1/(2 Ts).
    !!
    !! Run with no arguments to display the plots, or supply a file path to
    !! write them as a PNG image: `discrete_controls_example [output.png]`.
    !! Use forward slashes in the path; gnuplot treats backslashes as escapes.
    use iso_fortran_env, only : real64
    use spectrum, only : state_space, discrete_state_space, &
        discrete_transfer_function, c2d, d2c, SPCTRM_DISCRETIZE_ZOH, &
        SPCTRM_DISCRETIZE_TUSTIN
    use fplot_core
    implicit none

    ! A unit force acts on a damped mass, and displacement is measured.
    real(real64), parameter :: mass = 1.0d0
    real(real64), parameter :: stiffness = 16.0d0
    real(real64), parameter :: damping = 1.6d0
    real(real64), parameter :: ts = 0.1d0
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: wn = sqrt(stiffness / mass)
    ! Natural frequency, damping ratio, and damped frequency; these are used
    ! by the analytical step response.
    real(real64), parameter :: zeta = damping / (2.0d0 * mass * wn)
    real(real64), parameter :: wd = wn * sqrt(1.0d0 - zeta**2)
    integer, parameter :: ns = 81       ! time samples
    integer, parameter :: nf = 400      ! frequency points
    integer, parameter :: nc = 361      ! points drawing the unit circle

    integer :: i
    real(real64) :: omega, theta
    real(real64), dimension(2) :: x_zoh, x_tustin
    real(real64), dimension(ns) :: time, y_zoh, y_tustin, y_tf, y_exact
    real(real64), dimension(nf) :: freq, mag_zoh, mag_tustin, mag_cont, &
        phase_zoh, phase_tustin, phase_cont
    real(real64), dimension(nc) :: circle_x, circle_y
    real(real64), allocatable, dimension(:) :: numerator, denominator
    complex(real64) :: h_zoh, h_tustin, h_cont
    complex(real64), allocatable, dimension(:) :: poles, tf_poles, zeros
    type(state_space) :: continuous, recovered
    type(discrete_state_space) :: zoh, tustin
    type(discrete_transfer_function) :: tf_zoh, tf_tustin, tf_coefficients
    type(multiplot) :: figure
    type(plot_2d) :: step_plot, pole_plot, magnitude_plot, phase_plot
    type(plot_data_2d) :: samples, pole_data, zero_data
    class(legend), pointer :: key
    logical :: to_file
    integer :: status
    character(len = 1024) :: output_file

    if (command_argument_count() > 1) &
        error stop "Usage: discrete_controls_example [output.png]"
    to_file = command_argument_count() == 1
    if (to_file) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) &
            error stop "Invalid PNG output path"
    end if

    ! Continuous model of mass*q'' + damping*q' + stiffness*q = u with state
    ! [q, q'].  The output matrix selects the displacement, q.
    continuous = state_space(mass, damping, stiffness)
    continuous%C = reshape([1.0d0, 0.0d0], [1, 2])

    ! Step 1: discretize.  Both results are models of the form
    !     x(k+1) = A x(k) + B u(k),  y(k) = C x(k) + D u(k).
    zoh = c2d(continuous, ts, SPCTRM_DISCRETIZE_ZOH)
    tustin = c2d(continuous, ts, SPCTRM_DISCRETIZE_TUSTIN)

    ! Step 2: the equivalent input-output (transfer function) descriptions.
    tf_zoh = zoh%to_transfer_function()
    tf_tustin = tustin%to_transfer_function()

    ! Coefficients are ordered as b0, b1, b2 and a0, a1, a2 in z**(-1).
    numerator = tf_zoh%numerator
    denominator = tf_zoh%denominator
    ! A transfer function can also be built directly from its coefficients,
    ! as done here.
    tf_coefficients = discrete_transfer_function(numerator, denominator, ts)

    ! A discrete system is stable when every pole lies inside the unit circle.
    ! Both descriptions should report the same poles.
    poles = zoh%poles()
    tf_poles = tf_coefficients%poles()
    zeros = tf_coefficients%zeros()

    print "(A, F6.3, A)", "Sample time: ", ts, " s"
    print "(A, *(ES15.6, 1X))", "Numerator (z^-1):   ", numerator
    print "(A, *(ES15.6, 1X))", "Denominator (z^-1): ", denominator
    print "(A)", "ZOH state-space poles (real, imaginary):"
    do i = 1, size(poles)
        print "(2ES15.6)", real(poles(i)), aimag(poles(i))
    end do
    print "(A)", "Transfer-function poles (real, imaginary):"
    do i = 1, size(tf_poles)
        print "(2ES15.6)", real(tf_poles(i)), aimag(tf_poles(i))
    end do
    print "(A)", "Transfer-function zeros (real, imaginary):"
    do i = 1, size(zeros)
        print "(2ES15.6)", real(zeros(i)), aimag(zeros(i))
    end do
    ! Step 3: d2c undoes c2d.  Use the same method for both directions; the
    ! errors should be near machine precision.
    recovered = d2c(zoh, SPCTRM_DISCRETIZE_ZOH)
    print "(A, ES12.4)", "ZOH round-trip max matrix error: ", &
        matrix_error(continuous, recovered)
    recovered = d2c(tustin, SPCTRM_DISCRETIZE_TUSTIN)
    print "(A, ES12.4)", "Tustin round-trip max matrix error: ", &
        matrix_error(continuous, recovered)

    ! Step 4: unit-step responses, computed three ways: by iterating the
    ! state equations, by the difference equation of the transfer function,
    ! and from the analytical solution of the continuous system.
    ! Both models start from zero state; u(k) = 1 for k >= 0.
    x_zoh = 0.0d0
    x_tustin = 0.0d0
    y_tf = 0.0d0
    do i = 1, ns
        time(i) = real(i - 1, real64) * ts
        y_zoh(i) = dot_product(zoh%C(1,:), x_zoh) + zoh%D(1,1)
        y_tustin(i) = dot_product(tustin%C(1,:), x_tustin) + tustin%D(1,1)
        x_zoh = matmul(zoh%A, x_zoh) + zoh%B(:,1)
        x_tustin = matmul(tustin%A, x_tustin) + tustin%B(:,1)

        ! a0*y(k) = b0*u(k) + b1*u(k-1) + b2*u(k-2)
        !             - a1*y(k-1) - a2*y(k-2); past inputs are zero.
        y_tf(i) = numerator(1)
        if (i > 1) &
            y_tf(i) = y_tf(i) + numerator(2) - denominator(2) * y_tf(i-1)
        if (i > 2) &
            y_tf(i) = y_tf(i) + numerator(3) - denominator(3) * y_tf(i-2)
        y_tf(i) = y_tf(i) / denominator(1)
        y_exact(i) = (1.0d0 - exp(-zeta * wn * time(i)) * &
            (cos(wd * time(i)) + zeta * wn / wd * sin(wd * time(i)))) / &
            stiffness
    end do
    print "(A, ES12.4)", "Max ZOH state-space / difference-equation error: ", &
        maxval(abs(y_zoh - y_tf))
    print "(A, ES12.4)", "Max ZOH / exact sampled step error: ", &
        maxval(abs(y_zoh - y_exact))

    ! Step 5: evaluate H(exp(i*omega*Ts)) below the Nyquist frequency, along
    ! with the continuous response H(i*omega) for reference.  evaluate() takes
    ! omega in rad/s.
    do i = 1, nf
        freq(i) = 0.49d0 / ts * real(i - 1, real64) / real(nf - 1, real64)
        omega = 2.0d0 * pi * freq(i)
        h_zoh = tf_coefficients%evaluate(omega)
        h_tustin = tf_tustin%evaluate(omega)
        h_cont = 1.0d0 / cmplx(stiffness - mass * omega**2, &
            damping * omega, kind = real64)
        mag_zoh(i) = 20.0d0 * log10(abs(h_zoh))
        mag_tustin(i) = 20.0d0 * log10(abs(h_tustin))
        mag_cont(i) = 20.0d0 * log10(abs(h_cont))
        phase_zoh(i) = phase_degrees(h_zoh)
        phase_tustin(i) = phase_degrees(h_tustin)
        phase_cont(i) = phase_degrees(h_cont)

        ! Remove 360 degree jumps so that the ZOH phase curve is continuous.
        if (i > 1) then
            if (phase_zoh(i) - phase_zoh(i-1) > 180.0d0) &
                phase_zoh(i) = phase_zoh(i) - 360.0d0
            if (phase_zoh(i) - phase_zoh(i-1) < -180.0d0) &
                phase_zoh(i) = phase_zoh(i) + 360.0d0
        end if
    end do
    ! Points on the unit circle, the discrete-time stability boundary.
    do i = 1, nc
        theta = 2.0d0 * pi * real(i - 1, real64) / real(nc - 1, real64)
        circle_x(i) = cos(theta)
        circle_y(i) = sin(theta)
    end do

    ! A 2-by-2 figure: step response and frequency response (left column),
    ! phase and pole-zero map (right column).
    if (to_file) then
        call figure%initialize(2, 2, term = GNUPLOT_TERMINAL_PNG, &
            width = 1200, height = 800, fname = trim(output_file))
    else
        call figure%initialize(2, 2, width = 1200, height = 800)
    end if
    call step_plot%initialize()
    call pole_plot%initialize()
    call magnitude_plot%initialize()
    call phase_plot%initialize()

    call step_plot%set_title("Unit-step response")
    call step_plot%set_x_axis_title("t [s]")
    call step_plot%set_y_axis_title("Displacement [m]")
    key => step_plot%get_legend()
    call key%set_draw_border(.false.)
    call key%set_is_visible(.true.)
    call step_plot%push(time, y_zoh, name = "ZOH state space", lw = 2.0)
    call step_plot%push(time, y_tustin, name = "Tustin state space", &
        ls = LINE_DASHED)
    call samples%define_data(time, y_tf)
    call samples%set_name("ZOH transfer function")
    call samples%set_draw_line(.false.)
    call samples%set_draw_markers(.true.)
    call samples%set_marker_style(MARKER_EMPTY_CIRCLE)
    call samples%set_marker_scaling(0.6)
    call step_plot%push(samples)
    call figure%set(1, 1, step_plot)

    call pole_plot%set_title("ZOH poles and zeros")
    call pole_plot%set_x_axis_title("Real(z)")
    call pole_plot%set_y_axis_title("Imag(z)")
    call pole_plot%set_square_axes(.true.)
    key => pole_plot%get_legend()
    call key%set_is_visible(.true.)
    call key%set_draw_border(.false.)
    call key%set_horizontal_position(LEGEND_CENTER)
    call key%set_vertical_position(LEGEND_CENTER)
    call pole_plot%push(circle_x, circle_y, name = "Unit circle", &
        ls = LINE_DASHED)
    call pole_data%define_data(real(poles), aimag(poles))
    call pole_data%set_name("Poles")
    call pole_data%set_draw_line(.false.)
    call pole_data%set_draw_markers(.true.)
    call pole_data%set_marker_style(MARKER_EMPTY_CIRCLE)
    call pole_data%set_marker_scaling(1.5)
    call pole_plot%push(pole_data)
    call zero_data%define_data(real(zeros), aimag(zeros))
    call zero_data%set_name("Zeros")
    call zero_data%set_draw_line(.false.)
    call zero_data%set_draw_markers(.true.)
    call zero_data%set_marker_style(MARKER_EMPTY_SQUARE)
    call zero_data%set_marker_scaling(1.5)
    call pole_plot%push(zero_data)
    call figure%set(2, 2, pole_plot)

    call magnitude_plot%set_title("Frequency response magnitude")
    call magnitude_plot%set_x_axis_title("Frequency [Hz]")
    call magnitude_plot%set_y_axis_title("Magnitude [dB]")
    key => magnitude_plot%get_legend()
    call key%set_is_visible(.true.)
    call key%set_draw_border(.false.)
    call magnitude_plot%push(freq, mag_zoh, name = "ZOH")
    call magnitude_plot%push(freq, mag_tustin, name = "Tustin", &
        ls = LINE_DASHED)
    call magnitude_plot%push(freq, mag_cont, name = "Continuous")
    call figure%set(2, 1, magnitude_plot)

    call phase_plot%set_title("Frequency response phase")
    call phase_plot%set_x_axis_title("Frequency [Hz]")
    call phase_plot%set_y_axis_title("Phase [deg]")
    key => phase_plot%get_legend()
    call key%set_is_visible(.true.)
    call key%set_draw_border(.false.)
    call phase_plot%push(freq, phase_zoh, name = "ZOH")
    call phase_plot%push(freq, phase_tustin, name = "Tustin", &
        ls = LINE_DASHED)
    call phase_plot%push(freq, phase_cont, name = "Continuous")
    call figure%set(1, 2, phase_plot)
    call figure%draw(persist = .not.to_file)

contains
    function phase_degrees(h) result(rst)
        !! Computes the phase angle of a complex value.
        complex(real64), intent(in) :: h
            !! The value.
        real(real64) :: rst
            !! The phase, in degrees.

        rst = atan2(aimag(h), real(h)) * 180.0d0 / pi
    end function

    function matrix_error(a, b) result(err)
        !! Computes the largest difference between two sets of model matrices.
        type(state_space), intent(in) :: a
            !! The first model.
        type(state_space), intent(in) :: b
            !! The second model.
        real(real64) :: err
            !! The largest absolute difference.

        err = max(maxval(abs(a%A - b%A)), maxval(abs(a%B - b%B)), &
            maxval(abs(a%C - b%C)), maxval(abs(a%D - b%D)))
    end function
end program
