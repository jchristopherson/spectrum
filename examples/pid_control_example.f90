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
module pid_control_model
    !! The plant parameters and command signal of the PID control example.
    use iso_fortran_env, only : real64
    implicit none

    real(real64), parameter :: m = 6.0d-4
    real(real64), parameter :: k = 2.0d3
    real(real64), parameter :: zeta = 3.0d-1
    real(real64), parameter :: b = 2.0d0 * zeta * sqrt(k * m)
    real(real64), parameter :: X = 0.5d0
    real(real64), parameter :: f = 5.0d0
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)

contains
    subroutine command_signal(t, r, args)
        !! Returns a square wave command signal.
        real(real64), intent(in) :: t
            !! The current simulation time.
        real(real64), intent(out), dimension(:) :: r
            !! The command signal.
        class(*), intent(in), optional :: args
            !! Unused.

        r = sign(X, sin(2.0d0 * pi * f * t))
    end subroutine
end module

program pid_control_example
    !! PID control, with a filtered derivative, of a mass-spring-damper.
    !!
    !! This example shows how to:
    !!
    !! 1. Build a state-space model of a mechanical system.
    !! 2. Close a PID feedback loop around it.
    !! 3. Simulate the closed loop with `lti_solve`.
    !! 4. Compute its poles, zeros, and frequency response.
    !!
    !! The block diagram of the system is
    !!
    !!     r --> (+) --> e --> [ PID ] --> u --> [ plant ] --+--> y
    !!           (-)                                         |
    !!            ^                                          |
    !!            +------------------------------------------+
    !!
    !! where r is the command, e = r - y is the tracking error, u is the force
    !! applied to the mass, and y is the measured output.
    !!
    !! Run with no arguments to display the plots, or supply two file paths to
    !! write the step response and Bode plots as PNG images:
    !! `pid_control_example [response.png bode.png]`.
    !! Use forward slashes in the paths; gnuplot treats backslashes as escapes.
    use iso_fortran_env, only : real64
    use spectrum, only : state_space, lti_solve
    use fplot_core
    use pid_control_model
    implicit none

    ! Match the filtered PID characteristic polynomial to real poles at
    ! -1400, -1600, -2200, and -3200 rad/s for plant output y = k*X*q.
    real(real64), parameter :: Kp = 0.551048902d0
    real(real64), parameter :: Ki = 1295.323281d0
    real(real64), parameter :: Kd = 1.086432759d-3
    real(real64), parameter :: tau = 1.369008811d-4

    ! Simulation time span and initial state of the plant.  The mass starts at
    ! rest in its equilibrium position.
    real(real64), parameter :: tmax = 0.5d0
    real(real64), parameter :: init_position = 0.0d0
    real(real64), parameter :: init_velocity = 0.0d0

    ! Local Variables
    integer :: i, n
    real(real64) :: ic(4), t(2), ri(1)
    real(real64), allocatable, dimension(:) :: r, freq, omega, mag, phase
    real(real64), allocatable, dimension(:,:) :: sol
    complex(real64), allocatable, dimension(:) :: poles, zeros
    complex(real64), allocatable, dimension(:,:,:) :: H
    type(state_space) :: plant, mdl

    ! Plot Variables
    type(plot_2d) :: plt, plt1, plt2
    type(plot_data_2d) :: pd
    class(plot_axis), pointer :: xAxis, yAxis, x1, y1, x2, y2
    type(multiplot) :: bode
    logical :: to_file
    integer :: status(2)
    character(len = 1024) :: response_file, bode_file

    if (command_argument_count() /= 0 .and. &
        command_argument_count() /= 2) &
        error stop "Usage: pid_control_example [response.png bode.png]"
    to_file = command_argument_count() == 2
    if (to_file) then
        call get_command_argument(1, response_file, status = status(1))
        call get_command_argument(2, bode_file, status = status(2))
        if (any(status /= 0) .or. len_trim(response_file) == 0 .or. &
            len_trim(bode_file) == 0) error stop "Invalid PNG output path"
    end if

    ! Step 1: the plant.  state_space(m, b, k) builds the model of
    !     m q'' + b q' + k q = u
    ! in the form x' = A x + B u, y = C x + D u, with state x = [q, q'].
    plant = state_space(m, b, k)

    ! Replace the default output matrix so that the measured output is
    ! y = k * X * q.  reshape() turns the list into a 1-by-2 matrix
    ! (1 output, 2 states).
    plant%C = reshape([k * X, 0.0d0], [1, 2])

    ! Step 2: the closed loop.  This constructor wraps unity negative feedback
    ! and the controller
    !     u = Kp e + Ki (integral of e) + Kd s / (tau s + 1) e
    ! around the plant.  The result is again a state-space model; its input is
    ! the command r and its output is y.  The derivative term is low-pass
    ! filtered (time constant tau) so that it does not amplify fast changes.
    mdl = state_space(Kp, Ki, Kd, tau, plant)

    ! Step 3: simulate.  Supplying exactly two times returns every step taken
    ! by the adaptive integrator between them.  The closed loop has four
    ! states: the two plant states, the error integral, and the state of the
    ! derivative filter.
    t = [0.0d0, tmax]
    ic = [init_position, init_velocity, 0.0d0, 0.0d0]

    ! command_signal is called by the solver whenever it needs r(t).  The
    ! result holds time in column 1 and the output y in column 2.
    sol = lti_solve(mdl, command_signal, t, ic)

    ! Step 4: poles and zeros.  All poles having negative real parts means the
    ! closed loop is stable.
    poles = mdl%poles()
    zeros = mdl%zeros()
    print "(A)", "Poles:"
    do i = 1, size(poles)
        print "(A, A, F0.3, A, F0.3, A)", &
            achar(9), "(", real(poles(i)), ", ", aimag(poles(i)), ")"
    end do
    print "(A)", "Zeros:"
    do i = 1, size(zeros)
        print "(A, A, F0.3, A, F0.3, A)", &
            achar(9), "(", real(zeros(i)), ", ", aimag(zeros(i)), ")"
    end do

    ! Frequency response from command to output, from 1 Hz to 1 kHz.  The
    ! library works in angular frequency (rad/s), hence the factor of 2 pi.
    freq = linspace(1.0d0, 1.0d3, 1000)
    omega = 2.0d0 * pi * freq

    ! H is indexed as (output, input, frequency).  This system has one input
    ! and one output, so H(1,1,:) is the whole response.
    H = mdl%evaluate_transfer_function(omega)
    mag = 2.0d1 * log10(abs(H(1,1,:)))  ! convert to dB
    phase = atan2(aimag(H(1,1,:)), real(H(1,1,:))) * 1.8d2 / pi

    ! Evaluate the command again at the solution times so that it can be
    ! plotted alongside the output.
    n = size(sol, 1)
    allocate(r(n))
    do i = 1, n
        call command_signal(sol(i,1), ri)
        r(i) = ri(1)
    end do

    ! Figure 1: the time response.  The PNG terminal writes to a file; without
    ! it an interactive window is opened.
    if (to_file) then
        call plt%initialize(term = GNUPLOT_TERMINAL_PNG, &
            fname = trim(response_file))
    else
        call plt%initialize()
    end if
    xAxis => plt%get_x_axis()
    yAxis => plt%get_y_axis()
    call xAxis%set_title("t")
    call yAxis%set_title("x(t)")

    call pd%define_data(sol(:,1), sol(:,2))
    call pd%set_line_width(2.0)
    call pd%set_name("Output")
    call plt%push(pd)

    call pd%clear_all()
    call pd%define_data(sol(:,1), r)
    call pd%set_name("Command")
    call plt%push(pd)

    call plt%draw(persist = .not.to_file)

    ! Figure 2: the Bode plot, with magnitude stacked above phase.
    if (to_file) then
        call bode%initialize(2, 1, term = GNUPLOT_TERMINAL_PNG, &
            fname = trim(bode_file))
    else
        call bode%initialize(2, 1)
    end if
    call plt1%initialize()
    call plt2%initialize()
    x1 => plt1%get_x_axis()
    y1 => plt1%get_y_axis()
    x2 => plt2%get_x_axis()
    y2 => plt2%get_y_axis()
    call x1%set_title("f [Hz]")
    call y1%set_title("Y/U [dB]")
    call x2%set_title("f [Hz]")
    call y2%set_title("{/Symbol f} [deg]")

    call pd%clear_all()
    call pd%define_data(freq, mag)
    call plt1%push(pd)

    call pd%clear_all()
    call pd%define_data(freq, phase)
    call plt2%push(pd)

    call bode%set(1, 1, plt1)
    call bode%set(2, 1, plt2)
    call bode%draw(persist = .not.to_file)
end program
