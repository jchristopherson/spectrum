! MIT License
!
! Copyright (c) 2023-2026 Jason Christopherson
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
! A forced, hardening Duffing oscillator:
!
!   x'' + damping*x' + x + cubic_stiffness*x**3 = forcing*cos(omega*t)
!
! Increasing and decreasing omega follow different stable responses where
! the oscillator is bistable. Abrupt transitions between them appear as jumps.
program duffing_sweep_example
    use iso_fortran_env, only : real64
    use spectrum, only : frf_sweep, frf_sweep_settings, frf_sweep_parameters
    use diffeq, only : ode_container, ode_callback_error, tsitouras_54
    use fplot_core
    implicit none

    ! The sweep updates the inherited omega in a local copy of these model
    ! parameters before calling the right-hand side at each frequency.
    type, extends(frf_sweep_parameters) :: duffing_parameters
        real(real64) :: damping = 0.08d0
        real(real64) :: cubic_stiffness = 1.0d0
        real(real64) :: forcing = 0.3d0
    end type

    integer, parameter :: nfreq = 161
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: omega_min = 0.75d0, omega_max = 2.15d0
    type(ode_container) :: model
    type(tsitouras_54) :: solver
    type(frf_sweep_settings) :: settings
    type(duffing_parameters) :: params
    real(real64) :: forward_omega(nfreq), reverse_omega(nfreq), state(2)
    complex(real64) :: forward(nfreq, 2), reverse(nfreq, 2)
    integer :: i, j, status, forward_jump, reverse_jump
    character(len=512) :: output_file
    type(multiplot) :: plt
    type(plot_2d) :: panel(2, 2)
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd

    if (command_argument_count() > 1) error stop "Usage: duffing_sweep_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status=status)
        if (status /= 0 .or. len_trim(output_file) == 0) error stop "Invalid PNG output path"
    end if

    ! Configure the model and request a long transient to allow each solution
    ! to settle before the final five cycles are sampled. A finite transient
    ! does not guarantee convergence, especially close to a jump.
    model%fcn => duffing_rhs
    settings%transient_count = 100
    settings%cycle_count = 5
    settings%points_per_cycle = 96
    call solver%set_absolute_tolerance(1.0d-9)
    call solver%set_relative_tolerance(1.0d-9)
    call solver%set_maximum_step_size(0.15d0)

    ! Frequencies are angular frequencies in rad/s. Carry the final displacement
    ! and velocity from one frequency to the next, including the turnaround
    ! from the forward sweep into the reverse sweep.
    do i = 1, nfreq
        forward_omega(i) = omega_min + (omega_max - omega_min) * real(i - 1, real64) / real(nfreq - 1, real64)
    end do
    reverse_omega = forward_omega(nfreq:1:-1)
    state = 0.0d0
    call sweep_branch(forward_omega, state, forward)
    call sweep_branch(reverse_omega, state, reverse)

    ! Summarize the largest changes between adjacent points in sweep order.
    forward_jump = maxloc(abs(abs(forward(2:,1)) - abs(forward(:nfreq-1,1))), dim=1)
    reverse_jump = maxloc(abs(abs(reverse(2:,1)) - abs(reverse(:nfreq-1,1))), dim=1)
    print "(A, F6.3, A, F6.3, A, F7.4)", "Forward largest jump: omega = ", &
        forward_omega(forward_jump), " to ", forward_omega(forward_jump+1), &
        ", amplitude change = ", abs(forward(forward_jump+1,1)) - abs(forward(forward_jump,1))
    print "(A, F6.3, A, F6.3, A, F7.4)", "Reverse largest jump: omega = ", &
        reverse_omega(reverse_jump), " to ", reverse_omega(reverse_jump+1), &
        ", amplitude change = ", abs(reverse(reverse_jump+1,1)) - abs(reverse(reverse_jump,1))
    print "(A, F7.4)", "Maximum forward/reverse fundamental separation: ", &
        maxval(abs(abs(forward(:,1)) - abs(reverse(nfreq:1:-1,1))))
    print "(A, F7.4)", "Maximum third-harmonic amplitude: ", &
        max(maxval(abs(forward(:,2))), maxval(abs(reverse(:,2))))

    ! The optional PNG path makes the same plots available without a GUI.
    if (command_argument_count() == 1) then
        call plt%initialize(2, 2, term=GNUPLOT_TERMINAL_PNG, width=1200, height=800, fname=trim(output_file))
    else
        call plt%initialize(2, 2, width=1200, height=800)
    end if
    do j = 1, 2
        do i = 1, 2
            call panel(i,j)%initialize()
            xaxis => panel(i,j)%get_x_axis()
            yaxis => panel(i,j)%get_y_axis()
            lgnd => panel(i,j)%get_legend()
            call xaxis%set_title("Excitation frequency [rad/s]")
            call lgnd%set_is_visible(.true.)
            call lgnd%set_horizontal_position(LEGEND_LEFT)
            if (i == 1) then
                call yaxis%set_title("Displacement amplitude")
                if (j == 1) then
                    call panel(i,j)%set_title("Fundamental")
                else
                    call panel(i,j)%set_title("Third harmonic")
                end if
                call panel(i,j)%push(forward_omega, abs(forward(:,j)), lw=2.0, name="Forward")
                call panel(i,j)%push(reverse_omega, abs(reverse(:,j)), lw=2.0, name="Reverse", ls=LINE_DASHED)
            else
                call yaxis%set_title("Phase [degrees]")
                call lgnd%set_vertical_position(LEGEND_BOTTOM)
                call panel(i,j)%push(forward_omega, phase_degrees(forward(:,j)), lw=2.0, name="Forward")
                call panel(i,j)%push(reverse_omega, phase_degrees(reverse(:,j)), lw=2.0, &
                    name="Reverse", ls=LINE_DASHED)
            end if
            call plt%set(i, j, panel(i,j))
        end do
    end do
    call plt%draw(persist=command_argument_count() == 0)

contains
    subroutine sweep_branch(frequencies, initial_state, harmonics)
        real(real64), intent(in) :: frequencies(:)
        real(real64), intent(inout) :: initial_state(2)
        complex(real64), intent(out) :: harmonics(size(frequencies), 2)
        complex(real64), allocatable :: result(:,:)
        real(real64), allocatable :: solution(:,:)
        type(ode_callback_error) :: err
        integer :: k, m, samples

        ! Calling frf_sweep with the entire frequency array would directly
        ! return the fundamental response for the whole branch. Here we call
        ! it once per frequency so we can also inspect each retained solution
        ! and calculate its third harmonic.
        do k = 1, size(frequencies)
            result = frf_sweep(model, [frequencies(k)], initial_state, solver, settings, params, err)
            if (err%error_flag /= 0) then
                print "(A, F8.4, A, I0)", "Sweep failed at omega = ", frequencies(k), ": ", err%error_flag
                error stop "Duffing integration failed"
            end if
            ! The result is indexed by (frequency, state); state 1 is x.
            ! The solver buffer includes time, displacement, and velocity.
            harmonics(k,1) = result(1,1)
            solution = solver%get_solution()
            initial_state = solution(size(solution,1), 2:3)

            ! The buffer starts with the initial state, then contains the
            ! uniformly sampled measurement window including its endpoint.
            ! Exclude the repeated endpoint and project x onto exp(-i*3*omega*t).
            ! The factor 2/N gives the peak amplitude of a real sinusoid.
            samples = settings%cycle_count * settings%points_per_cycle
            harmonics(k,2) = cmplx(0.0d0, 0.0d0, real64)
            do m = 2, samples + 1
                harmonics(k,2) = harmonics(k,2) + solution(m,2) * &
                    exp(cmplx(0.0d0, -3.0d0 * frequencies(k) * solution(m,1), real64))
            end do
            harmonics(k,2) = 2.0d0 * harmonics(k,2) / real(samples, real64)
        end do
    end subroutine

    ! The model, not frf_sweep, supplies the harmonic forcing. The callback
    ! receives the current omega alongside the user's physical parameters.
    subroutine duffing_rhs(t, y, dydt, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: dydt(:)
        class(*), intent(in), optional :: args

        if (.not.present(args)) error stop "Duffing parameters are required"
        select type (p => args)
        type is (duffing_parameters)
            dydt(1) = y(2)
            dydt(2) = p%forcing * cos(p%omega * t) - p%damping * y(2) - &
                y(1) - p%cubic_stiffness * y(1)**3
        class default
            error stop "Incorrect Duffing parameter type"
        end select
    end subroutine

    ! Each phase is relative to cos(n*omega*t) and wrapped to [-180, 180]
    ! degrees; amplitudes are displacement amplitudes, not force-normalized.
    pure function phase_degrees(z) result(phase)
        complex(real64), intent(in) :: z(:)
        real(real64) :: phase(size(z))
        phase = atan2(aimag(z), real(z, real64)) * 180.0d0 / pi
    end function
end program
