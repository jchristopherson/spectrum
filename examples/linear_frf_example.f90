! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Matrix-defined frequency response of a coupled two-degree-of-freedom system.
!
! A unit harmonic force is applied to the first mass. The two displacement
! responses show both coupled modes and their different amplitudes and phases.
! Run without arguments for an interactive plot, or provide a PNG file path.
program linear_frf_example
    use iso_fortran_env, only : real64
    use spectrum, only : linear_frf, frf_excitation
    use fplot_core, only : multiplot, plot_2d, color
    use example_support, only : setup_panel, start_figure, finish_figure
    implicit none

    integer, parameter :: nfreq = 501
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64) :: mass(2,2), damp(2,2), stiff(2,2)
    real(real64) :: omega(nfreq), magnitude_db(nfreq,2), phase_deg(nfreq,2)
    complex(real64), allocatable :: response(:,:)
    procedure(frf_excitation), pointer :: force
    integer :: i

    type(multiplot) :: figure
    type(plot_2d) :: magnitude_plot(2), phase_plot(2)
    character(len=32) :: title

    ! Two masses connect to ground through k1 and k2; kc couples the masses.
    mass = reshape([1.0d0, 0.0d0, 0.0d0, 0.7d0], [2, 2])
    stiff = reshape([28.0d0, -8.0d0, -8.0d0, 13.0d0], [2, 2])
    damp = reshape([0.20d0, -0.08d0, -0.08d0, 0.18d0], [2, 2])
    omega = [(0.02d0 * real(i - 1, real64), i = 1, nfreq)]
    force => unit_force

    response = linear_frf(mass, damp, stiff, omega, force)
    call start_figure(figure, 2, 2, 800)
    do i = 1, 2
        magnitude_db(:,i) = 20.0d0 * log10(abs(response(:,i)))
        phase_deg(:,i) = atan2(aimag(response(:,i)), real(response(:,i), real64)) * &
            180.0d0 / pi
        call unwrap_phase(phase_deg(:,i))

        write(title, '("DOF ", I0, " magnitude")') i
        call setup_panel(magnitude_plot(i), trim(title), &
            "Frequency [rad/s]", "|X| [dB]", [0.0d0, 10.0d0], [-50.0d0, 25.0d0])
        call magnitude_plot(i)%push(omega, magnitude_db(:,i), &
            lc = color(0, 114, 189), lw = 2.0)

        write(title, '("DOF ", I0, " phase")') i
        call setup_panel(phase_plot(i), trim(title), &
            "Frequency [rad/s]", "Phase [degrees]", &
            [0.0d0, 10.0d0], [-360.0d0, 10.0d0])
        call phase_plot(i)%push(omega, phase_deg(:,i), &
            lc = color(217, 83, 25), lw = 2.0)
        call figure%set(1, i, magnitude_plot(i))
        call figure%set(2, i, phase_plot(i))
    end do
    call finish_figure(figure)

contains
    subroutine unit_force(omega, frc, args)
        real(real64), intent(in) :: omega
        complex(real64), intent(out) :: frc(:)
        class(*), intent(in), optional :: args
        frc = cmplx(0.0d0, 0.0d0, real64)
        frc(1) = cmplx(1.0d0, 0.0d0, real64)
    end subroutine

    pure subroutine unwrap_phase(phase)
        real(real64), intent(inout) :: phase(:)

        integer :: i
        real(real64) :: offset, change, previous

        offset = 0.0d0
        previous = phase(1)
        do i = 2, size(phase)
            change = phase(i) - previous
            if (change > 180.0d0) offset = offset - 360.0d0
            if (change < -180.0d0) offset = offset + 360.0d0
            previous = phase(i)
            phase(i) = phase(i) + offset
        end do
    end subroutine

end program
