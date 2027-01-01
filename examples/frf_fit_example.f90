! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Fitting a modal model to a measured frequency response function (FRF).
!
! The "structure" is a chain of three masses and four springs, fixed at both
! ends:
!
!   wall --k1-- [m1] --k2-- [m2] --k3-- [m3] --k4-- wall
!
! A unit harmonic force pushes on m1 and we "measure" the displacement of m1,
! i.e. a receptance FRF.  A little measurement noise is added.  fit_frf then
! identifies, for each of the three modes, its amplitude A, natural frequency
! wn, and damping ratio zeta such that
!
!   H(w) = sum A_i / (wn_i**2 - w**2 + 2j zeta_i wn_i w)
!
! Because this is a simulation we can compare the identified values with the
! exact ones computed from the mass and stiffness matrices.
!
! Usage: frf_fit_example              (opens an interactive plot)
!        frf_fit_example plot.png     (writes the plot to a PNG file)
program frf_fit_example
    use iso_fortran_env, only : real64
    use spectrum, only : fit_frf, evaluate_receptance_frf_model, &
        regression_statistics, SPCTRM_RECEPTANCE_MODEL
    use linalg, only : lu_factor, solve_lu, eigen
    use fplot_core
    implicit none

    ! Problem size and frequency range (10 Hz to 1 kHz)
    integer, parameter :: nfreq = 1000
    integer, parameter :: nmodes = 3
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fmin = 10.0d0, fmax = 1.0d3

    ! Masses [kg], stiffnesses [N/m], and proportional damping coefficients,
    ! where the damping matrix is C = alpha * M + beta * K.
    real(real64), parameter :: m1 = 0.5d0, m2 = 2.5d0, m3 = 0.75d0
    real(real64), parameter :: k1 = 5.0d6, k2 = 10.0d6, k3 = 10.0d6, &
        k4 = 5.0d6
    real(real64), parameter :: alpha = 1.0d-3, beta = 2.0d-6

    ! System matrices and FRF data
    real(real64) :: mass(3,3), stiff(3,3), damp(3,3)
    real(real64) :: omega(nfreq), freq(nfreq), u(2)
    complex(real64) :: measured(nfreq), force(3)
    complex(real64), allocatable :: dynamic(:,:), lu(:,:), fitted(:)
    integer, allocatable :: ipvt(:)

    ! Fit results
    real(real64), allocatable :: model(:)
    type(regression_statistics) :: stats(3 * nmodes)
    real(real64) :: exact_wn(nmodes)

    ! Plotting
    type(multiplot) :: plt
    type(plot_2d) :: magnitude_plot, phase_plot
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd
    character(len = 512) :: output_file
    integer :: i, status, seed_size
    integer, allocatable :: seed(:)

    ! Read the optional output file name
    if (command_argument_count() > 1) &
        error stop "Usage: frf_fit_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) &
            error stop "Invalid PNG output path"
    end if

    ! ------------------------------------------------------------------------
    ! Step 1: build the physical system
    mass = reshape([m1, 0.0d0, 0.0d0, 0.0d0, m2, 0.0d0, 0.0d0, 0.0d0, m3], &
        [3, 3])
    stiff = reshape([k1 + k2, -k2, 0.0d0, -k2, k2 + k3, -k3, 0.0d0, -k3, &
        k3 + k4], [3, 3])
    damp = alpha * mass + beta * stiff

    ! ------------------------------------------------------------------------
    ! Step 2: "measure" the FRF by solving (K - w^2 M + j w C) x = f at each
    ! frequency, with the force applied to m1.  Then perturb each value by 1%
    ! random noise.  The random seed is fixed so the output is repeatable.
    call random_seed(size = seed_size)
    allocate(seed(seed_size), source = 12345)
    call random_seed(put = seed)

    do i = 1, nfreq
        freq(i) = fmin + (fmax - fmin) * real(i - 1, real64) / (nfreq - 1)
        omega(i) = 2.0d0 * pi * freq(i)

        dynamic = cmplx(stiff - omega(i)**2 * mass, omega(i) * damp, real64)
        call lu_factor(dynamic, ipvt, lu = lu)
        force = [(1.0d0, 0.0d0), (0.0d0, 0.0d0), (0.0d0, 0.0d0)]
        force = solve_lu(lu, ipvt, force)    ! force now holds x

        ! u(1) sets the noise magnitude and u(2) its phase
        call random_number(u)
        measured(i) = force(1) * (1.0d0 + 1.0d-2 * sqrt(-2.0d0 * &
            log(1.0d0 - u(1))) * exp(cmplx(0.0d0, 2.0d0 * pi * u(2), real64)))
    end do

    ! ------------------------------------------------------------------------
    ! Step 3: fit the model.  Only the number of modes, the frequencies [rad/s]
    ! and the complex FRF are required; the initial estimate comes from the
    ! resonant peaks.  stats is optional and reports the uncertainty of each
    ! parameter.  The result is [A1, wn1, zeta1, A2, wn2, zeta2, ...].
    model = fit_frf(SPCTRM_RECEPTANCE_MODEL, nmodes, omega, measured, &
        stats = stats)

    ! Evaluate the fitted model at the measurement frequencies
    fitted = evaluate_receptance_frf_model(model, omega)

    ! ------------------------------------------------------------------------
    ! Step 4: compare with the exact natural frequencies
    call exact_natural_frequencies(mass, stiff, exact_wn)
    print "(A)", "Mode   Fitted [Hz]  95% CI [Hz]   Exact [Hz]   Damping ratio"
    do i = 1, nmodes
        print "(I4, F14.4, F13.4, F13.4, F16.5)", i, &
            model(3*i-1) / (2.0d0 * pi), &
            stats(3*i-1)%confidence_interval / (2.0d0 * pi), &
            exact_wn(i) / (2.0d0 * pi), model(3*i)
    end do

    ! ------------------------------------------------------------------------
    ! Step 5: plot magnitude (in dB) and phase
    if (command_argument_count() == 1) then
        call plt%initialize(2, 1, term = GNUPLOT_TERMINAL_PNG, &
            width = 1000, height = 700, fname = trim(output_file))
    else
        call plt%initialize(2, 1, width = 1000, height = 700)
    end if

    call magnitude_plot%initialize()
    call magnitude_plot%set_title("Receptance FRF")
    xaxis => magnitude_plot%get_x_axis()
    yaxis => magnitude_plot%get_y_axis()
    call xaxis%set_title("Frequency [Hz]")
    call yaxis%set_title("Magnitude [dB re 1 m/N]")
    lgnd => magnitude_plot%get_legend()
    call lgnd%set_is_visible(.true.)
    call lgnd%set_horizontal_position(LEGEND_CENTER)
    call lgnd%set_vertical_position(LEGEND_TOP)
    call magnitude_plot%push(freq, decibels(measured), lw = 3.0, &
        name = "Measured")
    call magnitude_plot%push(freq, decibels(fitted), lw = 1.5, &
        name = "Fitted", ls = LINE_DASHED)

    call phase_plot%initialize()
    call phase_plot%set_title("Phase")
    xaxis => phase_plot%get_x_axis()
    yaxis => phase_plot%get_y_axis()
    call xaxis%set_title("Frequency [Hz]")
    call yaxis%set_title("Phase [deg]")
    call phase_plot%push(freq, degrees(measured), lw = 3.0, name = "Measured")
    call phase_plot%push(freq, degrees(fitted), lw = 1.5, name = "Fitted", &
        ls = LINE_DASHED)

    call plt%set(1, 1, magnitude_plot)
    call plt%set(2, 1, phase_plot)
    call plt%draw(persist = command_argument_count() == 0)

contains
    ! The undamped natural frequencies solve K v = wn^2 M v.
    subroutine exact_natural_frequencies(m, k, wn)
        real(real64), intent(in) :: m(3,3), k(3,3)
        real(real64), intent(out) :: wn(3)

        complex(real64), allocatable :: vals(:)
        real(real64) :: a(3,3), tmp
        integer :: i, j

        ! M is diagonal, so M^-1 K is obtained by scaling the rows of K
        do i = 1, 3
            a(i,:) = k(i,:) / m(i,i)
        end do
        call eigen(a, vals)
        wn = sqrt(real(vals, real64))

        ! Sort ascending
        do i = 1, 2
            do j = i + 1, 3
                if (wn(j) < wn(i)) then
                    tmp = wn(i)
                    wn(i) = wn(j)
                    wn(j) = tmp
                end if
            end do
        end do
    end subroutine

    pure function decibels(h) result(x)
        complex(real64), intent(in) :: h(:)
        real(real64) :: x(size(h))

        x = 20.0d0 * log10(abs(h))
    end function

    ! Phase in degrees, placed in (-270, 90] so that noise around -180 degrees
    ! does not wrap to +180 and clutter the plot.
    pure function degrees(h) result(x)
        complex(real64), intent(in) :: h(:)
        real(real64) :: x(size(h))

        x = atan2(aimag(h), real(h, real64)) * 180.0d0 / pi
        where (x > 90.0d0) x = x - 360.0d0
    end function
end program
