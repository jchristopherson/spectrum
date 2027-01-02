! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Single-input, single-output frequency response estimation.
!
! A structure with three resonances is shaken with random noise, and its
! response is measured with a noisy sensor.  siso_transfer_function estimates
! the frequency response from the two records, and the coherence shows how far
! that estimate can be trusted.
!
! Two estimators are compared:
!   - H1 = Syx / Sxx is unaffected (on average) by noise on the output, and
!   - H2 = Syy / Sxy is biased by it, most of all where the response is weak.
!
! The Nyquist plot (imaginary against real part) turns each resonance into a
! loop, a classic way of seeing the modes of a structure.
!
! Usage: siso_tf_example              (opens an interactive plot)
!        siso_tf_example plot.png     (writes the plot to a PNG file)
program siso_tf_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 1024.0d0        ! sample rate [Hz]
    integer(int32), parameter :: npts = 262144      ! 256 s of data
    integer(int32), parameter :: segment = 2048
    integer(int32), parameter :: nmodes = 3
    real(real64), parameter :: mode_frequency(nmodes) = &
        [6.0d1, 1.4d2, 3.2d2]                       ! Hz
    real(real64), parameter :: mode_damping(nmodes) = &
        [3.0d-2, 2.0d-2, 1.5d-2]                    ! damping ratios
    real(real64), parameter :: mode_gain(nmodes) = &
        [1.0d0, 7.0d-1, 5.0d-1]                     ! gain at resonance
    real(real64), parameter :: sensor_noise = 4.0d-2

    ! Local Variables
    integer(int32) :: i, k, status
    real(real64) :: r, b(3), a(3)
    real(real64), allocatable, dimension(:) :: x, y, noise, f, coherence
    complex(real64), allocatable, dimension(:) :: h1, h2, exact
    type(hann_window) :: win
    character(len = 512) :: output_file

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: magnitude_plot, phase_plot, coherence_plot, nyquist_plot
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd

    if (command_argument_count() > 1) &
        error stop "Usage: siso_tf_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) &
            error stop "Invalid PNG output path"
    end if

    ! ------------------------------------------------------------------------
    ! Simulate the measurement.  The structure is the sum of three digital
    ! resonators, so its exact response is known.
    call seed_generator(2024)
    x = uniform_noise(npts)
    noise = uniform_noise(npts)

    allocate(y(npts), source = 0.0d0)
    f = linspace(0.0d0, fs / 2.0d0, segment / 2 + 1)
    allocate(exact(size(f)), source = (0.0d0, 0.0d0))
    do k = 1, nmodes
        r = exp(-2.0d0 * pi * mode_damping(k) * mode_frequency(k) / fs)
        a = [1.0d0, &
            -2.0d0 * r * cos(2.0d0 * pi * mode_frequency(k) / fs), r**2]
        b = [0.0d0, mode_gain(k) * (1.0d0 - r) * 2.0d0 * &
            sin(2.0d0 * pi * mode_frequency(k) / fs), 0.0d0]
        y = y + filter(b, a, x)
        exact = exact + filter_frequency_response(b, a, f, fs)
    end do
    y = y + sensor_noise * noise

    ! ------------------------------------------------------------------------
    ! Estimate the frequency response from input x and output y.
    win%size = segment
    h1 = siso_transfer_function(win, x, y, SPCTRM_H1_ESTIMATOR)
    h2 = siso_transfer_function(win, x, y, SPCTRM_H2_ESTIMATOR)

    ! Coherence, |Sxy|^2 / (Sxx Syy), is 1 for a noise-free linear system.
    coherence = abs(csd(win, x, y))**2 / (psd(win, x) * psd(win, y))

    ! ------------------------------------------------------------------------
    ! Plot the results.
    if (command_argument_count() == 1) then
        call figure%initialize(2, 2, term = GNUPLOT_TERMINAL_PNG, &
            width = 1200, height = 850, fname = trim(output_file))
    else
        call figure%initialize(2, 2, width = 1200, height = 850)
    end if

    call setup(magnitude_plot, "Magnitude", "Frequency [Hz]", "|H| [dB]")
    call xaxis%set_limits(0.0d0, fs / 2.0d0)
    lgnd => magnitude_plot%get_legend()
    call lgnd%set_is_visible(.true.)
    call magnitude_plot%push(f, decibels(h2), name = "H2", &
        lc = color(237, 177, 32), lw = 1.5)
    call magnitude_plot%push(f, decibels(h1), name = "H1", &
        lc = color(0, 114, 189), lw = 2.0)
    call magnitude_plot%push(f, decibels(exact), name = "Exact", &
        lc = CLR_BLACK, lw = 1.0)

    call setup(phase_plot, "Phase", "Frequency [Hz]", "Phase [deg]")
    call xaxis%set_limits(0.0d0, fs / 2.0d0)
    call yaxis%set_autoscale(.false.)
    call yaxis%set_limits(-2.7d2, 9.0d1)
    call phase_plot%push(f, degrees(h1), lc = color(0, 114, 189), lw = 2.0)
    call phase_plot%push(f, degrees(exact), lc = CLR_BLACK, lw = 1.0)

    call setup(coherence_plot, "Coherence: where the data can be trusted", &
        "Frequency [Hz]", "Coherence")
    call xaxis%set_limits(0.0d0, fs / 2.0d0)
    call yaxis%set_autoscale(.false.)
    call yaxis%set_limits(0.0d0, 1.05d0)
    call coherence_plot%push(f, coherence, lc = color(30, 130, 90), lw = 1.5)

    call setup(nyquist_plot, "Nyquist plot: one loop per resonance", &
        "Real(H)", "Imag(H)")
    call xaxis%set_limits(-7.0d-1, 7.0d-1)
    call yaxis%set_autoscale(.false.)
    call yaxis%set_limits(-1.15d0, 3.0d-1)
    call nyquist_plot%push(real(h1, real64), aimag(h1), &
        lc = color(0, 114, 189), lw = 2.0)
    call nyquist_plot%push(real(exact, real64), aimag(exact), &
        lc = CLR_BLACK, lw = 1.0)

    ! fplot fills the grid column by column.
    call figure%set(1, 1, magnitude_plot)
    call figure%set(2, 1, phase_plot)
    call figure%set(1, 2, coherence_plot)
    call figure%set(2, 2, nyquist_plot)
    call figure%draw(persist = command_argument_count() == 0)

contains
    ! Applies titles to a panel and leaves xaxis and yaxis pointing at its
    ! axes.  The x axis limits are set by the caller.
    subroutine setup(plt, title, x_title, y_title)
        type(plot_2d), intent(inout) :: plt
        character(len = *), intent(in) :: title
        character(len = *), intent(in) :: x_title
        character(len = *), intent(in) :: y_title

        call plt%initialize()
        call plt%set_title(title)
        xaxis => plt%get_x_axis()
        yaxis => plt%get_y_axis()
        call xaxis%set_title(x_title)
        call xaxis%set_autoscale(.false.)
        call yaxis%set_title(y_title)
    end subroutine

    ! Makes the random number sequence repeatable.
    subroutine seed_generator(value)
        integer, intent(in) :: value

        integer :: m
        integer, allocatable :: seed(:)

        call random_seed(size = m)
        seed = spread(value, 1, m)
        call random_seed(put = seed)
    end subroutine

    ! White noise, uniformly distributed between -1 and 1.
    function uniform_noise(m) result(rst)
        integer(int32), intent(in) :: m
        real(real64), allocatable :: rst(:)

        allocate(rst(m))
        call random_number(rst)
        rst = 2.0d0 * rst - 1.0d0
    end function

    function decibels(h) result(rst)
        complex(real64), intent(in) :: h(:)
        real(real64), allocatable :: rst(:)

        rst = 20.0d0 * log10(abs(h) + 1.0d-12)
    end function

    function degrees(h) result(rst)
        complex(real64), intent(in) :: h(:)
        real(real64), allocatable :: rst(:)

        rst = atan2(aimag(h), real(h, real64)) * 180.0d0 / pi

        ! This system only lags, so wrap at +90 rather than +180 degrees to
        ! stop noise near -180 degrees from jumping across the plot.
        where (rst > 90.0d0) rst = rst - 360.0d0
    end function
end program
