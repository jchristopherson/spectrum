! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Cross-spectral density: what do two signals have in common?
!
! Two sensors are mounted along a structure.  A vibration passes sensor A and
! reaches sensor B 3.9 ms later, somewhat weaker.  Each sensor also picks up
! interference that the other one cannot see: a pump at 240 Hz next to sensor A
! and a fan at 620 Hz next to sensor B, plus its own noise.
!
! The cross spectrum, Sab = average of A conj(B), separates these:
!   - Its magnitude keeps what the sensors share.
!   - The coherence, |Sab|^2 / (Saa Sbb), is near 1 where the two signals are
!     linearly related and near 0 where they are not.
!   - Its phase is 2 pi f tau for a pure delay tau, so the slope of the phase
!     measures the travel time between the sensors.
!
! Usage: csd_example              (opens an interactive plot)
!        csd_example plot.png     (writes the plot to a PNG file)
program csd_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 2048.0d0        ! sample rate [Hz]
    integer(int32), parameter :: npts = 131072      ! 64 s of data
    integer(int32), parameter :: segment = 1024
    integer(int32), parameter :: delay = 8          ! samples, A to B
    real(real64), parameter :: tau = delay / fs     ! seconds

    ! Local Variables
    integer(int32) :: i, n, status
    real(real64), allocatable, dimension(:) :: t, source, a, b, saa, sbb, &
        coherence, phase, expected, f
    real(real64), allocatable, dimension(:) :: force1, force2, broad, na, nb
    complex(real64), allocatable, dimension(:) :: sab
    type(hann_window) :: win
    character(len = 512) :: output_file

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: time_plot, magnitude_plot, coherence_plot, phase_plot
    type(plot_data_2d) :: measured, theory
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd

    if (command_argument_count() > 1) &
        error stop "Usage: csd_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) &
            error stop "Invalid PNG output path"
    end if

    ! ------------------------------------------------------------------------
    ! Build the signals.  The shared vibration is two resonances on top of a
    ! broadband component.
    call seed_generator(4321)
    n = npts + delay
    force1 = gaussian_noise(n)
    force2 = gaussian_noise(n)
    broad = gaussian_noise(n)
    source = resonator(force1, 1.1d2, 1.2d1) + &
        resonator(force2, 4.1d2, 3.0d1) + 0.3d0 * broad

    t = linspace(0.0d0, (npts - 1) / fs, npts)
    na = gaussian_noise(npts)
    nb = gaussian_noise(npts)

    ! B sees the source "delay" samples after A does.
    a = source(delay + 1:n) + 0.08d0 * na + 0.5d0 * sin(2.0d0 * pi * 2.4d2 * t)
    b = 0.7d0 * source(1:npts) + 0.08d0 * nb + &
        0.4d0 * sin(2.0d0 * pi * 6.2d2 * t)

    ! ------------------------------------------------------------------------
    ! Welch estimates of the two power spectra and the cross spectrum.  All
    ! three use the same window so they can be combined bin by bin.
    win%size = segment
    saa = psd(win, a, fs)
    sbb = psd(win, b, fs)
    sab = csd(win, a, b, fs)

    coherence = abs(sab)**2 / (saa * sbb)
    phase = atan2(aimag(sab), real(sab, real64)) * 180.0d0 / pi
    f = [(i * frequency_bin_width(fs, segment), i = 0, size(sab) - 1)]
    ! The delay predicts this phase, wrapped to (-180, 180] degrees.
    expected = modulo(360.0d0 * f * tau + 180.0d0, 360.0d0) - 180.0d0

    ! ------------------------------------------------------------------------
    ! Plot the results.
    if (command_argument_count() == 1) then
        call figure%initialize(2, 2, term = GNUPLOT_TERMINAL_PNG, &
            width = 1200, height = 850, fname = trim(output_file))
    else
        call figure%initialize(2, 2, width = 1200, height = 850)
    end if

    ! Time histories
    call time_plot%initialize()
    call time_plot%set_title("Time histories")
    xaxis => time_plot%get_x_axis()
    yaxis => time_plot%get_y_axis()
    call xaxis%set_title("Time [ms]")
    call yaxis%set_title("Response [g]")
    call yaxis%set_autoscale(.false.)
    call yaxis%set_limits(-1.5d0, 2.5d0)     ! leaves room for the legend
    lgnd => time_plot%get_legend()
    call lgnd%set_is_visible(.true.)
    call time_plot%push(1.0d3 * t(1:80), a(1:80), name = "Sensor A", &
        lw = 1.5)
    call time_plot%push(1.0d3 * t(1:80), b(1:80), name = "Sensor B", &
        lw = 1.5)

    ! Spectra
    call magnitude_plot%initialize()
    call magnitude_plot%set_title("Power and cross spectra")
    xaxis => magnitude_plot%get_x_axis()
    yaxis => magnitude_plot%get_y_axis()
    call xaxis%set_title("Frequency [Hz]")
    call xaxis%set_autoscale(.false.)
    call xaxis%set_limits(0.0d0, fs / 2.0d0)
    call yaxis%set_title("[g^{2}/Hz]")
    call yaxis%set_is_log_scaled(.true.)
    call yaxis%set_use_default_tic_label_format(.false.)
    call yaxis%set_tic_label_format("10^{%L}")
    lgnd => magnitude_plot%get_legend()
    call lgnd%set_is_visible(.true.)
    call magnitude_plot%push(f, saa, name = "Saa", lw = 1.0)
    call magnitude_plot%push(f, sbb, name = "Sbb", lw = 1.0)
    call magnitude_plot%push(f, abs(sab), name = "|Sab|", lw = 2.5)

    ! Coherence
    call coherence_plot%initialize()
    call coherence_plot%set_title("Coherence (interference drops out)")
    xaxis => coherence_plot%get_x_axis()
    yaxis => coherence_plot%get_y_axis()
    call xaxis%set_title("Frequency [Hz]")
    call xaxis%set_autoscale(.false.)
    call xaxis%set_limits(0.0d0, fs / 2.0d0)
    call yaxis%set_title("Coherence")
    call yaxis%set_autoscale(.false.)
    call yaxis%set_limits(0.0d0, 1.05d0)
    call coherence_plot%push(f, coherence, lc = color(30, 130, 90), lw = 2.0)

    ! Phase
    call phase_plot%initialize()
    call phase_plot%set_title("Cross-spectrum phase")
    xaxis => phase_plot%get_x_axis()
    yaxis => phase_plot%get_y_axis()
    call xaxis%set_title("Frequency [Hz]")
    call xaxis%set_autoscale(.false.)
    call xaxis%set_limits(0.0d0, fs / 2.0d0)
    call yaxis%set_title("Phase [deg]")
    call yaxis%set_autoscale(.false.)
    call yaxis%set_limits(-1.9d2, 3.2d2)
    lgnd => phase_plot%get_legend()
    call lgnd%set_is_visible(.true.)
    call measured%define_data(f, phase)
    call measured%set_name("Measured")
    call measured%set_draw_line(.false.)
    call measured%set_draw_markers(.true.)
    call measured%set_marker_style(MARKER_FILLED_CIRCLE)
    call measured%set_marker_scaling(0.6)
    call phase_plot%push(measured)
    call theory%define_data(f, expected)
    call theory%set_name("3.9 ms delay")
    call theory%set_line_width(1.0)
    call phase_plot%push(theory)

    ! fplot draws column by column, and gnuplot keeps a log scale in effect for
    ! later panels, so the log-scaled spectra go in the last position.
    call figure%set(1, 1, time_plot)
    call figure%set(2, 1, coherence_plot)
    call figure%set(1, 2, phase_plot)
    call figure%set(2, 2, magnitude_plot)
    call figure%draw(persist = command_argument_count() == 0)

contains
    ! Makes the random number sequence repeatable.
    subroutine seed_generator(value)
        integer, intent(in) :: value

        integer :: m
        integer, allocatable :: seed(:)

        call random_seed(size = m)
        seed = spread(value, 1, m)
        call random_seed(put = seed)
    end subroutine

    ! Zero-mean, unit-variance Gaussian noise using the Box-Muller method.
    function gaussian_noise(m) result(rst)
        integer(int32), intent(in) :: m
        real(real64), allocatable :: rst(:)

        ! Allocatable keeps these large work arrays off the stack.
        real(real64), allocatable :: u(:), v(:)

        allocate(u(m), v(m))
        call random_number(u)
        call random_number(v)
        rst = sqrt(-2.0d0 * log(1.0d0 - u)) * cos(2.0d0 * pi * v)
    end function

    ! A second-order digital resonator: a simple model of a structural mode at
    ! frequency f0 [Hz] with a half-power bandwidth bw [Hz].
    function resonator(input, f0, bw) result(rst)
        real(real64), intent(in) :: input(:)
        real(real64), intent(in) :: f0
        real(real64), intent(in) :: bw
        real(real64), allocatable :: rst(:)

        integer :: j
        real(real64) :: r, a1, a2, gain

        r = exp(-pi * bw / fs)
        a1 = 2.0d0 * r * cos(2.0d0 * pi * f0 / fs)
        a2 = -r**2
        gain = (1.0d0 - r) * 2.0d0 * sin(2.0d0 * pi * f0 / fs)

        allocate(rst(size(input)))
        rst(1:2) = 0.0d0
        do j = 3, size(input)
            rst(j) = a1 * rst(j-1) + a2 * rst(j-2) + gain * input(j)
        end do
    end function
end program
