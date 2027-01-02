! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Power spectral density: finding structure that is hidden in noise.
!
! The signal imitates an accelerometer on a running machine.  It contains
!   - two lightly damped structural resonances (90 Hz and 340 Hz), excited by
!     random forces,
!   - three weak tones (harmonics of a 123 Hz shaft speed), and
!   - broadband sensor noise.
! None of this is obvious in the time history, but it stands out in the
! frequency domain.
!
! Two estimates are compared.  A single periodogram of the whole record has very
! fine frequency resolution, but its scatter does not shrink as the record gets
! longer.  Welch's method (psd) averages many shorter segments, trading
! resolution for a much smoother estimate.
!
! Usage: psd_example              (opens an interactive plot)
!        psd_example plot.png     (writes the plot to a PNG file)
program psd_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 2048.0d0        ! sample rate [Hz]
    integer(int32), parameter :: npts = 65536       ! 32 s of data
    integer(int32), parameter :: segment = 2048     ! Welch segment length

    ! Local Variables
    integer(int32) :: i, status
    real(real64), allocatable, dimension(:) :: t, x, single, welch, f1, f2
    real(real64), allocatable, dimension(:) :: force1, force2, noise
    type(hann_window) :: long_window, short_window
    character(len = 512) :: output_file

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: time_plot, spectrum_plot
    type(plot_data_2d) :: single_data, welch_data
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd

    if (command_argument_count() > 1) &
        error stop "Usage: psd_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) &
            error stop "Invalid PNG output path"
    end if

    ! ------------------------------------------------------------------------
    ! Build the signal.  The generator is seeded so every run is the same.
    call seed_generator(1234)
    t = linspace(0.0d0, (npts - 1) / fs, npts)
    force1 = gaussian_noise(npts)
    force2 = gaussian_noise(npts)
    noise = gaussian_noise(npts)

    x = resonator(force1, 9.0d1, 2.0d0) + &
        0.6d0 * resonator(force2, 3.4d2, 6.0d0) + &
        0.25d0 * noise + &
        0.12d0 * sin(2.0d0 * pi * 1.23d2 * t) + &
        0.08d0 * sin(2.0d0 * pi * 2.46d2 * t) + &
        0.05d0 * sin(2.0d0 * pi * 4.92d2 * t)

    ! ------------------------------------------------------------------------
    ! One periodogram of the entire record.  The window must match its length.
    long_window%size = npts
    single = periodogram(long_window, x, fs)

    ! Welch's estimate: overlapping segments, windowed and averaged.  Passing
    ! fs scales the result to a density, here in units of g^2/Hz.
    short_window%size = segment
    welch = psd(short_window, x, fs)

    ! The first bin is 0 Hz; each following bin is one bin width higher.
    f1 = [(i * frequency_bin_width(fs, npts), i = 0, size(single) - 1)]
    f2 = [(i * frequency_bin_width(fs, segment), i = 0, size(welch) - 1)]

    ! ------------------------------------------------------------------------
    ! Plot the time history above the two spectral estimates.
    if (command_argument_count() == 1) then
        call figure%initialize(2, 1, term = GNUPLOT_TERMINAL_PNG, &
            width = 1100, height = 850, fname = trim(output_file))
    else
        call figure%initialize(2, 1, width = 1100, height = 850)
    end if

    call time_plot%initialize()
    call time_plot%set_title("What the sensor records (first second)")
    xaxis => time_plot%get_x_axis()
    yaxis => time_plot%get_y_axis()
    call xaxis%set_title("Time [s]")
    call yaxis%set_title("Acceleration [g]")
    call time_plot%push(t(1:2048), x(1:2048), lc = CLR_BLUE, lw = 1.0)

    call spectrum_plot%initialize()
    call spectrum_plot%set_title("What it contains")
    xaxis => spectrum_plot%get_x_axis()
    yaxis => spectrum_plot%get_y_axis()
    call xaxis%set_title("Frequency [Hz]")
    call xaxis%set_autoscale(.false.)
    call xaxis%set_limits(0.0d0, 6.0d2)
    call yaxis%set_title("PSD [g^{2}/Hz]")
    call yaxis%set_is_log_scaled(.true.)
    call yaxis%set_use_default_tic_label_format(.false.)
    call yaxis%set_tic_label_format("10^{%L}")
    call yaxis%set_autoscale(.false.)
    call yaxis%set_limits(1.0d-6, 1.0d0)
    lgnd => spectrum_plot%get_legend()
    call lgnd%set_is_visible(.true.)

    call single_data%define_data(f1, single)
    call single_data%set_name("Periodogram of the whole record")
    call single_data%set_line_color(color(170, 190, 215))
    call single_data%set_line_width(1.0)
    call spectrum_plot%push(single_data)

    call welch_data%define_data(f2, welch)
    call welch_data%set_name("Welch PSD")
    call welch_data%set_line_color(color(200, 30, 60))
    call welch_data%set_line_width(2.0)
    call spectrum_plot%push(welch_data)

    call figure%set(1, 1, time_plot)
    call figure%set(2, 1, spectrum_plot)
    call figure%draw(persist = command_argument_count() == 0)

contains
    ! Makes the random number sequence repeatable.
    subroutine seed_generator(value)
        integer, intent(in) :: value

        integer :: n
        integer, allocatable :: seed(:)

        call random_seed(size = n)
        seed = spread(value, 1, n)
        call random_seed(put = seed)
    end subroutine

    ! Zero-mean, unit-variance Gaussian noise using the Box-Muller method.
    function gaussian_noise(n) result(rst)
        integer(int32), intent(in) :: n
        real(real64), allocatable :: rst(:)

        ! Allocatable keeps these large work arrays off the stack.
        real(real64), allocatable :: u(:), v(:)

        allocate(u(n), v(n))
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
