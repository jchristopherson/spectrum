! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Multiple-input, multiple-output frequency response estimation.
!
! A structure with three modes is shaken at two points at once, with
! independent random forces, and its motion is measured at two points.
! mimo_transfer_function estimates all four input-to-output paths from that one
! test.
!
! Each mode appears in a path with a strength and sign set by its mode shape.
! Where the contributions of neighboring modes cancel, the response has a deep
! anti-resonance.  Resonance frequencies are common to all paths, while the
! anti-resonances differ from path to path.
!
! Usage: mimo_tf_example              (opens an interactive plot)
!        mimo_tf_example plot.png     (writes the plot to a PNG file)
program mimo_tf_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 1024.0d0        ! sample rate [Hz]
    integer(int32), parameter :: npts = 262144      ! 256 s of data
    integer(int32), parameter :: segment = 2048
    integer(int32), parameter :: nin = 2
    integer(int32), parameter :: nout = 2
    integer(int32), parameter :: nmodes = 3
    real(real64), parameter :: mode_frequency(nmodes) = &
        [5.0d1, 1.2d2, 2.3d2]                       ! Hz
    real(real64), parameter :: mode_damping(nmodes) = &
        [3.0d-2, 2.0d-2, 1.5d-2]                    ! damping ratios
    ! Mode shape values at point 1 and point 2 for each mode.  Inputs and
    ! outputs share the same two points, so H12 = H21 (reciprocity).
    real(real64), parameter :: shapes(2, nmodes) = reshape( &
        [1.0d0, 0.7d0, 0.8d0, -0.9d0, 0.5d0, 0.8d0], [2, nmodes])

    ! Local Variables
    integer(int32) :: i, j, k, status
    integer :: seed_size
    integer, allocatable :: seed(:)
    real(real64) :: r, b(3), a(3), rel_error
    real(real64), allocatable :: x(:,:), y(:,:), f(:)
    complex(real64), allocatable :: tf(:,:,:), exact(:,:,:)
    type(hann_window) :: win
    character(len = 512) :: output_file
    character(len = 64) :: title

    ! Plot Variables
    type(multiplot) :: figure
    type(plot_2d) :: panel(nout, nin)
    class(plot_axis), pointer :: xaxis, yaxis
    class(legend), pointer :: lgnd

    if (command_argument_count() > 1) &
        error stop "Usage: mimo_tf_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) &
            error stop "Invalid PNG output path"
    end if

    ! ------------------------------------------------------------------------
    ! Independent broadband inputs make all four paths observable.
    call random_seed(size = seed_size)
    allocate(seed(seed_size), source = 12345)
    call random_seed(put = seed)
    allocate(x(npts, nin), y(npts, nout))
    call random_number(x)
    x = 2.0d0 * x - 1.0d0

    ! Simulate the structure one mode at a time.  Each mode is a digital
    ! resonator weighted by the mode shape at the input and output points.
    y = 0.0d0
    f = linspace(0.0d0, fs / 2.0d0, segment / 2 + 1)
    allocate(exact(nout, nin, size(f)), source = (0.0d0, 0.0d0))
    do k = 1, nmodes
        r = exp(-2.0d0 * pi * mode_damping(k) * mode_frequency(k) / fs)
        a = [1.0d0, &
            -2.0d0 * r * cos(2.0d0 * pi * mode_frequency(k) / fs), r**2]
        b = [0.0d0, (1.0d0 - r) * 2.0d0 * &
            sin(2.0d0 * pi * mode_frequency(k) / fs), 0.0d0]
        do j = 1, nout
            do i = 1, nin
                y(:,j) = y(:,j) + &
                    filter(shapes(j,k) * shapes(i,k) * b, a, x(:,i))
                exact(j,i,:) = exact(j,i,:) + filter_frequency_response( &
                    shapes(j,k) * shapes(i,k) * b, a, f, fs)
            end do
        end do
    end do

    ! ------------------------------------------------------------------------
    ! Estimate all paths.  The result is indexed (output, input, frequency).
    win%size = segment
    tf = mimo_transfer_function(win, x, y)

    do j = 1, nout
        do i = 1, nin
            rel_error = sqrt(sum(abs(tf(j,i,:) - exact(j,i,:))**2) / &
                sum(abs(exact(j,i,:))**2))
            print "(A, I0, I0, A, F6.3)", "H", j, i, &
                " relative RMS error: ", rel_error
        end do
    end do

    ! ------------------------------------------------------------------------
    ! Plot each path: outputs down the rows, inputs across the columns.
    if (command_argument_count() == 1) then
        call figure%initialize(nout, nin, term = GNUPLOT_TERMINAL_PNG, &
            width = 1200, height = 850, fname = trim(output_file))
    else
        call figure%initialize(nout, nin, width = 1200, height = 850)
    end if

    do j = 1, nout
        do i = 1, nin
            call panel(j,i)%initialize()
            write(title, '("H", I0, I0, ": input ", I0, " to output ", I0)') &
                j, i, i, j
            call panel(j,i)%set_title(trim(title))
            xaxis => panel(j,i)%get_x_axis()
            yaxis => panel(j,i)%get_y_axis()
            call xaxis%set_title("Frequency [Hz]")
            call xaxis%set_autoscale(.false.)
            call xaxis%set_limits(0.0d0, 4.0d2)
            call yaxis%set_title("Magnitude [dB]")
            call yaxis%set_autoscale(.false.)
            call yaxis%set_limits(-6.0d1, 2.0d1)
            lgnd => panel(j,i)%get_legend()
            call lgnd%set_is_visible(.true.)
            call panel(j,i)%push(f, 20.0d0 * log10(abs(tf(j,i,:)) + 1.0d-12), &
                name = "Estimated", lc = color(0, 114, 189), lw = 3.0)
            call panel(j,i)%push(f, &
                20.0d0 * log10(abs(exact(j,i,:)) + 1.0d-12), &
                name = "Exact", lc = color(217, 83, 25), lw = 1.0)
            call figure%set(j, i, panel(j,i))
        end do
    end do
    call figure%draw(persist = command_argument_count() == 0)
end program
