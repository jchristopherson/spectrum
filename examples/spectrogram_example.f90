! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Short-time Fourier transform: how does frequency content change with time?
!
! The 12 second "street recording" built here contains
!   - a vehicle driving past, whose engine harmonics drop in pitch as it goes
!     by (the Doppler effect) and are loudest when it is closest,
!   - a warbling siren,
!   - groups of short, rising bird-like chirps,
!   - two sharp clicks, and
!   - faint background noise.
! A spectrum of the whole record would smear all of these together.  The STFT
! transforms short, windowed segments instead, so each sound can be seen where
! and when it happens.
!
! Usage: spectrogram_example              (opens an interactive plot)
!        spectrogram_example plot.png     (writes the plot to a PNG file)
program spectrogram_example
    use iso_fortran_env, only : int32, real64
    use spectrum
    use fplot_core
    implicit none

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: fs = 8192.0d0        ! sample rate [Hz]
    real(real64), parameter :: duration = 12.0d0    ! seconds
    integer(int32), parameter :: window_size = 512  ! 62.5 ms segments
    real(real64), parameter :: floor_db = -60.0d0   ! bottom of the color scale

    ! Vehicle
    real(real64), parameter :: sound_speed = 343.0d0    ! m/s
    real(real64), parameter :: vehicle_speed = 45.0d0   ! m/s
    real(real64), parameter :: closest = 15.0d0         ! m
    real(real64), parameter :: t_closest = 6.0d0        ! s
    real(real64), parameter :: engine_frequency = 180.0d0   ! Hz

    ! Local Variables
    integer(int32) :: i, k, npts, status
    real(real64) :: distance, position, radial_speed, phase, siren_phase, tc
    real(real64), allocatable, dimension(:) :: t, x, noise, f, s
    real(real64), allocatable, dimension(:,:) :: level
    real(real64), allocatable, dimension(:,:,:) :: xy
    type(hann_window) :: win
    type(stft_result) :: z
    character(len = 512) :: output_file

    ! Plot Variables
    type(multiplot) :: figure
    type(surface_plot) :: plt
    type(surface_plot_data) :: pd
    class(plot_axis), pointer :: xaxis, yaxis
    type(parula_colormap) :: map

    if (command_argument_count() > 1) &
        error stop "Usage: spectrogram_example [output.png]"
    if (command_argument_count() == 1) then
        call get_command_argument(1, output_file, status = status)
        if (status /= 0 .or. len_trim(output_file) == 0) &
            error stop "Invalid PNG output path"
    end if

    ! ------------------------------------------------------------------------
    ! Build the signal.
    npts = nint(duration * fs)
    t = [(i / fs, i = 0, npts - 1)]
    allocate(noise(npts))
    call random_number(noise)
    x = 4.0d-3 * (noise - 0.5d0)

    ! Vehicle: the phase is the running integral of the received frequency,
    ! which depends on how fast the source approaches or recedes.
    phase = 0.0d0
    do i = 1, npts
        position = vehicle_speed * (t(i) - t_closest)
        distance = hypot(position, closest)
        radial_speed = vehicle_speed * position / distance
        phase = phase + 2.0d0 * pi * engine_frequency * sound_speed / &
            (sound_speed + radial_speed) / fs
        do k = 1, 6
            x(i) = x(i) + (closest / distance) * sin(k * phase) / k
        end do
    end do

    ! Siren: a tone whose frequency swings between 2000 and 2800 Hz.
    siren_phase = 0.0d0
    do i = 1, npts
        siren_phase = siren_phase + &
            2.0d0 * pi * (2.4d3 + 4.0d2 * sin(2.0d0 * pi * 0.45d0 * t(i))) / fs
        x(i) = x(i) + 0.12d0 * sin(siren_phase)
    end do

    ! Bird: three groups of four quick upward chirps.
    do k = 0, 11
        tc = 0.8d0 + 4.0d0 * (k / 4) + 0.22d0 * modulo(k, 4)
        x = x + 0.4d0 * exp(-((t - tc) / 4.0d-2)**2) * &
            sin(2.0d0 * pi * (3.3d3 * (t - tc) + 4.5d3 * (t - tc)**2))
    end do

    ! Clicks: very brief events contain every frequency at once.
    x(nint(3.6d0 * fs)) = x(nint(3.6d0 * fs)) + 2.5d1
    x(nint(9.4d0 * fs)) = x(nint(9.4d0 * fs)) + 2.5d1

    ! ------------------------------------------------------------------------
    ! Compute the STFT.  z%stft has one row per frequency bin and one column per
    ! segment; z%offsets holds the first sample index of each segment.
    win%size = window_size
    z = stft(win, x)

    ! Show magnitudes in decibels relative to the strongest value so that loud
    ! and quiet sounds are both visible.
    level = abs(z%stft)
    level = max(20.0d0 * log10(level / maxval(level) + tiny(1.0d0)), floor_db)

    ! Frequencies of the rows and center times of the columns.
    f = [(i * frequency_bin_width(fs, window_size), i = 0, size(level, 1) - 1)]
    s = (real(z%offsets - 1, real64) + 0.5d0 * window_size) / fs
    xy = meshgrid(s, f)

    ! ------------------------------------------------------------------------
    ! Draw the result as a color map viewed from above.
    if (command_argument_count() == 1) then
        call figure%initialize(1, 1, term = GNUPLOT_TERMINAL_PNG, &
            width = 1200, height = 750, fname = trim(output_file))
    else
        call figure%initialize(1, 1, width = 1200, height = 750)
    end if

    call plt%initialize()
    call plt%set_title("Spectrogram [dB relative to peak]")
    call plt%set_colormap(map)
    call plt%set_use_map_view(.true.)
    xaxis => plt%get_x_axis()
    yaxis => plt%get_y_axis()
    call xaxis%set_title("Time [s]")
    call xaxis%set_autoscale(.false.)
    call xaxis%set_limits(0.0d0, duration)
    call yaxis%set_title("Frequency [Hz]")
    call yaxis%set_autoscale(.false.)
    call yaxis%set_limits(0.0d0, fs / 2.0d0)

    call pd%define_data(xy(:,:,1), xy(:,:,2), level)
    call plt%push(pd)
    call figure%set(1, 1, plt)
    call figure%draw(persist = command_argument_count() == 0)
end program
