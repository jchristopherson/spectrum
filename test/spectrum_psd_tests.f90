! MIT License
!
! Copyright (c) 2023-2027 Jason Christopherson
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
module spectrum_psd_tests
    use iso_fortran_env
    use spectrum
    use fortran_test_helper
    implicit none

    type, extends(window) :: parameterized_test_window
        !! Nonconstant window with a configurable shape for cache tests.
        real(real64) :: slope
            !! Coefficient controlling the quadratic variation over the window.
    contains
        procedure :: evaluate => evaluate_test_window
    end type

contains

! ------------------------------------------------------------------------------
pure function evaluate_test_window(this, bin) result(value)
    !! Evaluates the configurable test window at a zero-based index.
    class(parameterized_test_window), intent(in) :: this
        !! Window providing the size and slope.
    integer(int32), intent(in) :: bin
        !! Index from zero through size - 1.
    real(real64) :: value
        !! Window coefficient at bin.

    value = 1.0d0 + this%slope * (real(bin, real64) / this%size)**2
end function

! ------------------------------------------------------------------------------
function test_shared_spectral_transform() result(rst)
    !! Compares windowed periodograms with independently transformed segments.
    logical :: rst
        !! True when odd/even and padded transforms agree.
    integer(int32) :: n, nf, k, i
    real(real64) :: gain, scale
    real(real64), allocatable :: x(:), y(:), weights(:), p(:)
    complex(real64), allocatable :: tx(:), ty(:), c(:)
    type(parameterized_test_window) :: win

    rst = .true.
    do n = 7, 8
        win%size = n
        win%slope = 0.7d0
        allocate(x(n), y(n), weights(n))
        do i = 1, n
            x(i) = sin(0.37d0 * i) + 0.03d0 * i
            y(i) = cos(0.19d0 * i) - 0.02d0 * i
            weights(i) = win%evaluate(i - 1)
        end do
        gain = n / sum(weights)
        if (mod(n, 2) == 0) then
            scale = 2.0d0 / n
        else
            scale = 2.0d0 / (n - 1.0d0)
        end if
        do k = 1, 3
            nf = n
            if (k == 2) nf = n + 3
            if (k == 3) nf = n + 4
            tx = rfft(weights * x, nf) * (gain * scale)
            ty = rfft(weights * y, nf) * (gain * scale)
            tx(1) = 0.5d0 * tx(1)
            ty(1) = 0.5d0 * ty(1)
            if (mod(nf, 2) == 0) then
                tx(size(tx)) = 0.5d0 * tx(size(tx))
                ty(size(ty)) = 0.5d0 * ty(size(ty))
            end if
            p = periodogram(win, x, nfft=nf)
            c = cross_periodogram(win, x, y, nfft=nf)
            if (maxval(abs(p - real(tx * conjg(tx), real64))) > 1.0d-11) &
                rst = .false.
            if (maxval(abs(c - tx * conjg(ty))) > 1.0d-11) rst = .false.
        end do
        deallocate(x, y, weights)
    end do
    if (.not.rst) print '(A)', 'TEST FAILED: test_shared_spectral_transform'
end function

! ------------------------------------------------------------------------------
function test_cached_windows() result(rst)
    !! Compares cached Welch and STFT results with uncached segment references.
    !! Covers custom window changes, odd and even sizes, and zero padding.
    logical :: rst
        !! True when all computed spectra and segment offsets match.
    integer(int32), parameter :: lengths(2) = [7, 8]
    real(real64), parameter :: fs = 12.5d0, tol = 1.0d-11
    integer(int32) :: w, scenario, n, nf, nx, nk, i, j
    real(real64) :: total
    real(real64), allocatable, dimension(:) :: x, y, sx, sy, weights
    real(real64), allocatable, dimension(:) :: expected_p, actual_p
    complex(real64), allocatable, dimension(:) :: expected_c, actual_c
    complex(real64), allocatable, dimension(:) :: expected_stft
    type(parameterized_test_window) :: win
    type(stft_result) :: actual_stft

    rst = .true.
    do w = 1, size(lengths)
        n = lengths(w)
        nf = n + 4
        win%size = n
        do scenario = 1, 3
            select case (scenario)
            case (1)
                nx = n - 2
            case (2)
                nx = n
            case (3)
                nx = 4 * n + 3
            end select
            win%slope = 0.3d0 * scenario
            allocate(x(nx), y(nx), sx(n), sy(n), weights(n))
            do i = 1, nx
                x(i) = sin(0.37d0 * i) + 0.02d0 * i
                y(i) = cos(0.21d0 * i) - 0.03d0 * i
            end do
            do i = 1, n
                weights(i) = win%evaluate(i - 1)
            end do
            total = sum(weights)
            nk = compute_overlap_segment_count(nx, n)
            allocate(expected_p(compute_transform_length(nf)), source = 0.0d0)
            allocate(expected_c(compute_transform_length(nf)), &
                source = (0.0d0, 0.0d0))
            if (nx >= n) actual_stft = stft(win, x)
            do i = 1, nk
                call overlap(x, i, n, sx)
                call overlap(y, i, n, sy)
                expected_p = expected_p + periodogram(win, sx, fs, nf)
                expected_c = expected_c + &
                    cross_periodogram(win, sx, sy, fs, nf)
                if (nx >= n) then
                    expected_stft = rfft(weights * sx) * (2.0d0 / total)
                    expected_stft(1) = expected_stft(1) * 0.5d0
                    if (mod(n, 2) == 0) expected_stft(size(expected_stft)) = &
                        expected_stft(size(expected_stft)) * 0.5d0
                    if (maxval(abs(actual_stft%stft(:,i) - &
                        expected_stft)) > tol) rst = .false.
                    j = actual_stft%offsets(i)
                    if (any(abs(x(j:j+n-1) - sx) > tol)) rst = .false.
                end if
            end do
            expected_p = expected_p / nk
            expected_c = expected_c / nk
            actual_p = psd(win, x, fs, nf)
            actual_c = csd(win, x, y, fs, nf)
            if (maxval(abs(actual_p - expected_p)) > tol) rst = .false.
            if (maxval(abs(actual_c - expected_c)) > tol) rst = .false.
            deallocate(x, y, sx, sy, weights, expected_p, expected_c)
        end do
    end do
    if (.not.rst) print '(A)', "TEST FAILED: test_cached_windows"
end function

! ------------------------------------------------------------------------------
function test_psd() result(rst)
    ! Arguments
    logical :: rst

    ! Local Variables
    real(real64), parameter :: tol = 1.0d-6
    integer(int32), parameter :: npts = 10000
    integer(int32), parameter :: winsize = 1024
    integer(int32), parameter :: nfft = 4096
    real(real64), parameter :: sample_rate_hz = 1.024d3
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: freq1 = 2.5d1
    real(real64), parameter :: amp1 = 2.0d0
    integer(int32) :: i
    real(real64) :: t, dt, ans, df, p
    real(real64) :: x(npts)
    real(real64), allocatable :: pwr(:)
    type(hann_window) :: win

    ! Initialization
    rst = .true.
    win%size = winsize

    ! Construct a sinusoidal signal
    t = 0.0d0
    dt = 1.0d0 / sample_rate_hz
    x(1) = 0.0d0
    do i = 2, npts


        t = t + dt
        x(i) = amp1 * sin(2.0d0 * pi * freq1 * t)
    end do

    ! Compute the power spectrum
    pwr = psd(win, x, sample_rate_hz)

    ! Compute the expected solution
    df = frequency_bin_width(sample_rate_hz, winsize)
    ans = amp1**2 / df

    ! Test
    p = maxval(pwr)
    if (.not.assert(p, ans, tol)) then
        rst = .false.
        print '(A)', "TEST FAILED: test_psd 1-1"
    end if

    ! Zero Padding
    deallocate(pwr)
    pwr = psd(win, x, fs = sample_rate_hz, nfft = nfft)

    ! Compute the expected solution
    df = frequency_bin_width(sample_rate_hz, nfft)
    ans = amp1**2 / df

    ! Test
    p = maxval(pwr)
    if (.not.assert(p, ans, tol)) then
        rst = .false.
        print '(A)', "TEST FAILED: test_psd 1-2"
    end if
end function



function test_periodogram() result(rst)
    ! Arguments
    logical :: rst

    ! Local Variables
    real(real64), parameter :: tol = 1.0d-6
    integer(int32), parameter :: npts = 1024
    integer(int32), parameter :: nfft = 4096
    real(real64), parameter :: sample_rate_hz = 1.024d3
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: freq1 = 2.5d1
    real(real64), parameter :: amp1 = 2.0d0
    integer(int32) :: i
    real(real64) :: t, dt, ans, df, p
    real(real64) :: x(npts)
    real(real64), allocatable :: pwr(:)
    type(hann_window) :: win

    ! Initialization
    rst = .true.
    win%size = npts

    ! Construct a sinusoidal signal
    t = 0.0d0
    dt = 1.0d0 / sample_rate_hz
    x(1) = 0.0d0
    do i = 2, npts
        t = t + dt
        x(i) = amp1 * sin(2.0d0 * pi * freq1 * t)
    end do

    ! Compute the power spectrum
    ! pwr = psd(win, x, sample_rate_hz)
    pwr = periodogram(win, x, sample_rate_hz)

    ! Compute the expected solution
    df = frequency_bin_width(sample_rate_hz, npts)
    ans = amp1**2 / df

    ! Test
    p = maxval(pwr)
    if (.not.assert(p, ans, tol)) then
        rst = .false.
        print '(A)', "TEST FAILED: test_periodogram 1-1"
    end if

    ! Test 2 - pad with zeros
    deallocate(pwr)
    pwr = periodogram(win, x, nfft = nfft)

    ! Compute the expected solution
    ans = amp1**2

    ! Test
    p = maxval(pwr)
    if (.not.assert(p, ans, tol)) then
        rst = .false.
        print '(A)', "TEST FAILED: test_periodogram 1-2"
    end if
end function



function test_csd() result(rst)
    ! Arguments
    logical :: rst

    ! Local Variables
    real(real64), parameter :: tol = 1.0d-6
    integer(int32), parameter :: npts = 10000
    integer(int32), parameter :: winsize = 1024
    integer(int32), parameter :: nfft = 4096
    real(real64), parameter :: sample_rate_hz = 1.024d3
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: freq1 = 2.5d1
    real(real64), parameter :: amp1 = 2.0d0
    integer(int32) :: i
    real(real64) :: t, dt, ans, df, p
    real(real64) :: x(npts)
    real(real64), allocatable :: pwr(:)
    type(hann_window) :: win

    ! Initialization
    rst = .true.
    win%size = winsize

    ! Construct a sinusoidal signal
    t = 0.0d0
    dt = 1.0d0 / sample_rate_hz
    x(1) = 0.0d0
    do i = 2, npts
        t = t + dt
        x(i) = amp1 * sin(2.0d0 * pi * freq1 * t)
    end do

    ! Compute the CSD of x with itself.  This is equivalent to the PSD of x.
    pwr = abs(csd(win, x, x, sample_rate_hz))

    ! Compute the expected solution
    df = frequency_bin_width(sample_rate_hz, winsize)
    ans = amp1**2 / df

    ! Test
    p = maxval(pwr)
    if (.not.assert(p, ans, tol)) then
        rst = .false.
        print '(A)', "TEST FAILED: test_csd 1-1"
    end if

    ! Zero padding
    deallocate(pwr)
    pwr = abs(csd(win, x, x, fs = sample_rate_hz, nfft = nfft))

    ! Compute the expected solution
    df = frequency_bin_width(sample_rate_hz, nfft)
    ans = amp1**2 / df

    ! Test
    p = maxval(pwr)
    if (.not.assert(p, ans, tol)) then
        rst = .false.
        print '(A)', "TEST FAILED: test_csd 1-2"
    end if
end function



function test_cross_periodogram() result(rst)
    ! Arguments
    logical :: rst

    ! Local Variables
    real(real64), parameter :: tol = 1.0d-6
    integer(int32), parameter :: npts = 1024
    integer(int32), parameter :: nfft = 4096
    real(real64), parameter :: sample_rate_hz = 1.024d3
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: freq1 = 2.5d1
    real(real64), parameter :: amp1 = 2.0d0
    integer(int32) :: i
    real(real64) :: t, dt, ans, df, p
    real(real64) :: x(npts)
    real(real64), allocatable :: pwr(:)
    type(hann_window) :: win

    ! Initialization
    rst = .true.
    win%size = npts

    ! Construct a sinusoidal signal
    t = 0.0d0
    dt = 1.0d0 / sample_rate_hz
    x(1) = 0.0d0
    do i = 2, npts
        t = t + dt
        x(i) = amp1 * sin(2.0d0 * pi * freq1 * t)
    end do

    ! Compute the CSD of x with itself.  This is equivalent to the PSD of x.
    pwr = abs(cross_periodogram(win, x, x, sample_rate_hz))

    ! Compute the expected solution
    df = frequency_bin_width(sample_rate_hz, npts)
    ans = amp1**2 / df

    ! Test
    p = maxval(pwr)
    if (.not.assert(p, ans, tol)) then
        rst = .false.
        print '(A)', "TEST FAILED: test_cross_periodogram 1-1"
    end if

    ! Test zero padding
    deallocate(pwr)
    pwr = abs(cross_periodogram(win, x, x, nfft = nfft))

    ! Compute the expected solution
    ans = amp1**2

    ! Test
    p = maxval(pwr)
    if (.not.assert(p, ans, tol)) then
        rst = .false.
        print '(A)', "TEST FAILED: test_cross_periodogram 1-2"
    end if
end function



function test_spectrogram() result(rst)
    ! Arguments
    logical :: rst

    ! Parameters
    integer(int32), parameter :: window_size = 512
    real(real64), parameter :: fs = 2048.0d0
    real(real64), parameter :: f0 = 1.0d2
    real(real64), parameter :: f1 = 1.0d3
    real(real64), parameter :: duration = 50.0d0
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: tol = 1.0d-1

    ! Local Variables
    integer(int32) :: i, npts
    real(real64) :: k, check, dt
    type(stft_result) :: srst
    complex(real64), allocatable, dimension(:,:) :: r
    real(real64), allocatable, dimension(:) :: t, x
    real(real64), allocatable, dimension(:,:) :: mag
    type(flat_top_window) :: win

    ! Initialization
    rst = .true.

    ! Create the exponential chirp signal
    npts = floor(duration * fs) + 1
    allocate(t(npts))
    dt = duration / (npts - 1.0d0)
    t = (/ (dt * i, i = 0, npts - 1) /)
    k = (f1 / f0)**(1.0 / duration)
    x = sin(2.0d0 * pi * f0 * (k**t - 1.0d0) / log(k))

    ! Define the window
    win%size = window_size

    ! Compute the spectrogram of x
    srst = stft(win, x)
    r = srst%stft

    ! Compute the magnitude
    mag = abs(r)

    ! Ensure the magnitude of the largest component of each transform is one
    do i = 1, size(mag, 2)
        check = maxval(mag(:,i))
        if (.not.assert(check, 1.0d0, tol)) then
            rst = .false.
            print '(A)', "TEST FAILED: test_spectrogram 1-2"
        end if
    end do
end function

    function test_stft_scaling() result(rst)
        logical :: rst

        integer(int32), parameter :: window_size = 4
        integer(int32), parameter :: signal_length = 10
        real(real64), parameter :: tol = 1.0d-12
        real(real64) :: x(signal_length)
        type(rectangular_window) :: win
        type(stft_result) :: result

        x = 1.0d0
        win%size = window_size
        result = stft(win, x)
        rst = size(result%stft, 1) == 3 .and. size(result%stft, 2) == 3 .and. &
            all(result%offsets == [1, 4, 7]) .and. &
            maxval(abs(result%stft(1,:) - (1.0d0, 0.0d0))) < tol .and. &
            maxval(abs(result%stft(2:,:))) < tol
        if (.not.rst) print '(A)', "TEST FAILED: test_stft_scaling -1"
    end function

function test_spectral_endpoint_scaling() result(rst)
    logical :: rst

    integer(int32), parameter :: npts = 8
    real(real64), parameter :: fs = 8.0d0
    real(real64), parameter :: tol = 1.0d-12
    real(real64) :: x(npts), y(npts), df
    real(real64), allocatable :: p(:), pwelch(:)
    complex(real64), allocatable :: c(:), cwelch(:)
    type(rectangular_window) :: win

    x = 1.0d0
    y = 2.0d0 * x
    win%size = npts
    df = frequency_bin_width(fs, npts)
    p = periodogram(win, x)
    pwelch = psd(win, x, fs)
    c = cross_periodogram(win, x, y)
    cwelch = csd(win, x, y, fs)
    rst = abs(p(1) - 1.0d0) < tol .and. maxval(abs(p(2:))) < tol .and. &
        abs(pwelch(1) - 1.0d0 / df) < tol .and. &
        maxval(abs(pwelch(2:))) < tol .and. &
        abs(c(1) - (2.0d0, 0.0d0)) < tol .and. maxval(abs(c(2:))) < tol .and. &
        abs(cwelch(1) - cmplx(2.0d0 / df, 0.0d0, real64)) < tol .and. &
        maxval(abs(cwelch(2:))) < tol
    if (.not.rst) print '(A)', "TEST FAILED: test_spectral_endpoint_scaling -1"
end function

end module