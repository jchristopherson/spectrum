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
module spectrum_fft
    use iso_fortran_env
    use fftpack, only : dffti, dfftf, dfftb
    use spectrum_windows
    use spectrum_routines
    implicit none
    private
    public :: stft
    public :: rfft
    public :: irfft
    public :: stft_result

    type stft_result
        !! A container for STFT output.
        complex(real64), allocatable, dimension(:,:) :: stft
            !! An M-by-N matrix containing the M-element complex-valued 
            !! transforms for each of the N time points studied.  M is the 
            !! size of the positive half of the transform, and N is the total 
            !! number of transformed segments.
        integer(int32), allocatable, dimension(:) :: offsets
            !! The starting indices of each window segment.
    end type

contains
! ------------------------------------------------------------------------------
pure function rfft(x, n) result(rst)
    !! Computes the Fourier transform of a real-valued data set.  Only the 
    !! positive half of the transform is returned.
    real(real64), intent(in), dimension(:) :: x
        !! The real-valued array to transform.
    integer(int32), intent(in), optional :: n
        !! An optional input that can be used to specify the length of the 
        !! transform.  If less than the length of x, x is truncated; however, 
        !! if greater than the length of x, x is padded with zeros.
    complex(real64), allocatable, dimension(:) :: rst
        !! The complex-valued result of the transform.

    ! Local Variables
    integer(int32) :: i, m, nx, nxfrm, lensav
    real(real64), allocatable, dimension(:) :: wsave, rrst

    ! Initialization
    nx = size(x)
    if (present(n)) then
        nxfrm = n
        if (nxfrm <= nx) then
            rrst = x(1:nxfrm)
        else
            rrst = [x, (0.0d0, i = 1, nxfrm - nx)]
        end if
    else
        nxfrm = nx
        rrst = x
    end if
    lensav = 2 * nxfrm + 15
    allocate(wsave(lensav))
    call dffti(nxfrm, wsave)

    ! Process
    call dfftf(nxfrm, rrst, wsave)
    m = compute_transform_length(nxfrm)
    allocate(rst(m))
    rst = unpack_real_transform(rrst)
end function

! ------------------------------------------------------------------------------
pure function irfft(x, n) result(rst)
    !! Computes the inverse Fourier transform for a real-valued data set.  The
    !! result is not normalized; divide by its length to recover the signal
    !! that was supplied to rfft.
    complex(real64), intent(in), dimension(:) :: x
        !! The positive half of the transform.
    integer(int32), intent(in), optional :: n
        !! The length of the output signal.  The transform is truncated or
        !! padded with zeros to the matching n / 2 + 1 terms.  As signals of
        !! different lengths can produce the same number of terms, supply the
        !! original signal length to invert the output of rfft.  If not 
        !! supplied, a length of 2 * (M - 1) is used when the number of terms, 
        !! M, is odd, and 2 * M - 1 when M is even.
    real(real64), allocatable, dimension(:) :: rst
        !! The real-valued result of the inverse transform.

    ! Local Variables
    integer(int32) :: i, m, nx, lensav
    real(real64), allocatable, dimension(:) :: wsave

    ! Initialization
    nx = size(x)
    if (nx < 1) return
    if (present(n)) then
        m = n
    else if (mod(nx, 2) == 0) then
        m = 2 * nx - 1
    else
        m = max(2 * (nx - 1), 1)
    end if
    if (m < 1) return
    allocate(rst(m), source = 0.0d0)
    rst(1) = real(x(1), real64)
    do i = 2, min((m + 1) / 2, nx)
        rst(2*i-2) = real(x(i), real64)
        rst(2*i-1) = aimag(x(i))
    end do
    ! The Nyquist term is purely real and occupies the last slot
    if (mod(m, 2) == 0 .and. nx >= m / 2 + 1) then
        rst(m) = real(x(m/2 + 1), real64)
    end if
    lensav = 2 * m + 15
    allocate(wsave(lensav))
    call dffti(m, wsave)

    ! Process
    call dfftb(m, rst, wsave)
end function

! ------------------------------------------------------------------------------
pure function stft(win, x) result(rst)
    !! Computes the short time Fourier transform of a signal.
    !! The window coefficients and coherent gain are evaluated once per call
    !! and reused for all segments.
    !!
    !! See Also
    !!
    !! - <a href="https://en.wikipedia.org/wiki/Short-time_Fourier_transform" 
    !! target="_blank">Wikipedia - Short Time Fourier Transform</a>
    class(window), intent(in) :: win
        !! The window to apply.
    real(real64), intent(in) :: x(:)
        !! The signal to analyze.  The signal must be longer than the size of 
        !! the window.
    type(stft_result) :: rst
        !! A container filled with the transform results.

    ! Local Variables
    integer(int32) :: i, k, m, nx, nxfrm, nk, lwork, i1, nend
    real(real64) :: del, sumw, fac, scale
    real(real64), allocatable, dimension(:) :: work, buffer, weights
    
    ! Initialization
    nx = size(x)
    m = win%size          ! # of rows in the output matrix (transform length)
    if (m < 1 .or. nx < m) return
    nxfrm = compute_transform_length(m)
    lwork = 2 * m + 15
    nk = compute_overlap_segment_count(nx, m)
    if (nk > 1) then
        del = (nx - m) / (nk - 1.0d0)
    else
        del = 0.0d0
    end if
    if (mod(m, 2) == 0) then
        nend = nxfrm - 1
    else
        nend = nxfrm
    end if
    scale = 2.0d0 / m

    allocate(work(lwork), buffer(m), weights(m))
    allocate(rst%stft(nxfrm, nk))
    allocate(rst%offsets(nk), source = 0)

    ! Initialize the the transform.  As all transforms are the 
    ! same length, this array can be shared.
    call dffti(m, work)

    sumw = 0.0d0
    do k = 1, m
        weights(k) = win%evaluate(k - 1)
        sumw = sumw + weights(k)
    end do
    if (.not. (abs(sumw) <= tiny(1.0d0))) fac = m / sumw

    ! Compute each transform
    do i = 1, nk
        ! Compute the offset
        i1 = int((i - 1) * del + 0.5d0, int32)
        ! if (present(offsets)) offsets(i) = i1 + 1
        rst%offsets(i) = i1 + 1

        ! Apply the window
        if (abs(sumw) <= tiny(1.0d0)) return
        buffer = weights * x(i1+1:i1+m)

        ! Compute the transform
        call dfftf(m, buffer, work)

        ! Scale the transform
        if (m == 1) then
            rst%stft(1,i) = fac * cmplx(buffer(1), 0.0d0, real64)
        else
            rst%stft(1,i) = 0.5d0 * fac * scale * &
                cmplx(buffer(1), 0.0d0, real64)
        end if
        do k = 2, nend
            rst%stft(k,i) = fac * scale * &
                cmplx(buffer(2*k-2), buffer(2*k-1), real64)
        end do
        if (nend /= nxfrm) then
            rst%stft(nxfrm,i) = 0.5d0 * fac * scale * &
                cmplx(buffer(m), 0.0d0, real64)
        end if
    end do
end function

! ------------------------------------------------------------------------------
end module