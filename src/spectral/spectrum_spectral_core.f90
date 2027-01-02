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
module spectrum_spectral_core
    !! Shared window and real-transform operations for spectral estimators.
    use iso_fortran_env, only : int32, real64
    use fftpack, only : dfftf
    use spectrum_windows, only : window
    use spectrum_routines, only : unpack_real_transform
    implicit none
    private
    public :: window_cache
    public :: cache_window
    public :: transform_windowed_segment

    type :: window_cache
        !! Window coefficients and coherent gain for one estimator call.
        real(real64), allocatable, dimension(:) :: weights
            !! Coefficients in zero-based evaluation order.
        real(real64) :: total
            !! Sum of the coefficients.
        real(real64) :: gain
            !! Window length divided by total, or zero when total is tiny.
    end type

contains
! ------------------------------------------------------------------------------
pure function cache_window(win) result(cache)
    !! Evaluates a window once for reuse across all Welch segments.
    !! The caller must provide a window with a positive size.
    class(window), intent(in) :: win
        !! Window whose coefficients are evaluated at indices 0 to size - 1.
    type(window_cache) :: cache
        !! Allocated coefficients, their sum, and the coherent gain.
    integer(int32) :: i

    allocate(cache%weights(win%size))
    cache%total = 0.0d0
    cache%gain = 0.0d0
    do i = 1, win%size
        cache%weights(i) = win%evaluate(i - 1)
        cache%total = cache%total + cache%weights(i)
    end do
    if (.not. (abs(cache%total) <= tiny(1.0d0))) then
        cache%gain = win%size / cache%total
    end if
end function

! ------------------------------------------------------------------------------
pure subroutine transform_windowed_segment(data, work, window_length, gain, &
    spectrum)
    !! Transforms a windowed, zero-padded segment using initialized FFT work.
    !! The caller supplies correctly sized arrays and a positive window length.
    real(real64), intent(inout), dimension(:) :: data
        !! Windowed samples followed by padding; overwritten by the FFT.
    real(real64), intent(inout), dimension(:) :: work
        !! FFT workspace initialized for size(data).
    integer(int32), intent(in) :: window_length
        !! Number of windowed samples before padding.
    real(real64), intent(in) :: gain
        !! Coherent gain of the analysis window.
    complex(real64), intent(out), dimension(:) :: spectrum
        !! One-sided complex spectrum with endpoint scaling applied.
    integer(int32) :: nf
    real(real64) :: scale

    nf = size(data)
    if (window_length == 1) then
        scale = 1.0d0
    else if (mod(window_length, 2) == 0) then
        scale = 2.0d0 / window_length
    else
        scale = 2.0d0 / (window_length - 1.0d0)
    end if
    call dfftf(nf, data, work)
    spectrum = unpack_real_transform(data, gain * scale)
    if (nf > 1) then
        spectrum(1) = 0.5d0 * spectrum(1)
        if (mod(nf, 2) == 0) spectrum(size(spectrum)) = &
            0.5d0 * spectrum(size(spectrum))
    end if
end subroutine
end module
