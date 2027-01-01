! MIT License
!
! Copyright (c) 2023-2026 Jason Christopherson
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
module spectrum_tf
    use iso_fortran_env
    use spectrum_periodogram
    use spectrum_routines
    use spectrum_windows
    use spectrum_spectral_core, only : window_cache, cache_window, &
        transform_windowed_segment
    use fftpack, only : dffti
    implicit none
    private
    public :: siso_transfer_function
    public :: mimo_transfer_function
    public :: SPCTRM_H1_ESTIMATOR
    public :: SPCTRM_H2_ESTIMATOR

    integer(int32), parameter :: SPCTRM_H1_ESTIMATOR = 50002
        !! A flag for requesting an H1 transfer function estimator.  An H1 
        !! estimator is best used when noise is uncorrelated with the input, 
        !! and results in a transfer function estimate of the form
        !! 
        !! $$ H_{1} = \frac{P_{yx}}{P_{xx}} $$.
    integer(int32), parameter :: SPCTRM_H2_ESTIMATOR = 50003
        !! A flag for requesting an H2 transfer function estimator.  An H2 
        !! estimator is best used when noise is uncorrelated with the output, 
        !! and results in a transfer function estimate of the form
        !! 
        !! $$ H_{2} = \frac{P_{yy}}{P_{xy}} $$.

contains
! ------------------------------------------------------------------------------
! REF: 
! - https://github.com/giuliovv/tfest/blob/main/tfest/tfest.py
! - https://dsp.stackexchange.com/questions/71811/understanding-the-h1-and-h2-estimators
! - https://github.com/epezent/etfe/blob/main/include/ETFE.hpp
pure function siso_transfer_function(win, x, y, etype, nfft) result(rst)
    !! Estimates the transfer function for a single-input/single-output
    !! (SISO) system.
    !!
    !! Invalid signal or transform sizes, a window with negligible coherent
    !! gain, or unequal signals whose legacy overlap schedule would exceed
    !! the second signal, cause error stop.
    class(window), intent(in) :: win
        !! The window object.
    real(real64), intent(in) :: x(:)
        !! An N-element array containing the input signal.
    real(real64), intent(in) :: y(:)
        !! An N-element array containing the output signal.
    integer(int32), intent(in), optional :: etype
        !! An optional input that, if supplied, denotes the
        !! estimator to use.  If no value is specified, an H1 estimator is used.
        !! The following options are supported.
        !!
        !!  - SPCTRM_H1_ESTIMATOR: Uses an H1 estimate.
        !!
        !!  - SPCTRM_H2_ESTIMATOR: Uses an H2 estimate.
        !!
        !! If an unrecognized value is provided, the routine defaults to an 
        !! H1 estimator.
    integer(int32), intent(in), optional :: nfft
        !! An optional input that can be used to force the length of each
        !! individual DFT operation by padding any remaining space with zeros.
        !! If not supplied, the window size is used to determine the size of
        !! the DFT.
    complex(real64), allocatable :: rst(:)
        !! Returns the complex-valued transfer function estimate.

    ! Local Variables
    integer(int32) :: est, nf, first_length, second_length, second_segments
    complex(real64), allocatable, dimension(:) :: pcross
    complex(real64), allocatable, dimension(:,:,:) :: shared
    real(real64), allocatable, dimension(:) :: pwr
    type(window_cache) :: cache
    
    ! Initialization
    if (present(etype)) then
        est = etype
    else
        est = SPCTRM_H1_ESTIMATOR
    end if
    if (est /= SPCTRM_H1_ESTIMATOR .and. est /= SPCTRM_H2_ESTIMATOR) then
        est = SPCTRM_H1_ESTIMATOR
    end if
    nf = win%size
    if (present(nfft)) nf = nfft
    if (size(x) < 2 .or. size(y) < 2 .or. win%size < 1 .or. &
        nf < win%size) error stop "siso_transfer_function: invalid size"
    cache = cache_window(win)
    if (abs(cache%total) <= tiny(1.0d0)) &
        error stop "siso_transfer_function: window gain is zero"

    if (size(x) == size(y)) then
        call shared_transfer(win, est, nf, cache, shared, x_single=x, &
            y_single=y)
        rst = shared(1,1,:)
        return
    end if

    ! Unequal signals retain the original independent overlap schedules.
    first_length = size(y)
    second_length = size(x)
    if (est == SPCTRM_H2_ESTIMATOR) then
        first_length = size(x)
        second_length = size(y)
    end if
    second_segments = compute_overlap_segment_count(second_length, win%size)
    if (second_length >= win%size .and. second_segments > 1 .and. &
        compute_overlap_segment_count(first_length, win%size) > &
        second_segments) &
        error stop "siso_transfer_function: incompatible overlaps"
    select case (est)
    case (SPCTRM_H1_ESTIMATOR)
        pcross = csd(win, y, x, nfft = nfft)
        pwr = psd(win, x, nfft = nfft)
        allocate(rst(size(pcross)))
        rst = (0.0d0, 0.0d0)
        where (abs(pwr) > tiny(1.0d0))
            rst = pcross / pwr
        end where
    case (SPCTRM_H2_ESTIMATOR)
        pcross = csd(win, x, y, nfft = nfft)
        pwr = psd(win, y, nfft = nfft)
        allocate(rst(size(pcross)))
        rst = (0.0d0, 0.0d0)
        where (abs(pcross) > tiny(1.0d0))
            rst = pwr / pcross
        end where
    end select
end function

! ------------------------------------------------------------------------------
pure function mimo_transfer_function(win, x, y, etype, nfft) result(rst)
    !! Estimates the transfer function matrix for a multiple-input/
    !! multiple-output (MIMO) system.
    !!
    !! The input signal matrix is expected to have dimensions (n, nin) where
    !! the second index denotes the input channel.  The output signal matrix is
    !! expected to have dimensions (n, nout) where the second index denotes the
    !! output channel.  The returned transfer matrix has dimensions
    !! (nout, nin, m) where m is the transform length.
    !!
    !! Invalid signal or transform sizes, or a window with negligible
    !! coherent gain, cause error stop. Mismatched sample counts or empty
    !! channel dimensions return an unallocated result.
    class(window), intent(in) :: win
        !! The window object.
    real(real64), intent(in) :: x(:, :)
        !! An N-by-NIN array containing the input signals.
    real(real64), intent(in) :: y(:, :)
        !! An N-by-NOUT array containing the output signals.
    integer(int32), intent(in), optional :: etype
        !! An optional input that, if supplied, denotes the estimator to use.
        !! Supported values are the same as for SISO transfer estimates.
    integer(int32), intent(in), optional :: nfft
        !! An optional input that can be used to force the length of each
        !! individual DFT operation by padding any remaining space with zeros.
    complex(real64), allocatable :: rst(:, :, :)
        !! Returns the complex-valued transfer function estimate matrix.

    ! Local Variables
    integer(int32) :: est, nx, ny, nin, nout, nf
    type(window_cache) :: cache

    ! Initialization
    nx = size(x, 1)
    ny = size(y, 1)
    nin = size(x, 2)
    nout = size(y, 2)
    if (present(etype)) then
        est = etype
    else
        est = SPCTRM_H1_ESTIMATOR
    end if
    if (est /= SPCTRM_H1_ESTIMATOR .and. est /= SPCTRM_H2_ESTIMATOR) then
        est = SPCTRM_H1_ESTIMATOR
    end if
    if (nx /= ny .or. nin < 1 .or. nout < 1) return
    if (present(nfft)) then
        nf = nfft
    else
        nf = win%size
    end if
    if (nx < 2 .or. win%size < 1 .or. nf < win%size) &
        error stop "mimo_transfer_function: invalid size"
    cache = cache_window(win)
    if (abs(cache%total) <= tiny(1.0d0)) &
        error stop "mimo_transfer_function: window gain is zero"
    call shared_transfer(win, est, nf, cache, rst, x=x, y=y)
end function

! ------------------------------------------------------------------------------
pure subroutine shared_transfer(win, est, nf, cache, rst, x, y, &
    x_single, y_single)
    !! Accumulates pairwise Welch estimates using one FFT per channel/segment.
    !! Inputs have equal sample counts and validated sizes and window gain.
    !! The caller supplies either both channel matrices or both single signals.
    class(window), intent(in) :: win
        !! Analysis window defining the segment length.
    integer(int32), intent(in) :: est
        !! H1 or H2 estimator.
    integer(int32), intent(in) :: nf
        !! FFT length, at least the window length.
    type(window_cache), intent(in) :: cache
        !! Window coefficients and non-negligible coherent gain.
    complex(real64), allocatable, intent(out), dimension(:,:,:) :: rst
        !! Pairwise estimates indexed by output, input, and frequency.
    real(real64), intent(in), optional, dimension(:,:) :: x
        !! Input samples, with channels in columns.
    real(real64), intent(in), optional, dimension(:,:) :: y
        !! Output samples, with channels in columns.
    real(real64), intent(in), optional, dimension(:) :: x_single
        !! Single-channel input when x is omitted.
    real(real64), intent(in), optional, dimension(:) :: y_single
        !! Single-channel output when y is omitted.
    integer(int32) :: nw, nxfrm, nk, nin, nout, np, i, j, k
    real(real64), allocatable, dimension(:) :: work, buffer, segment
    real(real64), allocatable, dimension(:,:) :: pwr
    complex(real64), allocatable, dimension(:,:) :: tx, ty

    nw = win%size
    nxfrm = compute_transform_length(nf)
    if (present(x) .and. present(y) .and. &
        .not.present(x_single) .and. .not.present(y_single)) then
        nk = compute_overlap_segment_count(size(x,1), nw)
        nin = size(x,2)
        nout = size(y,2)
    else if (present(x_single) .and. present(y_single) .and. &
        .not.present(x) .and. .not.present(y)) then
        nk = compute_overlap_segment_count(size(x_single), nw)
        nin = 1
        nout = 1
    else
        error stop "shared_transfer: missing channel pair"
    end if
    np = nin
    if (est == SPCTRM_H2_ESTIMATOR) np = nout
    allocate(work(2*nf+15), buffer(nf), segment(nw))
    allocate(tx(nxfrm,nin), ty(nxfrm,nout), pwr(nxfrm,np))
    allocate(rst(nout,nin,nxfrm))
    pwr = 0.0d0
    rst = (0.0d0, 0.0d0)
    call dffti(nf, work)
    do k = 1, nk
        do i = 1, nin
            if (present(x)) then
                call overlap(x(:,i), k, nw, segment)
            else
                call overlap(x_single, k, nw, segment)
            end if
            buffer(1:nw) = segment * cache%weights
            if (nf > nw) buffer(nw+1:nf) = 0.0d0
            call transform_windowed_segment(buffer, work, nw, cache%gain, &
                tx(:,i))
            if (est == SPCTRM_H1_ESTIMATOR) &
                pwr(:,i) = pwr(:,i) + real(tx(:,i) * conjg(tx(:,i)), real64)
        end do
        do j = 1, nout
            if (present(y)) then
                call overlap(y(:,j), k, nw, segment)
            else
                call overlap(y_single, k, nw, segment)
            end if
            buffer(1:nw) = segment * cache%weights
            if (nf > nw) buffer(nw+1:nf) = 0.0d0
            call transform_windowed_segment(buffer, work, nw, cache%gain, &
                ty(:,j))
            if (est == SPCTRM_H2_ESTIMATOR) &
                pwr(:,j) = pwr(:,j) + real(ty(:,j) * conjg(ty(:,j)), real64)
        end do
        do j = 1, nout
            do i = 1, nin
                if (est == SPCTRM_H1_ESTIMATOR) then
                    rst(j,i,:) = rst(j,i,:) + ty(:,j) * conjg(tx(:,i))
                else
                    rst(j,i,:) = rst(j,i,:) + tx(:,i) * conjg(ty(:,j))
                end if
            end do
        end do
    end do
    rst = rst / real(nk, real64)
    pwr = pwr / real(nk, real64)
    do j = 1, nout
        do i = 1, nin
            if (est == SPCTRM_H1_ESTIMATOR) then
                where (abs(pwr(:,i)) > tiny(1.0d0))
                    rst(j,i,:) = rst(j,i,:) / pwr(:,i)
                elsewhere
                    rst(j,i,:) = (0.0d0, 0.0d0)
                end where
            else
                where (abs(rst(j,i,:)) > tiny(1.0d0))
                    rst(j,i,:) = pwr(:,j) / rst(j,i,:)
                elsewhere
                    rst(j,i,:) = (0.0d0, 0.0d0)
                end where
            end if
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
end module