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
module spectrum_tf_tests
    use iso_fortran_env
    use ieee_arithmetic
    use spectrum
    use fortran_test_helper
    implicit none

    type, extends(window) :: transfer_test_window
        !! Parameterized window used to verify shared transfer estimates.
        real(real64) :: slope = 0.0d0
            !! Quadratic variation of the window coefficients.
    contains
        procedure :: evaluate => evaluate_transfer_window
    end type

contains
! ------------------------------------------------------------------------------
    pure function evaluate_transfer_window(this, bin) result(value)
        !! Evaluates the custom window at a zero-based sample index.
        class(transfer_test_window), intent(in) :: this
            !! Window supplying the size and coefficient slope.
        integer(int32), intent(in) :: bin
            !! Sample index from zero to size minus one.
        real(real64) :: value
            !! Window coefficient.

        value = 1.0d0 + this%slope * (real(bin, real64) / this%size)**2
    end function

! ------------------------------------------------------------------------------
    function test_shared_transfer() result(ok)
        !! Compares shared SISO/MIMO results with independent PSD/CSD calls.
        logical :: ok
            !! True when all tested shapes, values, and defaults agree.
        type(transfer_test_window) :: win
        integer(int32) :: w, scenario, nf, nx, ny
        real(real64) :: magnitude
        logical :: local, gradual_underflow, underflow_control

        ok = .true.
        ! The near-tiny spectra require gradual underflow for stable comparisons.
        underflow_control = ieee_support_underflow_control(1.0d0)
        if (underflow_control) then
            call ieee_get_underflow_mode(gradual_underflow)
            call ieee_set_underflow_mode(.true.)
        end if
        do w = 7, 8
            win%size = w
            win%slope = 0.25d0 * w
            do scenario = 1, 5
                nx = 93
                ny = 93
                magnitude = 1.0d0
                select case (scenario)
                case (1)
                    nx = 3
                    ny = 3
                case (3)
                    magnitude = 1.0d-153
                case (4)
                    ny = 94
                case (5)
                    nx = 94
                end select
                local = check_transfer_case(win, nx, ny, magnitude)
                ok = ok .and. local
                do nf = w + 3, w + 4
                    local = check_transfer_case(win, nx, ny, magnitude, nf)
                    ok = ok .and. local
                end do
            end do
        end do
        win%size = 1
        local = check_transfer_case(win, 3, 3, 1.0d0)
        ok = ok .and. local
        if (underflow_control) call ieee_set_underflow_mode(gradual_underflow)
        if (.not.ok) print '(A)', 'TEST FAILED: test_shared_transfer'
    end function

! ------------------------------------------------------------------------------
    function check_transfer_case(win, nx, ny, magnitude, nfft) result(ok)
        !! Checks pairwise estimates against independently computed spectra.
        class(window), intent(in) :: win
            !! Positive-gain analysis window.
        integer(int32), intent(in) :: nx
            !! Number of input samples.
        integer(int32), intent(in) :: ny
            !! Number of output samples.
        real(real64), intent(in) :: magnitude
            !! Scale of the deterministic input and output signals.
        integer(int32), intent(in), optional :: nfft
            !! FFT length; omitted to exercise the default.
        logical :: ok
            !! True when all reference comparisons pass.
        integer(int32) :: i, j, est, zero_case, nf
        real(real64) :: x(nx,2), y(ny,3)
        complex(real64), allocatable :: actual(:), expected(:), matrix(:,:,:)
        logical :: local

        ok = .true.
        nf = win%size
        if (present(nfft)) nf = nfft
        do zero_case = 0, 3
            do i = 1, nx
                do j = 1, 2
                    x(i,j) = magnitude * (sin(0.13d0*i*j) + &
                        cos(0.017d0*i*i*j))
                end do
            end do
            do i = 1, ny
                do j = 1, 3
                    y(i,j) = magnitude * (cos(0.14d0*i*j) - &
                        sin(0.019d0*i*i*(j+1)))
                end do
            end do
            if (zero_case == 1) x = 0.0d0
            if (zero_case == 2) y = 0.0d0
            if (zero_case == 3) then
                x(:,2) = 0.0d0
                y(:,2) = 0.0d0
            end if
            do est = SPCTRM_H1_ESTIMATOR, SPCTRM_H2_ESTIMATOR
                actual = siso_transfer_function(win, x(:,1), y(:,1), &
                    est, nfft)
                expected = reference_transfer(win, x(:,1), y(:,1), est, nfft)
                local = matches_transfer(actual, expected)
                ok = ok .and. local
                if (nx == ny .and. nx > 3 .and. zero_case == 0) then
                    actual = siso_transfer_function(win, x(1:nx:2,1), &
                        y(1:ny:2,1), est, nfft)
                    expected = reference_transfer(win, x(1:nx:2,1), &
                        y(1:ny:2,1), est, nfft)
                    local = matches_transfer(actual, expected)
                    ok = ok .and. local
                    matrix = mimo_transfer_function(win, x(1:nx:2,:), &
                        y(1:ny:2,:), est, nfft)
                    expected = reference_transfer(win, x(1:nx:2,2), &
                        y(1:ny:2,3), est, nfft)
                    local = matches_transfer(matrix(3,2,:), expected)
                    ok = ok .and. local
                end if
                if (nx /= ny) cycle
                matrix = mimo_transfer_function(win, x, y, est, nfft)
                if (any(shape(matrix) /= [3, 2, &
                    compute_transform_length(nf)])) then
                    ok = .false.
                    cycle
                end if
                do j = 1, 3
                    do i = 1, 2
                        expected = reference_transfer(win, x(:,i), y(:,j), &
                            est, nfft)
                        local = matches_transfer(matrix(j,i,:), expected)
                        ok = ok .and. local
                    end do
                end do
                matrix = mimo_transfer_function(win, y, x, est, nfft)
                if (any(shape(matrix) /= [2, 3, &
                    compute_transform_length(nf)])) then
                    ok = .false.
                    cycle
                end if
                do j = 1, 2
                    do i = 1, 3
                        expected = reference_transfer(win, y(:,i), x(:,j), &
                            est, nfft)
                        local = matches_transfer(matrix(j,i,:), expected)
                        ok = ok .and. local
                    end do
                end do
            end do
        end do
        do i = 1, ny
            y(i,1) = magnitude * (cos(0.14d0*i) - sin(0.038d0*i*i))
        end do
        actual = siso_transfer_function(win, x(:,1), y(:,1), nfft=nfft)
        expected = siso_transfer_function(win, x(:,1), y(:,1), &
            SPCTRM_H1_ESTIMATOR, nfft)
        local = matches_transfer(actual, expected)
        ok = ok .and. local
        actual = siso_transfer_function(win, x(:,1), y(:,1), -1, nfft)
        local = matches_transfer(actual, expected)
        ok = ok .and. local
        if (nx == ny) then
            matrix = mimo_transfer_function(win, x, y, nfft=nfft)
            actual = matrix(1,1,:)
            matrix = mimo_transfer_function(win, x, y, -1, nfft)
            local = matches_transfer(matrix(1,1,:), actual)
            ok = ok .and. local
        end if
    end function

! ------------------------------------------------------------------------------
    function reference_transfer(win, x, y, est, nfft) result(rst)
        !! Computes the original pairwise estimator from public PSD/CSD calls.
        class(window), intent(in) :: win
            !! Analysis window.
        real(real64), intent(in), dimension(:) :: x
            !! Input signal.
        real(real64), intent(in), dimension(:) :: y
            !! Output signal.
        integer(int32), intent(in) :: est
            !! H1 or H2 estimator.
        integer(int32), intent(in), optional :: nfft
            !! Optional FFT length.
        complex(real64), allocatable, dimension(:) :: rst
            !! Pairwise reference estimate.
        real(real64), allocatable, dimension(:) :: pwr
        complex(real64), allocatable, dimension(:) :: cross

        if (est == SPCTRM_H1_ESTIMATOR) then
            cross = csd(win, y, x, nfft=nfft)
            pwr = psd(win, x, nfft=nfft)
            allocate(rst(size(cross)), source=(0.0d0, 0.0d0))
            where (abs(pwr) > tiny(1.0d0)) rst = cross / pwr
        else
            cross = csd(win, x, y, nfft=nfft)
            pwr = psd(win, y, nfft=nfft)
            allocate(rst(size(cross)), source=(0.0d0, 0.0d0))
            where (abs(cross) > tiny(1.0d0)) rst = pwr / cross
        end if
    end function

! ------------------------------------------------------------------------------
    function matches_transfer(actual, expected) result(ok)
        !! Checks shape, finiteness and scaled error against a reference.
        complex(real64), intent(in), dimension(:) :: actual
            !! Computed estimate.
        complex(real64), intent(in), dimension(:) :: expected
            !! Reference estimate.
        logical :: ok
            !! True for finite values within the comparison tolerance.

        ok = .false.
        if (size(actual) /= size(expected)) return
        if (.not.all(ieee_is_finite(abs(actual)))) return
        if (.not.all(ieee_is_finite(abs(expected)))) return
        ok = all(abs(actual - expected) <= 1.0d-11 * (1.0d0 + abs(expected)))
    end function

! ------------------------------------------------------------------------------
    function test_siso_transfer_function() result(rst)
        ! Arguments
        logical :: rst

        ! Parameters
        integer(int32), parameter :: n = 256
        real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)

        ! Local Variables
        integer(int32) :: i
        real(real64) :: x(n), y(n)
        complex(real64), allocatable :: tf(:)
        type(hamming_window) :: win

        ! Initialization
        rst = .true.
        win%size = n

        do i = 1, n
            x(i) = sin(2.0d0 * pi * real(i, real64) / real(n, real64))
        end do
        y = x

        tf = siso_transfer_function(win, x, y)

        if (size(tf) <= 0) then
            rst = .false.
            print "(A)", "TEST FAILED: test_siso_transfer_function -1"
            return
        end if
        if (any(.not.ieee_is_finite(real(tf))) .or. any(.not.ieee_is_finite(aimag(tf)))) then
            rst = .false.
            print "(A)", "TEST FAILED: test_siso_transfer_function -2"
            return
        end if
        if (maxval(abs(tf)) <= 0.5d0) then
            rst = .false.
            print "(A)", "TEST FAILED: test_siso_transfer_function -3"
            return
        end if
    end function

! ------------------------------------------------------------------------------
    function test_mimo_transfer_function() result(rst)
        ! Arguments
        logical :: rst

        ! Parameters
        integer(int32), parameter :: n = 256
        integer(int32), parameter :: nout = 2
        integer(int32), parameter :: nin = 2
        real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)

        ! Local Variables
        integer(int32) :: i
        real(real64) :: x(n, nin), y(n, nout)
        complex(real64), allocatable :: tf(:,:,:)
        type(hamming_window) :: win

        ! Initialization
        rst = .true.
        win%size = n

        ! Use orthogonal tones for each input channel so the diagonal entries are
        ! expected to be the dominant transfer terms and the off-diagonal terms
        ! remain near zero.
        do i = 1, n
            x(i,1) = sin(2.0d0 * pi * real(i, real64) / real(n, real64))
            x(i,2) = sin(2.0d0 * pi * 2.0d0 * real(i, real64) / real(n, real64))
        end do

        y(:,1) = x(:,1)
        y(:,2) = x(:,2)

        ! Compute the transfer matrix.
        tf = mimo_transfer_function(win, x, y)

        ! Validate the output shape and finiteness.
        if (size(tf, 1) /= nout .or. size(tf, 2) /= nin .or. size(tf, 3) /= n / 2 + 1) then
            rst = .false.
            print "(A)", "TEST FAILED: test_mimo_transfer_function -1"
            return
        end if
        if (any(.not.ieee_is_finite(real(tf))) .or. any(.not.ieee_is_finite(aimag(tf)))) then
            rst = .false.
            print "(A)", "TEST FAILED: test_mimo_transfer_function -2"
            return
        end if

        ! The diagonal terms should be finite and nontrivial for a matched
        ! MIMO identity mapping that preserves each input channel.
        if (maxval(abs(tf(1,1,:))) < 0.5d0 .or. maxval(abs(tf(2,2,:))) < 0.5d0) then
            rst = .false.
            print "(A)", "TEST FAILED: test_mimo_transfer_function -3"
            return
        end if

    end function
! ------------------------------------------------------------------------------
end module
