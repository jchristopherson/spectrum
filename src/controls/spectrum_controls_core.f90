! MIT License
!
! Copyright (c) 2022-2027 Jason Christopherson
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
module spectrum_controls_core
    !! Polynomial and dense linear algebra helpers shared by the controls
    !! modules.  Polynomial coefficients are always stored in ascending powers,
    !! such that \( c_1 + c_2 s + c_3 s^2 + \ldots \).  This module supports
    !! the controls modules and is not part of the public `spectrum` API.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use linalg, only : eigen, identity
    implicit none
    private
    public :: polynomial_degree
    public :: polynomial_evaluate
    public :: polynomial_multiply
    public :: polynomial_roots
    public :: finite_generalized_eigenvalues
    public :: solve_linear
    public :: matrix_exponential
    public :: matrix_logarithm
    public :: resolvent_coefficients

    integer, parameter :: SPCTRM_MAX_SQRT_ITERATIONS = 100
        !! The iteration limit of the matrix square root and logarithm.
    integer, parameter :: SPCTRM_MAX_SERIES_TERMS = 60
        !! The term limit of the matrix logarithm series.

    interface solve_linear
        !! Solves a dense linear system using LU factorization with partial
        !! pivoting.
        module procedure :: solve_linear_real
        module procedure :: solve_linear_complex
    end interface

contains
! ******************************************************************************
! POLYNOMIALS
! ------------------------------------------------------------------------------
pure function polynomial_degree(c) result(rst)
    !! Returns the degree of a polynomial, ignoring trailing zero
    !! coefficients.  The zero polynomial has degree zero.
    real(real64), intent(in), dimension(:) :: c
        !! The coefficients in ascending powers.
    integer :: rst
        !! The degree.

    rst = max(findloc(c /= 0.0d0, .true., dim = 1, back = .true.) - 1, 0)
end function

! ------------------------------------------------------------------------------
pure function polynomial_evaluate(c, s) result(rst)
    !! Evaluates a polynomial using Horner's method.
    real(real64), intent(in), dimension(:) :: c
        !! The coefficients in ascending powers.
    complex(real64), intent(in) :: s
        !! The value at which to evaluate the polynomial.
    complex(real64) :: rst
        !! The value of the polynomial.

    integer :: i

    rst = (0.0d0, 0.0d0)
    do i = size(c), 1, -1
        rst = rst * s + c(i)
    end do
end function

! ------------------------------------------------------------------------------
pure function polynomial_multiply(x, y) result(rst)
    !! Multiplies two polynomials.
    real(real64), intent(in), dimension(:) :: x
        !! The coefficients of the first polynomial.
    real(real64), intent(in), dimension(:) :: y
        !! The coefficients of the second polynomial.
    real(real64), allocatable, dimension(:) :: rst
        !! The `size(x) + size(y) - 1` product coefficients.

    integer :: i, n

    n = size(y)
    allocate(rst(size(x) + n - 1), source = 0.0d0)
    do i = 1, size(x)
        rst(i:i + n - 1) = rst(i:i + n - 1) + x(i) * y
    end do
end function

! ------------------------------------------------------------------------------
pure function polynomial_roots(c) result(rst)
    !! Computes the roots of a polynomial as the eigenvalues of its companion
    !! matrix.  Trailing zero coefficients are ignored.  Constant polynomials,
    !! including the zero polynomial, have no roots.
    real(real64), intent(in), dimension(:) :: c
        !! The coefficients in ascending powers.
    complex(real64), allocatable, dimension(:) :: rst
        !! The roots.

    integer :: i, n
    real(real64), allocatable, dimension(:,:) :: companion

    n = polynomial_degree(c)
    if (n == 0) then
        allocate(rst(0))
        return
    end if
    allocate(companion(n, n), source = 0.0d0)
    companion(1, :) = -c(n:1:-1) / c(n + 1)
    do i = 2, n
        companion(i, i - 1) = 1.0d0
    end do
    call eigen(companion, rst)
end function

! ******************************************************************************
! LINEAR ALGEBRA
! ------------------------------------------------------------------------------
pure function finite_generalized_eigenvalues(a, b) result(rst)
    !! Computes the finite eigenvalues of the generalized problem
    !! \( A v = \lambda B v \).  Eigenvalues with a negligible
    !! \(\beta\) (infinite eigenvalues) are excluded.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N matrix \(A\).
    real(real64), intent(in), dimension(:,:) :: b
        !! The N-by-N matrix \(B\).
    complex(real64), allocatable, dimension(:) :: rst
        !! The finite eigenvalues.

    complex(real64), allocatable, dimension(:) :: alpha
    real(real64), allocatable, dimension(:) :: beta
    logical, allocatable, dimension(:) :: keep

    if (size(a, 1) == 0) then
        allocate(rst(0))
        return
    end if
    call eigen(a, b, alpha, beta)
    keep = abs(beta) > 1.0d3 * epsilon(1.0d0) * (abs(alpha) + abs(beta))
    rst = pack(alpha, keep) / pack(beta, keep)
end function

! ------------------------------------------------------------------------------
pure subroutine solve_linear_real(a, b, x, ok)
    !! Solves \( A X = B \) for real matrices.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N coefficient matrix.
    real(real64), intent(in), dimension(:,:) :: b
        !! The N-by-M right-hand side.
    real(real64), intent(out), allocatable, dimension(:,:) :: x
        !! The N-by-M solution, valid only if `ok` is true.
    logical, intent(out) :: ok
        !! False if \(A\) is singular or the solution is not finite.

    integer :: i, k, n, p
    real(real64), allocatable, dimension(:,:) :: lu
    real(real64), allocatable, dimension(:) :: row

    n = size(a, 1)
    lu = a
    x = b
    ok = .false.
    do k = 1, n
        p = k - 1 + maxloc(abs(lu(k:n, k)), dim = 1)
        if (lu(p, k) == 0.0d0) return
        if (p /= k) then
            row = lu(k, :)
            lu(k, :) = lu(p, :)
            lu(p, :) = row
            row = x(k, :)
            x(k, :) = x(p, :)
            x(p, :) = row
        end if
        do i = k + 1, n
            lu(i, k) = lu(i, k) / lu(k, k)
            lu(i, k + 1:n) = lu(i, k + 1:n) - lu(i, k) * lu(k, k + 1:n)
            x(i, :) = x(i, :) - lu(i, k) * x(k, :)
        end do
    end do
    do i = n, 1, -1
        do k = i + 1, n
            x(i, :) = x(i, :) - lu(i, k) * x(k, :)
        end do
        x(i, :) = x(i, :) / lu(i, i)
    end do
    ok = all(ieee_is_finite(x))
end subroutine

! ------------------------------------------------------------------------------
pure subroutine solve_linear_complex(a, b, x, ok)
    !! Solves \( A X = B \) for complex matrices.
    complex(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N coefficient matrix.
    complex(real64), intent(in), dimension(:,:) :: b
        !! The N-by-M right-hand side.
    complex(real64), intent(out), allocatable, dimension(:,:) :: x
        !! The N-by-M solution, valid only if `ok` is true.
    logical, intent(out) :: ok
        !! False if \(A\) is singular or the solution is not finite.

    integer :: i, k, n, p
    complex(real64), allocatable, dimension(:,:) :: lu
    complex(real64), allocatable, dimension(:) :: row

    n = size(a, 1)
    lu = a
    x = b
    ok = .false.
    do k = 1, n
        p = k - 1 + maxloc(abs(lu(k:n, k)), dim = 1)
        if (lu(p, k) == (0.0d0, 0.0d0)) return
        if (p /= k) then
            row = lu(k, :)
            lu(k, :) = lu(p, :)
            lu(p, :) = row
            row = x(k, :)
            x(k, :) = x(p, :)
            x(p, :) = row
        end if
        do i = k + 1, n
            lu(i, k) = lu(i, k) / lu(k, k)
            lu(i, k + 1:n) = lu(i, k + 1:n) - lu(i, k) * lu(k, k + 1:n)
            x(i, :) = x(i, :) - lu(i, k) * x(k, :)
        end do
    end do
    do i = n, 1, -1
        do k = i + 1, n
            x(i, :) = x(i, :) - lu(i, k) * x(k, :)
        end do
        x(i, :) = x(i, :) / lu(i, i)
    end do
    ok = all(ieee_is_finite(real(x))) .and. all(ieee_is_finite(aimag(x)))
end subroutine

! ------------------------------------------------------------------------------
pure function matrix_norm1(a) result(rst)
    !! Computes the matrix 1-norm (maximum absolute column sum).
    real(real64), intent(in), dimension(:,:) :: a
        !! The matrix.
    real(real64) :: rst
        !! The 1-norm, or zero for an empty matrix.

    rst = 0.0d0
    if (size(a) > 0) rst = maxval(sum(abs(a), dim = 1))
end function

! ------------------------------------------------------------------------------
pure function matrix_exponential(a) result(rst)
    !! Computes the matrix exponential \( e^{A} \) using a degree-six Padé
    !! approximant combined with scaling and squaring.  Calls `error stop`
    !! if the Padé denominator cannot be factored, which indicates non-finite
    !! input.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N matrix.
    real(real64), allocatable, dimension(:,:) :: rst
        !! The N-by-N matrix exponential.

    real(real64), parameter :: SPCTRM_PADE_THETA = 0.25d0
    real(real64), parameter, dimension(0:6) :: SPCTRM_PADE_COEFFICIENTS = &
        [1.0d0, 0.5d0, 5.0d0 / 44.0d0, 1.0d0 / 66.0d0, 1.0d0 / 792.0d0, &
        1.0d0 / 15840.0d0, 1.0d0 / 665280.0d0]

    integer :: k, n, s
    logical :: ok
    real(real64) :: norm_a, sgn
    real(real64), allocatable, dimension(:,:) :: x, xk, num, den

    n = size(a, 1)
    if (size(a, 2) /= n) &
        error stop "Matrix exponential requires a square matrix."

    norm_a = matrix_norm1(a)
    s = 0
    if (norm_a > SPCTRM_PADE_THETA) &
        s = ceiling(log(norm_a / SPCTRM_PADE_THETA) / log(2.0d0))
    x = a / 2.0d0**s

    xk = identity(n)
    num = SPCTRM_PADE_COEFFICIENTS(0) * xk
    den = num
    do k = 1, ubound(SPCTRM_PADE_COEFFICIENTS, 1)
        xk = matmul(xk, x)
        sgn = merge(-1.0d0, 1.0d0, mod(k, 2) == 1)
        num = num + SPCTRM_PADE_COEFFICIENTS(k) * xk
        den = den + sgn * SPCTRM_PADE_COEFFICIENTS(k) * xk
    end do
    call solve_linear(den, num, rst, ok)
    if (.not.ok) error stop "Matrix exponential failed."

    do k = 1, s
        rst = matmul(rst, rst)
    end do
end function

! ------------------------------------------------------------------------------
pure subroutine matrix_square_root(a, rst)
    !! Computes the principal square root of a matrix using the Denman-Beavers
    !! iteration.
    real(real64), intent(in), dimension(:,:) :: a
        !! The square matrix.
    real(real64), intent(out), allocatable, dimension(:,:) :: rst
        !! The square root of \(A\), unallocated on failure.

    integer :: i, n
    logical :: ok_y, ok_z
    real(real64), allocatable, dimension(:,:) :: y, yi, ynew, z, zi

    n = size(a, 1)
    y = a
    z = identity(n)
    do i = 1, SPCTRM_MAX_SQRT_ITERATIONS
        call solve_linear(y, identity(n), yi, ok_y)
        call solve_linear(z, identity(n), zi, ok_z)
        if (.not.ok_y .or. .not.ok_z) return
        ynew = 0.5d0 * (y + zi)
        z = 0.5d0 * (z + yi)
        if (matrix_norm1(ynew - y) <= 1.0d-15 * matrix_norm1(ynew)) then
            rst = ynew
            return
        end if
        y = ynew
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine matrix_logarithm(a, rst)
    !! Computes the principal matrix logarithm by taking repeated square roots
    !! until \(A^{1/2^k}\) is near the identity, then evaluating the series
    !! \( \log(I+X)=\sum_j (-1)^{j+1}X^j/j \) and scaling by \(2^k\).
    real(real64), intent(in), dimension(:,:) :: a
        !! The square matrix.
    real(real64), intent(out), allocatable, dimension(:,:) :: rst
        !! The matrix logarithm of \(A\), unallocated on failure.

    integer :: j, k, n
    real(real64) :: sgn
    real(real64), allocatable, dimension(:,:) :: r, root, term, x

    n = size(a, 1)
    r = a
    k = 0
    do
        x = r - identity(n)
        if (matrix_norm1(x) <= 0.25d0) exit
        if (k >= SPCTRM_MAX_SQRT_ITERATIONS) return
        call matrix_square_root(r, root)
        if (.not.allocated(root)) return
        call move_alloc(root, r)
        k = k + 1
    end do
    allocate(rst(n, n), source = 0.0d0)
    term = identity(n)
    do j = 1, SPCTRM_MAX_SERIES_TERMS
        term = matmul(term, x)
        sgn = merge(1.0d0, -1.0d0, mod(j, 2) == 1)
        rst = rst + (sgn / real(j, real64)) * term
        if (matrix_norm1(term) / real(j, real64) <= 1.0d-17) exit
    end do
    rst = (2.0d0**k) * rst
end subroutine

! ------------------------------------------------------------------------------
pure subroutine resolvent_coefficients(a, b, c, den, markov)
    !! Computes the coefficients of the characteristic polynomial
    !! \( p(s) = \det(sI - A) \) and the scalar terms \( CB_kB \) required to
    !! form the numerator of a single-input, single-output transfer function
    !! from a state-space realization.  The Faddeev-LeVerrier algorithm is
    !! employed:
    !! $$ B_0 = I, \quad a_k = -\frac{1}{k}\text{tr}(AB_{k-1}), \quad
    !! B_k = AB_{k-1} + a_k I $$
    !! such that \( p(s) = \sum_{k=0}^{N} a_k s^{N-k} \) and
    !! \( \text{adj}(sI - A) = \sum_{k=0}^{N-1} B_k s^{N-1-k} \).
    !! Calls `error stop` if the matrices do not describe a single-input,
    !! single-output system.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N dynamics matrix.
    real(real64), intent(in), dimension(:,:) :: b
        !! The N-by-1 input matrix.
    real(real64), intent(in), dimension(:,:) :: c
        !! The 1-by-N output matrix.
    real(real64), intent(out), allocatable, dimension(:) :: den
        !! The N+1 characteristic polynomial coefficients, ordered from the
        !! leading coefficient; `den(k+1)` holds \(a_k\).
    real(real64), intent(out), allocatable, dimension(:) :: markov
        !! The N scalar values \( CB_kB \); `markov(k+1)` holds the value for
        !! index \(k\).

    integer :: i, k, n
    real(real64), allocatable, dimension(:,:) :: bk, ab

    n = size(a, 1)
    if (size(a, 2) /= n .or. size(b, 1) /= n .or. size(b, 2) /= 1 .or. &
        size(c, 1) /= 1 .or. size(c, 2) /= n) &
        error stop "A single-input, single-output system is required."
    allocate(den(n + 1), markov(n))
    bk = identity(n)
    den(1) = 1.0d0
    do k = 1, n
        markov(k) = sum(c(1, :) * matmul(bk, b(:, 1)))
        ab = matmul(a, bk)
        den(k + 1) = -sum([(ab(i, i), i = 1, n)]) / k
        bk = ab
        do i = 1, n
            bk(i, i) = bk(i, i) + den(k + 1)
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
end module
