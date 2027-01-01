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
    !! Dense factorizations are performed by LAPACK.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use linalg, only : eigen, identity
    use lapack, only : dgesv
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
    public :: schur_factor
    public :: solve_gramian
    public :: hessenberg_form
    public :: solve_shifted_hessenberg

    integer, parameter :: SPCTRM_MAX_SQUARE_ROOTS = 100
        !! The square root limit of the matrix logarithm.

    interface solve_linear
        !! Solves a dense linear system using LU factorization with partial
        !! pivoting.
        module procedure :: solve_linear_real
        module procedure :: solve_linear_complex
    end interface

    ! LAPACK routines which are not declared by the `lapack` module of linalg
    interface
        pure subroutine zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            !! LAPACK complex linear solver.
            import :: real64
            integer, intent(in) :: n, nrhs, lda, ldb
            complex(real64), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine

        pure subroutine dgebal(job, n, a, lda, ilo, ihi, scale, info)
            !! LAPACK matrix balancing.
            import :: real64
            character, intent(in) :: job
            integer, intent(in) :: n, lda
            real(real64), intent(inout) :: a(lda, *)
            integer, intent(out) :: ilo, ihi, info
            real(real64), intent(out) :: scale(*)
        end subroutine

        pure subroutine dgees(jobvs, sort, select, n, a, lda, sdim, wr, wi, &
            vs, ldvs, work, lwork, bwork, info)
            !! LAPACK real Schur factorization.
            import :: real64
            character, intent(in) :: jobvs, sort
            interface
                pure logical function select(re, im)
                    !! Eigenvalue selector, unused without sorting.
                    import :: real64
                    real(real64), intent(in) :: re, im
                end function
            end interface
            integer, intent(in) :: n, lda, ldvs, lwork
            real(real64), intent(inout) :: a(lda, *)
            integer, intent(out) :: sdim, info
            real(real64), intent(out) :: wr(*), wi(*), vs(ldvs, *), work(*)
            logical, intent(out) :: bwork(*)
        end subroutine

        pure subroutine zgees(jobvs, sort, select, n, a, lda, sdim, w, vs, &
            ldvs, work, lwork, rwork, bwork, info)
            !! LAPACK complex Schur factorization.
            import :: real64
            character, intent(in) :: jobvs, sort
            interface
                pure logical function select(z)
                    !! Eigenvalue selector, unused without sorting.
                    import :: real64
                    complex(real64), intent(in) :: z
                end function
            end interface
            integer, intent(in) :: n, lda, ldvs, lwork
            complex(real64), intent(inout) :: a(lda, *)
            integer, intent(out) :: sdim, info
            complex(real64), intent(out) :: w(*), vs(ldvs, *), work(*)
            real(real64), intent(out) :: rwork(*)
            logical, intent(out) :: bwork(*)
        end subroutine

        pure subroutine dtrsyl(trana, tranb, isgn, m, n, a, lda, b, ldb, c, &
            ldc, scale, info)
            !! LAPACK quasi-triangular Sylvester equation solver.
            import :: real64
            character, intent(in) :: trana, tranb
            integer, intent(in) :: isgn, m, n, lda, ldb, ldc
            real(real64), intent(in) :: a(lda, *), b(ldb, *)
            real(real64), intent(inout) :: c(ldc, *)
            real(real64), intent(out) :: scale
            integer, intent(out) :: info
        end subroutine

        pure subroutine dgehrd(n, ilo, ihi, a, lda, tau, work, lwork, info)
            !! LAPACK reduction to upper Hessenberg form.
            import :: real64
            integer, intent(in) :: n, ilo, ihi, lda, lwork
            real(real64), intent(inout) :: a(lda, *)
            real(real64), intent(out) :: tau(*), work(*)
            integer, intent(out) :: info
        end subroutine

        pure subroutine dorghr(n, ilo, ihi, a, lda, tau, work, lwork, info)
            !! LAPACK generation of the Hessenberg reduction orthogonal matrix.
            import :: real64
            integer, intent(in) :: n, ilo, ihi, lda, lwork
            real(real64), intent(inout) :: a(lda, *)
            real(real64), intent(in) :: tau(*)
            real(real64), intent(out) :: work(*)
            integer, intent(out) :: info
        end subroutine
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

    integer :: n, nrhs, info
    integer, allocatable, dimension(:) :: ipiv
    real(real64), allocatable, dimension(:,:) :: lu

    n = size(a, 1)
    nrhs = size(b, 2)
    lu = a
    x = b
    ok = .true.
    if (n == 0 .or. nrhs == 0) return
    allocate(ipiv(n))
    call dgesv(n, nrhs, lu, n, ipiv, x, n, info)
    ok = info == 0
    if (ok) ok = all(ieee_is_finite(x))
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

    integer :: n, nrhs, info
    integer, allocatable, dimension(:) :: ipiv
    complex(real64), allocatable, dimension(:,:) :: lu

    n = size(a, 1)
    nrhs = size(b, 2)
    lu = a
    x = b
    ok = .true.
    if (n == 0 .or. nrhs == 0) return
    allocate(ipiv(n))
    call zgesv(n, nrhs, lu, n, ipiv, x, n, info)
    ok = info == 0
    if (ok) ok = all(ieee_is_finite(real(x))) .and. &
        all(ieee_is_finite(aimag(x)))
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
    !! Computes the matrix exponential \( e^{A} \) by scaling and squaring
    !! with diagonal Padé approximants (Higham, 2005).  The approximant degree
    !! (3, 5, 7, 9 or 13) is chosen from the 1-norm of \(A\), and \(A\) is
    !! scaled only if that norm exceeds the degree-13 bound.  Calls
    !! `error stop` for non-square or non-finite input, or if the Padé
    !! denominator cannot be factored.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N matrix.
    real(real64), allocatable, dimension(:,:) :: rst
        !! The N-by-N matrix exponential.

    ! The largest norm for which each degree attains double precision
    real(real64), parameter :: SPCTRM_PADE_THETA(5) = [ &
        1.495585217958292d-2, 2.539398330063230d-1, 9.504178996162932d-1, &
        2.097847961257068d0, 5.371920351148152d0]
    integer, parameter :: SPCTRM_PADE_DEGREES(5) = [3, 5, 7, 9, 13]
    real(real64), parameter :: SPCTRM_PADE_3(0:3) = &
        [120.0d0, 60.0d0, 12.0d0, 1.0d0]
    real(real64), parameter :: SPCTRM_PADE_5(0:5) = &
        [30240.0d0, 15120.0d0, 3360.0d0, 420.0d0, 30.0d0, 1.0d0]
    real(real64), parameter :: SPCTRM_PADE_7(0:7) = &
        [17297280.0d0, 8648640.0d0, 1995840.0d0, 277200.0d0, 25200.0d0, &
        1512.0d0, 56.0d0, 1.0d0]
    real(real64), parameter :: SPCTRM_PADE_9(0:9) = &
        [17643225600.0d0, 8821612800.0d0, 2075673600.0d0, 302702400.0d0, &
        30270240.0d0, 2162160.0d0, 110880.0d0, 3960.0d0, 90.0d0, 1.0d0]
    real(real64), parameter :: SPCTRM_PADE_13(0:13) = &
        [64764752532480000.0d0, 32382376266240000.0d0, &
        7771770303897600.0d0, 1187353796428800.0d0, 129060195264000.0d0, &
        10559470521600.0d0, 670442572800.0d0, 33522128640.0d0, &
        1323241920.0d0, 40840800.0d0, 960960.0d0, 16380.0d0, 182.0d0, 1.0d0]

    integer :: i, n, s, degree
    logical :: ok
    real(real64) :: norm_a
    real(real64), allocatable, dimension(:,:) :: x, x2, x4, x6, odd, even, &
        num, den

    n = size(a, 1)
    if (size(a, 2) /= n) &
        error stop "Matrix exponential requires a square matrix."
    norm_a = matrix_norm1(a)
    if (.not.ieee_is_finite(norm_a) .or. .not.all(ieee_is_finite(a))) &
        error stop "Matrix exponential requires finite values."

    degree = 13
    do i = 1, 4
        if (norm_a <= SPCTRM_PADE_THETA(i)) then
            degree = SPCTRM_PADE_DEGREES(i)
            exit
        end if
    end do
    s = 0
    if (norm_a > SPCTRM_PADE_THETA(5)) &
        s = ceiling(log(norm_a / SPCTRM_PADE_THETA(5)) / log(2.0d0))
    x = a / 2.0d0**s
    x2 = matmul(x, x)

    ! The approximant is (V - U)**-1 (V + U), with U odd and V even in X
    select case (degree)
    case (3)
        call pade_terms(SPCTRM_PADE_3, x2, odd, even)
    case (5)
        call pade_terms(SPCTRM_PADE_5, x2, odd, even)
    case (7)
        call pade_terms(SPCTRM_PADE_7, x2, odd, even)
    case (9)
        call pade_terms(SPCTRM_PADE_9, x2, odd, even)
    case default
        x4 = matmul(x2, x2)
        x6 = matmul(x4, x2)
        associate (c => SPCTRM_PADE_13)
            odd = matmul(x6, c(13) * x6 + c(11) * x4 + c(9) * x2) + &
                c(7) * x6 + c(5) * x4 + c(3) * x2
            even = matmul(x6, c(12) * x6 + c(10) * x4 + c(8) * x2) + &
                c(6) * x6 + c(4) * x4 + c(2) * x2
            do i = 1, n
                odd(i,i) = odd(i,i) + c(1)
                even(i,i) = even(i,i) + c(0)
            end do
        end associate
    end select
    odd = matmul(x, odd)
    num = even + odd
    den = even - odd
    call solve_linear(den, num, rst, ok)
    if (.not.ok) error stop "Matrix exponential failed."

    do i = 1, s
        rst = matmul(rst, rst)
    end do
end function

! ------------------------------------------------------------------------------
pure subroutine pade_terms(c, x2, odd, even)
    !! Forms \( \sum_k c_{2k+1} X^{2k} \) and \( \sum_k c_{2k} X^{2k} \).
    real(real64), intent(in), dimension(0:) :: c
        !! The Padé coefficients, of odd degree.
    real(real64), intent(in), dimension(:,:) :: x2
        !! The square of the scaled matrix, \(X^2\).
    real(real64), intent(out), allocatable, dimension(:,:) :: odd
        !! The odd-coefficient sum.
    real(real64), intent(out), allocatable, dimension(:,:) :: even
        !! The even-coefficient sum.

    integer :: k, n
    real(real64), allocatable, dimension(:,:) :: power

    n = size(x2, 1)
    power = identity(n)
    odd = c(1) * power
    even = c(0) * power
    do k = 1, ubound(c, 1) / 2
        if (k == 1) then
            power = x2
        else
            power = matmul(power, x2)
        end if
        odd = odd + c(2*k+1) * power
        even = even + c(2*k) * power
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine matrix_logarithm(a, rst)
    !! Computes the principal logarithm of a real matrix by inverse scaling
    !! and squaring on its complex Schur form, \(A = U T U^H\).  Square roots
    !! of the triangular factor are taken until \(T^{1/2^k}\) is near the
    !! identity, where a degree-seven Padé approximant of \(\log(I+X)\) is
    !! applied.  No explicit inverses are formed.
    real(real64), intent(in), dimension(:,:) :: a
        !! The square matrix.
    real(real64), intent(out), allocatable, dimension(:,:) :: rst
        !! The matrix logarithm of \(A\), unallocated if \(A\) is not finite,
        !! has no real principal logarithm, or the factorization fails.

    ! Gauss-Legendre nodes and weights mapped to [0, 1]
    real(real64), parameter :: SPCTRM_LOG_NODES(7) = 0.5d0 * (1.0d0 + &
        [-0.9491079123427585d0, -0.7415311855993945d0, &
        -0.4058451513773972d0, 0.0d0, 0.4058451513773972d0, &
        0.7415311855993945d0, 0.9491079123427585d0])
    real(real64), parameter :: SPCTRM_LOG_WEIGHTS(7) = 0.5d0 * &
        [0.1294849661688697d0, 0.2797053914892767d0, &
        0.3818300505051189d0, 0.4179591836734694d0, &
        0.3818300505051189d0, 0.2797053914892767d0, 0.1294849661688697d0]
    real(real64), parameter :: SPCTRM_LOG_THETA = 0.25d0

    integer :: i, j, k, l, n, q, sdim, info
    logical, allocatable, dimension(:) :: bwork
    real(real64) :: norm_a
    real(real64), allocatable, dimension(:) :: rwork
    complex(real64), allocatable, dimension(:) :: lambda, work
    complex(real64), allocatable, dimension(:,:) :: t, u, x, m, y, lg

    n = size(a, 1)
    if (n == 0) then
        allocate(rst(0, 0))
        return
    end if
    if (.not.all(ieee_is_finite(a))) return

    t = cmplx(a, 0.0d0, real64)
    allocate(u(n, n), lambda(n), work(64 * n), rwork(n), bwork(n))
    call zgees('V', 'N', select_no_complex, n, t, n, sdim, lambda, u, n, &
        work, size(work), rwork, bwork, info)
    if (info /= 0) return

    ! Reject zero eigenvalues and those on the negative real axis
    norm_a = matrix_norm1(a)
    if (any(abs(lambda) <= epsilon(1.0d0) * norm_a)) return
    if (any(real(lambda) <= 0.0d0 .and. &
        abs(aimag(lambda)) <= 1.0d3 * epsilon(1.0d0) * abs(lambda))) return

    k = 0
    do
        x = t
        do i = 1, n
            x(i,i) = x(i,i) - 1.0d0
        end do
        if (maxval(sum(abs(x), dim = 1)) <= SPCTRM_LOG_THETA) exit
        if (k >= SPCTRM_MAX_SQUARE_ROOTS) return
        ! Bjorck-Hammarling square root of the triangular factor, in place
        do j = 1, n
            t(j,j) = sqrt(t(j,j))
            do i = j - 1, 1, -1
                if (t(i,i) + t(j,j) == (0.0d0, 0.0d0)) return
                t(i,j) = (t(i,j) - sum(t(i,i+1:j-1) * t(i+1:j-1,j))) / &
                    (t(i,i) + t(j,j))
            end do
        end do
        k = k + 1
    end do

    ! log(I + X) = sum_q w_q (I + t_q X)**-1 X, using triangular solves
    allocate(lg(n, n), source = (0.0d0, 0.0d0))
    do q = 1, size(SPCTRM_LOG_NODES)
        m = SPCTRM_LOG_NODES(q) * x
        do i = 1, n
            m(i,i) = m(i,i) + 1.0d0
        end do
        y = x
        do j = 1, n
            do l = j, 1, -1
                y(l,j) = y(l,j) / m(l,l)
                y(1:l-1,j) = y(1:l-1,j) - m(1:l-1,l) * y(l,j)
            end do
        end do
        lg = lg + SPCTRM_LOG_WEIGHTS(q) * y
    end do
    lg = (2.0d0**k) * lg
    ! The diagonal is known directly from the eigenvalues
    do i = 1, n
        lg(i,i) = log(lambda(i))
    end do

    lg = matmul(u, matmul(lg, conjg(transpose(u))))
    if (.not.all(ieee_is_finite(real(lg)))) return
    if (maxval(abs(aimag(lg))) > sqrt(epsilon(1.0d0)) * &
        max(1.0d0, maxval(abs(real(lg))))) return
    rst = real(lg)
end subroutine

! ------------------------------------------------------------------------------
pure logical function select_no_real(re, im)
    !! An unused eigenvalue selector required by the `dgees` interface.
    real(real64), intent(in) :: re
        !! The real part.
    real(real64), intent(in) :: im
        !! The imaginary part.

    select_no_real = .false.
end function

! ------------------------------------------------------------------------------
pure logical function select_no_complex(z)
    !! An unused eigenvalue selector required by the `zgees` interface.
    complex(real64), intent(in) :: z
        !! The eigenvalue.

    select_no_complex = .false.
end function

! ******************************************************************************
! MATRIX EQUATIONS
! ------------------------------------------------------------------------------
pure subroutine schur_factor(a, t, u, d, lambda, ok)
    !! Balances a matrix with a diagonal scaling \(D\) and computes the real
    !! Schur factorization \(D^{-1} A D = U T U^T\).
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N matrix, which must be finite.
    real(real64), intent(out), allocatable, dimension(:,:) :: t
        !! The upper quasi-triangular factor, \(T\).
    real(real64), intent(out), allocatable, dimension(:,:) :: u
        !! The orthogonal factor, \(U\).
    real(real64), intent(out), allocatable, dimension(:) :: d
        !! The diagonal of the balancing matrix, \(D\).
    complex(real64), intent(out), allocatable, dimension(:) :: lambda
        !! The eigenvalues of \(A\).
    logical, intent(out) :: ok
        !! False if the eigenvalue iteration fails.

    integer :: n, ilo, ihi, sdim, info
    logical, allocatable, dimension(:) :: bwork
    real(real64), allocatable, dimension(:) :: wr, wi, work

    n = size(a, 1)
    t = a
    allocate(u(n, n), d(n), wr(n), wi(n), work(max(1, 64 * n)), bwork(n))
    ok = .true.
    if (n == 0) then
        allocate(lambda(0))
        return
    end if
    call dgebal('S', n, t, n, ilo, ihi, d, info)
    call dgees('V', 'N', select_no_real, n, t, n, sdim, wr, wi, u, n, &
        work, size(work), bwork, info)
    ok = info == 0
    lambda = cmplx(wr, wi, real64)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine solve_gramian(t, u, d, q, discrete, adjoint, p, ok)
    !! Solves \(A^T P + P A + Q = 0\) (continuous) or
    !! \(A^T P A - P + Q = 0\) (discrete) using the factorization of \(A\)
    !! from `schur_factor` (Bartels-Stewart).  With `adjoint`, \(A\) is
    !! replaced by \(A^T\).  The cost is cubic in the size of \(A\), and one
    !! factorization serves both forms.
    real(real64), intent(in), dimension(:,:) :: t
        !! The quasi-triangular Schur factor.
    real(real64), intent(in), dimension(:,:) :: u
        !! The orthogonal Schur factor.
    real(real64), intent(in), dimension(:) :: d
        !! The balancing diagonal.
    real(real64), intent(in), dimension(:,:) :: q
        !! The symmetric N-by-N weighting matrix.
    logical, intent(in) :: discrete
        !! True to solve the discrete (Stein) equation.
    logical, intent(in) :: adjoint
        !! True to solve the equation for \(A^T\).
    real(real64), intent(out), allocatable, dimension(:,:) :: p
        !! The symmetric N-by-N solution.
    logical, intent(out) :: ok
        !! False if the equation is (numerically) singular.

    integer :: j, n, info
    real(real64) :: scale
    real(real64), allocatable, dimension(:) :: s
    real(real64), allocatable, dimension(:,:) :: f, y

    n = size(t, 1)
    if (n == 0) then
        allocate(p(0, 0))
        ok = .true.
        return
    end if

    ! Q and P are scaled by D, or by its inverse for the adjoint equation
    s = d
    if (adjoint) s = 1.0d0 / d
    allocate(f(n, n))
    do j = 1, n
        f(:,j) = s * q(:,j) * s(j)
    end do
    f = matmul(transpose(u), matmul(f, u))

    if (discrete) then
        if (adjoint) then
            ! Reversing rows and columns turns T Y T**T into the forward form
            call solve_stein(transpose(t(n:1:-1, n:1:-1)), f(n:1:-1, n:1:-1), &
                y, ok)
            if (ok) y = y(n:1:-1, n:1:-1)
        else
            call solve_stein(t, f, y, ok)
        end if
    else
        y = -f
        call dtrsyl(merge('N', 'T', adjoint), merge('T', 'N', adjoint), 1, &
            n, n, t, n, t, n, y, n, scale, info)
        ok = info == 0
        if (ok) y = y / scale
    end if
    if (.not.ok) return

    p = matmul(u, matmul(y, transpose(u)))
    p = 0.5d0 * (p + transpose(p))
    do j = 1, n
        p(:,j) = p(:,j) / (s * s(j))
    end do
    ok = all(ieee_is_finite(p))
end subroutine

! ------------------------------------------------------------------------------
pure subroutine solve_stein(t, f, y, ok)
    !! Solves \(T^T Y T - Y + F = 0\) for upper quasi-triangular \(T\) by
    !! block forward substitution over its 1-by-1 and 2-by-2 diagonal blocks.
    real(real64), intent(in), dimension(:,:) :: t
        !! The N-by-N upper quasi-triangular matrix.
    real(real64), intent(in), dimension(:,:) :: f
        !! The N-by-N right-hand side.
    real(real64), intent(out), allocatable, dimension(:,:) :: y
        !! The N-by-N solution.
    logical, intent(out) :: ok
        !! False if a block equation is singular.

    integer :: a, b, c, e, i, j, l, n, ni, nj, il, m, info, ipiv(4)
    real(real64) :: k(4,4), r(4,1)
    real(real64), allocatable, dimension(:,:) :: w

    n = size(t, 1)
    allocate(y(n, n), source = 0.0d0)
    allocate(w(n, 2))
    ok = .false.
    j = 1
    do while (j <= n)
        nj = 1
        if (j < n) then
            if (t(j+1,j) /= 0.0d0) nj = 2
        end if
        ! W holds the product of the solved columns with this block of T
        w(:,1:nj) = matmul(y(:,1:j-1), t(1:j-1,j:j+nj-1))
        i = 1
        do while (i <= n)
            ni = 1
            if (i < n) then
                if (t(i+1,i) /= 0.0d0) ni = 2
            end if
            il = i + ni - 1
            m = ni * nj
            do b = 1, nj
                do a = 1, ni
                    l = a + (b - 1) * ni
                    r(l,1) = -f(i+a-1, j+b-1) - &
                        dot_product(t(1:il, i+a-1), w(1:il, b))
                    do c = 1, nj
                        r(l,1) = r(l,1) - t(j+c-1, j+b-1) * &
                            dot_product(t(1:i-1, i+a-1), y(1:i-1, j+c-1))
                    end do
                    ! T_ii**T X T_jj - X, in Kronecker form
                    do c = 1, nj
                        do e = 1, ni
                            k(l, e + (c - 1) * ni) = &
                                t(i+e-1, i+a-1) * t(j+c-1, j+b-1)
                        end do
                    end do
                    k(l,l) = k(l,l) - 1.0d0
                end do
            end do
            call dgesv(m, 1, k, 4, ipiv, r, 4, info)
            if (info /= 0) return
            y(i:il, j:j+nj-1) = reshape(r(1:m,1), [ni, nj])
            i = i + ni
        end do
        j = j + nj
    end do
    ok = .true.
end subroutine

! ******************************************************************************
! FREQUENCY RESPONSE
! ------------------------------------------------------------------------------
pure subroutine hessenberg_form(a, b, c, h, bh, ch)
    !! Balances the model and applies an orthogonal similarity transformation
    !! that reduces \(A\) to upper Hessenberg form, leaving the transfer
    !! matrix \(C(sI-A)^{-1}B\) unchanged.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N dynamics matrix, which must be finite.
    real(real64), intent(in), dimension(:,:) :: b
        !! The N-by-M input matrix.
    real(real64), intent(in), dimension(:,:) :: c
        !! The P-by-N output matrix.
    real(real64), intent(out), allocatable, dimension(:,:) :: h
        !! The N-by-N upper Hessenberg matrix.
    real(real64), intent(out), allocatable, dimension(:,:) :: bh
        !! The transformed input matrix.
    real(real64), intent(out), allocatable, dimension(:,:) :: ch
        !! The transformed output matrix.

    integer :: i, n, ilo, ihi, info
    real(real64), allocatable, dimension(:) :: d, tau, work
    real(real64), allocatable, dimension(:,:) :: q

    n = size(a, 1)
    h = a
    bh = b
    ch = c
    if (n == 0) return
    allocate(d(n), tau(n), work(64 * n))
    call dgebal('S', n, h, n, ilo, ihi, d, info)
    do i = 1, n
        bh(i,:) = bh(i,:) / d(i)
        ch(:,i) = ch(:,i) * d(i)
    end do
    call dgehrd(n, 1, n, h, n, tau, work, size(work), info)
    q = h
    call dorghr(n, 1, n, q, n, tau, work, size(work), info)
    do i = 1, n - 2
        h(i+2:n, i) = 0.0d0
    end do
    bh = matmul(transpose(q), bh)
    ch = matmul(ch, q)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine solve_shifted_hessenberg(h, s, b, m, x, ok)
    !! Solves \((sI - H) X = B\) for upper Hessenberg \(H\) in
    !! \(O(N^2)\) operations per right-hand side.  Column operations with
    !! pivoting reduce \(sI - H\) to upper triangular form.
    real(real64), intent(in), dimension(:,:) :: h
        !! The N-by-N upper Hessenberg matrix.
    complex(real64), intent(in) :: s
        !! The shift.
    real(real64), intent(in), dimension(:,:) :: b
        !! The N-by-K right-hand side.
    complex(real64), intent(inout), dimension(:,:) :: m
        !! N-by-N workspace.
    complex(real64), intent(inout), dimension(:,:) :: x
        !! The N-by-K solution.
    logical, intent(out) :: ok
        !! False if the matrix is singular or the solution is not finite.

    integer :: j, k, n
    logical :: swapped(size(h, 1))
    complex(real64) :: factor(size(h, 1)), temp(size(h, 1))
    complex(real64) :: value

    n = size(h, 1)
    m = cmplx(-h, 0.0d0, real64)
    do j = 1, n
        m(j,j) = m(j,j) + s
    end do

    ! Annihilate the subdiagonal from the bottom up
    swapped = .false.
    factor = (0.0d0, 0.0d0)
    do k = n, 2, -1
        swapped(k) = abs(m(k,k-1)) > abs(m(k,k))
        if (swapped(k)) then
            temp(1:k) = m(1:k,k)
            m(1:k,k) = m(1:k,k-1)
            m(1:k,k-1) = temp(1:k)
        end if
        if (m(k,k) /= (0.0d0, 0.0d0)) then
            factor(k) = m(k,k-1) / m(k,k)
            m(1:k,k-1) = m(1:k,k-1) - factor(k) * m(1:k,k)
        end if
    end do

    ok = .false.
    x = cmplx(b, 0.0d0, real64)
    do j = n, 1, -1
        if (m(j,j) == (0.0d0, 0.0d0)) return
        x(j,:) = x(j,:) / m(j,j)
        do k = 1, size(x, 2)
            x(1:j-1,k) = x(1:j-1,k) - m(1:j-1,j) * x(j,k)
        end do
    end do

    ! Undo the column operations
    do j = 1, size(x, 2)
        do k = 2, n
            x(k,j) = x(k,j) - factor(k) * x(k-1,j)
            if (swapped(k)) then
                value = x(k,j)
                x(k,j) = x(k-1,j)
                x(k-1,j) = value
            end if
        end do
    end do
    ok = all(ieee_is_finite(real(x))) .and. all(ieee_is_finite(aimag(x)))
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
