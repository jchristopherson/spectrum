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
module spectrum_discrete_controls
    !! Defines discrete-time state-space and transfer function models along with
    !! conversions between continuous and discrete forms.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use linalg, only : eigen
    use spectrum_controls_core, only : polynomial_degree
    use spectrum_controls_core, only : polynomial_evaluate
    use spectrum_controls_core, only : polynomial_roots
    use spectrum_controls_core, only : finite_generalized_eigenvalues
    use spectrum_controls_core, only : solve_linear
    use spectrum_controls_core, only : matrix_exponential
    use spectrum_controls_core, only : matrix_logarithm
    use spectrum_controls_core, only : resolvent_coefficients
    use spectrum_controls, only : state_space
    use spectrum_controls, only : transfer_function
    implicit none
    private
    public :: discrete_state_space
    public :: discrete_transfer_function
    public :: c2d
    public :: d2c
    public :: try_d2c
    public :: SPCTRM_DISCRETIZE_ZOH
    public :: SPCTRM_DISCRETIZE_TUSTIN

    integer, parameter :: SPCTRM_DISCRETIZE_ZOH = 50004
        !! Zero-order hold discretization.
    integer, parameter :: SPCTRM_DISCRETIZE_TUSTIN = 50005
        !! Bilinear (Tustin) discretization.

! ------------------------------------------------------------------------------
    type discrete_state_space
        !! Defines a discrete-time state-space model of the form
        !! $$ x_{k+1}=Ax_k+Bu_k,\qquad y_k=Cx_k+Du_k. $$
        real(real64), allocatable, dimension(:,:) :: A
            !! The N-by-N state matrix.
        real(real64), allocatable, dimension(:,:) :: B
            !! The N-by-M input matrix.
        real(real64), allocatable, dimension(:,:) :: C
            !! The P-by-N output matrix.
        real(real64), allocatable, dimension(:,:) :: D
            !! The P-by-M feedthrough matrix.
        real(real64) :: sample_time = 0.0d0
            !! The sample time, \(T_s > 0\), of the model.
    contains
        procedure, public :: poles => dss_poles
        procedure, public :: zeros => dss_zeros
        procedure, public :: evaluate_next_state => dss_eval_next_state
        procedure, public :: evaluate_output => dss_eval_output
        procedure, public :: to_transfer_function => dss_to_tf
    end type

    interface discrete_state_space
        module procedure :: dss_init
    end interface

! ------------------------------------------------------------------------------
    type discrete_transfer_function
        !! Defines a discrete-time transfer function
        !! \( H(z) = N(z^{-1}) / D(z^{-1}) \) with coefficients stored in
        !! ascending powers of \(z^{-1}\), such that
        !! \( c_1 + c_2 z^{-1} + c_3 z^{-2} + \ldots \).
        real(real64), allocatable, dimension(:) :: numerator
            !! The numerator coefficients.
        real(real64), allocatable, dimension(:) :: denominator
            !! The denominator coefficients.
        real(real64) :: sample_time = 0.0d0
            !! The sample time, \(T_s > 0\), of the model.
    contains
        procedure, public :: poles => dtf_poles
        procedure, public :: zeros => dtf_zeros
        procedure, public :: evaluate => dtf_eval_omega
        procedure, public :: to_ccf_state_space => dtf_to_ccf
        procedure, public :: to_ocf_state_space => dtf_to_ocf
    end type

    interface discrete_transfer_function
        module procedure :: dtf_init
    end interface

contains
! ******************************************************************************
! CONSTRUCTORS
! ------------------------------------------------------------------------------
pure function dss_init(a, b, c, d, sample_time) result(rst)
    !! Creates a discrete-time state-space model.  Calls `error stop` for
    !! inconsistent dimensions or a non-positive sample time.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N state matrix.
    real(real64), intent(in), dimension(:,:) :: b
        !! The N-by-M input matrix.
    real(real64), intent(in), dimension(:,:) :: c
        !! The P-by-N output matrix.
    real(real64), intent(in), dimension(:,:) :: d
        !! The P-by-M feedthrough matrix.
    real(real64), intent(in) :: sample_time
        !! The sample time, which must be positive.
    type(discrete_state_space) :: rst
        !! The resulting model.

    type(state_space) :: ss

    if (sample_time <= 0.0d0) error stop "The sample time must be positive."
    ss = state_space(a, b, c, d)
    rst%A = ss%A
    rst%B = ss%B
    rst%C = ss%C
    rst%D = ss%D
    rst%sample_time = sample_time
end function

! ------------------------------------------------------------------------------
pure function dtf_init(numerator, denominator, sample_time) result(rst)
    !! Creates a discrete-time transfer function.  Calls `error stop` for an
    !! empty coefficient array or a non-positive sample time.
    real(real64), intent(in), dimension(:) :: numerator
        !! The numerator coefficients in ascending powers of \(z^{-1}\).
    real(real64), intent(in), dimension(:) :: denominator
        !! The denominator coefficients in ascending powers of \(z^{-1}\).
    real(real64), intent(in) :: sample_time
        !! The sample time, which must be positive.
    type(discrete_transfer_function) :: rst
        !! The resulting transfer function.

    if (size(numerator) < 1 .or. size(denominator) < 1) &
        error stop "Transfer function coefficient arrays cannot be empty."
    if (sample_time <= 0.0d0) error stop "The sample time must be positive."
    rst%numerator = numerator
    rst%denominator = denominator
    rst%sample_time = sample_time
end function

! ******************************************************************************
! DISCRETE STATE SPACE
! ------------------------------------------------------------------------------
pure function dss_poles(this) result(rst)
    !! Computes the poles of the model, which are the eigenvalues of \(A\).
    class(discrete_state_space), intent(in) :: this
        !! The model.
    complex(real64), allocatable, dimension(:) :: rst
        !! The poles.

    if (size(this%A, 1) == 0) then
        allocate(rst(0))
        return
    end if
    call eigen(this%A, rst)
end function

! ------------------------------------------------------------------------------
pure function dss_zeros(this) result(rst)
    !! Computes the finite zeros of the model, which are the values of \(z\)
    !! at which the Rosenbrock system matrix
    !! $$ \mathcal{R}(z)=\begin{bmatrix}zI-A&-B\\C&D\end{bmatrix} $$
    !! loses rank.  Zeros at \(z=\infty\) are not returned.  Calls
    !! `error stop` unless the model has the same number of inputs and outputs.
    class(discrete_state_space), intent(in) :: this
        !! The model.
    complex(real64), allocatable, dimension(:) :: rst
        !! The zeros.

    integer :: i, n, m, nz
    real(real64), allocatable, dimension(:,:) :: az, bz

    n = size(this%A, 1)
    m = size(this%B, 2)
    if (size(this%C, 1) /= m .or. size(this%D, 1) /= m) &
        error stop "Zeros require equal numbers of inputs and outputs."
    nz = n + m
    allocate(az(nz, nz), bz(nz, nz), source = 0.0d0)
    az(1:n,1:n) = this%A
    az(1:n,n+1:) = this%B
    az(n+1:,1:n) = -this%C
    az(n+1:,n+1:) = -this%D
    do i = 1, n
        bz(i,i) = 1.0d0
    end do
    rst = finite_generalized_eigenvalues(az, bz)
end function

! ------------------------------------------------------------------------------
pure function dss_eval_next_state(this, u, x) result(rst)
    !! Evaluates \( x_{k+1} = A x_k + B u_k \).
    class(discrete_state_space), intent(in) :: this
        !! The model.
    real(real64), intent(in), dimension(:) :: u
        !! The M-element input, \(u_k\).
    real(real64), intent(in), dimension(:) :: x
        !! The N-element state, \(x_k\).
    real(real64), allocatable, dimension(:) :: rst
        !! The N-element next state, \(x_{k+1}\).

    if (size(u) /= size(this%B, 2) .or. size(x) /= size(this%A, 1)) &
        error stop "Input or state array size is incorrect."
    rst = matmul(this%A, x) + matmul(this%B, u)
end function

! ------------------------------------------------------------------------------
pure function dss_eval_output(this, u, x) result(rst)
    !! Evaluates \( y_k = C x_k + D u_k \).
    class(discrete_state_space), intent(in) :: this
        !! The model.
    real(real64), intent(in), dimension(:) :: u
        !! The M-element input, \(u_k\).
    real(real64), intent(in), dimension(:) :: x
        !! The N-element state, \(x_k\).
    real(real64), allocatable, dimension(:) :: rst
        !! The P-element output, \(y_k\).

    if (size(u) /= size(this%D, 2) .or. size(x) /= size(this%C, 2)) &
        error stop "Input or state array size is incorrect."
    rst = matmul(this%C, x) + matmul(this%D, u)
end function

! ------------------------------------------------------------------------------
pure function dss_to_tf(this) result(rst)
    !! Converts a single-input, single-output model into a transfer function
    !! in ascending powers of \(z^{-1}\) by multiplying the numerator and
    !! denominator of \( H(z)=C(zI-A)^{-1}B+D \) by \(z^{-n}\).  Calls
    !! `error stop` if the model is not SISO.
    class(discrete_state_space), intent(in) :: this
        !! The model.
    type(discrete_transfer_function) :: rst
        !! The resulting transfer function.

    real(real64), allocatable, dimension(:) :: den, markov, num

    call resolvent_coefficients(this%A, this%B, this%C, den, markov)
    num = this%D(1,1) * den
    num(2:) = num(2:) + markov
    rst = discrete_transfer_function(num, den, this%sample_time)
end function

! ******************************************************************************
! DISCRETE TRANSFER FUNCTION
! ------------------------------------------------------------------------------
pure function dtf_poles(this) result(rst)
    !! Computes the poles in the \(z\) plane.
    class(discrete_transfer_function), intent(in) :: this
        !! The transfer function.
    complex(real64), allocatable, dimension(:) :: rst
        !! The poles.

    rst = z_roots(this%denominator, this)
end function

! ------------------------------------------------------------------------------
pure function dtf_zeros(this) result(rst)
    !! Computes the zeros in the \(z\) plane.  Zeros at \(z=\infty\) that
    !! arise from a numerator with fewer coefficients than the denominator are
    !! not returned.
    class(discrete_transfer_function), intent(in) :: this
        !! The transfer function.
    complex(real64), allocatable, dimension(:) :: rst
        !! The zeros.

    rst = z_roots(this%numerator, this)
end function

! ------------------------------------------------------------------------------
pure elemental function dtf_eval_omega(this, omega) result(rst)
    !! Evaluates the transfer function at \(z=e^{j\omega T_s}\).  Calls
    !! `error stop` if the denominator is zero there.
    class(discrete_transfer_function), intent(in) :: this
        !! The transfer function.
    real(real64), intent(in) :: omega
        !! The angular frequency, in rad/s.
    complex(real64) :: rst
        !! The value of the transfer function.

    complex(real64) :: delay, den

    delay = exp(cmplx(0.0d0, -omega * this%sample_time, real64))
    den = polynomial_evaluate(this%denominator, delay)
    if (den == (0.0d0, 0.0d0)) &
        error stop "The transfer function is singular at the requested value."
    rst = polynomial_evaluate(this%numerator, delay) / den
end function

! ------------------------------------------------------------------------------
pure function dtf_to_ccf(this) result(rst)
    !! Converts a causal transfer function to controllable canonical form.
    !! Calls `error stop` if the denominator's constant term is zero.
    class(discrete_transfer_function), intent(in) :: this
        !! The transfer function.
    type(discrete_state_space) :: rst
        !! The resulting model, with the original sample time.

    rst = dtf_to_canonical(this, .false.)
end function

! ------------------------------------------------------------------------------
pure function dtf_to_ocf(this) result(rst)
    !! Converts a causal transfer function to observable canonical form.
    !! Calls `error stop` if the denominator's constant term is zero.
    class(discrete_transfer_function), intent(in) :: this
        !! The transfer function.
    type(discrete_state_space) :: rst
        !! The resulting model, with the original sample time.

    rst = dtf_to_canonical(this, .true.)
end function

! ------------------------------------------------------------------------------
pure function dtf_to_canonical(this, observable) result(rst)
    !! Converts to canonical form by rewriting the polynomials in \(z\).
    class(discrete_transfer_function), intent(in) :: this
        !! The transfer function.
    logical, intent(in) :: observable
        !! True for observable form; false for controllable form.
    type(discrete_state_space) :: rst
        !! The resulting model.

    integer :: na, nb, n
    real(real64), allocatable, dimension(:) :: a, b
    type(transfer_function) :: tf
    type(state_space) :: ss

    if (this%sample_time <= 0.0d0) &
        error stop "The sample time must be positive."
    if (this%denominator(1) == 0.0d0) &
        error stop "The denominator constant term must be nonzero."

    ! Pad in z**(-1), then reverse to obtain polynomials in z.  A numerator
    ! longer than the denominator represents delays, not an improper model.
    na = polynomial_degree(this%denominator) + 1
    nb = polynomial_degree(this%numerator) + 1
    n = max(na, nb) - 1
    allocate(a(n + 1), b(n + 1), source = 0.0d0)
    a(1:na) = this%denominator(1:na)
    b(1:nb) = this%numerator(1:nb)
    tf = transfer_function(b(n+1:1:-1), a(n+1:1:-1))
    if (observable) then
        ss = tf%to_ocf_state_space()
    else
        ss = tf%to_ccf_state_space()
    end if
    rst%A = ss%A
    rst%B = ss%B
    rst%C = ss%C
    rst%D = ss%D
    rst%sample_time = this%sample_time
end function

! ------------------------------------------------------------------------------
pure function z_roots(c, this) result(rst)
    !! Computes the roots, in \(z\), of the numerator or denominator of a
    !! transfer function after multiplying both by the same power of \(z\).
    !! This retains the roots at \(z=0\) that arise when the two polynomials in
    !! \(z^{-1}\) differ in degree.
    real(real64), intent(in), dimension(:) :: c
        !! The coefficients in ascending powers of \(z^{-1}\).
    class(discrete_transfer_function), intent(in) :: this
        !! The transfer function.
    complex(real64), allocatable, dimension(:) :: rst
        !! The roots.

    integer :: n, nc
    real(real64), allocatable, dimension(:) :: padded

    n = max(polynomial_degree(this%numerator), &
        polynomial_degree(this%denominator)) + 1
    nc = polynomial_degree(c) + 1
    allocate(padded(n), source = 0.0d0)
    padded(1:nc) = c(1:nc)
    rst = polynomial_roots(padded(n:1:-1))
end function

! ******************************************************************************
! CONVERSIONS
! ------------------------------------------------------------------------------
pure function c2d(sys, sample_time, method) result(rst)
    !! Discretizes a continuous-time model.  The zero-order hold method uses
    !! $$ \exp\left(\begin{bmatrix}A&B\\0&0\end{bmatrix}T_s\right) $$
    !! to obtain \(A_d\) and \(B_d\).  The Tustin method is
    !! $$ A_d=F(I+\tfrac{T_s}{2}A),\quad B_d=T_sF^2B,\quad
    !!    D_d=D+\tfrac{T_s}{2}CFB,\quad F=(I-\tfrac{T_s}{2}A)^{-1}. $$
    !! Calls `error stop` for a non-positive sample time, an unknown method,
    !! or a singular Tustin transform.
    type(state_space), intent(in) :: sys
        !! The continuous-time model.
    real(real64), intent(in) :: sample_time
        !! The sample time, which must be positive.
    integer, intent(in), optional :: method
        !! `SPCTRM_DISCRETIZE_ZOH` (the default) or
        !! `SPCTRM_DISCRETIZE_TUSTIN`.
    type(discrete_state_space) :: rst
        !! The resulting discrete-time model.

    integer :: i, m, method_, n
    logical :: ok_f, ok_fb
    real(real64), allocatable, dimension(:,:) :: ad, bd, dd, f, fb, ident, &
        mtx, phi

    if (sample_time <= 0.0d0) error stop "The sample time must be positive."
    method_ = SPCTRM_DISCRETIZE_ZOH
    if (present(method)) method_ = method
    n = size(sys%A, 1)
    m = size(sys%B, 2)
    select case (method_)
    case (SPCTRM_DISCRETIZE_ZOH)
        allocate(mtx(n + m, n + m), source = 0.0d0)
        mtx(1:n, 1:n) = sys%A * sample_time
        mtx(1:n, n + 1:) = sys%B * sample_time
        phi = matrix_exponential(mtx)
        rst = discrete_state_space(phi(1:n, 1:n), phi(1:n, n + 1:), &
            sys%C, sys%D, sample_time)
    case (SPCTRM_DISCRETIZE_TUSTIN)
        allocate(ident(n, n), source = 0.0d0)
        do i = 1, n
            ident(i, i) = 1.0d0
        end do
        call solve_linear(ident - (0.5d0 * sample_time) * sys%A, ident, f, &
            ok_f)
        call solve_linear(ident - (0.5d0 * sample_time) * sys%A, sys%B, fb, &
            ok_fb)
        if (.not.ok_f .or. .not.ok_fb) &
            error stop "The Tustin transform is singular."
        ad = matmul(f, ident + (0.5d0 * sample_time) * sys%A)
        bd = sample_time * matmul(f, fb)
        dd = sys%D + (0.5d0 * sample_time) * matmul(sys%C, fb)
        rst = discrete_state_space(ad, bd, sys%C, dd, sample_time)
    case default
        error stop "Unknown discretization method."
    end select
end function

! ------------------------------------------------------------------------------
pure function d2c(sys, method) result(rst)
    !! Converts a discrete-time model to continuous time, inverting `c2d`.  The
    !! zero-order hold inverse takes the principal logarithm of
    !! $$ \begin{bmatrix}A_d&B_d\\0&I\end{bmatrix}, $$
    !! which requires \(A_d\) to have no eigenvalues on the nonpositive real
    !! axis.  The Tustin inverse, with \(G=(I+A_d)^{-1}\), is
    !! $$ A=\tfrac{2}{T_s}G(A_d-I),\quad B=\tfrac{4}{T_s}G^2B_d,\quad
    !!    D=D_d-\tfrac{T_s}{4}C(I+A_d)B. $$
    !! Calls `error stop` if the conversion fails.
    type(discrete_state_space), intent(in) :: sys
        !! The discrete-time model.
    integer, intent(in), optional :: method
        !! `SPCTRM_DISCRETIZE_ZOH` (the default) or
        !! `SPCTRM_DISCRETIZE_TUSTIN`.
    type(state_space) :: rst
        !! The resulting continuous-time model.

    integer :: method_
    logical :: ok

    method_ = SPCTRM_DISCRETIZE_ZOH
    if (present(method)) method_ = method
    call try_d2c(sys, method_, rst, ok)
    if (.not.ok) &
        error stop "The discrete model cannot be converted to continuous time."
end function

! ------------------------------------------------------------------------------
pure subroutine try_d2c(sys, method, rst, ok)
    !! Converts a discrete model as in `d2c`, returning false instead of
    !! stopping if the sample time, method, or numerical transform is invalid.
    type(discrete_state_space), intent(in) :: sys
        !! An initialized, finite model.
    integer, intent(in) :: method
        !! The discretization method to invert.
    type(state_space), intent(out) :: rst
        !! The continuous model, defined only on success.
    logical, intent(out) :: ok
        !! True if the conversion succeeded.

    integer :: i, m, n
    logical :: ok_g
    real(real64) :: ts
    complex(real64), allocatable, dimension(:) :: poles
    real(real64), allocatable, dimension(:,:) :: a, b, dc, g, ident, lg, mtx

    ts = sys%sample_time
    ok = .false.
    if (.not.ieee_is_finite(ts) .or. ts <= 0.0d0) return
    n = size(sys%A, 1)
    m = size(sys%B, 2)
    if (n == 0) return
    select case (method)
    case (SPCTRM_DISCRETIZE_ZOH)
        poles = sys%poles()
        if (any(real(poles) <= 0.0d0 .and. aimag(poles) == 0.0d0)) return
        allocate(mtx(n + m, n + m), source = 0.0d0)
        mtx(1:n, 1:n) = sys%A
        mtx(1:n, n + 1:) = sys%B
        do i = n + 1, n + m
            mtx(i, i) = 1.0d0
        end do
        call matrix_logarithm(mtx, lg)
        if (.not.allocated(lg)) return
        a = lg(1:n, 1:n) / ts
        b = lg(1:n, n + 1:) / ts
        dc = sys%D
    case (SPCTRM_DISCRETIZE_TUSTIN)
        allocate(ident(n, n), source = 0.0d0)
        do i = 1, n
            ident(i, i) = 1.0d0
        end do
        call solve_linear(ident + sys%A, ident, g, ok_g)
        if (.not.ok_g) return
        a = (2.0d0 / ts) * matmul(g, sys%A - ident)
        b = (4.0d0 / ts) * matmul(matmul(g, g), sys%B)
        dc = sys%D - (0.25d0 * ts) * matmul(sys%C, matmul(ident + sys%A, b))
    case default
        return
    end select
    ok = all(ieee_is_finite(a)) .and. all(ieee_is_finite(b)) .and. &
        all(ieee_is_finite(dc))
    if (ok) rst = state_space(a, b, sys%C, dc)
end subroutine

! ------------------------------------------------------------------------------
end module
