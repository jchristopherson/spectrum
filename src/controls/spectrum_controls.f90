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
module spectrum_controls
    !! Defines continuous-time linear time-invariant models in state-space and
    !! transfer function forms, conversions between them, and time integration
    !! of state-space models.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use diffeq, only : ode_integrator, ode_container, runge_kutta_45
    use linalg, only : eigen
    use spectrum_controls_core, only : polynomial_degree
    use spectrum_controls_core, only : polynomial_evaluate
    use spectrum_controls_core, only : polynomial_multiply
    use spectrum_controls_core, only : polynomial_roots
    use spectrum_controls_core, only : finite_generalized_eigenvalues
    use spectrum_controls_core, only : solve_linear
    use spectrum_controls_core, only : resolvent_coefficients
    use spectrum_controls_core, only : hessenberg_form
    use spectrum_controls_core, only : solve_shifted_hessenberg
    implicit none
    private
    public :: state_space
    public :: transfer_function
    public :: operator(*)
    public :: lti_solve
    public :: ss_excitation
    public :: ode_integrator

! ------------------------------------------------------------------------------
    type state_space
        !! Defines a continuous-time state-space model of the form
        !! $$ \dot{x}(t) = A x(t) + B u(t), \qquad
        !! y(t) = C x(t) + D u(t) $$
        !! where \(x(t)\) is the state vector, \(u(t)\) the input vector, and
        !! \(y(t)\) the output vector.
        real(real64), allocatable, dimension(:,:) :: A
            !! The N-by-N dynamics matrix, where N is the number of states.
        real(real64), allocatable, dimension(:,:) :: B
            !! The N-by-M input matrix, where M is the number of inputs.
        real(real64), allocatable, dimension(:,:) :: C
            !! The P-by-N output matrix, where P is the number of outputs.
        real(real64), allocatable, dimension(:,:) :: D
            !! The P-by-M feedthrough matrix.
    contains
        procedure, public :: evaluate_derivatives => ss_eval_deriv
        procedure, public :: evaluate_output => ss_eval_output
        procedure, public :: poles => ss_poles
        procedure, public :: zeros => ss_zeros
        procedure, public :: to_transfer_function => ss_to_tf
        generic, public :: evaluate_transfer_function => ss_transfer_s, &
            ss_transfer_omega, ss_transfer_s_array, ss_transfer_omega_array
        procedure, private :: ss_transfer_s
        procedure, private :: ss_transfer_omega
        procedure, private :: ss_transfer_s_array
        procedure, private :: ss_transfer_omega_array
    end type

    interface state_space
        module procedure :: ss_init_mechanical
        module procedure :: ss_init_scalar
        module procedure :: ss_init_matrices
        module procedure :: ss_init_pid
        module procedure :: ss_init_pid_plant
    end interface

! ------------------------------------------------------------------------------
    type transfer_function
        !! Defines a continuous-time transfer function
        !! \( H(s) = N(s) / D(s) \) with polynomial coefficients stored in
        !! ascending powers of \(s\), such that
        !! \( c_1 + c_2 s + c_3 s^2 + \ldots \).
        real(real64), allocatable, dimension(:) :: numerator
            !! The coefficients of the numerator polynomial \(N(s)\).
        real(real64), allocatable, dimension(:) :: denominator
            !! The coefficients of the denominator polynomial \(D(s)\).
    contains
        generic, public :: evaluate => tf_eval_omega, tf_eval_s
        procedure, private :: tf_eval_s
        procedure, private :: tf_eval_omega
        procedure, public :: poles => tf_poles
        procedure, public :: zeros => tf_zeros
        procedure, public :: to_ccf_state_space => tf_to_ccf
        procedure, public :: to_ocf_state_space => tf_to_ocf
    end type

    interface transfer_function
        module procedure :: tf_init
    end interface

! ------------------------------------------------------------------------------
    interface operator(*)
        !! Multiplies transfer functions by transfer functions, polynomials
        !! (coefficient arrays in ascending powers), or scalars.
        module procedure :: tf_tf_multiply
        module procedure :: poly_tf_multiply
        module procedure :: tf_poly_multiply
        module procedure :: tf_scalar_multiply
        module procedure :: scalar_tf_multiply
    end interface

! ------------------------------------------------------------------------------
    interface
        subroutine ss_excitation(t, u, args)
            !! Computes the excitation vector for a state-space model.
            use iso_fortran_env, only : real64
            real(real64), intent(in) :: t
                !! The time at which to compute the excitation.
            real(real64), intent(out), dimension(:) :: u
                !! The M-element excitation vector.
            class(*), intent(in), optional :: args
                !! An optional argument used to pass objects in and out of the
                !! routine.
        end subroutine
    end interface

! ------------------------------------------------------------------------------
    type argument_container
        !! Passes the model and excitation to the ODE integrator.
        procedure(ss_excitation), pointer, nopass :: excitation
            !! The excitation routine.
        class(*), allocatable :: user_args
            !! The user arguments, allocated only if supplied.
        class(state_space), pointer :: model
            !! The model being integrated.
    end type

contains
! ******************************************************************************
! STATE SPACE
! ------------------------------------------------------------------------------
pure subroutine validate_state_space(this)
    !! Calls `error stop` unless all matrices are allocated with consistent
    !! dimensions and at least one input and output.
    class(state_space), intent(in) :: this
        !! The model to validate.

    integer :: n, m, p

    if (.not.allocated(this%A) .or. .not.allocated(this%B) .or. &
        .not.allocated(this%C) .or. .not.allocated(this%D)) &
        error stop "State-space matrices are not allocated."
    n = size(this%A, 1)
    m = size(this%B, 2)
    p = size(this%C, 1)
    if (size(this%A, 2) /= n .or. m < 1 .or. p < 1 .or. &
        size(this%B, 1) /= n .or. size(this%C, 2) /= n .or. &
        size(this%D, 1) /= p .or. size(this%D, 2) /= m) &
        error stop "State-space matrix dimensions are inconsistent."
end subroutine

! ------------------------------------------------------------------------------
pure function ss_init_mechanical(m, b, k, n_out) result(rst)
    !! Creates a model of the second-order mechanical system
    !! $$ M\ddot{q}+B\dot{q}+Kq=u $$
    !! with state \(x=[q^T\ \dot{q}^T]^T\).  The output matrix \(C\) is
    !! filled with ones, and the feedthrough matrix \(D\) with zeros.  Calls
    !! `error stop` for inconsistent sizes or a singular mass matrix.
    real(real64), intent(in), dimension(:,:) :: m
        !! The N-by-N mass matrix.
    real(real64), intent(in), dimension(:,:) :: b
        !! The N-by-N damping matrix.
    real(real64), intent(in), dimension(:,:) :: k
        !! The N-by-N stiffness matrix.
    integer, intent(in), optional :: n_out
        !! The number of outputs.  The default is 1.
    type(state_space) :: rst
        !! The resulting model.

    integer :: i, n, q
    logical :: ok
    real(real64), allocatable, dimension(:,:) :: inv, rhs

    n = size(m, 1)
    if (n < 1 .or. any(shape(m) /= n) .or. any(shape(b) /= n) .or. &
        any(shape(k) /= n)) &
        error stop "Mass, damping, and stiffness sizes are inconsistent."
    q = 1
    if (present(n_out)) q = n_out
    if (q < 1) error stop "The number of outputs must be positive."

    allocate(rhs(n, n), source = 0.0d0)
    do i = 1, n
        rhs(i, i) = 1.0d0
    end do
    call solve_linear(m, rhs, inv, ok)
    if (.not.ok) error stop "The mass matrix is singular."

    allocate(rst%A(2 * n, 2 * n), rst%B(2 * n, n), rst%D(q, n), &
        source = 0.0d0)
    allocate(rst%C(q, 2 * n), source = 1.0d0)
    rst%A(1:n, n + 1:) = rhs
    rst%A(n + 1:, 1:n) = -matmul(inv, k)
    rst%A(n + 1:, n + 1:) = -matmul(inv, b)
    rst%B(n + 1:, :) = inv
end function

! ------------------------------------------------------------------------------
pure function ss_init_scalar(m, b, k) result(rst)
    !! Creates a model of \(m\ddot{q}+b\dot{q}+kq=u\):
    !! $$ A=\begin{bmatrix}0&1\\-k/m&-b/m\end{bmatrix},\quad
    !! B=\begin{bmatrix}0\\1/m\end{bmatrix}. $$
    !! The output matrix \(C\) is filled with ones, and \(D\) is zero.  Calls
    !! `error stop` if the mass is not positive.
    real(real64), intent(in) :: m
        !! The mass, which must be positive.
    real(real64), intent(in) :: b
        !! The damping.
    real(real64), intent(in) :: k
        !! The stiffness.
    type(state_space) :: rst
        !! The resulting model.

    if (m <= 0.0d0) error stop "The mass must be positive."
    allocate(rst%A(2, 2), rst%B(2, 1), rst%D(1, 1), source = 0.0d0)
    allocate(rst%C(1, 2), source = 1.0d0)
    rst%A(2, 1) = -k / m
    rst%A(1, 2) = 1.0d0
    rst%A(2, 2) = -b / m
    rst%B(2, 1) = 1.0d0 / m
end function

! ------------------------------------------------------------------------------
pure function ss_init_matrices(a, b, c, d) result(rst)
    !! Creates a model from its matrices.  Calls `error stop` if the matrix
    !! dimensions are inconsistent.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N dynamics matrix.
    real(real64), intent(in), dimension(:,:) :: b
        !! The N-by-M input matrix.
    real(real64), intent(in), dimension(:,:) :: c
        !! The P-by-N output matrix.
    real(real64), intent(in), dimension(:,:) :: d
        !! The P-by-M feedthrough matrix.
    type(state_space) :: rst
        !! The resulting model.

    rst%A = a
    rst%B = b
    rst%C = c
    rst%D = d
    call validate_state_space(rst)
end function

! ------------------------------------------------------------------------------
pure function ss_init_pid(kp, ki, kd, tau, a, b, c, d) result(rst)
    !! Creates the closed-loop model of a single-input, single-output plant
    !! under unity feedback with a PID controller that has a first-order
    !! filtered derivative.  The input is the reference \(r\) and the output
    !! is the plant output \(y\).
    !!
    !! With \( e = r - y \), \( \dot{x}_1 = e \),
    !! \( \dot{x}_3 = (e - x_3)/\tau \), and
    !! \( u = K_p e + K_i x_1 + (K_d/\tau)(e - x_3) \), define
    !! \( \alpha = K_p + K_d/\tau \) and \( \beta = 1/(1 + \alpha D) \).  The
    !! closed-loop state is \( [x_p^T\ x_1\ x_3]^T \).  Calls `error stop` if
    !! \(\tau\) is not positive, the sizes are inconsistent, or the algebraic
    !! loop \(1 + \alpha D\) is singular.
    real(real64), intent(in) :: kp
        !! The proportional gain.
    real(real64), intent(in) :: ki
        !! The integral gain.
    real(real64), intent(in) :: kd
        !! The derivative gain.
    real(real64), intent(in) :: tau
        !! The time constant of the derivative filter
        !! \( K_{d} s / (\tau s + 1) \), which must be positive.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N plant dynamics matrix.
    real(real64), intent(in), dimension(:,:) :: b
        !! The N-by-1 plant input matrix.
    real(real64), intent(in), dimension(:,:) :: c
        !! The 1-by-N plant output matrix.
    real(real64), intent(in), dimension(:,:) :: d
        !! The 1-by-1 plant feedthrough matrix.
    type(state_space) :: rst
        !! The resulting closed-loop model.

    integer :: n, n1, n2
    real(real64) :: alpha, beta, ab
    real(real64), allocatable, dimension(:,:) :: dc

    n = size(a, 1)
    if (tau <= 0.0d0) error stop "The filter time constant must be positive."
    if (n < 1 .or. size(a, 2) /= n .or. size(b, 1) /= n .or. &
        size(b, 2) /= 1 .or. size(c, 1) /= 1 .or. size(c, 2) /= n .or. &
        size(d, 1) /= 1 .or. size(d, 2) /= 1) &
        error stop "PID control requires a consistent SISO plant."

    n1 = n + 1
    n2 = n + 2
    allocate(rst%A(n2, n2), rst%B(n2, 1), rst%C(1, n2), rst%D(1, 1), &
        source = 0.0d0)
    dc = matmul(d, c)

    alpha = kp + kd / tau
    beta = 1.0d0
    if (d(1,1) /= 0.0d0) then
        if (abs(1.0d0 + alpha * d(1,1)) <= &
            sqrt(epsilon(1.0d0)) * max(1.0d0, abs(alpha * d(1,1)))) &
            error stop "The PID algebraic loop is singular."
        beta = 1.0d0 / (1.0d0 + alpha * d(1,1))
    end if
    ab = alpha * beta

    rst%A(1:n,1:n) = a - ab * matmul(b, c)
    rst%A(n1,1:n) = -c(1,:) + ab * dc(1,:)
    rst%A(n2,1:n) = rst%A(n1,1:n) / tau

    rst%A(1:n,n1) = beta * ki * b(:,1)
    rst%A(n1,n1) = -beta * ki * d(1,1)
    rst%A(n2,n1) = rst%A(n1,n1) / tau

    rst%A(1:n,n2) = -(beta * kd / tau) * b(:,1)
    rst%A(n1,n2) = beta * kd * d(1,1) / tau
    rst%A(n2,n2) = -1.0d0 / tau + beta * kd * d(1,1) / tau**2

    rst%B(1:n,1) = ab * b(:,1)
    rst%B(n1,1) = 1.0d0 - ab * d(1,1)
    rst%B(n2,1) = rst%B(n1,1) / tau

    rst%C(1,1:n) = c(1,:) - ab * dc(1,:)
    rst%C(1,n1) = beta * ki * d(1,1)
    rst%C(1,n2) = -(beta * kd / tau) * d(1,1)

    rst%D = ab * d
end function

! ------------------------------------------------------------------------------
pure function ss_init_pid_plant(kp, ki, kd, tau, plant) result(rst)
    !! Creates the closed-loop PID model for a plant given as a state-space
    !! model.  See `ss_init_pid` for the formulation and error conditions.
    real(real64), intent(in) :: kp
        !! The proportional gain.
    real(real64), intent(in) :: ki
        !! The integral gain.
    real(real64), intent(in) :: kd
        !! The derivative gain.
    real(real64), intent(in) :: tau
        !! The derivative filter time constant, which must be positive.
    class(state_space), intent(in) :: plant
        !! The single-input, single-output plant.
    type(state_space) :: rst
        !! The resulting closed-loop model.

    call validate_state_space(plant)
    rst = ss_init_pid(kp, ki, kd, tau, plant%A, plant%B, plant%C, plant%D)
end function

! ------------------------------------------------------------------------------
pure function ss_eval_deriv(this, u, x) result(rst)
    !! Evaluates \( \dot{x} = A x + B u \).
    class(state_space), intent(in) :: this
        !! The model.
    real(real64), intent(in), dimension(:) :: u
        !! The M-element input array.
    real(real64), intent(in), dimension(:) :: x
        !! The N-element state array.
    real(real64), allocatable, dimension(:) :: rst
        !! The N-element state derivative.

    call validate_state_space(this)
    if (size(u) /= size(this%B, 2) .or. size(x) /= size(this%A, 1)) &
        error stop "Input or state array size is incorrect."
    rst = matmul(this%A, x) + matmul(this%B, u)
end function

! ------------------------------------------------------------------------------
pure function ss_eval_output(this, u, x) result(rst)
    !! Evaluates \( y = C x + D u \).
    class(state_space), intent(in) :: this
        !! The model.
    real(real64), intent(in), dimension(:) :: u
        !! The M-element input array.
    real(real64), intent(in), dimension(:) :: x
        !! The N-element state array.
    real(real64), allocatable, dimension(:) :: rst
        !! The P-element output array.

    call validate_state_space(this)
    if (size(u) /= size(this%D, 2) .or. size(x) /= size(this%C, 2)) &
        error stop "Input or state array size is incorrect."
    rst = matmul(this%C, x) + matmul(this%D, u)
end function

! ------------------------------------------------------------------------------
pure function ss_poles(this) result(rst)
    !! Computes the poles of the model, which are the eigenvalues of \(A\).
    class(state_space), intent(in) :: this
        !! The model.
    complex(real64), allocatable, dimension(:) :: rst
        !! The poles.

    call validate_state_space(this)
    if (size(this%A, 1) == 0) then
        allocate(rst(0))
        return
    end if
    call eigen(this%A, rst)
end function

! ------------------------------------------------------------------------------
pure function ss_zeros(this) result(rst)
    !! Computes the finite invariant zeros of the model, which are the values
    !! of \(s\) at which the Rosenbrock system matrix
    !! $$ \mathcal{R}(s)=\begin{bmatrix}sI-A&-B\\C&D\end{bmatrix} $$
    !! loses rank.  Calls `error stop` unless the model has the same number of
    !! inputs and outputs.
    class(state_space), intent(in) :: this
        !! The model.
    complex(real64), allocatable, dimension(:) :: rst
        !! The zeros.

    integer :: i, n, m, nz
    real(real64), allocatable, dimension(:,:) :: az, bz

    call validate_state_space(this)
    n = size(this%A, 1)
    m = size(this%B, 2)
    if (size(this%C, 1) /= m) &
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
pure function ss_transfer_s(this, s) result(rst)
    !! Evaluates \( H(s)=C(sI-A)^{-1}B+D \).  Calls `error stop` if \(s\) is
    !! a pole of the model.
    class(state_space), intent(in) :: this
        !! The model.
    complex(real64), intent(in) :: s
        !! The Laplace variable.
    complex(real64), allocatable, dimension(:,:) :: rst
        !! The P-by-M transfer matrix.

    integer :: j, n
    logical :: ok
    complex(real64), allocatable, dimension(:,:) :: lhs, rhs, x

    call validate_state_space(this)
    n = size(this%A, 1)
    lhs = cmplx(-this%A, 0.0d0, real64)
    do j = 1, n
        lhs(j,j) = lhs(j,j) + s
    end do
    rhs = cmplx(this%B, 0.0d0, real64)
    call solve_linear(lhs, rhs, x, ok)
    if (.not.ok) &
        error stop "The transfer matrix is singular at the requested value."
    rst = matmul(this%C, x) + this%D
end function

! ------------------------------------------------------------------------------
pure function ss_transfer_omega(this, omega) result(rst)
    !! Evaluates the transfer matrix on the imaginary axis, \(s=j\omega\).
    class(state_space), intent(in) :: this
        !! The model.
    real(real64), intent(in) :: omega
        !! The angular frequency, in rad/s.
    complex(real64), allocatable, dimension(:,:) :: rst
        !! The P-by-M transfer matrix.

    rst = ss_transfer_s(this, cmplx(0.0d0, omega, real64))
end function

! ------------------------------------------------------------------------------
pure function ss_transfer_s_array(this, s) result(rst)
    !! Evaluates the transfer matrix at each value in `s`.  For more than two
    !! values, \(A\) is reduced to Hessenberg form once so that each value
    !! costs \(O(N^2)\) rather than \(O(N^3)\) operations.  Calls `error stop`
    !! if a value is a pole of the model.
    class(state_space), intent(in) :: this
        !! The model.
    complex(real64), intent(in), dimension(:) :: s
        !! The values of the Laplace variable.
    complex(real64), allocatable, dimension(:,:,:) :: rst
        !! The P-by-M-by-size(s) transfer matrices.

    integer :: i, n, m
    logical :: ok
    real(real64), allocatable, dimension(:,:) :: h, bh, ch
    complex(real64), allocatable, dimension(:,:) :: work, x

    call validate_state_space(this)
    n = size(this%A, 1)
    m = size(this%B, 2)
    allocate(rst(size(this%C, 1), m, size(s)))

    ! The reduction does not pay for itself for one or two values
    if (size(s) <= 2 .or. n < 2) then
        do i = 1, size(s)
            rst(:,:,i) = ss_transfer_s(this, s(i))
        end do
        return
    end if

    if (.not.all(ieee_is_finite(this%A))) &
        error stop "The state matrix must be finite."
    call hessenberg_form(this%A, this%B, this%C, h, bh, ch)
    allocate(work(n, n), x(n, m))
    do i = 1, size(s)
        call solve_shifted_hessenberg(h, s(i), bh, work, x, ok)
        if (.not.ok) &
            error stop "The transfer matrix is singular at the requested value."
        rst(:,:,i) = matmul(ch, x) + this%D
    end do
end function

! ------------------------------------------------------------------------------
pure function ss_transfer_omega_array(this, omega) result(rst)
    !! Evaluates the transfer matrix at each angular frequency in `omega`.
    class(state_space), intent(in) :: this
        !! The model.
    real(real64), intent(in), dimension(:) :: omega
        !! The angular frequencies, in rad/s.
    complex(real64), allocatable, dimension(:,:,:) :: rst
        !! The P-by-M-by-size(omega) transfer matrices.

    rst = ss_transfer_s_array(this, cmplx(0.0d0, omega, real64))
end function

! ------------------------------------------------------------------------------
pure function ss_to_tf(this) result(rst)
    !! Converts a single-input, single-output model into a transfer function.
    !! The denominator is the characteristic polynomial of \(A\), and the
    !! numerator is formed from the Faddeev-LeVerrier expansion of
    !! \(\text{adj}(sI-A)\).  Calls `error stop` if the model is not SISO.
    class(state_space), intent(in) :: this
        !! The model.
    type(transfer_function) :: rst
        !! The resulting transfer function.

    integer :: i, n
    real(real64), allocatable, dimension(:) :: den, markov, num, x

    call validate_state_space(this)
    n = size(this%A, 1)
    call resolvent_coefficients(this%A, this%B, this%C, den, markov)
    ! den and markov are ordered from the highest power of s
    x = den(n + 1:1:-1)
    num = this%D(1,1) * x
    do i = 1, n
        num(i) = num(i) + markov(n + 1 - i)
    end do
    rst = transfer_function(num, x)
end function

! ******************************************************************************
! TRANSFER FUNCTION
! ------------------------------------------------------------------------------
pure function tf_init(numerator, denominator) result(rst)
    !! Creates a transfer function.  Calls `error stop` if either coefficient
    !! array is empty.
    real(real64), intent(in), dimension(:) :: numerator
        !! The numerator coefficients in ascending powers of \(s\).
    real(real64), intent(in), dimension(:) :: denominator
        !! The denominator coefficients in ascending powers of \(s\).
    type(transfer_function) :: rst
        !! The resulting transfer function.

    if (size(numerator) < 1 .or. size(denominator) < 1) &
        error stop "Transfer function coefficient arrays cannot be empty."
    rst%numerator = numerator
    rst%denominator = denominator
end function

! ------------------------------------------------------------------------------
pure elemental function tf_eval_s(this, s) result(rst)
    !! Evaluates the transfer function at \(s\).  Calls `error stop` if the
    !! denominator is zero at \(s\).
    class(transfer_function), intent(in) :: this
        !! The transfer function.
    complex(real64), intent(in) :: s
        !! The Laplace variable.
    complex(real64) :: rst
        !! The value of the transfer function.

    complex(real64) :: den

    den = polynomial_evaluate(this%denominator, s)
    if (den == (0.0d0, 0.0d0)) &
        error stop "The transfer function is singular at the requested value."
    rst = polynomial_evaluate(this%numerator, s) / den
end function

! ------------------------------------------------------------------------------
pure elemental function tf_eval_omega(this, omega) result(rst)
    !! Evaluates the transfer function at \(s=j\omega\).
    class(transfer_function), intent(in) :: this
        !! The transfer function.
    real(real64), intent(in) :: omega
        !! The angular frequency, in rad/s.
    complex(real64) :: rst
        !! The value of the transfer function.

    rst = tf_eval_s(this, cmplx(0.0d0, omega, real64))
end function

! ------------------------------------------------------------------------------
pure function tf_poles(this) result(rst)
    !! Computes the poles, which are the roots of the denominator.
    class(transfer_function), intent(in) :: this
        !! The transfer function.
    complex(real64), allocatable, dimension(:) :: rst
        !! The poles.

    rst = polynomial_roots(this%denominator)
end function

! ------------------------------------------------------------------------------
pure function tf_zeros(this) result(rst)
    !! Computes the zeros, which are the roots of the numerator.
    class(transfer_function), intent(in) :: this
        !! The transfer function.
    complex(real64), allocatable, dimension(:) :: rst
        !! The zeros.

    rst = polynomial_roots(this%numerator)
end function

! ------------------------------------------------------------------------------
pure function tf_to_ccf(this) result(rst)
    !! Converts a proper transfer function into
    !! <a href="https://en.wikipedia.org/wiki/State-space_representation">
    !! controllable canonical form</a>.  Calls `error stop` if the denominator
    !! is zero or the transfer function is improper.
    class(transfer_function), intent(in) :: this
        !! The transfer function.
    type(state_space) :: rst
        !! The resulting model.

    integer :: i, order, norder
    real(real64) :: a

    call check_proper(this, order, norder)
    a = this%denominator(order + 1)
    allocate(rst%A(order, order), rst%B(order, 1), rst%C(1, order), &
        rst%D(1, 1), source = 0.0d0)
    if (norder == order) rst%D(1,1) = this%numerator(order + 1) / a
    if (order == 0) return
    do i = 1, order
        rst%A(order,i) = -this%denominator(i) / a
    end do
    do i = 1, order - 1
        rst%A(i,i+1) = 1.0d0
    end do
    rst%B(order,1) = 1.0d0
    do i = 1, order
        rst%C(1,i) = -rst%D(1,1) * this%denominator(i)
        if (i <= norder + 1) rst%C(1,i) = rst%C(1,i) + this%numerator(i)
        rst%C(1,i) = rst%C(1,i) / a
    end do
end function

! ------------------------------------------------------------------------------
pure function tf_to_ocf(this) result(rst)
    !! Converts a proper transfer function into
    !! <a href="https://en.wikipedia.org/wiki/State-space_representation">
    !! observable canonical form</a>, the dual of the controllable canonical
    !! form.  Calls `error stop` if the denominator is zero or the transfer
    !! function is improper.
    class(transfer_function), intent(in) :: this
        !! The transfer function.
    type(state_space) :: rst
        !! The resulting model.

    type(state_space) :: ccf

    ccf = tf_to_ccf(this)
    rst%A = transpose(ccf%A)
    rst%B = transpose(ccf%C)
    rst%C = transpose(ccf%B)
    rst%D = ccf%D
end function

! ------------------------------------------------------------------------------
pure subroutine check_proper(this, order, norder)
    !! Determines the polynomial orders, ignoring trailing zero coefficients.
    class(transfer_function), intent(in) :: this
        !! The transfer function.
    integer, intent(out) :: order
        !! The denominator order.
    integer, intent(out) :: norder
        !! The numerator order.

    if (all(this%denominator == 0.0d0)) &
        error stop "The transfer function denominator is zero."
    order = polynomial_degree(this%denominator)
    norder = polynomial_degree(this%numerator)
    if (norder > order) &
        error stop "The transfer function is improper."
end subroutine

! ******************************************************************************
! OPERATORS
! ------------------------------------------------------------------------------
pure function tf_tf_multiply(x, y) result(rst)
    !! Multiplies two transfer functions.
    class(transfer_function), intent(in) :: x
        !! The left-hand-side argument.
    class(transfer_function), intent(in) :: y
        !! The right-hand-side argument.
    type(transfer_function) :: rst
        !! The product.

    rst%numerator = polynomial_multiply(x%numerator, y%numerator)
    rst%denominator = polynomial_multiply(x%denominator, y%denominator)
end function

! ------------------------------------------------------------------------------
pure function poly_tf_multiply(x, y) result(rst)
    !! Multiplies a polynomial and a transfer function.
    real(real64), intent(in), dimension(:) :: x
        !! The polynomial coefficients in ascending powers of \(s\).
    class(transfer_function), intent(in) :: y
        !! The transfer function.
    type(transfer_function) :: rst
        !! The product.

    rst%numerator = polynomial_multiply(x, y%numerator)
    rst%denominator = y%denominator
end function

! ------------------------------------------------------------------------------
pure function tf_poly_multiply(x, y) result(rst)
    !! Multiplies a transfer function and a polynomial.
    class(transfer_function), intent(in) :: x
        !! The transfer function.
    real(real64), intent(in), dimension(:) :: y
        !! The polynomial coefficients in ascending powers of \(s\).
    type(transfer_function) :: rst
        !! The product.

    rst = poly_tf_multiply(y, x)
end function

! ------------------------------------------------------------------------------
pure function tf_scalar_multiply(x, y) result(rst)
    !! Multiplies a transfer function by a scalar.
    class(transfer_function), intent(in) :: x
        !! The transfer function.
    real(real64), intent(in) :: y
        !! The scalar.
    type(transfer_function) :: rst
        !! The product.

    rst%numerator = y * x%numerator
    rst%denominator = x%denominator
end function

! ------------------------------------------------------------------------------
pure function scalar_tf_multiply(x, y) result(rst)
    !! Multiplies a scalar by a transfer function.
    real(real64), intent(in) :: x
        !! The scalar.
    class(transfer_function), intent(in) :: y
        !! The transfer function.
    type(transfer_function) :: rst
        !! The product.

    rst = tf_scalar_multiply(y, x)
end function

! ******************************************************************************
! LTI SOLVER
! ------------------------------------------------------------------------------
function lti_solve(mdl, u, t, ic, solver, args) result(rst)
    !! Integrates a state-space model in time.  Calls `error stop` if the
    !! model is inconsistent or `ic` does not match the state count.
    class(state_space), intent(in), target :: mdl
        !! The model.
    procedure(ss_excitation), pointer, intent(in) :: u
        !! The routine used to compute the excitation vector.
    real(real64), intent(in), dimension(:) :: t
        !! The times at which to compute the solution, with at least 2 values.
        !! If exactly 2 values are given, every integration step between them
        !! is returned; otherwise the solution is returned at the given times.
    real(real64), intent(in), dimension(:) :: ic
        !! The N-element initial state.
    class(ode_integrator), intent(inout), optional, target :: solver
        !! The integrator.  The default is a 4th/5th order Runge-Kutta
        !! method.
    class(*), intent(in), optional :: args
        !! Arguments passed to the excitation routine.
    real(real64), allocatable, dimension(:,:) :: rst
        !! The solution times in the first column followed by one column per
        !! output.

    integer :: i, npts, ninputs, noutputs
    real(real64), allocatable, dimension(:) :: uv
    real(real64), allocatable, dimension(:,:) :: sol
    type(argument_container) :: container
    class(ode_integrator), pointer :: integrator
    type(runge_kutta_45), target :: default_integrator
    type(ode_container) :: ode_model

    call validate_state_space(mdl)
    if (size(mdl%A, 1) < 1) error stop "The model has no states to integrate."
    if (size(ic) /= size(mdl%A, 1)) &
        error stop "The initial condition size is incorrect."
    if (size(t) < 2) error stop "At least two time values are required."

    container%excitation => u
    container%model => mdl
    if (present(args)) allocate(container%user_args, source = args)
    ninputs = size(mdl%B, 2)
    noutputs = size(mdl%C, 1)

    if (present(solver)) then
        integrator => solver
    else
        integrator => default_integrator
    end if
    ode_model%fcn => lti_equations
    call integrator%solve(ode_model, t, ic, args = container)

    sol = integrator%get_solution()
    npts = size(sol, 1)
    allocate(rst(npts, noutputs + 1), uv(ninputs))
    do i = 1, npts
        call u(sol(i,1), uv, args = args)
        rst(i,1) = sol(i,1)
        rst(i,2:) = mdl%evaluate_output(uv, sol(i,2:))
    end do
end function

! ------------------------------------------------------------------------------
subroutine lti_equations(t, x, dxdt, args)
    !! The ODE right-hand side used by `lti_solve`.
    real(real64), intent(in) :: t
        !! The time.
    real(real64), intent(in), dimension(:) :: x
        !! The state.
    real(real64), intent(out), dimension(:) :: dxdt
        !! The state derivative, NaN if `args` has the wrong type.
    class(*), intent(in), optional :: args
        !! The `argument_container`.

    real(real64), allocatable, dimension(:) :: u

    select type (args)
    class is (argument_container)
        allocate(u(size(args%model%B, 2)), source = 0.0d0)
        if (allocated(args%user_args)) then
            call args%excitation(t, u, args = args%user_args)
        else
            call args%excitation(t, u)
        end if
        dxdt = args%model%evaluate_derivatives(u, x)
    class default
        dxdt = ieee_value(0.0d0, ieee_quiet_nan)
    end select
end subroutine

! ------------------------------------------------------------------------------
end module
