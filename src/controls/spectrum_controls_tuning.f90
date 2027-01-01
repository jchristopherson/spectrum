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
module spectrum_controls_tuning
    !! Provides integral state feedback control of state-space plants, along
    !! with gain optimization that minimizes the integral squared error of the
    !! closed-loop step response.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_value, ieee_positive_inf, ieee_is_finite
    use spectrum_controls_core, only : solve_linear
    use spectrum_controls_core, only : schur_factor
    use spectrum_controls_core, only : solve_gramian
    use spectrum_controls, only : state_space
    use spectrum_discrete_controls, only : discrete_state_space
    implicit none
    private
    public :: integral_state_feedback_controller
    public :: controller_optimizer

    real(real64), parameter :: SPCTRM_ARMIJO_FACTOR = 1.0d-4
        !! The sufficient decrease factor of the line search.
    integer, parameter :: SPCTRM_MAX_BACKTRACKS = 50
        !! The maximum number of trial steps per line search.

! ------------------------------------------------------------------------------
    type plant_data
        !! A copy of a plant used internally by the tuning routines.  A zero
        !! sample time denotes a continuous-time plant.
        real(real64), allocatable, dimension(:,:) :: A
            !! The N-by-N state matrix.
        real(real64), allocatable, dimension(:,:) :: B
            !! The N-by-M input matrix.
        real(real64), allocatable, dimension(:,:) :: C
            !! The P-by-N output matrix.
        real(real64), allocatable, dimension(:,:) :: D
            !! The P-by-M feedthrough matrix.
        real(real64) :: sample_time = 0.0d0
            !! The sample time, or zero for continuous-time plants.
    end type

! ------------------------------------------------------------------------------
    type loop_data
        !! Closed-loop quantities shared between the cost and gradient
        !! evaluations.
        real(real64), allocatable, dimension(:,:) :: acl
            !! The closed-loop dynamics matrix.
        real(real64), allocatable, dimension(:,:) :: shifted
            !! \(A_{cl} - \delta I\).
        real(real64), allocatable, dimension(:,:) :: ce
            !! The error output matrix, \(C_e\).
        real(real64), allocatable, dimension(:,:) :: h
            !! The control rate output matrix, allocated if weighted.
        real(real64), allocatable, dimension(:,:) :: z
            !! The negated steady-state augmented state.
        real(real64), allocatable, dimension(:,:) :: p
            !! The gramian, \(P\).
        real(real64), allocatable, dimension(:,:) :: t
            !! The quasi-triangular Schur factor of \(A_{cl}\).
        real(real64), allocatable, dimension(:,:) :: u
            !! The orthogonal Schur factor of \(A_{cl}\).
        real(real64), allocatable, dimension(:) :: d
            !! The balancing diagonal of \(A_{cl}\).
    end type

! ------------------------------------------------------------------------------
    type integral_state_feedback_controller
        !! Defines a state feedback controller with integral action of the
        !! form
        !! $$ u = -Kx - K_i \xi, \qquad \dot{\xi} = y - r $$
        !! where \(K\) is the M-by-N state gain, \(K_i\) is the M-by-P integral
        !! gain, \(r\) is the reference, and \(\xi\) is the integral of the
        !! tracking error.
        real(real64), allocatable, dimension(:,:) :: K
            !! The M-by-N state feedback gain matrix.
        real(real64), allocatable, dimension(:,:) :: Ki
            !! The M-by-P integral gain matrix.
    contains
        generic, public :: is_stable => is_stable_continuous, &
            is_stable_discrete
        generic, public :: integral_squared_error => ise_continuous, &
            ise_discrete
        procedure, private :: is_stable_continuous
        procedure, private :: is_stable_discrete
        procedure, private :: ise_continuous
        procedure, private :: ise_discrete
        procedure, public :: apply_to_state_space_plant => &
            isfc_apply_to_ss_plant
        procedure, public :: apply_to_discrete_state_space_plant => &
            isfc_apply_to_dss_plant
    end type

    interface integral_state_feedback_controller
        module procedure :: isfc_init
    end interface

! ------------------------------------------------------------------------------
    type controller_optimizer
        !! Defines the settings used to optimize the gains of an
        !! `integral_state_feedback_controller` by minimizing the integral
        !! squared error of the closed-loop response to a unit step in every
        !! reference channel, plus an optional penalty on the control rate.
        !! A BFGS method with an analytic (adjoint) gradient is employed.
        real(real64) :: tolerance = 1.0d-10
            !! The convergence tolerance, applied to the largest gradient
            !! component relative to the cost and to the relative step size.
        integer :: max_evaluations = 1000
            !! The maximum number of cost function evaluations.
        real(real64) :: control_weight = 0.0d0
            !! The non-negative weight applied to the control effort, measured
            !! as the integral of the squared rate of change of the control
            !! input (the first difference for discrete systems).  A value of
            !! zero minimizes the integral squared error alone.
    contains
        generic, public :: optimize => optimize_continuous, optimize_discrete
        procedure, private :: optimize_continuous
        procedure, private :: optimize_discrete
    end type

contains
! ******************************************************************************
! CONTROLLER PROCEDURES
! ------------------------------------------------------------------------------
pure function isfc_init(k, ki) result(rst)
    !! Creates an integral state feedback controller.  Calls `error stop` if
    !! the gain matrices have different row counts.
    real(real64), intent(in), dimension(:,:) :: k
        !! The M-by-N state feedback gain matrix.
    real(real64), intent(in), dimension(:,:) :: ki
        !! The M-by-P integral gain matrix.
    type(integral_state_feedback_controller) :: rst
        !! The controller.

    if (size(k, 1) /= size(ki, 1)) &
        error stop "The gain matrices must have the same number of rows."
    rst%K = k
    rst%Ki = ki
end function

! ------------------------------------------------------------------------------
pure function is_stable_continuous(this, plant) result(rst)
    !! Determines if the closed loop with a continuous-time plant is stable.
    class(integral_state_feedback_controller), intent(in) :: this
        !! The controller.
    type(state_space), intent(in) :: plant
        !! The continuous-time plant.
    logical :: rst
        !! True if all closed-loop eigenvalues are in the open left half
        !! plane.

    type(plant_data) :: pd

    pd = plant_from_continuous(plant)
    call check_gain_dimensions(pd, this%K, this%Ki)
    rst = is_stable_loop(closed_loop_matrix(pd, gain_matrix(this%K, this%Ki)), &
        pd%sample_time)
end function

! ------------------------------------------------------------------------------
pure function is_stable_discrete(this, plant) result(rst)
    !! Determines if the closed loop with a discrete-time plant is stable.
    class(integral_state_feedback_controller), intent(in) :: this
        !! The controller.
    type(discrete_state_space), intent(in) :: plant
        !! The discrete-time plant.
    logical :: rst
        !! True if all closed-loop eigenvalues are inside the unit circle.

    type(plant_data) :: pd

    pd = plant_from_discrete(plant)
    call check_gain_dimensions(pd, this%K, this%Ki)
    rst = is_stable_loop(closed_loop_matrix(pd, gain_matrix(this%K, this%Ki)), &
        pd%sample_time)
end function

! ------------------------------------------------------------------------------
pure function ise_continuous(this, plant) result(rst)
    !! Computes the integral squared error of the closed-loop response to a
    !! unit step in every reference channel for a continuous-time plant.
    class(integral_state_feedback_controller), intent(in) :: this
        !! The controller.
    type(state_space), intent(in) :: plant
        !! The continuous-time plant.
    real(real64) :: rst
        !! The integral squared error, or positive infinity if unstable.

    type(plant_data) :: pd
    type(loop_data) :: state

    pd = plant_from_continuous(plant)
    call check_gain_dimensions(pd, this%K, this%Ki)
    call evaluate_cost(pd, gain_matrix(this%K, this%Ki), 0.0d0, rst, state)
end function

! ------------------------------------------------------------------------------
pure function ise_discrete(this, plant) result(rst)
    !! Computes the integral squared error of the closed-loop response to a
    !! unit step in every reference channel for a discrete-time plant.  The
    !! sum of squared errors is scaled by the sample time to approximate the
    !! continuous-time integral.
    class(integral_state_feedback_controller), intent(in) :: this
        !! The controller.
    type(discrete_state_space), intent(in) :: plant
        !! The discrete-time plant.
    real(real64) :: rst
        !! The integral squared error, or positive infinity if unstable.

    type(plant_data) :: pd
    type(loop_data) :: state

    pd = plant_from_discrete(plant)
    call check_gain_dimensions(pd, this%K, this%Ki)
    call evaluate_cost(pd, gain_matrix(this%K, this%Ki), 0.0d0, rst, state)
end function

! ------------------------------------------------------------------------------
pure function isfc_apply_to_ss_plant(this, plant) result(rst)
    !! Applies the controller to a continuous-time plant, returning the closed
    !! loop with the augmented state \([x^T\ \xi^T]^T\).  The inputs are the
    !! P references, and the outputs are the M control inputs followed by the
    !! P plant outputs.  Calls `error stop` for inconsistent dimensions.
    class(integral_state_feedback_controller), intent(in) :: this
        !! The controller.
    class(state_space), intent(in) :: plant
        !! The plant.
    type(state_space) :: rst
        !! The closed-loop model.

    integer :: i, m, n, p
    real(real64), allocatable, dimension(:,:) :: a, b, c, d
    type(plant_data) :: pd

    pd%A = plant%A
    pd%B = plant%B
    pd%C = plant%C
    pd%D = plant%D
    call check_gain_dimensions(pd, this%K, this%Ki)
    n = size(plant%A, 1)
    m = size(this%K, 1)
    p = size(this%Ki, 2)

    a = closed_loop_matrix(pd, gain_matrix(this%K, this%Ki))
    allocate(b(n + p, p), d(m + p, p), source = 0.0d0)
    do i = 1, p
        b(n + i, i) = -1.0d0
    end do
    c = closed_loop_output(pd, this%K, this%Ki)
    rst = state_space(a, b, c, d)
end function

! ------------------------------------------------------------------------------
pure function isfc_apply_to_dss_plant(this, plant) result(rst)
    !! Applies the controller to a discrete-time plant.  The integrator is
    !! updated as \(\xi_{k+1} = \xi_k + T_s(y_k - r_k)\), and the inputs,
    !! outputs, and augmented state match `apply_to_state_space_plant`.
    class(integral_state_feedback_controller), intent(in) :: this
        !! The controller.
    class(discrete_state_space), intent(in) :: plant
        !! The plant.
    type(discrete_state_space) :: rst
        !! The closed-loop model.

    integer :: i, m, n, p
    real(real64), allocatable, dimension(:,:) :: a, b, c, d
    type(plant_data) :: pd

    pd%A = plant%A
    pd%B = plant%B
    pd%C = plant%C
    pd%D = plant%D
    pd%sample_time = plant%sample_time
    call check_gain_dimensions(pd, this%K, this%Ki)
    n = size(plant%A, 1)
    m = size(this%K, 1)
    p = size(this%Ki, 2)

    a = closed_loop_matrix(pd, gain_matrix(this%K, this%Ki))
    allocate(b(n + p, p), d(m + p, p), source = 0.0d0)
    do i = 1, p
        b(n + i, i) = -plant%sample_time
    end do
    c = closed_loop_output(pd, this%K, this%Ki)
    rst = discrete_state_space(a, b, c, d, plant%sample_time)
end function

! ******************************************************************************
! OPTIMIZER PROCEDURES
! ------------------------------------------------------------------------------
subroutine optimize_continuous(this, plant, controller, fout, converged)
    !! Optimizes the controller gains for a continuous-time plant.  Calls
    !! `error stop` if the initial controller is not stabilizing or the
    !! settings are invalid.
    class(controller_optimizer), intent(in) :: this
        !! The optimizer settings.
    type(state_space), intent(in) :: plant
        !! The continuous-time plant.
    type(integral_state_feedback_controller), intent(inout) :: controller
        !! On input, the initial gains; on output, the optimized gains.
    real(real64), intent(out), optional :: fout
        !! The optimized cost: the integral squared error plus the weighted
        !! control rate.
    logical, intent(out), optional :: converged
        !! True if the tolerance was satisfied within the evaluation limit.

    call run_optimizer(this, plant_from_continuous(plant), controller, fout, &
        converged)
end subroutine

! ------------------------------------------------------------------------------
subroutine optimize_discrete(this, plant, controller, fout, converged)
    !! Optimizes the controller gains for a discrete-time plant.  Calls
    !! `error stop` if the initial controller is not stabilizing or the
    !! settings are invalid.
    class(controller_optimizer), intent(in) :: this
        !! The optimizer settings.
    type(discrete_state_space), intent(in) :: plant
        !! The discrete-time plant.
    type(integral_state_feedback_controller), intent(inout) :: controller
        !! On input, the initial gains; on output, the optimized gains.
    real(real64), intent(out), optional :: fout
        !! The optimized cost: the integral squared error plus the weighted
        !! control rate.
    logical, intent(out), optional :: converged
        !! True if the tolerance was satisfied within the evaluation limit.

    call run_optimizer(this, plant_from_discrete(plant), controller, fout, &
        converged)
end subroutine

! ------------------------------------------------------------------------------
subroutine run_optimizer(this, plant, controller, fout, converged)
    !! Minimizes the cost with respect to the gains using BFGS with a
    !! backtracking (Armijo) line search.  Destabilizing trial gains have an
    !! infinite cost and are therefore rejected by the line search.
    class(controller_optimizer), intent(in) :: this
        !! The optimizer settings.
    type(plant_data), intent(in) :: plant
        !! The plant.
    type(integral_state_feedback_controller), intent(inout) :: controller
        !! The controller.
    real(real64), intent(out), optional :: fout
        !! The optimized cost.
    logical, intent(out), optional :: converged
        !! The convergence flag.

    integer :: i, neval, nx, nback
    logical :: done, identity, accepted
    real(real64) :: f, ft, slope, alpha, alpha_new, ys
    real(real64), allocatable, dimension(:) :: x, xt, g, gt, dir, s, y, hy
    real(real64), allocatable, dimension(:,:) :: h
    type(loop_data) :: state

    if (this%control_weight < 0.0d0) &
        error stop "The control weight must not be negative."
    if (this%tolerance <= 0.0d0 .or. this%max_evaluations < 1) &
        error stop "The optimizer settings are invalid."
    call check_gain_dimensions(plant, controller%K, controller%Ki)

    x = reshape(gain_matrix(controller%K, controller%Ki), &
        [size(controller%K) + size(controller%Ki)])
    nx = size(x)
    call objective(x, f)
    if (ieee_is_finite(f)) call objective_gradient(x, g, f)
    if (.not.ieee_is_finite(f)) &
        error stop "The initial controller must stabilize the plant."
    neval = 1

    allocate(h(nx, nx))
    call reset_inverse_hessian()
    done = .false.
    do
        if (maxval(abs(g)) <= this%tolerance * max(1.0d0, abs(f))) then
            done = .true.
            exit
        end if
        if (neval >= this%max_evaluations) exit

        dir = -matmul(h, g)
        slope = dot_product(g, dir)
        if (slope >= 0.0d0) then
            call reset_inverse_hessian()
            dir = -g
            slope = -dot_product(g, g)
        end if

        alpha = 1.0d0
        if (identity) alpha = min(1.0d0, 1.0d0 / maxval(abs(dir)))
        do nback = 1, SPCTRM_MAX_BACKTRACKS
            xt = x + alpha * dir
            call objective(xt, ft)
            neval = neval + 1
            accepted = ft <= f + SPCTRM_ARMIJO_FACTOR * alpha * slope
            ! The gradient is only needed for an accepted step
            if (accepted) then
                call objective_gradient(xt, gt, ft)
                accepted = ieee_is_finite(ft)
            end if
            if (accepted) exit
            if (neval >= this%max_evaluations) exit
            alpha_new = 0.5d0 * alpha
            if (ieee_is_finite(ft)) alpha_new = -slope * alpha**2 / &
                (2.0d0 * (ft - f - slope * alpha))
            alpha = min(0.5d0 * alpha, max(0.1d0 * alpha, alpha_new))
        end do

        if (.not.accepted) then
            if (neval >= this%max_evaluations) exit
            if (identity) then
                ! No further decrease is attainable in finite precision
                done = maxval(abs(g)) <= &
                    sqrt(this%tolerance) * max(1.0d0, abs(f))
                exit
            end if
            call reset_inverse_hessian()
            cycle
        end if

        s = xt - x
        y = gt - g
        x = xt
        f = ft
        g = gt
        if (maxval(abs(s)) <= this%tolerance * max(1.0d0, maxval(abs(x)))) then
            done = .true.
            exit
        end if

        ys = dot_product(y, s)
        if (ys > 0.0d0) then
            if (identity) then
                h = (ys / dot_product(y, y)) * h
                identity = .false.
            end if
            hy = matmul(h, y)
            do i = 1, nx
                h(:,i) = h(:,i) + &
                    ((ys + dot_product(y, hy)) / ys**2) * s * s(i) - &
                    (hy * s(i) + s * hy(i)) / ys
            end do
        end if
    end do

    call unpack_gains(x, controller%K, controller%Ki)
    if (present(fout)) fout = f
    if (present(converged)) converged = done

contains
    subroutine objective(v, cost)
        !! Evaluates the cost for the packed gains, updating `state`.
        real(real64), intent(in), dimension(:) :: v
            !! The packed gain matrix [K, Ki].
        real(real64), intent(out) :: cost
            !! The cost.

        integer :: m

        m = size(controller%K, 1)
        call evaluate_cost(plant, reshape(v, [m, size(v) / m]), &
            this%control_weight, cost, state)
    end subroutine

    subroutine objective_gradient(v, grad, cost)
        !! Evaluates the gradient at the gains last passed to `objective`.
        real(real64), intent(in), dimension(:) :: v
            !! The packed gain matrix [K, Ki].
        real(real64), intent(out), allocatable, dimension(:) :: grad
            !! The gradient.
        real(real64), intent(inout) :: cost
            !! Set to infinity if the gradient cannot be computed.

        integer :: m
        logical :: ok
        real(real64), allocatable, dimension(:,:) :: dg

        m = size(controller%K, 1)
        call evaluate_gradient(plant, reshape(v, [m, size(v) / m]), &
            this%control_weight, state, dg, ok)
        grad = reshape(dg, [size(v)])
        if (.not.ok) cost = ieee_value(cost, ieee_positive_inf)
    end subroutine

    subroutine reset_inverse_hessian()
        !! Resets the inverse Hessian estimate to the identity.
        integer :: j

        h = 0.0d0
        do j = 1, nx
            h(j,j) = 1.0d0
        end do
        identity = .true.
    end subroutine
end subroutine

! ------------------------------------------------------------------------------
pure subroutine unpack_gains(x, k, ki)
    !! Unpacks a gain vector into the gain matrices.
    real(real64), intent(in), dimension(:) :: x
        !! The packed gain matrix [K, Ki].
    real(real64), intent(inout), dimension(:,:) :: k
        !! The state feedback gain.
    real(real64), intent(inout), dimension(:,:) :: ki
        !! The integral gain.

    k = reshape(x(1:size(k)), shape(k))
    ki = reshape(x(size(k) + 1:), shape(ki))
end subroutine

! ******************************************************************************
! PLANT CONVERSION
! ------------------------------------------------------------------------------
pure function plant_from_continuous(sys) result(rst)
    !! Creates a `plant_data` object from a continuous-time model.
    type(state_space), intent(in) :: sys
        !! The model.
    type(plant_data) :: rst
        !! The plant data.

    rst%A = sys%A
    rst%B = sys%B
    rst%C = sys%C
    rst%D = sys%D
end function

! ------------------------------------------------------------------------------
pure function plant_from_discrete(sys) result(rst)
    !! Creates a `plant_data` object from a discrete-time model.  Calls
    !! `error stop` if the sample time is not positive.
    type(discrete_state_space), intent(in) :: sys
        !! The model.
    type(plant_data) :: rst
        !! The plant data.

    if (sys%sample_time <= 0.0d0) &
        error stop "The sample time must be positive."
    rst%A = sys%A
    rst%B = sys%B
    rst%C = sys%C
    rst%D = sys%D
    rst%sample_time = sys%sample_time
end function

! ------------------------------------------------------------------------------
pure subroutine check_gain_dimensions(plant, k, ki)
    !! Calls `error stop` unless the gains are consistent with the plant.
    type(plant_data), intent(in) :: plant
        !! The plant.
    real(real64), intent(in), dimension(:,:) :: k
        !! The state feedback gain.
    real(real64), intent(in), dimension(:,:) :: ki
        !! The integral gain.

    integer :: m, n, p

    m = size(plant%B, 2)
    n = size(plant%A, 1)
    p = size(plant%C, 1)
    if (any(shape(k) /= [m, n]) .or. any(shape(ki) /= [m, p])) &
        error stop "The gain dimensions are inconsistent with the plant."
end subroutine

! ******************************************************************************
! CLOSED-LOOP ANALYSIS
! ------------------------------------------------------------------------------
pure function gain_matrix(k, ki) result(rst)
    !! Concatenates the gains into \(G = [K\ K_i]\).
    real(real64), intent(in), dimension(:,:) :: k
        !! The M-by-N state feedback gain.
    real(real64), intent(in), dimension(:,:) :: ki
        !! The M-by-P integral gain.
    real(real64), allocatable, dimension(:,:) :: rst
        !! The M-by-(N+P) gain matrix.

    allocate(rst(size(k, 1), size(k, 2) + size(ki, 2)))
    rst(:,1:size(k, 2)) = k
    rst(:,size(k, 2) + 1:) = ki
end function

! ------------------------------------------------------------------------------
pure function closed_loop_matrix(plant, g) result(rst)
    !! Builds the closed-loop dynamics matrix \(A_{cl} = A_0 - B_z G\) for the
    !! augmented state \(z = [x^T\ \xi^T]^T\), where
    !! $$ A_0 = \begin{bmatrix}A&0\\hC&\delta I\end{bmatrix},\qquad
    !! B_z = \begin{bmatrix}B\\hD\end{bmatrix}, $$
    !! with \(h = T_s\), \(\delta = 1\) for discrete plants and \(h = 1\),
    !! \(\delta = 0\) for continuous plants.
    type(plant_data), intent(in) :: plant
        !! The plant.
    real(real64), intent(in), dimension(:,:) :: g
        !! The gain matrix \([K\ K_i]\).
    real(real64), allocatable, dimension(:,:) :: rst
        !! The closed-loop dynamics matrix.

    integer :: i, n, p
    real(real64) :: h
    real(real64), allocatable, dimension(:,:) :: bz

    n = size(plant%A, 1)
    p = size(plant%C, 1)
    h = 1.0d0
    if (plant%sample_time > 0.0d0) h = plant%sample_time
    allocate(rst(n + p, n + p), source = 0.0d0)
    rst(1:n,1:n) = plant%A
    rst(n + 1:,1:n) = h * plant%C
    if (plant%sample_time > 0.0d0) then
        do i = 1, p
            rst(n + i, n + i) = 1.0d0
        end do
    end if
    bz = input_matrix(plant)
    rst = rst - matmul(bz, g)
end function

! ------------------------------------------------------------------------------
pure function input_matrix(plant) result(rst)
    !! Builds the augmented input matrix \(B_z\).
    type(plant_data), intent(in) :: plant
        !! The plant.
    real(real64), allocatable, dimension(:,:) :: rst
        !! The (N+P)-by-M matrix.

    integer :: n
    real(real64) :: h

    n = size(plant%A, 1)
    h = 1.0d0
    if (plant%sample_time > 0.0d0) h = plant%sample_time
    allocate(rst(n + size(plant%C, 1), size(plant%B, 2)))
    rst(1:n,:) = plant%B
    rst(n + 1:,:) = h * plant%D
end function

! ------------------------------------------------------------------------------
pure function closed_loop_output(plant, k, ki) result(rst)
    !! Builds the closed-loop output matrix producing \([u^T\ y^T]^T\).
    type(plant_data), intent(in) :: plant
        !! The plant.
    real(real64), intent(in), dimension(:,:) :: k
        !! The state feedback gain.
    real(real64), intent(in), dimension(:,:) :: ki
        !! The integral gain.
    real(real64), allocatable, dimension(:,:) :: rst
        !! The (M+P)-by-(N+P) output matrix.

    integer :: m, n, p

    n = size(plant%A, 1)
    m = size(k, 1)
    p = size(ki, 2)
    allocate(rst(m + p, n + p))
    rst(1:m,1:n) = -k
    rst(1:m,n + 1:) = -ki
    rst(m + 1:,1:n) = plant%C - matmul(plant%D, k)
    rst(m + 1:,n + 1:) = -matmul(plant%D, ki)
end function

! ------------------------------------------------------------------------------
pure function is_stable_loop(acl, sample_time) result(rst)
    !! Determines if a closed-loop dynamics matrix is stable.
    real(real64), intent(in), dimension(:,:) :: acl
        !! The closed-loop dynamics matrix.
    real(real64), intent(in) :: sample_time
        !! The sample time, or zero for continuous-time systems.
    logical :: rst
        !! True if stable.

    logical :: ok
    real(real64), allocatable, dimension(:) :: d
    real(real64), allocatable, dimension(:,:) :: t, u
    complex(real64), allocatable, dimension(:) :: lambda

    rst = .false.
    if (.not.all(ieee_is_finite(acl))) return
    call schur_factor(acl, t, u, d, lambda, ok)
    if (ok) rst = is_stable_spectrum(lambda, sample_time)
end function

! ------------------------------------------------------------------------------
pure function is_stable_spectrum(lambda, sample_time) result(rst)
    !! Determines if a set of closed-loop eigenvalues is stable.
    complex(real64), intent(in), dimension(:) :: lambda
        !! The eigenvalues.
    real(real64), intent(in) :: sample_time
        !! The sample time, or zero for continuous-time systems.
    logical :: rst
        !! True if stable.

    if (sample_time > 0.0d0) then
        rst = all(abs(lambda) < 1.0d0)
    else
        rst = all(real(lambda) < 0.0d0)
    end if
end function

! ------------------------------------------------------------------------------
pure subroutine evaluate_cost(plant, g, weight, cost, state)
    !! Evaluates the cost \(J = z^T P z\) of the unit step response, where
    !! \(z\) is the (negated) steady-state augmented state and \(P\) the
    !! gramian with weight
    !! $$ Q = \sigma C_e^T C_e + \frac{w}{\sigma} H^T H,\quad
    !! C_e = [C\ 0] - DG,\quad H = G(A_{cl} - \delta I), $$
    !! where \(\sigma\) is the sample time (or 1 for continuous plants).  An
    !! unstable or singular closed loop yields an infinite cost.
    type(plant_data), intent(in) :: plant
        !! The plant.
    real(real64), intent(in), dimension(:,:) :: g
        !! The gain matrix \([K\ K_i]\).
    real(real64), intent(in) :: weight
        !! The control rate weight, \(w\).
    real(real64), intent(out) :: cost
        !! The cost.
    type(loop_data), intent(out) :: state
        !! Intermediate results needed by `evaluate_gradient`, complete only
        !! if the cost is finite.

    integer :: i, n, np, nz
    logical :: discrete, ok
    real(real64) :: scale
    real(real64), allocatable, dimension(:,:) :: q, rhs
    complex(real64), allocatable, dimension(:) :: lambda

    cost = ieee_value(cost, ieee_positive_inf)

    state%acl = closed_loop_matrix(plant, g)
    if (.not.all(ieee_is_finite(state%acl))) return
    call schur_factor(state%acl, state%t, state%u, state%d, lambda, ok)
    if (.not.ok) return
    if (.not.is_stable_spectrum(lambda, plant%sample_time)) return

    n = size(plant%A, 1)
    np = size(plant%C, 1)
    nz = n + np
    discrete = plant%sample_time > 0.0d0
    scale = 1.0d0
    if (discrete) scale = plant%sample_time

    ! The steady state, z = -z_ss, for a unit step in every reference
    allocate(rhs(nz, 1), source = 0.0d0)
    rhs(n + 1:, 1) = -scale
    state%shifted = state%acl
    if (discrete) then
        do i = 1, nz
            state%shifted(i,i) = state%shifted(i,i) - 1.0d0
        end do
    end if
    call solve_linear(state%shifted, rhs, state%z, ok)
    if (.not.ok) return

    state%ce = -matmul(plant%D, g)
    state%ce(:,1:n) = state%ce(:,1:n) + plant%C
    q = scale * matmul(transpose(state%ce), state%ce)
    if (weight > 0.0d0) then
        state%h = matmul(g, state%shifted)
        q = q + (weight / scale) * matmul(transpose(state%h), state%h)
    end if
    call solve_gramian(state%t, state%u, state%d, q, discrete, .false., &
        state%p, ok)
    if (.not.ok) return
    cost = dot_product(state%z(:,1), matmul(state%p, state%z(:,1)))
end subroutine

! ------------------------------------------------------------------------------
pure subroutine evaluate_gradient(plant, g, weight, state, gradient, ok)
    !! Evaluates the gradient of the cost with respect to \(G\) using the
    !! adjoint gramian \(S\) (driven by \(zz^T\)) and the adjoint state
    !! \(\lambda\).  The Schur factorization from `evaluate_cost` is reused.
    type(plant_data), intent(in) :: plant
        !! The plant.
    real(real64), intent(in), dimension(:,:) :: g
        !! The gain matrix \([K\ K_i]\).
    real(real64), intent(in) :: weight
        !! The control rate weight, \(w\).
    type(loop_data), intent(in) :: state
        !! The results of `evaluate_cost` at `g`, which must have produced a
        !! finite cost.
    real(real64), intent(out), allocatable, dimension(:,:) :: gradient
        !! The gradient with respect to `g`, zero on failure.
    logical, intent(out) :: ok
        !! False if the adjoint equations are singular.

    logical :: discrete
    real(real64) :: scale
    real(real64), allocatable, dimension(:,:) :: bz, s, lhs, lambda, ga, gce

    allocate(gradient(size(g, 1), size(g, 2)), source = 0.0d0)
    discrete = plant%sample_time > 0.0d0
    scale = 1.0d0
    if (discrete) scale = plant%sample_time

    call solve_gramian(state%t, state%u, state%d, &
        matmul(state%z, transpose(state%z)), discrete, .true., s, ok)
    if (.not.ok) return
    ! (A_cl)**T lambda = P z, or (I - A_cl)**T lambda = P z
    lhs = transpose(state%shifted)
    if (discrete) lhs = -lhs
    call solve_linear(lhs, matmul(state%p, state%z), lambda, ok)
    if (.not.ok) return

    if (discrete) then
        ga = 2.0d0 * matmul(state%p, matmul(state%acl, s)) + &
            2.0d0 * matmul(lambda, transpose(state%z))
    else
        ga = 2.0d0 * matmul(state%p, s) - &
            2.0d0 * matmul(lambda, transpose(state%z))
    end if
    gce = (2.0d0 * scale) * matmul(state%ce, s)
    if (weight > 0.0d0) &
        ga = ga + (2.0d0 * weight / scale) * &
            matmul(transpose(g), matmul(state%h, s))

    bz = input_matrix(plant)
    gradient = -matmul(transpose(bz), ga) - matmul(transpose(plant%D), gce)
    if (weight > 0.0d0) &
        gradient = gradient + (2.0d0 * weight / scale) * &
            matmul(matmul(state%h, s), transpose(state%shifted))
end subroutine

! ------------------------------------------------------------------------------
end module
