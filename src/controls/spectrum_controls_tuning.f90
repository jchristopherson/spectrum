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
    use nonlin_multi_var, only : fcnnvar, fcnnvar_helper, gradientfcn
    use nonlin_optimize, only : bfgs
    implicit none
    private
    public :: integral_state_feedback_controller
    public :: controller_optimizer

    real(real64), parameter :: SPCTRM_COST_SCALING = 1.0d4
        !! The value that the initial cost, if at least one, is scaled to for
        !! NONLIN.  The first BFGS step is the negative gradient, so this sets
        !! its length.  A large value lets the search reach lower costs for
        !! problems without a control weight, at some expense in speed of
        !! convergence for weighted problems.
    real(real64), parameter :: SPCTRM_UNSTABLE_PENALTY = &
        1.0d3 * SPCTRM_COST_SCALING
        !! The scaled cost reported to the optimizer for unusable gains.  The
        !! scaled cost of any accepted gains is much smaller.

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
    type optimizer_data
        !! The state of a gain optimization shared with the NONLIN callbacks.
        type(plant_data) :: plant
            !! The plant.
        type(loop_data) :: state
            !! Intermediate results of the cost evaluation at `x`.
        integer :: inputs = 0
            !! The number of plant inputs, M.
        integer :: evaluations = 0
            !! The number of cost function evaluations performed.
        integer :: max_evaluations = 0
            !! The maximum number of cost function evaluations.
        real(real64) :: weight = 0.0d0
            !! The control rate weight.
        real(real64) :: scale = 1.0d0
            !! The divisor applied to the cost and gradient given to NONLIN.
        real(real64), allocatable, dimension(:) :: x
            !! The packed gains of the last cost evaluation.
        real(real64) :: cost = 0.0d0
            !! The cost at `x`.
        real(real64), allocatable, dimension(:) :: best_x
            !! The packed gains of the lowest cost found.
        real(real64) :: best_cost = 0.0d0
            !! The lowest cost found.
        logical :: gradient_failed = .false.
            !! True if a gradient could not be computed.
    end type

! ------------------------------------------------------------------------------
    type optimizer_context
        !! Passes `optimizer_data` through the `intent(in)` argument of the
        !! NONLIN callbacks.
        type(optimizer_data), pointer :: data => null()
            !! The optimization state.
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
        !! The BFGS solver of the NONLIN library is employed with an analytic
        !! (adjoint) gradient.
        real(real64) :: tolerance = 1.0d-10
            !! The convergence tolerance.  Convergence requires that no
            !! component of the gradient exceed this value multiplied by the
            !! larger of one and the cost.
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
    !! Minimizes the cost with respect to the gains using the BFGS solver of
    !! the NONLIN library.  The solver is restarted from the best gains found,
    !! which resets its Hessian estimate, for as long as it reduces the cost.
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

    logical :: done
    real(real64) :: f, previous
    real(real64), allocatable, dimension(:) :: x, g
    ! The callbacks modify "data" through a pointer held by their intent(in)
    ! argument.  VOLATILE stops the optimizer from reusing stale values.
    type(optimizer_data), target, volatile :: data
    type(optimizer_context) :: context
    type(fcnnvar_helper) :: objective
    type(bfgs) :: solver
    procedure(fcnnvar), pointer :: cost_routine
    procedure(gradientfcn), pointer :: gradient_routine

    if (this%control_weight < 0.0d0) &
        error stop "The control weight must not be negative."
    if (this%tolerance <= 0.0d0 .or. this%max_evaluations < 1) &
        error stop "The optimizer settings are invalid."
    call check_gain_dimensions(plant, controller%K, controller%Ki)

    x = reshape(gain_matrix(controller%K, controller%Ki), &
        [size(controller%K) + size(controller%Ki)])

    data%plant = plant
    data%inputs = size(controller%K, 1)
    data%weight = this%control_weight
    data%max_evaluations = this%max_evaluations
    context%data => data
    call evaluate_cost(data%plant, &
        reshape(x, [data%inputs, size(x) / data%inputs]), data%weight, f, &
        data%state)
    if (.not.ieee_is_finite(f)) &
        error stop "The initial controller must stabilize the plant."
    data%x = x
    data%cost = f
    data%evaluations = 1
    data%scale = max(1.0d0, abs(f)) / SPCTRM_COST_SCALING
    data%best_x = x
    data%best_cost = f

    cost_routine => optimizer_cost
    gradient_routine => optimizer_gradient
    call objective%set_fcn(cost_routine, size(x))
    call objective%set_gradient_fcn(gradient_routine)
    call solver%set_tolerance(this%tolerance * SPCTRM_COST_SCALING)
    call solver%set_var_tolerance(this%tolerance)
    call solver%set_max_fcn_evals(this%max_evaluations)

    allocate(g(size(x)))
    do
        x = data%best_x
        call optimizer_gradient(x, g, context)
        if (data%gradient_failed) then
            done = .false.
            exit
        end if
        ! Convergence is judged here from the unscaled gradient
        done = maxval(abs(g)) * data%scale <= &
            this%tolerance * max(1.0d0, abs(data%best_cost))
        if (done .or. data%evaluations >= this%max_evaluations) exit

        previous = data%best_cost
        call solver%solve(objective, x, args = context)
        if (previous - data%best_cost <= &
            this%tolerance * max(1.0d0, abs(data%best_cost))) &
        then
            ! No further meaningful decrease is attainable
            done = maxval(abs(g)) * data%scale <= &
                sqrt(this%tolerance) * max(1.0d0, abs(data%best_cost)) .and. &
                data%evaluations < this%max_evaluations
            exit
        end if
    end do

    call unpack_gains(data%best_x, controller%K, controller%Ki)
    if (present(fout)) fout = data%best_cost
    if (present(converged)) converged = done
end subroutine

! ------------------------------------------------------------------------------
function optimizer_cost(x, args) result(f)
    !! Evaluates the cost, divided by the cost of the initial gains, for
    !! NONLIN.  Gains that cannot be used, and any request beyond the
    !! evaluation budget, return a finite penalty that the line search rejects.
    !! A finite value keeps the penalized trial in the line search model.
    real(real64), intent(in), dimension(:) :: x
        !! The packed gain matrix [K, Ki].
    class(*), intent(in), optional :: args
        !! The `optimizer_context` of the optimization.
    real(real64) :: f
        !! The scaled cost.

    real(real64) :: cost
    type(optimizer_data), pointer :: data

    f = SPCTRM_UNSTABLE_PENALTY
    if (.not.all(ieee_is_finite(x))) return
    select type (args)
    class is (optimizer_context)
        data => args%data
    class default
        return
    end select

    if (any(abs(x - data%x) > 0.0d0)) then
        if (data%evaluations >= data%max_evaluations) return
        data%evaluations = data%evaluations + 1
        call evaluate_cost(data%plant, &
            reshape(x, [data%inputs, size(x) / data%inputs]), data%weight, &
            cost, data%state)
        data%x = x
        data%cost = cost
        if (cost < data%best_cost) then
            data%best_cost = cost
            data%best_x = x
        end if
    end if
    if (ieee_is_finite(data%cost)) &
        f = min(data%cost / data%scale, SPCTRM_UNSTABLE_PENALTY)
end function

! ------------------------------------------------------------------------------
subroutine optimizer_gradient(x, g, args)
    !! Evaluates the gradient of the scaled cost for NONLIN.  The intermediate
    !! results of the last cost evaluation are reused when they apply to `x`.
    !! A gradient that cannot be computed is returned as zero, which stops the
    !! solver, and is recorded as a failure.
    real(real64), intent(in), dimension(:) :: x
        !! The packed gain matrix [K, Ki].
    real(real64), intent(out), dimension(:) :: g
        !! The gradient.
    class(*), intent(in), optional :: args
        !! The `optimizer_context` of the optimization.

    logical :: ok
    real(real64), allocatable, dimension(:,:) :: gains, dg
    type(optimizer_data), pointer :: data

    g = 0.0d0
    select type (args)
    class is (optimizer_context)
        data => args%data
    class default
        return
    end select

    gains = reshape(x, [data%inputs, size(x) / data%inputs])
    if (any(abs(x - data%x) > 0.0d0)) then
        call evaluate_cost(data%plant, gains, data%weight, data%cost, &
            data%state)
        data%x = x
    end if
    ok = ieee_is_finite(data%cost)
    if (ok) call evaluate_gradient(data%plant, gains, data%weight, &
        data%state, dg, ok)
    if (ok) then
        g = reshape(dg, [size(x)]) / data%scale
    else
        data%gradient_failed = .true.
    end if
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
