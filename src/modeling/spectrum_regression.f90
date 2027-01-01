! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
module spectrum_regression
    !! Nonlinear least-squares support for the model fitting routines: solver
    !! controls, the solver driver, and statistics describing the quality of a
    !! fit.
    use iso_fortran_env, only : int32, real64
    use ieee_arithmetic, only : ieee_is_finite, ieee_value, &
        ieee_positive_inf, ieee_quiet_nan
    use linalg, only : svd
    use nonlin, only : vecfcn_helper, vecfcn, jacobianfcn, iteration_behavior, &
        constrained_least_squares_solver, iteration_monitor, &
        least_squares_solver, equation_solver
    implicit none
    private
    public :: regression_statistics
    public :: fit_controls
    public :: iteration_behavior
    public :: calculate_regression_statistics
    public :: least_squares_model
    public :: fit_least_squares

    ! Replaces non-finite residuals so the solver rejects the trial step
    ! instead of stopping.
    real(real64), parameter :: SPCTRM_NONFINITE_RESIDUAL = 1.0d30

    ! The number of solver iterations without sufficient improvement after
    ! which the fit is considered converged.
    integer(int32), parameter :: SPCTRM_STALL_ITERATIONS = 10

    type regression_statistics
        !! Statistics describing one fitted model parameter.
        real(real64) :: standard_error
            !! The standard error of the parameter estimate.
        real(real64) :: t_statistic
            !! The parameter value divided by its standard error.
        real(real64) :: probability
            !! The two-sided p-value of the t-statistic.
        real(real64) :: confidence_interval
            !! The half-width of the confidence interval about the estimate.
    end type

    type fit_controls
        !! Settings controlling the iterative least-squares solution.
        integer(int32) :: max_evaluations = 500
            !! The maximum number of residual evaluations used by the solver,
            !! excluding those used to estimate the Jacobian.
        real(real64) :: residual_tolerance = 1.0d-8
            !! Convergence tolerance on the relative reduction of the residual.
            !! The fit also converges when the residual norm fails to decrease
            !! by this relative amount over 10 solver iterations.
        real(real64) :: solution_tolerance = 1.0d-12
            !! Convergence tolerance on the relative change of the solution.
        real(real64) :: gradient_tolerance = 1.0d-12
            !! Convergence tolerance on the scaled gradient.
        real(real64) :: finite_difference_step = 0.0d0
            !! Relative step used for finite-difference Jacobians.  A value of
            !! zero or less selects the fitting routine's default.
    end type

    type, abstract :: least_squares_model
        !! A model whose parameters are determined by least squares.
        real(real64) :: default_step = 1.4901161193847656d-8
            !! Relative finite-difference step used when the caller does not
            !! supply one.
    contains
        procedure(residual_evaluation), deferred, public :: residual
        procedure, public :: jacobian => lsm_fd_jacobian
    end type

    abstract interface
        subroutine residual_evaluation(this, p, r)
            !! Computes the weighted residual vector of a model.
            import least_squares_model, real64
            class(least_squares_model), intent(in) :: this
                !! The model.
            real(real64), intent(in), dimension(:) :: p
                !! The model parameters.
            real(real64), intent(out), dimension(:) :: r
                !! The weighted residuals.
        end subroutine
    end interface

    type fit_problem
        !! State shared with the NONLIN callbacks.  The solver works with
        !! parameters divided by scale.
        class(least_squares_model), pointer :: model => null()
        real(real64), allocatable, dimension(:) :: scale
        real(real64), allocatable, dimension(:) :: lower
        real(real64), allocatable, dimension(:) :: upper
        real(real64) :: step
        integer(int32), pointer :: evaluations => null()
        real(real64), pointer, dimension(:) :: last_p => null()
        real(real64), pointer, dimension(:) :: last_r => null()
        real(real64) :: tolerance
            !! The relative improvement required to reset the stall count.
        real(real64), pointer :: best => null()
            !! The smallest residual norm reached.
        integer(int32), pointer :: stall_count => null()
        logical, pointer :: stalled => null()
    end type

contains
! ------------------------------------------------------------------------------
subroutine fit_least_squares(model, neqn, p, lower, upper, controls, info, &
    stats, alpha, cov, residuals)
    !! Minimizes the Euclidean norm of a model's residual vector using a
    !! Levenberg-Marquardt solver, or a trust-region (dogleg) solver when
    !! bounds are supplied.  Calls error stop if the sizes
    !! are inconsistent, there are fewer equations than parameters, a lower
    !! bound exceeds the corresponding upper bound, or statistics are
    !! requested without at least one degree of freedom.
    class(least_squares_model), intent(in), target :: model
        !! The model to fit.
    integer(int32), intent(in) :: neqn
        !! The number of residuals produced by the model.
    real(real64), intent(inout), dimension(:) :: p
        !! On input, the initial parameter estimate.  On output, the fitted
        !! parameters.
    real(real64), intent(in), optional, dimension(:) :: lower
        !! Optional lower parameter bounds.
    real(real64), intent(in), optional, dimension(:) :: upper
        !! Optional upper parameter bounds.
    type(fit_controls), intent(in), optional :: controls
        !! Optional solver settings.
    type(iteration_behavior), intent(out), optional :: info
        !! Optional convergence information.  The function count includes
        !! finite-difference evaluations.
    type(regression_statistics), intent(out), optional, dimension(:) :: stats
        !! Optional statistics for each parameter.
    real(real64), intent(in), optional :: alpha
        !! Significance level for the confidence intervals.  The default is
        !! 0.05, giving 95% intervals.
    real(real64), intent(out), optional, dimension(:,:) :: cov
        !! Optional covariance matrix of the parameters, not scaled by the
        !! residual variance.
    real(real64), intent(out), optional, dimension(:) :: residuals
        !! Optional residual vector at the solution.

    ! Local Variables
    integer(int32) :: n
    ! The callbacks change these through pointers, so they must be re-read
    ! after the solver returns.
    integer(int32), target, volatile :: evaluations, stall_count
    real(real64), target, volatile :: best
    logical, target, volatile :: stalled
    real(real64), allocatable, target, dimension(:) :: last_p, last_r
    real(real64), allocatable, dimension(:) :: q, f, r
    real(real64), allocatable, dimension(:,:) :: jac, c
    type(fit_problem) :: problem
    type(fit_controls) :: opts
    type(iteration_behavior) :: ib
    type(vecfcn_helper) :: helper
    class(equation_solver), allocatable :: solver
    procedure(vecfcn), pointer :: fcn
    procedure(jacobianfcn), pointer :: jfcn
    procedure(iteration_monitor), pointer :: monitor

    ! Input Checking
    n = size(p)
    if (n < 1 .or. neqn < n) &
        error stop "fit_least_squares: fewer equations than parameters"
    if (present(lower)) then
        if (size(lower) /= n) &
            error stop "fit_least_squares: invalid lower bound size"
    end if
    if (present(upper)) then
        if (size(upper) /= n) &
            error stop "fit_least_squares: invalid upper bound size"
    end if
    if (present(lower) .and. present(upper)) then
        if (any(lower > upper)) &
            error stop "fit_least_squares: lower bound exceeds upper bound"
    end if
    if (present(stats)) then
        if (size(stats) /= n) &
            error stop "fit_least_squares: invalid statistics array size"
        if (neqn <= n) &
            error stop "fit_least_squares: statistics need more equations"
    end if
    if (present(cov)) then
        if (size(cov, 1) /= n .or. size(cov, 2) /= n) &
            error stop "fit_least_squares: invalid covariance matrix size"
    end if
    if (present(residuals)) then
        if (size(residuals) /= neqn) &
            error stop "fit_least_squares: invalid residual array size"
    end if

    ! Initialization
    if (present(controls)) opts = controls
    evaluations = 0
    problem%model => model
    problem%evaluations => evaluations
    allocate(last_p(n), source = ieee_value(0.0d0, ieee_quiet_nan))
    allocate(last_r(neqn))
    problem%last_p => last_p
    problem%last_r => last_r
    problem%step = model%default_step
    if (opts%finite_difference_step > 0.0d0) &
        problem%step = opts%finite_difference_step
    allocate(problem%lower(n), source = -huge(1.0d0))
    allocate(problem%upper(n), source = huge(1.0d0))
    if (present(lower)) problem%lower = lower
    if (present(upper)) problem%upper = upper
    p = min(max(p, problem%lower), problem%upper)
    problem%scale = abs(p)
    where (problem%scale == 0.0d0) problem%scale = 1.0d0
    q = p / problem%scale
    allocate(f(neqn), r(neqn))

    fcn => scaled_residual
    jfcn => scaled_jacobian
    call helper%set_fcn(fcn, neqn, n)
    call helper%set_jacobian(jfcn)

    ! Solve
    if (present(lower) .or. present(upper)) then
        allocate(constrained_least_squares_solver :: solver)
    else
        allocate(least_squares_solver :: solver)
    end if
    call solver%set_max_fcn_evals(opts%max_evaluations)
    call solver%set_fcn_tolerance(opts%residual_tolerance)
    call solver%set_var_tolerance(opts%solution_tolerance)
    call solver%set_gradient_tolerance(opts%gradient_tolerance)
    call solver%set_require_residual_convergence(.false.)
    select type (solver)
    type is (constrained_least_squares_solver)
        call solver%set_lower_limits( &
            scale_bound(problem%lower, problem%scale) &
        )
        call solver%set_upper_limits( &
            scale_bound(problem%upper, problem%scale) &
        )
    end select
    stall_count = 0
    best = huge(best)
    stalled = .false.
    problem%tolerance = opts%residual_tolerance
    problem%best => best
    problem%stall_count => stall_count
    problem%stalled => stalled
    monitor => detect_stall
    call solver%set_iteration_monitor(monitor)
    call solver%solve(helper, q, f, ib = ib, args = problem)
    p = min(max(q * problem%scale, problem%lower), problem%upper)
    if (stalled) then
        ib%converge_on_fcn = .true.
        ib%stopped_by_monitor = .false.
    end if

    ! Post-Processing
    if (present(stats) .or. present(cov) .or. present(residuals)) then
        call evaluate(problem, p, r)
    end if
    if (present(residuals)) residuals = r
    if (present(stats) .or. present(cov)) then
        allocate(jac(neqn, n))
        call problem%model%jacobian(p, r, problem%lower, problem%upper, &
            problem%step, jac, evaluations)
        c = covariance(jac)
        if (present(cov)) cov = c
        if (present(stats)) &
            stats = calculate_regression_statistics(r, p, c, alpha)
    end if
    if (present(info)) then
        info = ib
        info%fcn_count = evaluations
    end if

end subroutine

! ------------------------------------------------------------------------------
pure elemental function scale_bound(x, s) result(rst)
    !! Divides a bound by a positive scale factor without overflowing.
    real(real64), intent(in) :: x
        !! The bound.
    real(real64), intent(in) :: s
        !! The scale factor.
    real(real64) :: rst
        !! The scaled bound.

    if (abs(x) >= huge(x) * min(s, 1.0d0)) then
        rst = sign(huge(x), x)
    else
        rst = x / s
    end if
end function

! ------------------------------------------------------------------------------
subroutine evaluate(problem, p, r)
    !! Evaluates the residuals, counting the call and removing non-finite
    !! values.
    type(fit_problem), intent(in) :: problem
        !! The problem definition.
    real(real64), intent(in), dimension(:) :: p
        !! The unscaled parameters.
    real(real64), intent(out), dimension(:) :: r
        !! The residuals.

    problem%evaluations = problem%evaluations + 1
    call problem%model%residual(p, r)
    where (.not.ieee_is_finite(r)) r = SPCTRM_NONFINITE_RESIDUAL
    problem%last_p = p
    problem%last_r = r
end subroutine

! ------------------------------------------------------------------------------
subroutine detect_stall(iter, x, fvec, stop, args)
    !! The NONLIN iteration monitor.  Noise in finite-difference Jacobians
    !! can keep the gradient above its tolerance indefinitely, so the solver
    !! is stopped once the residual norm no longer improves.
    integer, intent(in) :: iter
    real(real64), intent(in), dimension(:) :: x
    real(real64), intent(in), dimension(:) :: fvec
    logical, intent(inout) :: stop
    class(*), intent(in), optional :: args

    real(real64) :: norm

    select type (args)
    type is (fit_problem)
        norm = norm2(fvec)
        if (norm < args%best * (1.0d0 - args%tolerance)) then
            args%best = norm
            args%stall_count = 0
        else
            args%stall_count = args%stall_count + 1
        end if
        if (args%stall_count >= SPCTRM_STALL_ITERATIONS) then
            args%stalled = .true.
            stop = .true.
        end if
    end select
end subroutine

! ------------------------------------------------------------------------------
subroutine scaled_residual(x, f, args)
    !! The NONLIN residual callback.
    real(real64), intent(in), dimension(:) :: x
    real(real64), intent(out), dimension(:) :: f
    class(*), intent(in), optional :: args

    select type (args)
    type is (fit_problem)
        call evaluate(args, x * args%scale, f)
    end select
end subroutine

! ------------------------------------------------------------------------------
subroutine scaled_jacobian(x, jac, args)
    !! The NONLIN Jacobian callback.
    real(real64), intent(in), dimension(:) :: x
    real(real64), intent(out), dimension(:,:) :: jac
    class(*), intent(in), optional :: args

    ! Local Variables
    integer(int32) :: j
    real(real64), allocatable, dimension(:) :: p, r

    select type (args)
    type is (fit_problem)
        p = x * args%scale
        ! The solver usually asks for the Jacobian at the point it has just
        ! evaluated, so that residual is reused.
        if (all(p == args%last_p)) then
            r = args%last_r
        else
            allocate(r(size(jac, 1)))
            call evaluate(args, p, r)
        end if
        call args%model%jacobian(p, r, args%lower, args%upper, args%step, &
            jac, args%evaluations)
        do j = 1, size(jac, 2)
            jac(:,j) = jac(:,j) * args%scale(j)
        end do
    end select
end subroutine

! ------------------------------------------------------------------------------
subroutine lsm_fd_jacobian(this, p, r, lower, upper, step, jac, evaluations)
    !! Estimates the Jacobian of the residuals by one-sided differences that
    !! remain within the parameter bounds.
    class(least_squares_model), intent(in) :: this
        !! The model.
    real(real64), intent(in), dimension(:) :: p
        !! The parameters at which to evaluate the Jacobian.
    real(real64), intent(in), dimension(:) :: r
        !! The residuals at p.
    real(real64), intent(in), dimension(:) :: lower
        !! Lower parameter bounds.
    real(real64), intent(in), dimension(:) :: upper
        !! Upper parameter bounds.
    real(real64), intent(in) :: step
        !! The relative step size.
    real(real64), intent(out), dimension(:,:) :: jac
        !! The Jacobian matrix, one column per parameter.
    integer(int32), intent(inout) :: evaluations
        !! Incremented by the number of residual evaluations performed.

    ! Local Variables
    integer(int32) :: j
    real(real64) :: h
    real(real64), dimension(size(p)) :: ph
    real(real64), dimension(size(r)) :: rh

    ph = p
    do j = 1, size(p)
        h = step * abs(p(j))
        if (h == 0.0d0) h = step
        if (p(j) + h > upper(j) .and. p(j) - h >= lower(j)) h = -h
        ph(j) = p(j) + h
        h = ph(j) - p(j)
        call this%residual(ph, rh)
        evaluations = evaluations + 1
        if (all(ieee_is_finite(rh))) then
            jac(:,j) = (rh - r) / h
        else
            jac(:,j) = 0.0d0
        end if
        ph(j) = p(j)
    end do
end subroutine

! ------------------------------------------------------------------------------
function covariance(jac) result(c)
    !! Computes the pseudo-inverse of J**T J from a singular value
    !! decomposition of J with columns normalized to unit length, so that
    !! parameters of very different magnitudes are not mistaken as dependent.
    real(real64), intent(in), dimension(:,:) :: jac
        !! The M-by-N Jacobian.
    real(real64), allocatable, dimension(:,:) :: c
        !! The N-by-N result.  Directions the data cannot determine do not
        !! contribute.

    ! Local Variables
    integer(int32) :: j, n
    real(real64) :: tol
    real(real64), allocatable, dimension(:) :: d, s
    real(real64), allocatable, dimension(:,:) :: a, vt, w

    n = size(jac, 2)
    allocate(c(n, n), source = 0.0d0)
    if (.not.all(ieee_is_finite(jac))) then
        c = ieee_value(0.0d0, ieee_quiet_nan)
        return
    end if
    allocate(d(n))
    a = jac
    do j = 1, n
        d(j) = norm2(a(:,j))
        if (d(j) == 0.0d0) d(j) = 1.0d0
        a(:,j) = a(:,j) / d(j)
    end do
    call svd(a, s = s, vt = vt)
    if (s(1) == 0.0d0) return
    tol = real(maxval(shape(jac)), real64) * epsilon(1.0d0) * s(1)
    allocate(w(size(s), n), source = 0.0d0)
    do j = 1, size(s)
        if (s(j) > tol) w(j,:) = vt(j,:) / (s(j) * d)
    end do
    c = matmul(transpose(w), w)
end function

! ------------------------------------------------------------------------------
function calculate_regression_statistics(resid, params, c, alpha) result(rst)
    !! Computes statistics describing the quality of a least-squares fit.  Calls
    !! error stop if there are no degrees of freedom, alpha is not within
    !! (0, 1), or the covariance matrix has the wrong size.
    real(real64), intent(in), dimension(:) :: resid
        !! The residuals.
    real(real64), intent(in), dimension(:) :: params
        !! The fitted parameters.
    real(real64), intent(in), dimension(:,:) :: c
        !! The parameter covariance matrix, (J**T J)**-1.
    real(real64), intent(in), optional :: alpha
        !! The significance level of the confidence intervals.  The default is
        !! 0.05, giving 95% intervals.
    type(regression_statistics), allocatable, dimension(:) :: rst
        !! The statistics for each parameter.

    ! Local Variables
    integer(int32) :: i, n, dof
    real(real64) :: a, variance, talpha, t2

    n = size(params)
    dof = size(resid) - n
    a = 0.05d0
    if (present(alpha)) a = alpha
    if (dof <= 0) &
        error stop "calculate_regression_statistics: no degrees of freedom"
    if (a <= 0.0d0 .or. a >= 1.0d0) &
        error stop "calculate_regression_statistics: alpha out of range"
    if (size(c, 1) /= n .or. size(c, 2) /= n) &
        error stop "calculate_regression_statistics: invalid covariance size"

    variance = norm2(resid)**2 / dof
    talpha = student_t_critical(real(dof, real64), a)
    allocate(rst(n))
    do i = 1, n
        rst(i)%standard_error = sqrt(variance * c(i,i))
        rst(i)%confidence_interval = talpha * rst(i)%standard_error
        if (rst(i)%standard_error == 0.0d0) then
            if (params(i) == 0.0d0) then
                rst(i)%t_statistic = 0.0d0
                rst(i)%probability = 1.0d0
            else
                rst(i)%t_statistic = sign( &
                    ieee_value(0.0d0, ieee_positive_inf), params(i))
                rst(i)%probability = 0.0d0
            end if
        else
            rst(i)%t_statistic = params(i) / rst(i)%standard_error
            t2 = rst(i)%t_statistic**2
            rst(i)%probability = regularized_beta(0.5d0 * dof, 0.5d0, &
                dof / (dof + t2), t2 / (dof + t2))
        end if
    end do
end function

! ------------------------------------------------------------------------------
pure function student_t_critical(dof, alpha) result(rst)
    !! Finds t such that a Student-t variate exceeds it in magnitude with
    !! probability alpha, by bisection on the incomplete beta function.
    real(real64), intent(in) :: dof
        !! Degrees of freedom.
    real(real64), intent(in) :: alpha
        !! The two-sided tail probability.
    real(real64) :: rst
        !! The critical value.

    ! Local Variables
    integer(int32) :: i
    real(real64) :: lo, hi, x

    lo = 0.0d0
    hi = 1.0d0
    do i = 1, 2000
        x = 0.5d0 * (lo + hi)
        if (x <= lo .or. x >= hi) exit
        if (regularized_beta(0.5d0 * dof, 0.5d0, x, 1.0d0 - x) > alpha) then
            hi = x
        else
            lo = x
        end if
    end do
    rst = sqrt(dof * (1.0d0 - x) / x)
end function

! ------------------------------------------------------------------------------
pure function regularized_beta(a, b, x, y) result(rst)
    !! Computes the regularized incomplete beta function I_x(a, b).
    real(real64), intent(in) :: a
        !! First shape parameter, positive.
    real(real64), intent(in) :: b
        !! Second shape parameter, positive.
    real(real64), intent(in) :: x
        !! The upper limit, within [0, 1].
    real(real64), intent(in) :: y
        !! The complement 1 - x, supplied separately to retain precision.
    real(real64) :: rst
        !! The function value.

    ! Local Variables
    real(real64) :: front

    if (x <= 0.0d0) then
        rst = 0.0d0
        return
    end if
    if (y <= 0.0d0) then
        rst = 1.0d0
        return
    end if
    front = exp(log_gamma(a + b) - log_gamma(a) - log_gamma(b) + &
        a * log(x) + b * log(y))
    if (x < (a + 1.0d0) / (a + b + 2.0d0)) then
        rst = front * beta_continued_fraction(a, b, x) / a
    else
        rst = 1.0d0 - front * beta_continued_fraction(b, a, y) / b
    end if
end function

! ------------------------------------------------------------------------------
pure function beta_continued_fraction(a, b, x) result(rst)
    !! Evaluates the continued fraction of the incomplete beta function by the
    !! modified Lentz method.
    real(real64), intent(in) :: a
        !! First shape parameter.
    real(real64), intent(in) :: b
        !! Second shape parameter.
    real(real64), intent(in) :: x
        !! The argument.
    real(real64) :: rst
        !! The continued fraction value.

    ! Parameters
    integer(int32), parameter :: maxiter = 100000
    real(real64), parameter :: fpmin = tiny(1.0d0) / epsilon(1.0d0)

    ! Local Variables
    integer(int32) :: m, k
    real(real64) :: aa, c, d, del

    c = 1.0d0
    d = 1.0d0 - (a + b) * x / (a + 1.0d0)
    if (abs(d) < fpmin) d = fpmin
    d = 1.0d0 / d
    rst = d
    do m = 1, maxiter
        do k = 1, 2
            if (k == 1) then
                aa = m * (b - m) * x / ((a - 1.0d0 + 2 * m) * (a + 2 * m))
            else
                aa = -(a + m) * (a + b + m) * x / &
                    ((a + 2 * m) * (a + 1.0d0 + 2 * m))
            end if
            d = 1.0d0 + aa * d
            if (abs(d) < fpmin) d = fpmin
            c = 1.0d0 + aa / c
            if (abs(c) < fpmin) c = fpmin
            d = 1.0d0 / d
            del = d * c
            rst = rst * del
        end do
        if (abs(del - 1.0d0) <= epsilon(1.0d0)) return
    end do
    rst = ieee_value(0.0d0, ieee_quiet_nan)
end function

! ------------------------------------------------------------------------------
end module
