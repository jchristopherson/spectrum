! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
module spectrum_system_id
    !! Estimates the parameters of differential equation models of
    !! single-input, single-output dynamic systems from measured data.
    use iso_fortran_env, only : int32, real64
    use diffeq, only : ode, ode_container, ode_integrator, runge_kutta_45, &
        ode_callback_error
    use spectrum_regression, only : fit_controls, regression_statistics, &
        iteration_behavior, least_squares_model, fit_least_squares
    implicit none
    private
    public :: dynamic_system_measurement
    public :: model_information
    public :: linear_interpolator
    public :: constraint_equations
    public :: siso_model_fit_least_squares

    interface
        subroutine constraint_equations(xg, fg, xc, p, fc, args)
            !! Defines additional equations the fitted model must satisfy.
            use iso_fortran_env, only : real64
            real(real64), intent(in), dimension(:) :: xg
                !! Sample times of every measurement, concatenated.
            real(real64), intent(in), dimension(:) :: fg
                !! The model output at those times.
            real(real64), intent(in), dimension(:) :: xc
                !! Independent variable values of the constraint equations.
            real(real64), intent(in), dimension(:) :: p
                !! The model parameters.
            real(real64), intent(out), dimension(:) :: fc
                !! The value of each constraint equation.  The fit drives
                !! these toward the values supplied as yc.
            class(*), intent(in), optional :: args
                !! User data supplied to the fitting routine.
        end subroutine
    end interface

    type dynamic_system_measurement
        !! One measured data set.
        real(real64), allocatable, dimension(:) :: t
            !! Strictly increasing sample times.
        real(real64), allocatable, dimension(:) :: output
            !! The measured output.
        real(real64), allocatable, dimension(:) :: input
            !! The measured input.
    end type

    type linear_interpolator
        !! Piecewise linear interpolation which holds the end values outside
        !! the data range.
        private
        real(real64), allocatable, dimension(:) :: x
        real(real64), allocatable, dimension(:) :: y
        real(real64) :: inverse_spacing
    contains
        procedure, public :: initialize => li_initialize
        procedure, public :: interpolate_value => li_interpolate
    end type

    type model_information
        !! Information passed to the model's differential equations through
        !! their args argument.
        real(real64), allocatable, dimension(:) :: model
            !! The current model parameters.
        class(linear_interpolator), pointer :: excitation => null()
            !! Samples the measured input at any time.
        class(*), pointer :: user_info => null()
            !! The user data supplied as args to the fitting routine, if any.
    end type

    type, extends(least_squares_model) :: ode_model
        !! Residuals of every measurement record, followed by the constraint
        !! residuals, each multiplied by the square root of its weight.
        procedure(ode), pointer, nopass :: equations => null()
        procedure(constraint_equations), pointer, nopass :: constraints => &
            null()
        class(ode_integrator), pointer :: integrator => null()
        type(linear_interpolator), pointer, dimension(:) :: inputs => null()
        class(*), pointer :: user_info => null()
        integer(int32) :: solution_index
        integer(int32), allocatable, dimension(:) :: last
        real(real64), allocatable, dimension(:) :: t
        real(real64), allocatable, dimension(:) :: data
        real(real64), allocatable, dimension(:) :: xc
        real(real64), allocatable, dimension(:) :: root_weights
        real(real64), allocatable, dimension(:,:) :: ic
    contains
        procedure, public :: residual => ode_residual
    end type

    interface siso_model_fit_least_squares
        module procedure :: fit_shared_ic
        module procedure :: fit_individual_ic
    end interface

contains
! ------------------------------------------------------------------------------
subroutine fit_shared_ic(fcn, x, ic, p, integrator, ind, maxp, minp, stats, &
    alpha, controls, info, cov, xc, yc, constraints, weights, args)
    !! Fits a differential equation model to measured data, starting every
    !! record from the same initial state.  See fit_individual_ic for the
    !! method and error behavior.
    procedure(ode) :: fcn
        !! The differential equations.  The args argument receives a
        !! model_information instance.
    class(dynamic_system_measurement), intent(in), dimension(:) :: x
        !! The measured data sets.
    real(real64), intent(in), dimension(:) :: ic
        !! The initial state used for every data set.
    real(real64), intent(inout), dimension(:) :: p
        !! On input, the initial parameter estimate.  On output, the fitted
        !! parameters.
    class(ode_integrator), intent(inout), optional, target :: integrator
        !! The integrator.  The default is a Dormand-Prince method with
        !! relative and absolute tolerances of 1e-8 and 1e-10.
    integer(int32), intent(in), optional :: ind
        !! The state variable compared with the measured output, default 1.
    real(real64), intent(in), optional, dimension(:) :: maxp
        !! Parameter upper bounds.
    real(real64), intent(in), optional, dimension(:) :: minp
        !! Parameter lower bounds.
    type(regression_statistics), intent(out), optional, dimension(:) :: stats
        !! Fit statistics for each parameter.
    real(real64), intent(in), optional :: alpha
        !! Significance level of the confidence intervals, default 0.05.
    type(fit_controls), intent(in), optional :: controls
        !! Solver settings.
    type(iteration_behavior), intent(out), optional :: info
        !! Convergence information.
    real(real64), intent(out), optional, dimension(:,:) :: cov
        !! The parameter covariance matrix.
    real(real64), intent(in), optional, dimension(:) :: xc
        !! Independent values of the constraint equations.
    real(real64), intent(in), optional, dimension(:) :: yc
        !! Target values of the constraint equations.
    procedure(constraint_equations), optional :: constraints
        !! The constraint equations, used with xc and yc.
    real(real64), intent(in), optional, dimension(:) :: weights
        !! Non-negative weights, one for each sample followed by one for each
        !! constraint.
    class(*), intent(in), optional, target :: args
        !! User data made available through model_information.

    call fit_individual_ic(fcn, x, spread(ic, 1, size(x)), p, integrator, &
        ind, maxp, minp, stats, alpha, controls, info, cov, xc, yc, &
        constraints, weights, args)
end subroutine

! ------------------------------------------------------------------------------
subroutine fit_individual_ic(fcn, x, ic, p, integrator, ind, maxp, minp, &
    stats, alpha, controls, info, cov, xc, yc, constraints, weights, args)
    !! Fits a differential equation model to measured data.  Each record is
    !! integrated from its own initial state with its input linearly
    !! interpolated, and the parameters minimize
    !!
    !! $$ \Phi(p) = \frac{1}{2} \sum_{i} w_i \left[ y_i - \hat{y}(t_i; p)
    !! \right]^2 $$
    !!
    !! over every sample and constraint, subject to any bounds.  Parameter
    !! sets for which integration fails are rejected by the solver.
    !!
    !! Calls error stop if a record has fewer than three samples, has
    !! mismatched array sizes, or has non-increasing times; if the sizes of
    !! ic, weights, xc, and yc are inconsistent; if a weight is negative; if
    !! ind is out of range; or if there are fewer samples than parameters.
    procedure(ode) :: fcn
        !! The differential equations.  The args argument receives a
        !! model_information instance.
    class(dynamic_system_measurement), intent(in), dimension(:) :: x
        !! The M measured data sets.
    real(real64), intent(in), dimension(:,:) :: ic
        !! An M-by-NEQN matrix of initial states, one row per data set.
    real(real64), intent(inout), dimension(:) :: p
        !! On input, the initial parameter estimate.  On output, the fitted
        !! parameters.
    class(ode_integrator), intent(inout), optional, target :: integrator
        !! The integrator.  The default is a Dormand-Prince method with
        !! relative and absolute tolerances of 1e-8 and 1e-10.
    integer(int32), intent(in), optional :: ind
        !! The state variable compared with the measured output, default 1.
    real(real64), intent(in), optional, dimension(:) :: maxp
        !! Parameter upper bounds.
    real(real64), intent(in), optional, dimension(:) :: minp
        !! Parameter lower bounds.
    type(regression_statistics), intent(out), optional, dimension(:) :: stats
        !! Fit statistics for each parameter.
    real(real64), intent(in), optional :: alpha
        !! Significance level of the confidence intervals, default 0.05.
    type(fit_controls), intent(in), optional :: controls
        !! Solver settings.  The default finite-difference step is 1e-4.  Much
        !! smaller steps are unreliable because the integrator's step
        !! selection introduces small discontinuities in the response.
    type(iteration_behavior), intent(out), optional :: info
        !! Convergence information.
    real(real64), intent(out), optional, dimension(:,:) :: cov
        !! The parameter covariance matrix.
    real(real64), intent(in), optional, dimension(:) :: xc
        !! Independent values of the constraint equations.
    real(real64), intent(in), optional, dimension(:) :: yc
        !! Target values of the constraint equations.
    procedure(constraint_equations), optional :: constraints
        !! The constraint equations, used with xc and yc.
    real(real64), intent(in), optional, dimension(:) :: weights
        !! Non-negative weights, one for each sample followed by one for each
        !! constraint.
    class(*), intent(in), optional, target :: args
        !! User data made available through model_information.

    ! Local Variables
    integer(int32) :: i, i1, i2, n, npts, nc
    type(ode_model) :: model
    type(runge_kutta_45), target :: default_integrator
    type(linear_interpolator), allocatable, target, dimension(:) :: inputs

    ! Input Checking
    n = size(x)
    if (n < 1) error stop "siso_model_fit_least_squares: no data"
    if (size(ic, 1) /= n .or. size(ic, 2) < 1) &
        error stop "siso_model_fit_least_squares: invalid ic size"
    npts = 0
    do i = 1, n
        if (.not.allocated(x(i)%t) .or. .not.allocated(x(i)%input) .or. &
            .not.allocated(x(i)%output)) &
            error stop "siso_model_fit_least_squares: unallocated data"
        if (size(x(i)%t) < 3 .or. size(x(i)%input) /= size(x(i)%t) .or. &
            size(x(i)%output) /= size(x(i)%t)) &
            error stop "siso_model_fit_least_squares: invalid data size"
        npts = npts + size(x(i)%t)
    end do

    nc = 0
    if (present(xc) .or. present(yc) .or. present(constraints)) then
        if (.not.(present(xc) .and. present(yc) .and. present(constraints))) &
            error stop &
            "siso_model_fit_least_squares: xc, yc, constraints go together"
        nc = size(xc)
        if (size(yc) /= nc) &
            error stop "siso_model_fit_least_squares: xc and yc sizes differ"
    end if
    if (present(weights)) then
        if (size(weights) /= npts + nc) &
            error stop "siso_model_fit_least_squares: invalid weights size"
        if (any(weights < 0.0d0)) &
            error stop "siso_model_fit_least_squares: negative weight"
    end if

    model%solution_index = 1
    if (present(ind)) model%solution_index = ind
    if (model%solution_index < 1 .or. model%solution_index > size(ic, 2)) &
        error stop "siso_model_fit_least_squares: ind out of range"

    ! Initialization
    allocate(inputs(n), model%last(0:n), model%t(npts), &
        model%data(npts + nc), model%root_weights(npts + nc))
    model%last(0) = 0
    do i = 1, n
        i1 = model%last(i-1) + 1
        i2 = model%last(i-1) + size(x(i)%t)
        model%last(i) = i2
        model%t(i1:i2) = x(i)%t
        model%data(i1:i2) = x(i)%output
        call inputs(i)%initialize(x(i)%t, x(i)%input)
    end do
    model%inputs => inputs
    model%ic = ic
    model%default_step = 1.0d-4
    model%root_weights = 1.0d0
    if (present(weights)) model%root_weights = sqrt(weights)
    if (present(constraints)) then
        model%constraints => constraints
        model%xc = xc
        model%data(npts+1:) = yc
    end if
    model%equations => fcn
    if (present(args)) model%user_info => args
    if (present(integrator)) then
        model%integrator => integrator
    else
        call default_integrator%set_relative_tolerance(1.0d-8)
        call default_integrator%set_absolute_tolerance(1.0d-10)
        model%integrator => default_integrator
    end if

    ! Fit
    call fit_least_squares(model, npts + nc, p, lower = minp, upper = maxp, &
        controls = controls, info = info, stats = stats, alpha = alpha, &
        cov = cov)
end subroutine

! ------------------------------------------------------------------------------
subroutine ode_residual(this, p, r)
    !! Integrates every record and computes the weighted output errors.  Fills
    !! the residuals with a large value if integration fails.
    class(ode_model), intent(in) :: this
        !! The model.
    real(real64), intent(in), dimension(:) :: p
        !! The model parameters.
    real(real64), intent(out), dimension(:) :: r
        !! The residuals.

    ! Local Variables
    integer(int32) :: i, i1, i2, npts
    real(real64), allocatable, dimension(:,:) :: sol
    type(model_information) :: info
    type(ode_container) :: system
    type(ode_callback_error) :: err

    system%fcn => this%equations
    info%model = p
    if (associated(this%user_info)) info%user_info => this%user_info
    npts = size(this%t)
    do i = 1, ubound(this%last, 1)
        i1 = this%last(i-1) + 1
        i2 = this%last(i)
        info%excitation => this%inputs(i)
        call this%integrator%clear_buffer()
        call this%integrator%solve(system, this%t(i1:i2), this%ic(i,:), &
            err = err, args = info)
        if (err%error_flag == 0) then
            sol = this%integrator%get_solution()
            if (size(sol, 1) == i2 - i1 + 1) then
                r(i1:i2) = sol(:,this%solution_index + 1)
                cycle
            end if
        end if
        r = 1.0d10 * max(1.0d0, maxval(abs(this%data)))
        return
    end do

    if (associated(this%constraints)) then
        if (associated(this%user_info)) then
            call this%constraints(this%t, r(1:npts), this%xc, p, r(npts+1:), &
                args = this%user_info)
        else
            call this%constraints(this%t, r(1:npts), this%xc, p, r(npts+1:))
        end if
    end if
    r = this%root_weights * (r - this%data)
end subroutine

! ------------------------------------------------------------------------------
subroutine li_initialize(this, x, y)
    !! Stores the data to interpolate.  Calls error stop if the sizes differ,
    !! fewer than two points are supplied, or x is not strictly increasing.
    class(linear_interpolator), intent(inout) :: this
        !! The interpolator.
    real(real64), intent(in), dimension(:) :: x
        !! The independent values.
    real(real64), intent(in), dimension(:) :: y
        !! The dependent values.

    ! Local Variables
    integer(int32) :: n

    n = size(x)
    if (n < 2 .or. size(y) /= n) &
        error stop "linear_interpolator: invalid data size"
    if (any(x(2:n) <= x(1:n-1))) &
        error stop "linear_interpolator: x must be strictly increasing"
    this%x = x
    this%y = y
    this%inverse_spacing = (n - 1) / (x(n) - x(1))
end subroutine

! ------------------------------------------------------------------------------
pure function li_interpolate(this, t) result(rst)
    !! Interpolates the data at t.
    class(linear_interpolator), intent(in) :: this
        !! The interpolator.
    real(real64), intent(in) :: t
        !! The independent value.
    real(real64) :: rst
        !! The interpolated value.

    ! Local Variables
    integer(int32) :: i, lo, hi, mid, n

    n = size(this%x)
    if (t <= this%x(1)) then
        rst = this%y(1)
        return
    else if (t >= this%x(n)) then
        rst = this%y(n)
        return
    else if (t /= t) then
        rst = t
        return
    end if

    ! Uniformly sampled data is indexed directly; otherwise bisect.
    i = min(n - 1, 1 + int((t - this%x(1)) * this%inverse_spacing))
    if (t < this%x(i) .or. t > this%x(i+1)) then
        lo = 1
        hi = n
        do while (hi - lo > 1)
            mid = (lo + hi) / 2
            if (this%x(mid) <= t) then
                lo = mid
            else
                hi = mid
            end if
        end do
        i = lo
    end if
    rst = this%y(i) + (this%y(i+1) - this%y(i)) * (t - this%x(i)) / &
        (this%x(i+1) - this%x(i))
end function

! ------------------------------------------------------------------------------
end module
