! MIT License
!
! Copyright (c) 2023-2027 Jason Christopherson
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
module spectrum_frequency_sweep
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use diffeq, only : ode_integrator, ode_container, ggl_container, &
        ode_callback_error, tsitouras_54
    use diffeq_errors, only : DIFFEQ_INVALID_INPUT_ERROR, DIFFEQ_INVALID_OPERATION_ERROR
    implicit none
    private
    public :: frf_sweep_settings
    public :: frf_sweep_parameters
    public :: ode_container
    public :: frf_sweep

    type frf_sweep_settings
        !! Settings controlling the behavior of the frequency sweeping algorithm.
        integer :: cycle_count = 5
            !! A parameter controlling the number of cycles to analyze when 
            !! determining the amplitude and phase of the response.  The default
            !! is 5.  This value must be at least 1.
        integer :: transient_count = 30
            !! A parameter controlling the number of cycles to consider as
            !! transient cycles.  Transient cycles are assumed to be at the
            !! beginning of the response, and are ignored when computing the
            !! amplitude and phase.  The default is 30.  This value must be
            !! at least 1.
        integer :: points_per_cycle = 100
            !! A parameter controlling the number of evenly spaced time points
            !! per cycle.  The default is 100.  This value must be at least 2.
            !! At least 3 points per cycle are used for harmonic projection.
    end type

    type frf_sweep_parameters
        !! A container for parameters to pass to the model during integration
        !! of the model.
        real(real64) :: omega = 1.0d0 
            !! The current excitation frequency, in rad/s.
    end type

contains
! ------------------------------------------------------------------------------
    function frf_sweep(model, omega, init, solver, settings, args, err) result(rst)
        !! Sweeps through the specified frequency values to determine the
        !! amplitude and phase of the model's response to each of the supplied
        !! frequency values.  The amplitude and phase are determined  by
        !! harmonic projection.
        class(ode_container), intent(inout) :: model
            !! The model to analyze.  The `arg` component of the model callbacks
            !! is provided an frf_sweep_parameters instance containing the 
            !! frequency at which the callbacks should be evaluated.
        real(real64), intent(in), dimension(:) :: omega
            !! An array of frequency values at which the model should be
            !! analyzed, in rad/s. Values must be positive, finite, and either
            !! monotonically increasing or monotonically decreasing.
        real(real64), intent(in), dimension(:) :: init
            !! An NEQN-element array containing the initial conditions for the
            !! first solve at the first frequency.  The initial conditions for
            !! each subsequent frequency solve are updated to be the last values
            !! from the previous solve. Each solve starts at time zero. GGL
            !! multipliers are recomputed at each frequency; coordinates and
            !! velocities must already satisfy the constraints.
        class(ode_integrator), intent(inout), optional, target :: solver
            !! The integrator to utilize.  The default is `tsitouras_54`.  
            !! If a DAE is specified, the appropriate integrator must be 
            !! supplied as the default is not suitable for DAE's.
        class(frf_sweep_settings), intent(in), optional :: settings
            !! Optional settings controlling the behavior of the routine.
        class(frf_sweep_parameters), intent(in), optional :: args
            !! An optional type that can be used to pass additional arguments
            !! to the model callbacks.  To utilize, simply extend the 
            !! `frf_sweep_parameters` type.  This routine will utilize the
            !! frequency term `omega` in a local copy, preserving the dynamic
            !! type and leaving the caller's value unchanged.
        type(ode_callback_error), intent(out), optional :: err
            !! Failure status. If omitted, invalid input or a failed solve
            !! terminates execution. On failure the result has shape (0, 0).
        complex(real64), allocatable, dimension(:,:) :: rst
            !! An N-by-NEQN matrix containing the N frequency response values
            !! (amplitude and phase) at each of the N frequency points in 
            !! `omega` for each of the NEQN equations defined in model. These
            !! are output amplitudes, not normalized by the forcing amplitude.
            !! The convention is y(t) = real(rst * exp(i * omega * t)).

        ! Local Variables
        real(real64), parameter :: twopi = 4.0d0 * acos(0.0d0)
        type(frf_sweep_settings) :: opts
        type(tsitouras_54), target :: default_solver
        class(ode_integrator), pointer :: integrator
        class(frf_sweep_parameters), allocatable :: parameters
        type(ode_callback_error) :: status
        real(real64), allocatable :: times(:), solution(:,:), state(:)
        real(real64) :: period, total_cycles
        integer :: i, j, k, samples, points

        ! Initialization & Input Validation
        if (present(err)) err = ode_callback_error()
        if (present(settings)) opts = settings
        if (size(omega) < 1 .or. size(init) < 1) then
            call sweep_error(ode_callback_error(DIFFEQ_INVALID_INPUT_ERROR), &
                "frf_sweep: frequencies and initial state must not be empty", err, rst)
            return
        end if
        if (.not.all(ieee_is_finite(omega)) .or. .not.all(ieee_is_finite(init))) then
            call sweep_error(ode_callback_error(DIFFEQ_INVALID_INPUT_ERROR), &
                "frf_sweep: frequencies and initial state must be finite", err, rst)
            return
        end if
        if (any(omega <= 0.0d0) .or. opts%cycle_count < 1 .or. &
            opts%transient_count < 1 .or. opts%points_per_cycle < 2) then
            call sweep_error(ode_callback_error(DIFFEQ_INVALID_INPUT_ERROR), &
                "frf_sweep: invalid frequency or settings", err, rst)
            return
        end if
        if (size(omega) > 1) then
            if (.not.(all(omega(2:) >= omega(:size(omega)-1)) .or. &
                all(omega(2:) <= omega(:size(omega)-1)))) then
                call sweep_error(ode_callback_error(DIFFEQ_INVALID_INPUT_ERROR), &
                    "frf_sweep: frequencies must be monotonic", err, rst)
                return
            end if
        end if
        if (.not.model%get_is_ode_defined()) then
            call sweep_error(ode_callback_error(DIFFEQ_INVALID_INPUT_ERROR), &
                "frf_sweep: model is not defined", err, rst)
            return
        end if
        if (.not.present(solver)) then
            if (model%has_mass_matrix() .or. model%has_sparse_mass_matrix()) then
                call sweep_error(ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR), &
                    "frf_sweep: a compatible solver is required for a mass-matrix model", err, rst)
                return
            end if
        end if
        points = max(3, opts%points_per_cycle)
        if (opts%cycle_count > (huge(samples) - 2) / points) then
            call sweep_error(ode_callback_error(DIFFEQ_INVALID_INPUT_ERROR), &
                "frf_sweep: sample count is too large", err, rst)
            return
        end if
        samples = opts%cycle_count * points
        total_cycles = real(opts%transient_count, real64) + real(opts%cycle_count, real64)
        if (any(omega < twopi / (huge(period) / total_cycles))) then
            call sweep_error(ode_callback_error(DIFFEQ_INVALID_INPUT_ERROR), &
                "frf_sweep: integration interval is too large", err, rst)
            return
        end if

        if (present(args)) then
            allocate(parameters, source=args)
        else
            allocate(frf_sweep_parameters :: parameters)
        end if
        if (present(solver)) then
            integrator => solver
        else
            integrator => default_solver
        end if
        allocate(times(samples + 2), state(size(init)))
        allocate(rst(size(omega), size(init)))
        state = init

        ! Process
        do i = 1, size(omega)
            ! Define the frequency
            parameters%omega = omega(i)
            period = twopi / omega(i)
            times(1) = 0.0d0

            ! Define the values at which the integrator should return the solution
            do j = 0, samples
                times(j + 2) = period * (real(opts%transient_count, real64) + &
                    real(j, real64) / real(points, real64))
            end do
            if (.not.all(ieee_is_finite(times)) .or. any(times(2:) <= times(:size(times)-1))) then
                call sweep_error(ode_callback_error(DIFFEQ_INVALID_INPUT_ERROR), &
                    "frf_sweep: integration times cannot be represented", err, rst)
                return
            end if

            ! Set up the rest of the integrator and perform the integration
            select type (system => model)
            class is (ggl_container)
                call system%initialize_multipliers(0.0d0, state, args=parameters, err=status)
                if (status%error_flag /= 0) then
                    call sweep_error(status, "frf_sweep: GGL initialization failed", err, rst)
                    return
                end if
            end select
            call integrator%clear_buffer()
            call integrator%solve(model, times, state, args=parameters, err=status)
            if (status%error_flag /= 0) then
                call sweep_error(status, "frf_sweep: integration failed", err, rst)
                return
            end if
            solution = integrator%get_solution()
            if (.not.integrator%get_integration_successful() .or. &
                size(solution, 1) /= size(times) .or. size(solution, 2) /= size(init) + 1) then
                call sweep_error(ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR), &
                    "frf_sweep: integration ended before all samples were returned", err, rst)
                return
            end if
            if (.not.all(ieee_is_finite(solution))) then
                call sweep_error(ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR), &
                    "frf_sweep: integration returned non-finite values", err, rst)
                return
            end if
            if (any(solution(:, 1) /= times)) then
                call sweep_error(ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR), &
                    "frf_sweep: integration stopped before the final time", err, rst)
                return
            end if

            ! Compute the amplitude and phase, and store the solution
            do k = 1, size(init)
                rst(i, k) = harmonic_projection(omega(i), solution(2:samples+1, 1), &
                    solution(2:samples+1, k+1))
            end do

            ! Update the initial conditions for the next time around
            state = solution(size(times), 2:)
        end do
    end function

! ------------------------------------------------------------------------------
    subroutine sweep_error(status, message, err, rst)
        type(ode_callback_error), intent(in) :: status
        character(*), intent(in) :: message
        type(ode_callback_error), intent(out), optional :: err
        complex(real64), allocatable, intent(out) :: rst(:,:)

        if (present(err)) then
            err = status
            allocate(rst(0, 0))
        else
            error stop message
        end if
    end subroutine

! ------------------------------------------------------------------------------
    pure function harmonic_projection(omega, t, y) result(rst)
        !! Utilizes a harmonic projection method to determine the amplitude and
        !! phase of the supplied solution.
        real(real64), intent(in) :: omega
            !! The excitation frequency, in rad/s.
        real(real64), intent(in), dimension(:) :: t
            !! The solution time points.
        real(real64), intent(in), dimension(size(t)) :: y
            !! The solution vector.
        complex(real64) :: rst
            !! The complex amplitude.

        ! Local Variables
        integer :: i, n
        real(real64) :: a, b

        ! Initialization
        n = size(t)
        a = 0.0d0
        b = 0.0d0

        ! Process
        do i = 1, n
            a = a + y(i) * cos(omega * t(i))
            b = b + y(i) * sin(omega * t(i))
        end do
        a = 2.0d0 * a / n
        b = 2.0d0 * b / n
        rst = cmplx(a, -b, kind=real64)
    end function

! ------------------------------------------------------------------------------
end module