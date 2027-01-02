! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
module spectrum_stability
    !! Classifies the local stability of the fixed points of a dynamic system
    !! from the eigenvalues of its linearized dynamics matrix.
    use iso_fortran_env, only : int32, real64
    use ieee_arithmetic, only : ieee_is_finite
    use linalg, only : eigen
    implicit none
    private
    public :: SPCTRM_HYPERBOLIC_FIXED_POINT_SINK
    public :: SPCTRM_HYPERBOLIC_FIXED_POINT_SOURCE
    public :: SPCTRM_HYPERBOLIC_FIXED_POINT_SADDLE
    public :: SPCTRM_NONHYPERBOLIC_FIXED_POINT_UNSTABLE
    public :: SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE
    public :: SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER
    public :: determine_local_stability

    integer(int32), parameter :: SPCTRM_HYPERBOLIC_FIXED_POINT_SINK = 100
        !! Every eigenvalue has a negative real part.  The point is
        !! asymptotically stable.
    integer(int32), parameter :: SPCTRM_HYPERBOLIC_FIXED_POINT_SOURCE = 101
        !! Every eigenvalue has a positive real part.  The point is unstable.
    integer(int32), parameter :: SPCTRM_HYPERBOLIC_FIXED_POINT_SADDLE = 102
        !! No eigenvalue has a zero real part, and the real parts have both
        !! signs.  The point is unstable.
    integer(int32), parameter :: &
        SPCTRM_NONHYPERBOLIC_FIXED_POINT_UNSTABLE = 103
        !! At least one eigenvalue has a zero real part and at least one has a
        !! positive real part.  The point is unstable.
    integer(int32), parameter :: &
        SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE = 104
        !! No eigenvalue has a positive real part, at least one has a zero real
        !! part, and the point is not a center.  The linearization does not
        !! settle the stability.  For instance, a repeated zero eigenvalue can
        !! produce unbounded drift.
    integer(int32), parameter :: &
        SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER = 105
        !! Every eigenvalue is purely imaginary and nonzero.  The linearized
        !! motion is a bounded oscillation, provided no repeated eigenvalue is
        !! defective.

contains
! ------------------------------------------------------------------------------
function determine_local_stability(a, ev, tol) result(rst)
    !! Determines the nature of the stability near the fixed point at which the
    !! dynamics matrix was computed.
    !!
    !! For the linearized system
    !! $$ \dot{\boldsymbol{x}} = A \boldsymbol{x}, $$
    !! a mode with eigenvalue \(\lambda_i\) behaves as \(e^{\lambda_i t}\), so
    !! the sign of \(\operatorname{Re}(\lambda_i)\) determines whether it grows
    !! or decays.  A fixed point is hyperbolic when no eigenvalue has a zero
    !! real part; only then does the linearization settle the stability of the
    !! nonlinear system.
    !!
    !! Calls error stop if a is empty, not square, or not finite, if ev has the
    !! wrong size, or if tol is negative.
    real(real64), intent(in), dimension(:,:) :: a
        !! The N-by-N dynamics (state) matrix, A.
    complex(real64), intent(out), optional, dimension(:) :: ev
        !! An optional N-element array receiving the eigenvalues of A.
    real(real64), intent(in), optional :: tol
        !! The magnitude at or below which a real part, or an eigenvalue, is
        !! treated as zero.  The default is 100 times machine epsilon times the
        !! largest eigenvalue magnitude.
    integer(int32) :: rst
        !! One of the fixed-point classification constants of this module.

    ! Local Variables
    integer(int32) :: n, npositive, nnegative
    real(real64) :: zero_tol
    complex(real64), allocatable, dimension(:) :: vals

    ! Input Checking
    n = size(a, 1)
    if (n < 1 .or. size(a, 2) /= n) &
        error stop "determine_local_stability: a must be square and non-empty"
    if (.not.all(ieee_is_finite(a))) &
        error stop "determine_local_stability: a must be finite"
    if (present(ev)) then
        if (size(ev) /= n) &
            error stop "determine_local_stability: invalid ev size"
    end if
    if (present(tol)) then
        if (.not.(tol >= 0.0d0)) &
            error stop "determine_local_stability: tol must be non-negative"
    end if

    ! Eigen Analysis
    allocate(vals(n))
    call eigen(a, vals)
    if (present(ev)) ev = vals

    ! Classification
    zero_tol = 1.0d2 * epsilon(zero_tol) * maxval(abs(vals))
    if (present(tol)) zero_tol = tol
    npositive = count(real(vals, real64) > zero_tol)
    nnegative = count(real(vals, real64) < -zero_tol)

    if (npositive + nnegative == n) then
        if (nnegative == n) then
            rst = SPCTRM_HYPERBOLIC_FIXED_POINT_SINK
        else if (npositive == n) then
            rst = SPCTRM_HYPERBOLIC_FIXED_POINT_SOURCE
        else
            rst = SPCTRM_HYPERBOLIC_FIXED_POINT_SADDLE
        end if
    else if (npositive > 0) then
        rst = SPCTRM_NONHYPERBOLIC_FIXED_POINT_UNSTABLE
    else if (nnegative == 0 .and. all(abs(vals) > zero_tol)) then
        rst = SPCTRM_NONHYPERBOLIC_FIXED_POINT_CENTER
    else
        rst = SPCTRM_NONHYPERBOLIC_FIXED_POINT_NEUTRALLY_STABLE
    end if
end function

! ------------------------------------------------------------------------------
end module
