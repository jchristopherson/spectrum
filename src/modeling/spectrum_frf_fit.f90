! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
module spectrum_frf_fit
    !! Fits modal models to measured frequency response functions.
    use iso_fortran_env, only : int32, real64
    use ieee_arithmetic, only : ieee_is_finite
    use spectrum_regression, only : fit_controls, regression_statistics, &
        iteration_behavior, least_squares_model, fit_least_squares
    implicit none
    private
    public :: SPCTRM_RECEPTANCE_MODEL
    public :: SPCTRM_ACCELERANCE_MODEL
    public :: fit_frf
    public :: evaluate_receptance_frf_model
    public :: evaluate_accelerance_frf_model

    integer(int32), parameter :: SPCTRM_RECEPTANCE_MODEL = 1
        !! Selects a receptance (displacement per force) model.
    integer(int32), parameter :: SPCTRM_ACCELERANCE_MODEL = 2
        !! Selects an accelerance (acceleration per force) model.

    real(real64), parameter :: SPCTRM_INITIAL_DAMPING = 0.1d0
    real(real64), parameter :: SPCTRM_PEAK_THRESHOLD = 5.0d-3

    interface evaluate_receptance_frf_model
        module procedure :: receptance_scalar
        module procedure :: receptance_array
    end interface

    interface evaluate_accelerance_frf_model
        module procedure :: accelerance_scalar
        module procedure :: accelerance_array
    end interface

    type, extends(least_squares_model) :: frf_model
        !! The residuals are the amplitude errors, divided by the largest
        !! measured amplitude, followed by the phase errors in radians.
        integer(int32) :: model_type
        real(real64), allocatable, dimension(:) :: freq
        real(real64), allocatable, dimension(:) :: amplitude
        real(real64), allocatable, dimension(:) :: phase
        real(real64) :: amplitude_scale
    contains
        procedure, public :: residual => frf_residual
        procedure, public :: jacobian => frf_jacobian
    end type

contains
! ------------------------------------------------------------------------------
function fit_frf(mt, n, freq, rsp, maxp, minp, init, stats, alpha, controls, &
    info) result(rst)
    !! Fits a measured frequency response function with n modes of either a
    !! receptance model,
    !!
    !! $$ H(\omega) = \sum_{i=1}^{n} \frac{A_i}{\omega_{ni}^2 - \omega^2 +
    !! 2 j \zeta_i \omega_{ni} \omega}, $$
    !!
    !! or an accelerance model,
    !!
    !! $$ H(\omega) = \sum_{i=1}^{n} \frac{-A_i \omega^2}{\omega_{ni}^2 -
    !! \omega^2 + 2 j \zeta_i \omega_{ni} \omega}. $$
    !!
    !! A Levenberg-Marquardt solver, or a trust-region solver when bounds are
    !! given, minimizes the sum of the squared
    !! amplitude errors (normalized by the largest measured amplitude) and the
    !! squared phase errors (wrapped to [-pi, pi]).  Unless init is supplied,
    !! resonant peaks
    !! provide the initial amplitudes and natural frequencies, and each
    !! damping ratio starts at 0.1.  Natural frequencies are returned
    !! non-negative and in ascending order unless bounds or init are given.
    !!
    !! Calls error stop for an unknown model type, n < 1, fewer than two
    !! frequencies, too few points to determine 3n parameters, inconsistent
    !! array sizes, or a lower bound exceeding its upper bound.
    integer(int32), intent(in) :: mt
        !! SPCTRM_RECEPTANCE_MODEL or SPCTRM_ACCELERANCE_MODEL.
    integer(int32), intent(in) :: n
        !! The number of resonant modes.
    real(real64), intent(in), dimension(:) :: freq
        !! The M excitation frequencies in rad/s, in ascending order.
    complex(real64), intent(in), dimension(:) :: rsp
        !! The M measured frequency response values.
    real(real64), intent(in), optional, dimension(:) :: maxp
        !! Optional 3n-element array of parameter upper bounds.
    real(real64), intent(in), optional, dimension(:) :: minp
        !! Optional 3n-element array of parameter lower bounds.
    real(real64), intent(in), optional, dimension(:) :: init
        !! Optional 3n-element initial estimate, replacing peak detection.
    type(regression_statistics), intent(out), optional, dimension(:) :: stats
        !! Optional 3n-element array of fit statistics.
    real(real64), intent(in), optional :: alpha
        !! Significance level of the confidence intervals, default 0.05.
    type(fit_controls), intent(in), optional :: controls
        !! Optional solver settings.
    type(iteration_behavior), intent(out), optional :: info
        !! Optional convergence information.
    real(real64), allocatable, dimension(:) :: rst
        !! The parameters, stored as [A1, wn1, zeta1, A2, wn2, zeta2, ...].

    ! Local Variables
    integer(int32) :: m, i, nparam
    type(frf_model) :: model

    ! Input Checking
    if (mt /= SPCTRM_RECEPTANCE_MODEL .and. mt /= SPCTRM_ACCELERANCE_MODEL) &
        error stop "fit_frf: unknown model type"
    m = size(freq)
    nparam = 3 * n
    if (n < 1 .or. m < 2) error stop "fit_frf: invalid model order or data"
    if (size(rsp) /= m) error stop "fit_frf: freq and rsp sizes differ"
    if (2 * m < nparam) error stop "fit_frf: too few points for the order"
    if (present(init)) then
        if (size(init) /= nparam) error stop "fit_frf: invalid init size"
    end if
    if (present(maxp)) then
        if (size(maxp) /= nparam) error stop "fit_frf: invalid maxp size"
    end if
    if (present(minp)) then
        if (size(minp) /= nparam) error stop "fit_frf: invalid minp size"
    end if
    if (present(stats)) then
        if (size(stats) /= nparam) error stop "fit_frf: invalid stats size"
    end if

    ! Initialization
    model%model_type = mt
    model%freq = freq
    model%amplitude = abs(rsp)
    model%phase = atan2(aimag(rsp), real(rsp, real64))
    model%amplitude_scale = maxval(model%amplitude)
    if (model%amplitude_scale <= 0.0d0) model%amplitude_scale = 1.0d0
    if (present(init)) then
        rst = init
    else
        rst = initial_guess(mt, n, freq, model%amplitude)
    end if

    ! Fit
    call fit_least_squares(model, 2 * m, rst, lower = minp, upper = maxp, &
        controls = controls, info = info, stats = stats, alpha = alpha)

    ! Both (wn, zeta) and (-wn, -zeta) describe the same mode.
    if (.not.(present(minp) .or. present(maxp))) then
        do i = 2, nparam, 3
            if (rst(i) < 0.0d0) then
                rst(i:i+1) = -rst(i:i+1)
                if (present(stats)) &
                    stats(i:i+1)%t_statistic = -stats(i:i+1)%t_statistic
            end if
        end do
        if (.not.present(init)) call sort_modes(rst, stats)
    end if
end function

! ------------------------------------------------------------------------------
function initial_guess(mt, n, freq, amp) result(rst)
    !! Estimates model parameters from the most prominent resonant peaks.
    !! Ranking by prominence rather than height prevents noise on top of a
    !! tall resonance from being counted as additional modes.  Modes not
    !! matched by a peak are spread evenly over the frequency range.
    integer(int32), intent(in) :: mt
        !! The model type.
    integer(int32), intent(in) :: n
        !! The number of modes.
    real(real64), intent(in), dimension(:) :: freq
        !! The frequencies.
    real(real64), intent(in), dimension(:) :: amp
        !! The measured amplitudes.
    real(real64), allocatable, dimension(:) :: rst
        !! The initial parameters.

    ! Local Variables
    integer(int32) :: i, k, m, npk
    integer(int32), allocatable, dimension(:) :: peaks, chosen
    real(real64) :: w, f0, f1
    real(real64), allocatable, dimension(:) :: rank
    logical, allocatable, dimension(:) :: used

    m = size(freq)
    peaks = find_peaks(amp, &
        SPCTRM_PEAK_THRESHOLD * (maxval(amp) - minval(amp)))
    rank = peak_prominence(amp, peaks)
    allocate(used(size(peaks)), source = .false.)
    allocate(chosen(n), source = 0)
    npk = min(n, size(peaks))
    do i = 1, npk
        k = maxloc(rank, dim = 1, mask = .not.used)
        used(k) = .true.
        chosen(i) = peaks(k)
    end do

    f0 = minval(freq)
    f1 = maxval(freq)
    do i = npk + 1, n
        w = f0 + (f1 - f0) * real(i - npk, real64) / real(n - npk + 1, real64)
        chosen(i) = minloc(abs(freq - w), dim = 1)
    end do

    allocate(rst(3 * n))
    do i = 1, n
        k = chosen(i)
        w = freq(k)
        if (w == 0.0d0) w = freq(min(k + 1, m))
        ! At resonance |H| = A / (2 zeta wn^2), or A / (2 zeta) for
        ! accelerance.
        if (mt == SPCTRM_RECEPTANCE_MODEL) then
            rst(3*i-2) = 2.0d0 * SPCTRM_INITIAL_DAMPING * w**2 * amp(k)
        else
            rst(3*i-2) = 2.0d0 * SPCTRM_INITIAL_DAMPING * amp(k)
        end if
        rst(3*i-1) = w
        rst(3*i) = SPCTRM_INITIAL_DAMPING
    end do
    call sort_modes(rst)
end function

! ------------------------------------------------------------------------------
pure function find_peaks(x, delta) result(rst)
    !! Locates local maxima which are followed by a drop of more than delta,
    !! using Eli Billauer's peak detection method.
    real(real64), intent(in), dimension(:) :: x
        !! The signal.
    real(real64), intent(in) :: delta
        !! The required prominence.
    integer(int32), allocatable, dimension(:) :: rst
        !! Indices of the peaks in ascending order.

    ! Local Variables
    integer(int32) :: i, n, mxpos
    integer(int32), dimension(size(x)) :: buffer
    real(real64) :: mx, mn
    logical :: look_for_max

    n = 0
    mx = -huge(mx)
    mn = huge(mn)
    mxpos = 1
    look_for_max = .true.
    do i = 1, size(x)
        if (x(i) > mx) then
            mx = x(i)
            mxpos = i
        end if
        mn = min(mn, x(i))
        if (look_for_max) then
            if (x(i) < mx - delta) then
                n = n + 1
                buffer(n) = mxpos
                mn = x(i)
                look_for_max = .false.
            end if
        else if (x(i) > mn + delta) then
            mx = x(i)
            mxpos = i
            look_for_max = .true.
        end if
    end do
    rst = buffer(1:n)
end function

! ------------------------------------------------------------------------------
pure function peak_prominence(x, peaks) result(rst)
    !! Computes the height of each peak above the higher of the two lowest
    !! points separating it from taller samples, or from the ends of the
    !! signal.
    real(real64), intent(in), dimension(:) :: x
        !! The signal.
    integer(int32), intent(in), dimension(:) :: peaks
        !! Indices of the peaks.
    real(real64), allocatable, dimension(:) :: rst
        !! The prominence of each peak.

    ! Local Variables
    integer(int32) :: i, j, k
    real(real64) :: left, right

    allocate(rst(size(peaks)))
    do i = 1, size(peaks)
        k = peaks(i)
        left = x(k)
        do j = k - 1, 1, -1
            if (x(j) > x(k)) exit
            left = min(left, x(j))
        end do
        right = x(k)
        do j = k + 1, size(x)
            if (x(j) > x(k)) exit
            right = min(right, x(j))
        end do
        rst(i) = x(k) - max(left, right)
    end do
end function

! ------------------------------------------------------------------------------
pure subroutine sort_modes(p, stats)
    !! Orders modes by ascending natural frequency.
    real(real64), intent(inout), dimension(:) :: p
        !! The model parameters.
    type(regression_statistics), intent(inout), optional, dimension(:) :: stats
        !! Statistics reordered with the parameters.

    ! Local Variables
    integer(int32) :: i, j
    real(real64) :: mode(3)
    type(regression_statistics) :: s(3)

    do i = 4, size(p), 3
        j = i
        do while (j > 1)
            if (p(j-2) <= p(j+1)) exit
            mode = p(j:j+2)
            p(j:j+2) = p(j-3:j-1)
            p(j-3:j-1) = mode
            if (present(stats)) then
                s = stats(j:j+2)
                stats(j:j+2) = stats(j-3:j-1)
                stats(j-3:j-1) = s
            end if
            j = j - 3
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine frf_residual(this, p, r)
    !! Computes the amplitude and phase residuals of a modal model.
    class(frf_model), intent(in) :: this
        !! The model.
    real(real64), intent(in), dimension(:) :: p
        !! The model parameters.
    real(real64), intent(out), dimension(:) :: r
        !! The residuals.

    ! Parameters
    real(real64), parameter :: twopi = 2.0d0 * acos(-1.0d0)

    ! Local Variables
    integer(int32) :: i, m
    real(real64) :: dphi
    complex(real64) :: h

    m = size(this%freq)
    do i = 1, m
        if (this%model_type == SPCTRM_RECEPTANCE_MODEL) then
            h = receptance_scalar(p, this%freq(i))
        else
            h = accelerance_scalar(p, this%freq(i))
        end if
        r(i) = (abs(h) - this%amplitude(i)) / this%amplitude_scale
        dphi = atan2(aimag(h), real(h, real64)) - this%phase(i)
        r(m+i) = dphi - twopi * anint(dphi / twopi)
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine frf_jacobian(this, p, r, lower, upper, step, jac, evaluations)
    !! Computes the exact Jacobian of frf_residual.  With D = wn**2 - w**2 +
    !! 2 j zeta wn w, each mode of the receptance H = A / D has derivatives
    !! 1 / D, -2 A (wn + j zeta w) / D**2, and -2 j A wn w / D**2 with respect
    !! to A, wn, and zeta.  The amplitude and phase derivatives are then
    !! Re(conj(H) dH) / |H| and Im(conj(H) dH) / |H|**2.
    class(frf_model), intent(in) :: this
        !! The model.
    real(real64), intent(in), dimension(:) :: p
        !! The model parameters.
    real(real64), intent(in), dimension(:) :: r
        !! Unused; required by the interface.
    real(real64), intent(in), dimension(:) :: lower
        !! Unused; required by the interface.
    real(real64), intent(in), dimension(:) :: upper
        !! Unused; required by the interface.
    real(real64), intent(in) :: step
        !! Unused; required by the interface.
    real(real64), intent(out), dimension(:,:) :: jac
        !! The 2M-by-3n Jacobian.
    integer(int32), intent(inout) :: evaluations
        !! Left unchanged, as no residual evaluations are needed.

    ! Local Variables
    integer(int32) :: i, j, m
    real(real64) :: w, mag, factor
    complex(real64) :: h, g, inv, dinv
    complex(real64), dimension(size(p)) :: dh

    m = size(this%freq)
    do i = 1, m
        w = this%freq(i)
        factor = 1.0d0
        if (this%model_type == SPCTRM_ACCELERANCE_MODEL) factor = -w**2
        h = (0.0d0, 0.0d0)
        do j = 1, size(p) - 2, 3
            inv = 1.0d0 / cmplx(p(j+1)**2 - w**2, &
                2.0d0 * p(j+2) * p(j+1) * w, real64)
            dinv = -2.0d0 * p(j) * inv**2
            h = h + p(j) * inv
            dh(j) = factor * inv
            dh(j+1) = factor * dinv * cmplx(p(j+1), p(j+2) * w, real64)
            dh(j+2) = factor * dinv * cmplx(0.0d0, p(j+1) * w, real64)
        end do
        h = factor * h

        mag = abs(h)
        if (mag > 0.0d0) then
            g = conjg(h) / mag
            jac(i,:) = real(g * dh, real64) / this%amplitude_scale
            jac(m+i,:) = aimag(g * dh) / mag
        else
            jac(i,:) = 0.0d0
            jac(m+i,:) = 0.0d0
        end if
    end do
    where (.not.ieee_is_finite(jac)) jac = 0.0d0
end subroutine

! ------------------------------------------------------------------------------
pure function receptance_scalar(mdl, w) result(rst)
    !! Evaluates a receptance model at one frequency.
    real(real64), intent(in), dimension(:) :: mdl
        !! Parameters stored as [A1, wn1, zeta1, A2, wn2, zeta2, ...].
    real(real64), intent(in) :: w
        !! The frequency in rad/s.
    complex(real64) :: rst
        !! The frequency response.

    ! Local Variables
    integer(int32) :: j

    rst = (0.0d0, 0.0d0)
    do j = 1, size(mdl) - 2, 3
        rst = rst + mdl(j) / &
            cmplx(mdl(j+1)**2 - w**2, 2.0d0 * mdl(j+2) * mdl(j+1) * w, real64)
    end do
end function

! ------------------------------------------------------------------------------
pure function receptance_array(mdl, w) result(rst)
    !! Evaluates a receptance model at several frequencies.
    real(real64), intent(in), dimension(:) :: mdl
        !! Parameters stored as [A1, wn1, zeta1, A2, wn2, zeta2, ...].
    real(real64), intent(in), dimension(:) :: w
        !! The frequencies in rad/s.
    complex(real64), allocatable, dimension(:) :: rst
        !! The frequency response at each frequency.

    ! Local Variables
    integer(int32) :: i

    allocate(rst(size(w)))
    do i = 1, size(w)
        rst(i) = receptance_scalar(mdl, w(i))
    end do
end function

! ------------------------------------------------------------------------------
pure function accelerance_scalar(mdl, w) result(rst)
    !! Evaluates an accelerance model at one frequency.
    real(real64), intent(in), dimension(:) :: mdl
        !! Parameters stored as [A1, wn1, zeta1, A2, wn2, zeta2, ...].
    real(real64), intent(in) :: w
        !! The frequency in rad/s.
    complex(real64) :: rst
        !! The frequency response.

    rst = -w**2 * receptance_scalar(mdl, w)
end function

! ------------------------------------------------------------------------------
pure function accelerance_array(mdl, w) result(rst)
    !! Evaluates an accelerance model at several frequencies.
    real(real64), intent(in), dimension(:) :: mdl
        !! Parameters stored as [A1, wn1, zeta1, A2, wn2, zeta2, ...].
    real(real64), intent(in), dimension(:) :: w
        !! The frequencies in rad/s.
    complex(real64), allocatable, dimension(:) :: rst
        !! The frequency response at each frequency.

    ! Local Variables
    integer(int32) :: i

    allocate(rst(size(w)))
    do i = 1, size(w)
        rst(i) = accelerance_scalar(mdl, w(i))
    end do
end function

! ------------------------------------------------------------------------------
end module
