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
module spectrum_frequency_response
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use lapack, only : ZGELSY
    implicit none
    private
    public :: frf_excitation
    public :: linear_frf

    abstract interface
        subroutine frf_excitation(omega, frc, args)
            !! Defines the interface to a routine for defining the forcing
            !! function for a modal frequency analysis.
            use iso_fortran_env, only : real64
            real(real64), intent(in) :: omega
                !! The excitation frequency, in rad/s.
            complex(real64), intent(out), dimension(:) :: frc
                !! An N-element array where the forcing function should be
                !! written.
            class(*), intent(in), optional :: args
                !! An optional argument that can be used to communicate with
                !! the outside world.
        end subroutine
    end interface

contains
! ------------------------------------------------------------------------------
    pure subroutine dynamic_stiffness_dense(omega, mass, damp, stiff, dyn_stiff)
        !! Computes the dynamic stiffness matrix at the specified frequency 
        !! such that /( K_{dyn}(\omega) = K - \omega^{2} M + j \omega C /).
        real(real64), intent(in) :: omega
            !! The frequency, in rad/s.
        real(real64), intent(in), dimension(:,:) :: mass
            !! The N-by-N mass matrix.
        real(real64), intent(in), dimension(:,:) :: damp
            !! The N-by-N damping matrix.
        real(real64), intent(in), dimension(:,:) :: stiff
            !! The N-by-N stiffness matrix.
        complex(real64), intent(out), dimension(:,:) :: dyn_stiff
            !! The N-by-N dynamic stiffness matrix.

        ! Parameters
        complex(real64), parameter :: j = (0.0d0, 1.0d0)

        ! Local Variables
        integer :: n

        ! Input Checking
        n = size(mass, 1)
        if (n < 1 .or. size(mass, 2) /= n) &
            error stop "dynamic_stiffness_dense: mass must be non-empty and square"
        if (size(damp, 1) /= n .or. size(damp, 2) /= n) &
            error stop "dynamic_stiffness_dense: damping matrix has invalid dimensions"
        if (size(stiff, 1) /= n .or. size(stiff, 2) /= n) &
            error stop "dynamic_stiffness_dense: stiffness matrix has invalid dimensions"
        if (size(dyn_stiff, 1) /= n .or. size(dyn_stiff, 2) /= n) &
            error stop "dynamic_stiffness_dense: output matrix has invalid dimensions"
        if (.not.ieee_is_finite(omega) .or. .not.all(ieee_is_finite(mass)) .or. &
            .not.all(ieee_is_finite(damp)) .or. .not.all(ieee_is_finite(stiff))) &
            error stop "dynamic_stiffness_dense: inputs must be finite"

        ! Process
        dyn_stiff = stiff - omega**2 * mass + j * omega * damp
        if (.not.all(ieee_is_finite(real(dyn_stiff))) .or. &
            .not.all(ieee_is_finite(aimag(dyn_stiff)))) &
            error stop "dynamic_stiffness_dense: result contains non-finite values"
    end subroutine

! ------------------------------------------------------------------------------
    function linear_frf(mass, damp, stiff, omega, frc, ranks, args) result(rst)
        !! Computes the frequency response functions for a multi-degree-of-freedom
        !! system that has a general damping matrix, and is not necessarily 
        !! symmetric.  The problem is treated as the solution to the linear
        !! system \( \left( K - \omega^{2} M + j \omega C \right) H(\omega) = 
        !! F(\omega) \).
        real(real64), intent(in), dimension(:,:) :: mass
            !! The N-by-N mass matrix.
        real(real64), intent(in), dimension(:,:) :: damp
            !! The N-by-N damping matrix.
        real(real64), intent(in), dimension(:,:) :: stiff
            !! The N-by-N stiffness matrix.
        real(real64), intent(in), dimension(:) :: omega
            !! An M-element array of frequency values at which to evaluate the
            !! frequency response functions, in units of rad/s.
        procedure(frf_excitation), pointer, intent(in) :: frc
            !! A pointer to a routine used to compute the forcing function.
        integer, intent(out), optional, dimension(:) :: ranks
            !! Provides information on the rank of the dynamic stiffness matrix
            !! for each frequency.  If provided, this array must be the same
            !! length as `omega`.
        class(*), intent(in), optional :: args
            !! An optional argument that can be used to communicate with
            !! the outside world.
        complex(real64), allocatable, dimension(:,:) :: rst
            !! The resulting M-by-N matrix containing the N frequency responses
            !! for each of the M frequencies in `omega`.

        ! Parameters
        complex(real64), parameter :: j = (0.0d0, 1.0d0)

        ! Local Variables
        integer :: i, m, n, lwork, lrwork, rnk, info
        integer, allocatable, dimension(:) :: jpvt
        real(real64) :: rcond
        real(real64), allocatable, dimension(:) :: rwork
        complex(real64), allocatable, dimension(:) :: work
        complex(real64), allocatable, dimension(:,:) :: K_dyn
        complex(real64) :: dummy(1), temp(1)

        ! Input Checking
        m = size(omega)
        n = size(mass, 1)
        if (n < 1 .or. size(mass, 2) /= n) &
            error stop "linear_frf: mass must be non-empty and square"
        if (size(damp, 1) /= n .or. size(damp, 2) /= n) &
            error stop "linear_frf: damping matrix has invalid dimensions"
        if (size(stiff, 1) /= n .or. size(stiff, 2) /= n) &
            error stop "linear_frf: stiffness matrix has invalid dimensions"
        if (m < 1) error stop "linear_frf: omega must not be empty"
        if (.not.associated(frc)) error stop "linear_frf: forcing function is not associated"
        if (.not.all(ieee_is_finite(omega)) .or. .not.all(ieee_is_finite(mass)) .or. &
            .not.all(ieee_is_finite(damp)) .or. .not.all(ieee_is_finite(stiff))) &
            error stop "linear_frf: inputs must be finite"
        if (present(ranks)) then
            if (size(ranks) /= m) error stop "linear_frf: ranks has invalid size"
        end if

        ! Initialization
        if (n > huge(lrwork) / 2) error stop "linear_frf: system size is too large"
        lrwork = 2 * n
        rcond = epsilon(rcond)

        ! Memory Allocations
        allocate( &
            rst(m, n), &
            jpvt(n), &
            rwork(lrwork), &
            K_dyn(n, n) &
        )

        ! Determine an appropriate workspace
        K_dyn = (0.0d0, 0.0d0)
        dummy = (0.0d0, 0.0d0)
        jpvt = 0
        call ZGELSY(n, n, 1, K_dyn, n, dummy, n, jpvt, rcond, rnk, temp, &
            -1, rwork, info)
        if (info /= 0) error stop "linear_frf: LAPACK workspace query failed"
        if (.not.ieee_is_finite(real(temp(1), real64)) .or. &
            real(temp(1), real64) < 1.0d0 .or. &
            real(temp(1), real64) > real(huge(lwork), real64)) &
            error stop "linear_frf: LAPACK returned an invalid workspace size"
        lwork = int(real(temp(1), real64))
        allocate(work(lwork))

        ! Loop over each frequency and solve the linear system
        do i = 1, m
            ! Evaluate the forcing function
            call frc(omega(i), rst(i,:), args)
            if (.not.all(ieee_is_finite(real(rst(i,:)))) .or. &
                .not.all(ieee_is_finite(aimag(rst(i,:))))) &
                error stop "linear_frf: forcing function returned non-finite values"

            ! Evaluate the dynamic stiffness
            call dynamic_stiffness_dense(omega(i), mass, damp, stiff, K_dyn)

            ! Solve the linear system
            jpvt = 0
            call ZGELSY(n, n, 1, K_dyn, n, rst(i,:), n, jpvt, rcond, &
                rnk, work, lwork, rwork, info)
            if (info /= 0) error stop "linear_frf: LAPACK linear solve failed"
            if (.not.all(ieee_is_finite(real(rst(i,:)))) .or. &
                .not.all(ieee_is_finite(aimag(rst(i,:))))) &
                error stop "linear_frf: LAPACK returned non-finite response values"

            ! Store the rank?
            if (present(ranks)) then
                ranks(i) = rnk
            end if
        end do
    end function

! ------------------------------------------------------------------------------
end module