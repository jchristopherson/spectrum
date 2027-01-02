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
module spectrum_frequency_response_tests
    use iso_fortran_env, only : real64
    use spectrum_frequency_response, only : frf_excitation, linear_frf
    implicit none
    private
    public :: test_linear_frf

contains
    function test_linear_frf() result(ok)
        logical :: ok
        real(real64) :: mass(1,1), damp(1,1), stiff(1,1), omega(3)
        integer :: ranks(3), singular_rank(1), i
        complex(real64), allocatable :: response(:,:)
        complex(real64) :: expected
        procedure(frf_excitation), pointer :: frc

        mass = 1.0d0
        damp = 0.2d0
        stiff = 4.0d0
        omega = [0.0d0, 1.0d0, 2.0d0]
        frc => unit_force
        response = linear_frf(mass, damp, stiff, omega, frc, ranks)
        ok = all(shape(response) == [3, 1]) .and. all(ranks == 1)
        if (.not.ok) then
            print *, "TEST FAILED: linear_frf output shape or ranks"
            return
        end if
        do i = 1, size(omega)
            expected = 1.0d0 / cmplx(4.0d0 - omega(i)**2, 0.2d0 * omega(i), real64)
            if (abs(response(i,1) - expected) > 1.0d-13) then
                ok = .false.
                print *, "TEST FAILED: linear_frf response", i, response(i,1), expected
                return
            end if
        end do

        ! A rank-deficient dynamic stiffness is solved in the least-squares sense.
        mass = 0.0d0
        damp = 0.0d0
        stiff = 0.0d0
        response = linear_frf(mass, damp, stiff, [0.0d0], frc, singular_rank)
        ok = singular_rank(1) == 0 .and. all(response == cmplx(0.0d0, 0.0d0, real64))
        if (.not.ok) print *, "TEST FAILED: linear_frf rank-deficient solve"
    end function

    subroutine unit_force(omega, frc, args)
        real(real64), intent(in) :: omega
        complex(real64), intent(out) :: frc(:)
        class(*), intent(in), optional :: args
        frc = cmplx(1.0d0, 0.0d0, real64)
    end subroutine
end module
