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
program spectrum_frequency_response_error_test
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use spectrum_frequency_response, only : frf_excitation, linear_frf
    implicit none
    real(real64) :: mass(2,2), damp(2,2), stiff(2,2), nan, empty_omega(0)
    complex(real64), allocatable :: response(:,:)
    integer :: ranks(2)
    character(len=32) :: scenario
    procedure(frf_excitation), pointer :: frc

    mass = 1.0d0
    damp = 0.1d0
    stiff = 2.0d0
    frc => unit_force
    nan = ieee_value(0.0d0, ieee_quiet_nan)
    call get_command_argument(1, scenario)

    select case (trim(scenario))
    case ("mass-shape")
        response = linear_frf(mass(1:1,:), damp, stiff, [1.0d0, 2.0d0], frc)
    case ("matrix-shape")
        response = linear_frf(mass, damp(1:1,:), stiff, [1.0d0, 2.0d0], frc)
    case ("empty-omega")
        response = linear_frf(mass, damp, stiff, empty_omega, frc)
    case ("nonfinite-omega")
        response = linear_frf(mass, damp, stiff, [nan], frc)
    case ("overflow")
        response = linear_frf(mass, damp, stiff, [1.0d308], frc)
    case ("ranks-size")
        response = linear_frf(mass, damp, stiff, [1.0d0, 2.0d0], frc, ranks(1:1))
    case ("missing-force")
        nullify(frc)
        response = linear_frf(mass, damp, stiff, [1.0d0], frc)
    case ("nonfinite-force")
        frc => invalid_force
        response = linear_frf(mass, damp, stiff, [1.0d0], frc)
    case default
        error stop "Unknown frequency response error scenario"
    end select

contains
    subroutine unit_force(omega, frc, args)
        real(real64), intent(in) :: omega
        complex(real64), intent(out) :: frc(:)
        class(*), intent(in), optional :: args
        frc = cmplx(1.0d0, 0.0d0, real64)
    end subroutine

    subroutine invalid_force(omega, frc, args)
        real(real64), intent(in) :: omega
        complex(real64), intent(out) :: frc(:)
        class(*), intent(in), optional :: args
        frc = cmplx(ieee_value(0.0d0, ieee_quiet_nan), 0.0d0, real64)
    end subroutine
end program
