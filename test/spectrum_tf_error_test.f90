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
!
program spectrum_tf_error_test
    !! Exercises transfer-estimator inputs that must terminate with an error.
    use iso_fortran_env, only : real64
    use spectrum, only : hann_window, rectangular_window, &
        siso_transfer_function, mimo_transfer_function, SPCTRM_H2_ESTIMATOR
    implicit none
    type(hann_window) :: zero_window
    type(rectangular_window) :: win
    complex(real64), allocatable :: siso(:), mimo(:,:,:)
    character(len=24) :: scenario
    real(real64) :: x(4), xy(4,1), long_x(93), short_y(74)

    x = 1.0d0
    xy = 1.0d0
    long_x = 1.0d0
    short_y = 1.0d0
    win%size = 4
    zero_window%size = 1
    call get_command_argument(1, scenario)
    select case (scenario)
    case ('siso-size')
        siso = siso_transfer_function(win, x, x, nfft=3)
    case ('mimo-size')
        mimo = mimo_transfer_function(win, xy, xy, nfft=3)
    case ('siso-window')
        siso = siso_transfer_function(zero_window, x, x)
    case ('mimo-window')
        mimo = mimo_transfer_function(zero_window, xy, xy)
    case ('siso-overlap-h1')
        win%size = 7
        siso = siso_transfer_function(win, short_y, long_x)
    case ('siso-overlap-h2')
        win%size = 7
        siso = siso_transfer_function(win, long_x, short_y, &
            SPCTRM_H2_ESTIMATOR)
    case default
        error stop 'Unknown transfer error scenario'
    end select
end program
