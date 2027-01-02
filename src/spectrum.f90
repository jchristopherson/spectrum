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
module spectrum
    use spectrum_windows
    use spectrum_routines
    use spectrum_periodogram
    use spectrum_fft
    use spectrum_convolve
    use spectrum_filter
    use spectrum_filter_design
    use spectrum_tf
    use spectrum_diff
    use spectrum_integrate
    use spectrum_resample
    use spectrum_frequency_sweep
    use spectrum_controls
    use spectrum_discrete_controls
    use spectrum_controls_tuning
    use spectrum_stability
    use spectrum_regression, only : regression_statistics, fit_controls, &
        iteration_behavior, calculate_regression_statistics
    use spectrum_frf_fit
    use spectrum_system_id
    use spectrum_frequency_response
    use fftpack, only : zffti, zfftf, zfftb, dffti, dfftf, dfftb, fft, ifft, &
        fftshift, ifftshift
end module