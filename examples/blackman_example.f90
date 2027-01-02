! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! The Blackman-Harris window: a four-term cosine sum with very low side lobes,
! at the price of a wide main lobe.  Use it to find weak tones near strong ones
! when they are not too close together.
!
! Usage: blackman_example [plot.png]
program blackman_example
    use spectrum, only : blackman_harris_window
    use window_plots, only : plot_window
    implicit none

    type(blackman_harris_window) :: win

    call plot_window(win, "Blackman-Harris")
end program
