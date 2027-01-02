! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! The Hamming window: a raised cosine on a small pedestal.  The first side lobe
! is lower than the Hann window's, but the distant ones decay slowly.
!
! Usage: hamming_example [plot.png]
program hamming_example
    use spectrum, only : hamming_window
    use window_plots, only : plot_window
    implicit none

    type(hamming_window) :: win

    call plot_window(win, "Hamming")
end program
