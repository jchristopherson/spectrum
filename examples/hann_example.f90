! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! The Hann window: a raised cosine that falls smoothly to zero.  Its side lobes
! drop off quickly, which makes it a good general-purpose choice.
!
! Usage: hann_example [plot.png]
program hann_example
    use spectrum, only : hann_window
    use window_plots, only : plot_window
    implicit none

    type(hann_window) :: win

    call plot_window(win, "Hann")
end program
