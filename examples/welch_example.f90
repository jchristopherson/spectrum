! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! The Welch window: a parabola.  Its main lobe is fairly narrow, with moderate
! side lobe suppression.
!
! Usage: welch_example [plot.png]
program welch_example
    use spectrum, only : welch_window
    use window_plots, only : plot_window
    implicit none

    type(welch_window) :: win

    call plot_window(win, "Welch")
end program
