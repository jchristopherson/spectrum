! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! The rectangular window: every sample weighted equally, the same as using no
! window.  It has the narrowest main lobe but the highest side lobes, so a
! strong tone "leaks" across the spectrum and buries weak neighbors.
!
! Usage: rectangular_example [plot.png]
program rectangular_example
    use spectrum, only : rectangular_window
    use window_plots, only : plot_window
    implicit none

    type(rectangular_window) :: win

    call plot_window(win, "Rectangular")
end program
