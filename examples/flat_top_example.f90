! Copyright (c) 2023-2027 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! The flat-top window: its main lobe is flat across the middle, so a tone's
! amplitude is read accurately even when it falls between two bins.  The main
! lobe is very wide, so close tones merge.
!
! Usage: flat_top_example [plot.png]
program flat_top_example
    use spectrum, only : flat_top_window
    use window_plots, only : plot_window
    implicit none

    type(flat_top_window) :: win

    call plot_window(win, "Flat top")
end program
