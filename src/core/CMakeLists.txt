set(dir ${CMAKE_CURRENT_SOURCE_DIR})
set(SPECTRUM_CORE_SOURCES
    ${dir}/spectrum_routines.f90
    ${dir}/spectrum_convolve.f90
    ${dir}/spectrum_diff.f90
    ${dir}/spectrum_integrate.f90
    ${dir}/spectrum_windows.f90
    ${dir}/spectrum_resample.f90
    PARENT_SCOPE
)