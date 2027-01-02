set(dir ${CMAKE_CURRENT_SOURCE_DIR})
set(SPECTRUM_CONTROLS_SOURCES
    ${dir}/spectrum_controls_core.f90
    ${dir}/spectrum_controls.f90
    ${dir}/spectrum_discrete_controls.f90
    ${dir}/spectrum_controls_tuning.f90
    ${dir}/spectrum_stability.f90
    PARENT_SCOPE
)
