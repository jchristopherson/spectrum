set(dir ${CMAKE_CURRENT_SOURCE_DIR})
set(SPECTRUM_MODELING_SOURCES
    ${dir}/spectrum_regression.f90
    ${dir}/spectrum_frf_fit.f90
    ${dir}/spectrum_system_id.f90
    PARENT_SCOPE
)
