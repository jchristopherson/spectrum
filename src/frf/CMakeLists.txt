set(dir ${CMAKE_CURRENT_SOURCE_DIR})
set(SPECTRUM_FRF_SOURCES
    ${dir}/spectrum_tf.f90
    ${dir}/spectrum_frequency_sweep.f90
    ${dir}/spectrum_frequency_response.f90
    PARENT_SCOPE
)