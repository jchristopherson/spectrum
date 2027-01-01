set(dir ${CMAKE_CURRENT_SOURCE_DIR})
set(SPECTRUM_SPECTRAL_SOURCES
    ${dir}/spectrum_fft.f90
    ${dir}/spectrum_spectral_core.f90
    ${dir}/spectrum_periodogram.f90
    PARENT_SCOPE
)