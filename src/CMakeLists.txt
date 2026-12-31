# Define the source files
add_subdirectory(fftpack)
set(SPECTRUM_SOURCES
    spectrum.f90
    spectrum_windows.f90
    spectrum_routines.f90
    spectrum_fft.f90
    spectrum_convolve.f90
    spectrum_filter.f90
    spectrum_filter_design.f90
    spectrum_tf.f90
    spectrum_periodogram.f90
    spectrum_diff.f90
    spectrum_integrate.f90
    spectrum_resample.f90
    ${FFTPACK_SOURCES}
)

# Dependencies
include(FetchContent)
find_package(linalg 4.2.1 QUIET)

if (NOT linalg_FOUND)
    message(STATUS "LINALG could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        linalg
        GIT_REPOSITORY "https://github.com/jchristopherson/linalg"
        GIT_TAG v4.2.1
    )
    function(spectrum_fetch_linalg)
        set(BUILD_TESTING OFF)
        FetchContent_MakeAvailable(linalg)
    endfunction()
    spectrum_fetch_linalg()
    set(LINALG_LIBRARIES linalg)
else()
    set(LINALG_LIBRARIES linalg::linalg)
endif()

# Build
add_library(${PROJECT_NAME} ${SPECTRUM_SOURCES})
target_link_libraries(
    ${PROJECT_NAME}
    PRIVATE
    ${LINALG_LIBRARIES}
)

set_target_properties(
    ${PROJECT_NAME}
    PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)

set(SPECTRUM_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/mod_files/)
file(MAKE_DIRECTORY "${SPECTRUM_MOD_DIR}")

set_target_properties(
    ${PROJECT_NAME} PROPERTIES
    Fortran_MODULE_DIRECTORY ${SPECTRUM_MOD_DIR}
)
target_include_directories(
    ${PROJECT_NAME} PUBLIC
    $<BUILD_INTERFACE:${SPECTRUM_MOD_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_MODULEDIR}>
)

# Install
install(
    TARGETS ${PROJECT_NAME}
    EXPORT ${PROJECT_NAME}-targets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(DIRECTORY ${SPECTRUM_MOD_DIR} DESTINATION ${CMAKE_INSTALL_MODULEDIR})
