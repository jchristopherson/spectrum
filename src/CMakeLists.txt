# Define the source files
add_subdirectory(fftpack)
add_subdirectory(filtering)
add_subdirectory(core)
add_subdirectory(spectral)
add_subdirectory(frf)
add_subdirectory(controls)
add_subdirectory(modeling)
set(SPECTRUM_SOURCES
    ${FFTPACK_SOURCES}
    ${SPECTRUM_CORE_SOURCES}
    ${SPECTRUM_FILTER_SOURCES}
    ${SPECTRUM_SPECTRAL_SOURCES}
    ${SPECTRUM_FRF_SOURCES}
    ${SPECTRUM_CONTROLS_SOURCES}
    ${SPECTRUM_MODELING_SOURCES}
    spectrum.f90
)

# Dependencies
include(FetchContent)
find_package(linalg 4.2.1 QUIET)
find_package(diffeq 3.7.0 QUIET)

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

if (NOT diffeq_FOUND)
    message(STATUS "DIFFEQ could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        diffeq
        GIT_REPOSITORY "https://github.com/jchristopherson/diffeq"
        GIT_TAG v3.7.0
    )
    function(spectrum_fetch_diffeq)
        set(BUILD_TESTING OFF)
        FetchContent_MakeAvailable(diffeq)
    endfunction()
    spectrum_fetch_diffeq()
    set(DIFFEQ_LIBRARIES diffeq)
else()
    set(DIFFEQ_LIBRARIES diffeq::diffeq)
endif()

# NONLIN must follow DIFFEQ so that a shared AUTODIFF dependency is configured
# as DIFFEQ requires.
find_package(nonlin 3.3.2 QUIET)
if (NOT nonlin_FOUND)
    message(STATUS "NONLIN could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        nonlin
        GIT_REPOSITORY "https://github.com/jchristopherson/nonlin"
        GIT_TAG v3.3.2
    )
    function(spectrum_fetch_nonlin)
        set(BUILD_TESTING OFF)
        FetchContent_MakeAvailable(nonlin)
    endfunction()
    spectrum_fetch_nonlin()
    set(NONLIN_LIBRARIES nonlin)
else()
    set(NONLIN_LIBRARIES nonlin::nonlin)
endif()

# Build
add_library(${PROJECT_NAME} ${SPECTRUM_SOURCES})
target_link_libraries(
    ${PROJECT_NAME}
    PRIVATE
    ${LINALG_LIBRARIES}
    ${NONLIN_LIBRARIES}
    PUBLIC
    ${DIFFEQ_LIBRARIES}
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
