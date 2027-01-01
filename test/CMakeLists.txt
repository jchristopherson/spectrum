set(spectrum_test_sources
    spectrum_tests.f90
    spectrum_psd_tests.f90
    spectrum_convolution_tests.f90
    spectrum_diff_tests.f90
    spectrum_integrate_tests.f90
    spectrum_filter_tests.f90
    spectrum_resample_tests.f90
    spectrum_tf_tests.f90
    spectrum_frequency_sweep_tests.f90
    spectrum_fft_tests.f90
    spectrum_controls_tests.f90
    spectrum_modeling_tests.f90
)

find_package(fortran_test_helper QUIET)
if (NOT fortran_test_helper_FOUND)
    include(FetchContent)
    FetchContent_Declare(
        fortran_test_helper
        GIT_TAG "origin/main"
        GIT_REPOSITORY https://github.com/jchristopherson/fortran_test_helper
    )
    FetchContent_MakeAvailable(fortran_test_helper)
    set(FTH_LIBRARIES fortran_test_helper)
else()
    set(FTH_LIBRARIES fortran_test_helper::fortran_test_helper)
endif()

add_executable(spectrum_tests ${spectrum_test_sources})
target_link_libraries(
    spectrum_tests
    spectrum
    ${FTH_LIBRARIES}
)
add_test(
    NAME spectrum_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:spectrum_tests>
)

add_executable(spectrum_tf_error_test spectrum_tf_error_test.f90)
target_link_libraries(spectrum_tf_error_test PRIVATE spectrum)
foreach(scenario siso-size mimo-size siso-window mimo-window
    siso-overlap-h1 siso-overlap-h2)
    if (scenario MATCHES "window")
        set(expected "window gain is zero")
    elseif (scenario MATCHES "overlap")
        set(expected "incompatible overlaps")
    else()
        set(expected "invalid size")
    endif()
    add_test(
        NAME spectrum_tf_error_${scenario}
        COMMAND ${CMAKE_COMMAND}
        "-DEXECUTABLE=$<TARGET_FILE:spectrum_tf_error_test>"
        "-DSCENARIO=${scenario}" "-DEXPECTED=${expected}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/check_tf_error.cmake"
    )
endforeach()

if (${BUILD_SHARED_LIBS} AND WIN32)
    add_custom_command(
        TARGET spectrum_tests
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy 
        $<TARGET_RUNTIME_DLLS:spectrum_tests> 
        $<TARGET_FILE_DIR:spectrum_tests>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET spectrum_tf_error_test POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<TARGET_RUNTIME_DLLS:spectrum_tf_error_test>
        $<TARGET_FILE_DIR:spectrum_tf_error_test>
        COMMAND_EXPAND_LISTS
    )
endif()
