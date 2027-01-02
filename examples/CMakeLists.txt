# Get Dependencies
include(FetchContent)
FetchContent_Declare(
    fplot
    GIT_REPOSITORY "https://github.com/jchristopherson/fplot"
)
FetchContent_MakeAvailable(fplot)
set(fplot_LIBRARY fplot)

# Helpers shared by the examples
add_library(example_support STATIC example_support.f90)
target_link_libraries(example_support PUBLIC spectrum ${fplot_LIBRARY})
set_target_properties(example_support PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/example_support"
)
target_include_directories(example_support PUBLIC
    "${CMAKE_CURRENT_BINARY_DIR}/example_support"
)

# Spectrogram Example
add_executable(spectrogram_example spectrogram_example.f90)
target_link_libraries(spectrogram_example spectrum ${fplot_LIBRARY})

# Gaussian Filter Example
add_executable(gaussian_filter_example gaussian_filter_example.f90)
target_link_libraries(gaussian_filter_example example_support)

add_executable(gaussian_filter_example_2 gaussian_filter_example_2.f90)
target_link_libraries(gaussian_filter_example_2 example_support)

# Overlap Example
add_executable(overlap_example overlap_example.f90)
target_link_libraries(overlap_example example_support)

# PSD Example
add_executable(psd_example psd_example.f90)
target_link_libraries(psd_example spectrum ${fplot_LIBRARY})

# CSD Example
add_executable(csd_example csd_example.f90)
target_link_libraries(csd_example spectrum ${fplot_LIBRARY})

# Plotting code shared by the window examples
add_library(window_plots STATIC window_plots.f90)
target_link_libraries(window_plots PUBLIC spectrum ${fplot_LIBRARY})
set_target_properties(window_plots PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/window_plots"
)
target_include_directories(window_plots PUBLIC
    "${CMAKE_CURRENT_BINARY_DIR}/window_plots"
)

# Window Example
add_executable(window_example window_example.f90)
target_link_libraries(window_example window_plots)

# Hann Window Example
add_executable(hann_example hann_example.f90)
target_link_libraries(hann_example window_plots)

# Hamming Window Example
add_executable(hamming_example hamming_example.f90)
target_link_libraries(hamming_example window_plots)

# Welch Window Example
add_executable(welch_example welch_example.f90)
target_link_libraries(welch_example window_plots)

# Blackman-Harris Window Example
add_executable(blackman_example blackman_example.f90)
target_link_libraries(blackman_example window_plots)

# Flat-Top Window Example
add_executable(flat_top_example flat_top_example.f90)
target_link_libraries(flat_top_example window_plots)

# Rectangular Window Example
add_executable(rectangular_example rectangular_example.f90)
target_link_libraries(rectangular_example window_plots)

# Filter Example
add_executable(filter_example filter_example.f90)
target_link_libraries(filter_example example_support)

# Total Variation Filter Example
add_executable(tv_filter_example tv_filter_example.f90)
target_link_libraries(tv_filter_example example_support)

# SISO Transfer Function Example
add_executable(siso_tf_example siso_tf_example.f90)
target_link_libraries(siso_tf_example spectrum ${fplot_LIBRARY})

# MIMO Transfer Function Example
add_executable(mimo_tf_example mimo_tf_example.f90)
target_link_libraries(mimo_tf_example spectrum ${fplot_LIBRARY})

# Matrix-Defined Linear FRF Example
add_executable(linear_frf_example linear_frf_example.f90)
target_link_libraries(linear_frf_example example_support)

# Duffing Frequency Sweep Example
add_executable(duffing_sweep_example duffing_sweep_example.f90)
target_link_libraries(duffing_sweep_example spectrum ${fplot_LIBRARY})

# TVR Differentiation Example
add_executable(tvr_diff_example tvr_diff_example.f90)
target_link_libraries(tvr_diff_example example_support)

# Integration Example
add_executable(integrate_example integrate_example.f90)
target_link_libraries(integrate_example example_support)

# Remove Mean Example
add_executable(remove_mean_example remove_mean_example.f90)
target_link_libraries(remove_mean_example example_support)

# Resample Example
add_executable(resample_example resample_example.f90)
target_link_libraries(resample_example example_support)

# Filtered Derivative Example
add_executable(filtered_derivative_example filtered_derivative_example.f90)
target_link_libraries(filtered_derivative_example example_support)

# Filter Comparison Example
add_executable(filter_comparison_example filter_comparison_example.f90)
target_link_libraries(filter_comparison_example example_support)

# Filter Design Example
add_executable(filter_design_example filter_design_example.f90)
target_link_libraries(filter_design_example example_support)

# IIR Filter Design Example
add_executable(iir_filter_design_example iir_filter_design_example.f90)
target_link_libraries(iir_filter_design_example example_support)

# Controls Examples
add_executable(pid_control_example pid_control_example.f90)
target_link_libraries(pid_control_example spectrum ${fplot_LIBRARY})
set_target_properties(pid_control_example PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/pid_control_example"
)

add_executable(discrete_controls_example discrete_controls_example.f90)
target_link_libraries(discrete_controls_example spectrum ${fplot_LIBRARY})

add_executable(integral_state_feedback_example
    integral_state_feedback_example.f90)
target_link_libraries(integral_state_feedback_example spectrum ${fplot_LIBRARY})
set_target_properties(integral_state_feedback_example PROPERTIES
    Fortran_MODULE_DIRECTORY
    "${CMAKE_CURRENT_BINARY_DIR}/integral_state_feedback_example"
)

# Model Fitting Examples
add_executable(frf_fit_example frf_fit_example.f90)
target_link_libraries(frf_fit_example spectrum ${fplot_LIBRARY})

add_executable(system_id_example system_id_example.f90)
target_link_libraries(system_id_example spectrum ${fplot_LIBRARY})
set_target_properties(system_id_example PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/system_id_example"
)

# End-to-End Workflow Example
add_executable(workflow_example workflow_example.f90)
target_link_libraries(workflow_example example_support)
set_target_properties(workflow_example PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/workflow_example"
)
target_include_directories(workflow_example PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/workflow_example"
)

# Stability Example
add_executable(stability_example stability_example.f90)
target_link_libraries(stability_example spectrum ${fplot_LIBRARY})
set_target_properties(stability_example PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/stability_example"
)

#
if (${BUILD_SHARED_LIBS} AND WIN32)
    add_custom_command(
        TARGET spectrogram_example
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy 
        $<TARGET_RUNTIME_DLLS:spectrogram_example> 
        $<TARGET_FILE_DIR:spectrogram_example>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET duffing_sweep_example
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<TARGET_RUNTIME_DLLS:duffing_sweep_example>
        $<TARGET_FILE_DIR:duffing_sweep_example>
        COMMAND_EXPAND_LISTS
    )
    foreach(target frf_fit_example linear_frf_example system_id_example
            stability_example workflow_example)
        add_custom_command(
            TARGET ${target}
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy
            $<TARGET_RUNTIME_DLLS:${target}>
            $<TARGET_FILE_DIR:${target}>
            COMMAND_EXPAND_LISTS
        )
    endforeach()
endif()