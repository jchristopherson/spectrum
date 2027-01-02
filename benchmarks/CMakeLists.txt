add_executable(spectrum_spectral_benchmark spectral_benchmark.f90)
target_link_libraries(spectrum_spectral_benchmark PRIVATE spectrum)

add_executable(spectrum_filter_benchmark filter_benchmark.f90)
target_link_libraries(spectrum_filter_benchmark PRIVATE spectrum)

add_executable(spectrum_core_benchmark core_benchmark.f90)
target_link_libraries(spectrum_core_benchmark PRIVATE spectrum)

add_executable(spectrum_frf_benchmark frf_benchmark.f90)
target_link_libraries(spectrum_frf_benchmark PRIVATE spectrum)

add_executable(spectrum_controls_benchmark controls_benchmark.f90)
target_link_libraries(spectrum_controls_benchmark PRIVATE spectrum)

add_executable(spectrum_modeling_benchmark modeling_benchmark.f90)
target_link_libraries(spectrum_modeling_benchmark PRIVATE spectrum)

if (BUILD_TESTING)
    add_test(
        NAME filter_benchmark_gaussian
        COMMAND spectrum_filter_benchmark --profile gaussian 4096 17 1
    )
    add_test(
        NAME filter_benchmark_tv
        COMMAND spectrum_filter_benchmark --profile tv 4096 10 1
    )
    add_test(
        NAME filter_benchmark_invalid_case
        COMMAND spectrum_filter_benchmark --profile gaussian 4096 18 1
    )
    set_tests_properties(filter_benchmark_invalid_case PROPERTIES WILL_FAIL TRUE)

    add_test(
        NAME core_benchmark_convolution
        COMMAND spectrum_core_benchmark --profile convolve_full 1024 9 1
    )
    add_test(
        NAME core_benchmark_deconvolution
        COMMAND spectrum_core_benchmark --profile deconvolve_central 1024 9 1
    )
    add_test(
        NAME core_benchmark_calculus
        COMMAND spectrum_core_benchmark --profile filter_diff 4096 0 1
    )
    add_test(
        NAME core_benchmark_nonuniform
        COMMAND spectrum_core_benchmark --profile finite_nonuniform 4096 0 1
    )
    add_test(
        NAME core_benchmark_integrate
        COMMAND spectrum_core_benchmark --profile integrate 4096 0 1
    )
    add_test(
        NAME core_benchmark_tvr_sparse
        COMMAND spectrum_core_benchmark --profile tvr_sparse 256 3 1
    )
    set_tests_properties(core_benchmark_tvr_sparse PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;MKL_DYNAMIC=FALSE"
    )
    add_test(
        NAME core_benchmark_tvr_dense
        COMMAND spectrum_core_benchmark --profile tvr_dense 32 3 1
    )
    set_tests_properties(core_benchmark_tvr_dense PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;MKL_DYNAMIC=FALSE"
    )
    add_test(
        NAME core_benchmark_invalid_case
        COMMAND spectrum_core_benchmark --profile tvr_sparse 4096 3 1
    )
    set_tests_properties(core_benchmark_invalid_case PROPERTIES WILL_FAIL TRUE)

    add_test(
        NAME frf_benchmark_siso_h1
        COMMAND spectrum_frf_benchmark --profile siso_h1 256 1 1
    )
    add_test(
        NAME frf_benchmark_siso_h2
        COMMAND spectrum_frf_benchmark --profile siso_h2 256 1 1
    )
    add_test(
        NAME frf_benchmark_mimo_h1
        COMMAND spectrum_frf_benchmark --profile mimo_h1 256 2 1
    )
    add_test(
        NAME frf_benchmark_mimo_h2
        COMMAND spectrum_frf_benchmark --profile mimo_h2 256 2 1
    )
    add_test(
        NAME frf_benchmark_sweep
        COMMAND spectrum_frf_benchmark --profile frf_sweep 8 1 1
    )
    add_test(
        NAME frf_benchmark_invalid_case
        COMMAND spectrum_frf_benchmark --profile mimo_h1 256 3 1
    )
    set_tests_properties(frf_benchmark_invalid_case PROPERTIES WILL_FAIL TRUE)

    foreach(operation poles zeros freq_response ss_to_tf tf_roots c2d_zoh
        c2d_tustin d2c_zoh d2c_tustin lti_solve ise ise_discrete
        gradient_step optimize optimize_disc)
        add_test(
            NAME controls_benchmark_${operation}
            COMMAND spectrum_controls_benchmark --profile ${operation} 4 1
        )
    endforeach()
    add_test(
        NAME controls_benchmark_invalid_case
        COMMAND spectrum_controls_benchmark --profile optimize 128 1
    )
    set_tests_properties(controls_benchmark_invalid_case PROPERTIES
        WILL_FAIL TRUE)

    foreach(operation frf_eval fit_frf system_id)
        add_test(
            NAME modeling_benchmark_${operation}
            COMMAND spectrum_modeling_benchmark --profile ${operation} 256 2 1
        )
    endforeach()
    add_test(
        NAME modeling_benchmark_invalid_case
        COMMAND spectrum_modeling_benchmark --profile system_id 256 4 1
    )
    set_tests_properties(modeling_benchmark_invalid_case PROPERTIES
        WILL_FAIL TRUE)
endif()

if (BUILD_SHARED_LIBS AND WIN32)
    foreach(benchmark spectrum_spectral_benchmark spectrum_filter_benchmark
        spectrum_core_benchmark spectrum_frf_benchmark
        spectrum_controls_benchmark spectrum_modeling_benchmark)
        add_custom_command(
            TARGET ${benchmark} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy
            $<TARGET_RUNTIME_DLLS:${benchmark}>
            $<TARGET_FILE_DIR:${benchmark}>
            COMMAND_EXPAND_LISTS
        )
    endforeach()
endif()
