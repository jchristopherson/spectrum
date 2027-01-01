add_executable(spectrum_spectral_benchmark spectral_benchmark.f90)
target_link_libraries(spectrum_spectral_benchmark PRIVATE spectrum)

add_executable(spectrum_filter_benchmark filter_benchmark.f90)
target_link_libraries(spectrum_filter_benchmark PRIVATE spectrum)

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
endif()

if (BUILD_SHARED_LIBS AND WIN32)
    foreach(benchmark spectrum_spectral_benchmark spectrum_filter_benchmark)
        add_custom_command(
            TARGET ${benchmark} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy
            $<TARGET_RUNTIME_DLLS:${benchmark}>
            $<TARGET_FILE_DIR:${benchmark}>
            COMMAND_EXPAND_LISTS
        )
    endforeach()
endif()
