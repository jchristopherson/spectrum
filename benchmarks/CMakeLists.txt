add_executable(spectrum_spectral_benchmark spectral_benchmark.f90)
target_link_libraries(spectrum_spectral_benchmark PRIVATE spectrum)

if (BUILD_SHARED_LIBS AND WIN32)
    add_custom_command(
        TARGET spectrum_spectral_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<TARGET_RUNTIME_DLLS:spectrum_spectral_benchmark>
        $<TARGET_FILE_DIR:spectrum_spectral_benchmark>
        COMMAND_EXPAND_LISTS
    )
endif()
