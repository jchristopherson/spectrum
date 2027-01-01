execute_process(
    COMMAND "${EXECUTABLE}" "${SCENARIO}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error
)
if (status STREQUAL "0")
    message(FATAL_ERROR "${SCENARIO}: expected a nonzero exit")
endif()
string(FIND "${output}\n${error}" "${EXPECTED}" position)
if (position EQUAL -1)
    message(FATAL_ERROR "${SCENARIO}: expected '${EXPECTED}', got: ${error}")
endif()
