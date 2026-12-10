# ctest helper: dump the ppfsi regression table and compare it with the baseline from the original pp code
execute_process(COMMAND ${EXE} OUTPUT_FILE ${CMAKE_CURRENT_BINARY_DIR}/current_ppfsi.csv RESULT_VARIABLE r1)
if(NOT r1 EQUAL 0)
  message(FATAL_ERROR "make_baseline failed")
endif()
execute_process(COMMAND ${PY} ${SRC}/tests/regression/compare_csv.py ${SRC}/tests/regression/baseline_ppfsi.csv
                        ${CMAKE_CURRENT_BINARY_DIR}/current_ppfsi.csv 1e-10 RESULT_VARIABLE r2)
if(NOT r2 EQUAL 0)
  message(FATAL_ERROR "ppfsi regression differs from baseline")
endif()
