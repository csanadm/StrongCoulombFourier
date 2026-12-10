cmake_minimum_required(VERSION 3.16)
project(StrongCoulombFourier LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# ---------------------------------------------------------------- library
add_library(fsi src/fsi_calc.cpp src/pp_fsi_compat.cpp)
target_include_directories(fsi PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
                                      $<INSTALL_INTERFACE:include>)
set_target_properties(fsi PROPERTIES POSITION_INDEPENDENT_CODE ON)

# ---------------------------------------------------------------- examples without ROOT
foreach(tool test_pp dump_pp_curves make_example_data make_example_data_general general_pairs)
  add_executable(${tool} examples/${tool}.cpp)
  target_link_libraries(${tool} PRIVATE fsi)
endforeach()

# ---------------------------------------------------------------- tests
enable_testing()
add_executable(test_general tests/test_general.cpp)
target_include_directories(test_general PRIVATE tests)
target_link_libraries(test_general PRIVATE fsi)
add_test(NAME validation COMMAND test_general)

add_executable(make_baseline tests/regression/make_baseline.cpp)
target_link_libraries(make_baseline PRIVATE fsi)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  add_test(NAME ppfsi_regression
           COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:make_baseline> -DPY=${Python3_EXECUTABLE}
                   -DSRC=${CMAKE_CURRENT_SOURCE_DIR} -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/run_regression.cmake)
endif()

# ---------------------------------------------------------------- fitter (Minuit2 from ROOT or standalone)
set(MINUIT2_DIR "" CACHE PATH "Standalone Minuit2 (with include/Minuit2 and lib/libMinuit2)")
find_package(ROOT QUIET COMPONENTS Minuit2)
if(ROOT_FOUND)
  add_executable(fit_txt examples/fit_txt.cpp)
  target_link_libraries(fit_txt PRIVATE fsi ROOT::Minuit2 ROOT::Graf ROOT::Gpad ROOT::Hist)
  target_compile_definitions(fit_txt PRIVATE FSI_WITH_ROOT)
  foreach(rx fit_txt_pp fit_pp_root plot_pp_root)
    add_executable(${rx} examples/${rx}.cpp)
    target_link_libraries(${rx} PRIVATE fsi ROOT::Minuit2 ROOT::MathCore ROOT::Graf ROOT::Gpad ROOT::Hist)
  endforeach()
elseif(MINUIT2_DIR)
  find_library(MINUIT2_LIB Minuit2 PATHS ${MINUIT2_DIR}/lib NO_DEFAULT_PATH REQUIRED)
  add_executable(fit_txt examples/fit_txt.cpp)
  target_include_directories(fit_txt PRIVATE ${MINUIT2_DIR}/include)
  target_link_libraries(fit_txt PRIVATE fsi ${MINUIT2_LIB})
else()
  message(STATUS "fit_txt not built: no ROOT and no MINUIT2_DIR")
endif()

# ---------------------------------------------------------------- install
install(TARGETS fsi EXPORT fsiTargets ARCHIVE DESTINATION lib LIBRARY DESTINATION lib)
install(FILES include/fsi_calc.hpp include/pp_fsi_calc.hpp DESTINATION include)
install(EXPORT fsiTargets NAMESPACE fsi:: DESTINATION lib/cmake/fsi)
