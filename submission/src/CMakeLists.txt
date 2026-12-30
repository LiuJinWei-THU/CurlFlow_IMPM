cmake_minimum_required(VERSION 3.22)
project(CurlFlow LANGUAGES Fortran)
include(CTest)
set(CMAKE_Fortran_STANDARD 2008)
set(CMAKE_Fortran_STANDARD_REQUIRED ON)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  add_compile_options(-Wall -Wextra -fimplicit-none
    "$<$<CONFIG:Debug>:-fcheck=all;-ffpe-trap=invalid,zero,overflow;-fbacktrace>")
elseif(WIN32 AND CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  # Let the solver run outside of the oneAPI developer prompt.
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  add_compile_options(/fp:precise /traceback /warn:all "$<$<CONFIG:Debug>:/check:bounds;/fpe:0>")
endif()

add_library(flow mac_grid.f90 field_sampling.f90 blue_noise.f90 transport.f90 euler_step.f90)
target_sources(flow PRIVATE jagged_geometry.f90 disk_grid.f90 disk_direct.f90 disk_curl.f90 disk_trace.f90)
target_sources(flow PRIVATE tunnel_flow.f90 flip_transfer.f90)
add_executable(figure19 figure19.f90)
target_link_libraries(figure19 PRIVATE flow)
add_library(impm_flow mac_impm/transfer.f90 mac_impm/transport.f90)
target_link_libraries(impm_flow PUBLIC flow)
add_executable(mac_impm mac_impm/cylinder.f90)
target_link_libraries(mac_impm PRIVATE impm_flow)
add_executable(figure9 figure9.f90)
target_link_libraries(figure9 PRIVATE flow)
add_executable(figure17 figure17.f90)
target_link_libraries(figure17 PRIVATE flow)
if(BUILD_TESTING)
  add_executable(test_mac_impm ../tests/test_mac_impm.f90)
  target_link_libraries(test_mac_impm PRIVATE impm_flow)
  add_test(NAME mac_impm_operators COMMAND test_mac_impm)
  foreach(name projection sampling seeds transport step disk_grid disk_direct disk_curl disk_trace jagged flip_transfer)
    add_executable(test_${name} ../tests/test_${name}.f90)
    target_link_libraries(test_${name} PRIVATE flow)
    add_test(NAME ${name} COMMAND test_${name})
  endforeach()
  find_package(Python3 3.9 QUIET COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME mac_impm_cases COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/../tests/test_mac_impm.py" "$<TARGET_FILE:mac_impm>")
    add_test(NAME figure19_target COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/../tests/test_figure19.py" "$<TARGET_FILE:figure19>")
    add_test(NAME figure9_target COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/../tests/test_figure9.py" "$<TARGET_FILE:figure9>"
      "${CMAKE_CURRENT_SOURCE_DIR}/fig9.nml")
    add_test(NAME run_and_read COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/../tests/test_run.py" "$<TARGET_FILE:figure17>")
    add_test(NAME figure17_target COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/../tests/test_run.py" "$<TARGET_FILE:figure17>"
      "${CMAKE_CURRENT_SOURCE_DIR}/fig17.nml")
  endif()
endif()
