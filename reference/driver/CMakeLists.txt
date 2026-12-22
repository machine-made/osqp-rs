# SPDX-License-Identifier: Apache-2.0
cmake_minimum_required(VERSION 3.19)
project(osqp_reference C)

if(NOT REFERENCE_C_FLAGS MATCHES "^(-O[02] -ffp-contract=off|-O0 -ffp-contract=off --coverage)$")
  message(FATAL_ERROR "Set the reference C flags.")
endif()
set(CMAKE_PROJECT_INCLUDE "${CMAKE_CURRENT_SOURCE_DIR}/flags.cmake")
add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../../vendor/osqp" osqp)
add_executable(ref_driver ref_driver.c)
target_compile_options(ref_driver PRIVATE -Wall -Wextra -Werror -pedantic)
target_link_libraries(ref_driver PRIVATE osqpstatic m)
