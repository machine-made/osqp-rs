# SPDX-License-Identifier: Apache-2.0
cmake_minimum_required(VERSION 3.19)
project(linsys_reference C)
if(NOT REFERENCE_C_FLAGS MATCHES "^-O[02] -ffp-contract=off( --coverage)?$")
  message(FATAL_ERROR "Set the reference C flags.")
endif()
set(CMAKE_PROJECT_INCLUDE "${CMAKE_CURRENT_SOURCE_DIR}/../../driver/flags.cmake")
add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../../../vendor/osqp" osqp)
add_executable(linsys_driver linsys_driver.c zero_malloc.c)
target_link_options(linsys_driver PRIVATE "-Wl,--wrap=malloc")
target_include_directories(linsys_driver PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../../../vendor/osqp/include/public"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../../vendor/osqp/include/private"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../../vendor/osqp/algebra/_common"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../../vendor/osqp/algebra/builtin"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../../vendor/osqp/algebra/_common/lin_sys/qdldl"
  "${CMAKE_CURRENT_BINARY_DIR}/osqp/include/public"
  "${CMAKE_CURRENT_BINARY_DIR}/osqp/include/private"
  "${CMAKE_CURRENT_BINARY_DIR}/_deps/qdldl-build/include")
target_compile_options(linsys_driver PRIVATE -Wall -Wextra -Werror -pedantic)
target_link_libraries(linsys_driver PRIVATE osqpstatic m)
