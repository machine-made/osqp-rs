# SPDX-License-Identifier: Apache-2.0
cmake_minimum_required(VERSION 3.19)
project(kkt_reference C)
if(NOT REFERENCE_C_FLAGS MATCHES "^-O[02] -ffp-contract=off$")
  message(FATAL_ERROR "Set the reference C flags.")
endif()
set(CMAKE_PROJECT_INCLUDE "${CMAKE_CURRENT_SOURCE_DIR}/../../driver/flags.cmake")
add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../../../vendor/osqp" osqp)
add_executable(kkt_driver kkt_driver.c)
target_include_directories(kkt_driver PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../../../vendor/osqp/algebra/_common"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../../vendor/osqp/include/private")
target_compile_options(kkt_driver PRIVATE -Wall -Wextra -Werror -pedantic)
target_link_libraries(kkt_driver PRIVATE osqpstatic m)
