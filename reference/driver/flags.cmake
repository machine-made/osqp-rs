# SPDX-License-Identifier: Apache-2.0
# Both upstream projects add -O3. Reset the flags at each directory end.
# This sets the flags before CMake writes the compile commands.
cmake_language(DEFER CALL set CMAKE_C_FLAGS "${REFERENCE_C_FLAGS}")
