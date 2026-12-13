cmake_minimum_required(VERSION 3.24)
# Flang on macOS needs this before the first project() of the build.
set(CMAKE_USER_MAKE_RULES_OVERRIDE_Fortran ${TIAGO_SOURCE}/cmake/FlangAppleFrameworks.cmake)
project(TiagoConsumer LANGUAGES C Fortran)
enable_testing()
add_subdirectory("${TIAGO_SOURCE}" tiago)
add_executable(tiago_consumer consumer.f90)
target_link_libraries(tiago_consumer PRIVATE tiago_signals tiago_inference tiago_wall)
add_test(NAME consumer COMMAND tiago_consumer)
