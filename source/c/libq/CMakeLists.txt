# The Moon's position in C and on libq. GCC 16.
cmake_minimum_required(VERSION 3.30)
project(astronomy_libq C CXX)

include(FetchContent)
FetchContent_Declare(
    libq
    GIT_REPOSITORY https://github.com/PeterNeiss/libq.git
    GIT_TAG v0.15.0
    GIT_SHALLOW ON
)
FetchContent_MakeAvailable(libq)
find_package(Python3 REQUIRED COMPONENTS Interpreter)

add_library(moon OBJECT ../moon_libq.cpp)
target_link_libraries(moon PRIVATE libq::libq)
add_executable(compare compare.c)
target_link_libraries(compare PRIVATE moon m)
set_target_properties(compare PROPERTIES LINKER_LANGUAGE CXX)

enable_testing()
add_test(NAME moon COMMAND sh -c "$<TARGET_FILE:compare> | ${Python3_EXECUTABLE} -I ${CMAKE_CURRENT_SOURCE_DIR}/check.py")
