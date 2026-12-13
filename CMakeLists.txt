cmake_minimum_required(VERSION 3.16)
project(groove_sdf VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_library(groove_sdf INTERFACE)
target_include_directories(groove_sdf INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_compile_features(groove_sdf INTERFACE cxx_std_17)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  add_compile_options(-Wall -Wextra)
endif()

add_executable(groove_demo examples/demo.cpp)
target_link_libraries(groove_demo PRIVATE groove_sdf)

enable_testing()
add_executable(groove_tests tests/test_main.cpp)
target_link_libraries(groove_tests PRIVATE groove_sdf)
add_test(NAME groove_tests COMMAND groove_tests)
