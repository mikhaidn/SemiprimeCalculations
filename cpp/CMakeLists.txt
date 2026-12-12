cmake_minimum_required(VERSION 3.16)
project(semiprime_segment CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3")

find_package(Threads REQUIRED)

add_executable(semiprime_segment semiprime_segment.cpp)
target_link_libraries(semiprime_segment PRIVATE Threads::Threads)

add_executable(square_records square_records.cpp)
target_link_libraries(square_records PRIVATE Threads::Threads)
