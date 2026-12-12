cmake_minimum_required(VERSION 3.10)
project(cpp_bmp_huffman_omp)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Boost REQUIRED)
find_package(OpenMP)

add_executable(huffman_bench main.cpp classes.cpp)
target_link_libraries(huffman_bench PRIVATE Boost::boost pthread)
if(OpenMP_CXX_FOUND)
    target_link_libraries(huffman_bench PRIVATE OpenMP::OpenMP_CXX)
endif()
