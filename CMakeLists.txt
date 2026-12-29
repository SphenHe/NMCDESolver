cmake_minimum_required(VERSION 3.16)
project(NMCDESolver LANGUAGES CXX)

add_library(nmc_core STATIC src/Geometry.cpp src/Iteration.cpp src/IAEAPWR3D.cpp src/Random.cpp src/Sphere.cpp)
target_include_directories(nmc_core PUBLIC include)
target_compile_features(nmc_core PUBLIC cxx_std_17)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(nmc_core PUBLIC $<$<CONFIG:Release>:-march=native>)
endif()

foreach(backend IN ITEMS DRWSolver WoSSolver WoStSolver)
    add_executable(${backend} src/main.cpp src/${backend}.cpp)
    target_link_libraries(${backend} PRIVATE nmc_core)
endforeach()
