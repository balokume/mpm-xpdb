cmake_minimum_required(VERSION 3.25)
project(hybrid_sim CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_library(hybrid_sim STATIC
  src/math.cpp
  src/errors.cpp
  src/grid.cpp
  src/material.cpp
  src/snapshot.cpp
  src/world.cpp
)

target_include_directories(hybrid_sim PUBLIC include)

# C++20 must travel as usage requirement so downstream consumers that link
# hybrid_sim::hybrid_sim can compile public headers using C++20 features.
target_compile_features(hybrid_sim PUBLIC cxx_std_20)

add_library(hybrid_sim::hybrid_sim ALIAS hybrid_sim)
