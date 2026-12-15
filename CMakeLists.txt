# File: CMakeLists.txt
# Purpose: Build the GRIFFIN static library.
# Authors: Jackson Wallace and Lisong Chen
# Last updated: 2026-12-15

cmake_minimum_required(VERSION 3.20)
project(griffin VERSION 1.2.2 LANGUAGES CXX)

add_library(griffin STATIC
  src/core/classes.cc src/core/tools.cc
  src/sm/ff.cc src/sm/EWPOZ.cc src/sm/EWPOZ2.cc
  src/sm/deltar.cc src/sm/delrho.cc
  src/sm/xscnnlo.cc src/sm/xscaas.cc src/sm/xscnnlo2.cc
  src/numerics/B0.cc src/numerics/C0.cc src/numerics/D0.cc
  src/numerics/li.cc src/numerics/linex.cc
  src/smeft/SMEFTInput.cc src/smeft/ff0_smeft.cc
  src/smeft/EWPO_smeft.cc src/smeft/xsc_smeft.cc src/smeft/SMEFTvalG.cc
)
add_library(GRIFFIN::griffin ALIAS griffin)

target_include_directories(griffin PUBLIC include)
target_compile_features(griffin PUBLIC cxx_std_11)
set_target_properties(griffin PROPERTIES CXX_EXTENSIONS OFF)
