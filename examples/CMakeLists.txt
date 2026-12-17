cmake_minimum_required(VERSION 3.20)
project(griffin_examples LANGUAGES CXX)

if(NOT TARGET griffin)
  get_filename_component(griffin_root "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)
  set(griffin_lib "${griffin_root}/${CMAKE_STATIC_LIBRARY_PREFIX}griffin${CMAKE_STATIC_LIBRARY_SUFFIX}")
  if(NOT EXISTS "${griffin_lib}")
    message(FATAL_ERROR
      "GRIFFIN library not found. From examples/, build the root library first and retry.\n"
      "  cmake -S .. -B .. && cmake --build ..\n"
      "  cmake . && cmake --build .")
  endif()

  add_library(griffin STATIC IMPORTED)
  set_target_properties(griffin PROPERTIES IMPORTED_LOCATION "${griffin_lib}")
  target_include_directories(griffin INTERFACE "${griffin_root}/include")
  target_compile_features(griffin INTERFACE cxx_std_11)
endif()

foreach(example IN ITEMS sm_ewpo smeft_ewpo sm_xsc smeft_xsc)
  add_executable(${example} ${example}.cc)
  target_link_libraries(${example} PRIVATE griffin)
endforeach()
