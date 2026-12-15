cmake_minimum_required(VERSION 3.20)
project(griffin_examples LANGUAGES CXX)

# Build the library when starting directly in examples/.
if(NOT TARGET griffin)
  add_subdirectory(.. build-griffin)
endif()

foreach(example IN ITEMS sm_ewpo smeft_ewpo sm_xsc smeft_xsc)
  add_executable(${example} ${example}.cc)
  target_link_libraries(${example} PRIVATE griffin)
endforeach()
