foreach(example IN ITEMS sm_ewpo smeft_ewpo sm_xsc smeft_xsc)
  add_executable(${example} ${example}.cc)
  target_link_libraries(${example} PRIVATE GRIFFIN::griffin)
endforeach()
