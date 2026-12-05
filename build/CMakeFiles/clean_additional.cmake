# Additional clean files
cmake_minimum_required(VERSION 3.16)

if("${CONFIG}" STREQUAL "" OR "${CONFIG}" STREQUAL "Debug")
  file(REMOVE_RECURSE
  "CMakeFiles/scatter_autogen.dir/AutogenUsed.txt"
  "CMakeFiles/scatter_autogen.dir/ParseCache.txt"
  "scatter_autogen"
  )
endif()
