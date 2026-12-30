# Optional CMAKE_PROJECT_INCLUDE for a fresh LatticeGPUStudio build directory.
# Leave the existing link targets and RUNPATH alone. Select the five new
# shared libraries only for the tagged CT GPU subprocess via LD_LIBRARY_PATH.
if(NOT PROJECT_NAME STREQUAL "LatticeGPUStudio" OR
   NOT CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  return()
endif()

function(studio_ct_apply_headers)
  if(NOT TARGET lattice_gpu OR NOT DEFINED STUDIO_CT_ROOT)
    message(FATAL_ERROR "Studio CT requires the lattice_gpu target and STUDIO_CT_ROOT")
  endif()
  file(REAL_PATH "${STUDIO_CT_ROOT}" _root)
  file(READ "${_root}/plan.json" _plan)
  foreach(_header IN ITEMS orange/OrangeTrackView.hh orange/StudioCtNav.i.hh)
    string(JSON _expected GET "${_plan}" overlay "${_header}")
    file(SHA256 "${_root}/include/${_header}" _observed)
    if(NOT _expected STREQUAL _observed)
      message(FATAL_ERROR "CT header does not match the isolated build plan")
    endif()
  endforeach()
  target_include_directories(lattice_gpu BEFORE PRIVATE
    "${_root}/include" "${CMAKE_CURRENT_FUNCTION_LIST_DIR}")
  target_compile_definitions(lattice_gpu PRIVATE STUDIO_CT_NAV=1)
  string(JSON _abi ERROR_VARIABLE _abi_error GET "${_plan}" abi)
  if(NOT _abi_error AND _abi STREQUAL "1510998019")
    target_compile_definitions(lattice_gpu PRIVATE STUDIO_CT_EXTENDED_MEDIA=1)
  endif()
  # The parent project uses target_link_libraries' plain signature.
  target_link_libraries(lattice_gpu ${CMAKE_DL_LIBS})
  message(STATUS "Enabled Studio CT header overlay at ${_root}/include")
endfunction()
cmake_language(DEFER CALL studio_ct_apply_headers)
