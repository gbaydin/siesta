 
list(APPEND CMAKE_MESSAGE_CONTEXT elsi)

include(search_for_elsi)

if (ELSI_FOUND)
 if (ELSI_WITH_PEXSI AND (NOT ELSI_HAS_PEXSI))
    message(STATUS "** Warning: Installed ELSI library does not have PEXSI")
    message(STATUS "** Warning: Falling back to compiling it from sub-project.")
    set(ELSI_FOUND FALSE)
 else()
    list(POP_BACK CMAKE_MESSAGE_CONTEXT)
    return()
 endif()
endif()

# -- Use ELSI sub-project

# To override internal option() statements with variables
# set by the parent project
set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
#
# To accept <PACKAGE>_ROOT (uppercase version) as hint
#
set(CMAKE_POLICY_DEFAULT_CMP0144 NEW)

# Note that ELPA2024 does not work on the Mac
if(APPLE)
  option(ELSI_WITH_ELPA2024 "Use 2024 ELPA in ELSI" FALSE)
else()
  option(ELSI_WITH_ELPA2024 "Use 2024 ELPA in ELSI" TRUE)
endif()

# Should these options be passed to the top level?
# Note that ELSI_WITH_PEXSI triggers the enabling of CXX, which can only be
# done at the top level. It is set to FALSE here.
#
option(ELSI_WITH_CUDA "Use CUDA in ELSI" FALSE)
option(ELSI_WITH_EXTERNAL_ELPA "Use an external ELPA library in ELSI" FALSE)
option(ELSI_WITH_PEXSI "Enable PEXSI in ELSI" FALSE)
option(ELSI_WITH_EXTERNAL_PEXSI "Use an external PEXSI library in ELSI" FALSE)
option(ELSI_WITH_TESTS "Compile (Fortran) tests in ELSI" TRUE)
option(ELSI_WITH_C_TESTS "Compile (C) tests in ELSI" FALSE)

# Variables for subproject:

 # So that we do not need to use the MPI compilers
 # If this feature ever stops working, we can enable the following

 if (FALSE)
   set(CMAKE_Fortran_COMPILER ${MPI_Fortran_COMPILER} CACHE STRING "new Fortran compiler")
   set(CMAKE_C_COMPILER ${MPI_C_COMPILER} CACHE STRING "new C compiler")
   set(CMAKE_CXX_COMPILER ${MPI_CXX_COMPILER} CACHE STRING "new CXX compiler")
 else()
   set(ELSI_USE_FIND_PACKAGE_MPI ON)
 endif()

 # Setup proper dependency targets list for ELSI
 set(ELSI_EXTERNAL_TARGETS)
 # Maybe just SCALAPACK::SCALAPACK ?
 # Note that when using ELSI_USE_FIND_PACKAGE_MPI, ELSI's CMake scripts add transitive
 # dependencies to MPI::MPI_C and MPI::MPI_Fortran
 
 list(APPEND ELSI_EXTERNAL_TARGETS SCALAPACK::SCALAPACK LAPACK::LAPACK)
 #
 # Options for built-in libs
 #

 # 2020 adn 2024 are the only supported versions
 if(ELSI_WITH_ELPA2024)
   set(USE_ELPA_2024 ON)
 endif()

 if(ELSI_WITH_CUDA)
   set(USE_GPU_CUDA ON)
   set(CMAKE_CUDA_ARCHITECTURES 80)
   set(CMAKE_CUDA_FLAGS "-arch=sm_${CMAKE_CUDA_ARCHITECTURES} -O3 -std=c++11")
   find_package(CUDAToolkit REQUIRED)
   list(APPEND ELSI_EXTERNAL_TARGETS CUDA::cublasLt CUDA::cublas CUDA::cudart)
   if(ELSI_WITH_ELPA2024)
     list(APPEND ELSI_EXTERNAL_TARGETS CUDA::cusolver)
   endif()
   message("CMAKE_CUDA_FLAGS: ${CMAKE_CUDA_FLAGS}")
   set(ELSI_HAS_CUDA ON)
 endif()

 if(ELSI_WITH_PEXSI)
   set(ENABLE_PEXSI ON)
   set(ELSI_HAS_PEXSI ON)
   ## list(APPEND ELSI_EXTERNAL_TARGETS MPI::MPI_CXX)
 endif()
 #
 # Direct transcription of wrapper options to ELSI options via variables
 #
 set(ENABLE_TESTS ${ELSI_WITH_TESTS})
 set(ENABLE_C_TESTS ${ELSI_WITH_C_TESTS})


 # Handle external solver libraries in ELSI (just ELPA for now)

 if(ELSI_WITH_EXTERNAL_ELPA)
   if (NOT TARGET Elpa::elpa)
     message(STATUS "Looking for pre-compiled ELPA library for ELSI sub-project...")
     find_package(CustomElpa)
     if (NOT ELPA_FOUND)
        message(WARNING "External ELPA library not found for ELSI sub-project. Falling back to internal ELPA in ELSI")
     endif()
   endif()

   if (TARGET Elpa::elpa)
     message(STATUS "Using external ELPA for ELSI compilation")
     list(APPEND ELSI_EXTERNAL_TARGETS Elpa::elpa)
     set(USE_EXTERNAL_ELPA ON)
     set(ELSI_HAS_EXTERNAL_ELPA ON)
   endif()
 endif()

message(STATUS " ** External targets passed to ELSI via LIBS:")

foreach(_tgt ${ELSI_EXTERNAL_TARGETS})
  message(STATUS " --> ${_tgt}")
endforeach()

# LIBS is a cache variable in ELSI

# Policy 126 was introduced in CMake 3.21, too new for us, so we
# cannot rely on the NEW behavior, and have to set LIBS as a cache
# variable, otherwise it would be removed by the setting in ELSI

#
# If the parent project is using LIBS in the cache for something else, we should save its value,
# and restore it later
#
if(DEFINED CACHE{LIBS})
  message(WARNING "The LIBS variable has been set AS CACHE (${LIBS}) by project ${PROJECT_NAME}")
  set(_SAVED_CACHE_LIBS ${LIBS})
  set(LIBS "${ELSI_EXTERNAL_TARGETS}" CACHE STRING "LIBS as targets" FORCE)
else()
  set(LIBS "${ELSI_EXTERNAL_TARGETS}" CACHE STRING "LIBS as targets")
endif()

include(FetchContent)

# This could have been populated with a git submodule instantiation, for example, BUT
# take into account that if this source is found it will not be patched
 
if(EXISTS "${PROJECT_SOURCE_DIR}/External/ELSI-project/elsi_interface/CMakeLists.txt")
  set(FETCHCONTENT_SOURCE_DIR_ELSI "${PROJECT_SOURCE_DIR}/External/ELSI-project/elsi_interface")
  message(STATUS "... Configuring ELSI sources in ${PROJECT_SOURCE_DIR}/External/ELSI-project/elsi_interface")
else()
  message(STATUS "... Fetching ELSI sources from Git repository (and patching if needed)")
endif()

set(FETCHCONTENT_QUIET OFF)

FetchContent_Declare(
   elsi
   GIT_REPOSITORY https://gitlab.com/garalb/elsi_interface.git
   GIT_TAG        master--subproject
   ## For later -- OVERRIDE_FIND_PACKAGE
   ## Patching is no longer needed (it might be in the future)
   ## PATCH_COMMAND patch -p1 -i ${PROJECT_SOURCE_DIR}/External/ELSI-project/Patches/targets.patch
   UPDATE_DISCONNECTED true
   UPDATE_COMMAND ""
)
  # Slightly indirect way to avoid re-patching if CMake is invoked again.
  # The call to _Populate, as opposed to _MakeAvailable, seems not to
  # apply the patching step a second time...
  # (set -DFETCHCONTENT_QUIET=OFF to see the internal messages)
  #
  # The variable elsi_POPULATED is not stored in the cache,
  # and thus not saved across invocations of CMake. It is only useful
  # when the subproject might be added at several places in a given
  # CMake run.
  #
  FetchContent_GetProperties(elsi)

  if(NOT elsi_POPULATED)
    # Fetch the content using previously declared details
    message(STATUS "Populating elsi...")
    FetchContent_Populate(elsi)

    # Set custom variables, policies, etc.
    # ...
  endif()

  ##  Direct way, but will involve re-patching, and thus errors, if
  ##  CMake is re-run.
  ##
  ## FetchContent_MakeAvailable(elsi)

  # Bring the populated content into the build
  message(STATUS "Adding subdirectory ${elsi_SOURCE_DIR}")

  add_subdirectory("${elsi_SOURCE_DIR}" "${elsi_BINARY_DIR}")
  if(NOT EXISTS "${elsi_BINARY_DIR}/include")
     make_directory("${elsi_BINARY_DIR}/include")
  endif()

  set(ELSI_FOUND TRUE)

  if (NOT TARGET elsi::elsi)
   add_library(elsi::elsi INTERFACE IMPORTED GLOBAL)
   target_link_libraries(elsi::elsi INTERFACE elsi)
  endif()

  # Pass result variables upstream

  set(ELSI_FOUND ${ELSI_FOUND} PARENT_SCOPE)
  set(ELSI_HAS_PEXSI ${ELSI_HAS_PEXSI} PARENT_SCOPE)
  set(ELSI_HAS_CUDA ${ELSI_HAS_CUDA} PARENT_SCOPE)

  if(DEFINED _SAVED_CACHE_LIBS)
     set(LIBS "${_SAVED_CACHE_LIBS}" CACHE STRING "Restored ${PROJECT_NAME} LIBS" FORCE)
  endif()

list(POP_BACK CMAKE_MESSAGE_CONTEXT)
 
