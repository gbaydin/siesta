 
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

# Note that this does not work on the Mac
if(APPLE)
  option(ELSI_WITH_ELPA2024 "Use 2024 ELPA in ELSI" FALSE)
else()
  option(ELSI_WITH_ELPA2024 "Use 2024 ELPA in ELSI" TRUE)
endif()


 # Variables for subproject:
 
 set(ELSI_USE_FIND_PACKAGE_MPI ON)
 # To override internal option() statements with variables
 # set by the parent project
 set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)   

 # Setup proper dependency targets list for ELSI
 set(ELSI_EXTERNAL_TARGETS)
 # Maybe just SCALAPACK::SCALAPACK ?
 # Note that when using ELSI_USE_FIND_PACKAGE_MPI, ELSI's CMake scripts add transitive
 # dependencies to MPI::MPI_C and MPI::MPI_Fortran
 
 list(APPEND ELSI_EXTERNAL_TARGETS SCALAPACK::SCALAPACK LAPACK::LAPACK MPI::MPI_Fortran)
 #
 # Options for built-in libs
 #

 # This will default (for now) to ELPA_2020
 if(ELSI_WITH_ELPA2024)
   set(USE_ELPA_2024 ON)
 endif()

 if(ELSI_WITH_CUDA)
   set(USE_GPU_CUDA ON)
   find_package(CUDAToolkit REQUIRED)
   list(APPEND ELSI_EXTERNAL_TARGETS CUDA::cublasLt CUDA::cublas CUDA::cudart)
   if(ELSI_WITH_ELPA2024)
     list(APPEND ELSI_EXTERNAL_TARGETS CUDA::cusolver)
   endif()
 endif()

 if(ELSI_WITH_PEXSI)
   set(ENABLE_PEXSI ON)
   set(ELSI_HAS_PEXSI ON)
   list(APPEND ELSI_EXTERNAL_TARGETS MPI::MPI_CXX)
 endif()
 #

 if(ELSI_TESTS)
   set(ENABLE_TESTS ON)
 endif()
 #

 # Options for external libraries in ELSI: to be implemented

 if(ELSI_WITH_EXTERNAL_ELPA)
   if (NOT TARGET Elpa::elpa)
     message(STATUS "Looking for pre-compiled ELPA library for ELSI sub-project...")
     find_package(CustomElpa)
     if (NOT ELPA_FOUND)
        message(STATUS "External ELPA library not found for ELSI sub-project. Falling back to internal ELPA in ELSI")
     endif()
   endif()
   if (TARGET Elpa::elpa)
     message(STATUS "Using external ELPA for ELSI compilation")
     list(APPEND ELSI_EXTERNAL_TARGETS Elpa::elpa)
     set(USE_EXTERNAL_ELPA ON)
   endif()
 endif()

include(FetchContent)

# This could have been populated with a git submodule instantiation, for example, BUT
# take into account that if this source is found it will not be patched
 
if(EXISTS "${PROJECT_SOURCE_DIR}/External/ELSI-project/elsi_interface/CMakeLists.txt")
  set(FETCHCONTENT_SOURCE_DIR_ELSI "${PROJECT_SOURCE_DIR}/External/ELSI-project/elsi_interface")
  message(STATUS "... Configuring ELSI sources in ${PROJECT_SOURCE_DIR}/External/ELSI-project/elsi_interface")
else()
  message(STATUS "... Fetching ELSI sources from Git repository (and patching)")
endif()

set(FETCHCONTENT_QUIET OFF)

FetchContent_Declare(
   elsi
   GIT_REPOSITORY https://gitlab.com/elsi_project/elsi_interface.git
   GIT_TAG        master
   ## For later -- OVERRIDE_FIND_PACKAGE
   PATCH_COMMAND patch -p1 -i ${PROJECT_SOURCE_DIR}/External/ELSI-project/Patches/targets.patch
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

 set(ELSI_FOUND TRUE)

 # Remove if the above passing of targets to ELSI works
 # If not, this is needed so that the parent can use the proper CUDA dependencies.
 # (But it will not work for ELSI tests)
 ## if(ELSI_WITH_CUDA)
 ##   set(USE_GPU_CUDA ON)
 ##   target_link_libraries(elsi PUBLIC CUDA::cublasLt CUDA::cublas CUDA::cudart)
 ##   if(ELSI_WITH_ELPA2024)
 ##     target_link_libraries(elsi PUBLIC CUDA::cusolver)
 ##   endif()
 ## endif()

 if (NOT TARGET elsi::elsi)
#    add_library(elsi::elsi ALIAS elsi)
  add_library(elsi::elsi INTERFACE IMPORTED GLOBAL)
  target_link_libraries(elsi::elsi INTERFACE elsi)
 endif()

# Pass result variables upstream

set(ELSI_FOUND ${ELSI_FOUND} PARENT_SCOPE)
set(ELSI_HAS_PEXSI ${ELSI_HAS_PEXSI} PARENT_SCOPE)

list(POP_BACK CMAKE_MESSAGE_CONTEXT)
 
