 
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

option(ELSI_WITH_ELPA2024 "Use 2024 ELPA in ELSI" TRUE)

 # Variables for subproject:
 
 set(ELSI_USE_FIND_PACKAGE_MPI ON)
 set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
 set(ELSI_EXTERNAL_TARGETS)
 list(APPEND ELSI_EXTERNAL_TARGETS SCALAPACK::SCALAPACK LAPACK::LAPACK MPI::MPI_Fortran)
 #
 # Options for built-in libs
 #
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

   enable_language(CXX)
   set(CMAKE_CXX_LINKER_PREFERENCE_PROPAGATES 0)
   list(APPEND ELSI_EXTERNAL_TARGETS MPI::MPI_CXX)
 endif()
 #

 if(ELSI_TESTS)
   # We might need to pass the LIBS variables...
   set(ENABLE_TESTS ON)
 endif()
 #

 # Options for external libraries in ELSI: to be implemented

 if(ELSI_WITH_EXTERNAL_ELPA)
   # set(USE_EXTERNAL_ELPA ON)
   # ... provide the right LIB_PATH, etc
   list(APPEND ELSI_EXTERNAL_TARGETS Elpa::elpa)
 endif()

include(FetchContent)

# This could have been populated with a git submodule instantiation
 
if(EXISTS "${PROJECT_SOURCE_DIR}/External/ELSI-project/elsi_interface/CMakeLists.txt")
  set(FETCHCONTENT_SOURCE_DIR_ELSI "${PROJECT_SOURCE_DIR}/External/ELSI-project/elsi_interface")
  message(STATUS "... Configuring ELSI sources in ${PROJECT_SOURCE_DIR}/External/ELSI-project/elsi_interface")
else()
  message(STATUS "... Fetching ELSI sources from Git repository")
endif()

set(FETCHCONTENT_QUIET OFF)

FetchContent_Declare(
   elsi
   GIT_REPOSITORY https://gitlab.com/elsi_project/elsi_interface.git
   GIT_TAG        master
   ## OVERRIDE_FIND_PACKAGE
   PATCH_COMMAND patch -p1 -i ${PROJECT_SOURCE_DIR}/External/ELSI-project/Patches/targets.patch
)
FetchContent_MakeAvailable(elsi)

set(ELSI_FOUND TRUE)

 # Remove if the above works
 if(ELSI_WITH_CUDA)
   set(USE_GPU_CUDA ON)
   target_link_libraries(elsi PUBLIC CUDA::cublasLt CUDA::cublas CUDA::cudart)
   if(ELSI_WITH_ELPA2024)
     target_link_libraries(elsi PUBLIC CUDA::cusolver)
   endif()
 endif()

 if (NOT TARGET elsi::elsi)
    add_library(elsi::elsi ALIAS elsi)
 endif()

list(POP_BACK CMAKE_MESSAGE_CONTEXT)
 
