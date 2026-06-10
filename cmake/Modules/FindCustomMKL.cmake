# Distributed under the OSI-approved BSD 2-Clause License.
#
# Copyright (C) 2022  DFTB+ developers group (derivation of FindCustomLapack.cmake)
#

#[=======================================================================[.rst:
FindCustomMKL
----------------

Finds the MKL library.

NOTE: This only works when the environment variable MKLROOT/MKL_ROOT is defined
according to the MKL modules.

This will expose the MKL installation directory and then the MKLConfig is
findable.

This checks whether we can locate MKL through find_package and then
wraps details. Nothing more than that.

Subsequent details should decide on BLAS implementations, say if multiple
are found, then choose one.

Imported Targets
^^^^^^^^^^^^^^^^

See MKLConfig.cmake for details.

Result Variables
^^^^^^^^^^^^^^^^

See MKLConfig.cmake for details.

#]=======================================================================]

# indent for cleaner output
message(STATUS "Parsing MKL options (requires oneAPI>=2021.3)")
# see here for when it got introduced:
#https://www.intel.com/content/www/us/en/docs/onemkl/developer-guide-macos/2023-0/cmake-config-for-onemkl.html
list(APPEND CMAKE_MESSAGE_INDENT "  ")

# Determine if BLAS_LIBRARY contains MKL
string(TOLOWER "${BLAS_LIBRARY}" blas_library_lower)
string(TOLOWER "${LAPACK_LIBRARY}" lapack_library_lower)
string(TOLOWER "${SCALAPACK_LIBRARY}" scalapack_library_lower)
if(NOT DEFINED FFTW_LIBRARIES)
  string(TOLOWER "${FFTW_LIBRARY}" fftw_library_lower)
else()
  string(TOLOWER "${FFTW_LIBRARIES}" fftw_library_lower)
endif()

# The logic for using MKL is the following:
# If any
#  BLAS_LIBRARY
#  LAPACK_LIBRARY
#  SCALAPACK_LIBRARY
#  FFTW_LIBRARY|FFTW_LIBRARIES
# Are defined as =mkl
# Then we will use MKL and populate the previous
# libraries with the same, except if they are
# defined to something not equaling "MKL".
# It needs to be outside since the MKL could be located in other packages.
if("${blas_library_lower}" STREQUAL "mkl" OR NOT DEFINED BLAS_LIBRARY)
  set(ENABLE_BLAS95 ON)
endif()
if("${lapack_library_lower}" STREQUAL "mkl" OR NOT DEFINED LAPACK_LIBRARY)
  set(ENABLE_LAPACK95 ON)
  if(NOT DEFINED BLAS_LIBRARY)
    set(ENABLE_BLAS95 ON)
  endif()
endif()
if(SIESTA_WITH_MPI OR MPI_Fortran_FOUND) # only here!
  if("${scalapack_library_lower}" STREQUAL "mkl" OR
      NOT DEFINED SCALAPACK_LIBRARY)
    set(ENABLE_SCALAPACK ON)
    if(NOT DEFINED LAPACK_LIBRARY)
      set(ENABLE_LAPACK95 ON)
    endif()
    if(NOT DEFINED BLAS_LIBRARY)
      set(ENABLE_BLAS95 ON)
    endif()
  endif()
endif()
if(SIESTA_WITH_FFTW OR (NOT DEFINED SIESTA_WITH_FFTW))
  if(("${fftw_library_lower}" STREQUAL "mkl") OR
      ("${fftw_library_lower}" STREQUAL ""))
    set(ENABLE_DFT ON)
  endif()
endif()

# Check if we should do the discovery of MKLConfig, or whether it has already been
# found.
foreach(com IN ITEMS C CXX Fortran)
  if(DEFINED CMAKE_${com}_COMPILER_ID)
    set(_old_CMAKE_${com}_COMPILER_ID "${CMAKE_${com}_COMPILER_ID}")
  endif()
endforeach()

if(TARGET MKL::MKL)

  set(CUSTOMMKL_FOUND True)
  set(CustomMKL_FOUND True)
  if(NOT DEFINED MKL_FOUND)
    set(MKL_FOUND True)
  endif()

else()

  # Specify the interfaces
  if(NOT DEFINED MKL_INTERFACE)
    set(MKL_INTERFACE lp64)
  endif()

  # Specify link-options for MKL
  if(NOT DEFINED MKL_LINK)
    if(BUILD_SHARED_LIBS OR SIESTA_WITH_ELPA OR SIESTA_WITH_ELSI)
      set(MKL_LINK dynamic)
    else()
      set(MKL_LINK static)
    endif()
  endif()

  # Determine threading for MKL
  if(CMAKE_Fortran_COMPILER_ID MATCHES GNU)
    set(mkl_threading_default gnu_thread)
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES Intel)
    set(mkl_threading_default intel_thread)
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES NVHPC)
    # This is to signal to MKLConfig that we really need
    # GNU compiler.
    # It is far from elegant, and really BAD
    # But in this way, we don't rely on the 
    #foreach(com IN ITEMS C CXX Fortran)
    #  if(DEFINED CMAKE_${com}_COMPILER_ID)
    #    set(CMAKE_${com}_COMPILER_ID GNU)
    #  endif()
    #endforeach()
    # Default to intel_thread, the above is to
    # have it for future compilers which are not handled in
    # MKL config.
    set(mkl_threading_default intel_thread)
  else()
    set(mkl_threading_default sequential)
  endif()

  # Initialize the threading
  if(NOT DEFINED MKL_THREADING)

    # Only if unset
    if(SIESTA_WITH_OPENMP)
      set(MKL_THREADING "${mkl_threading_default}")
    else()
      set(MKL_THREADING sequential)
    endif()

  endif()

  # Initialize the backend
  if(MPI_Fortran_FOUND AND NOT DEFINED MKL_MPI)
    message(STATUS "Requesting MPI vendor ${SIESTA_MPI_VENDOR}.")
    set(MKL_MPI "${SIESTA_MPI_VENDOR}")
  endif()

  # Use MKLConfig.cmake and detect libraries
  message(CHECK_START "Locating MKL configuration")
  find_package(MKL CONFIG)

  if(TARGET MKL::MKL)
    message(CHECK_PASS "found")
    set(CUSTOMMKL_FOUND TRUE)
    set(CustomMKL_FOUND TRUE)
    if(NOT DEFINED MKL_FOUND)
      set(MKL_FOUND TRUE)
    endif()
  else()
    message(CHECK_FAIL "not found")
    set(CUSTOMMKL_FOUND FALSE)
    set(CustomMKL_FOUND FALSE)
    if(NOT DEFINED MKL_FOUND)
      set(MKL_FOUND FALSE)
    endif()
  endif()

  mark_as_advanced(
    MKL_MPI
    MKL_INTERFACE
    MKL_LINK
    MKL_THREADING
    )

endif()

if(TARGET MKL::MKL)
  message(CHECK_START "Interfacing MKL to libraries")
  list(APPEND CMAKE_MESSAGE_INDENT " - ")
  # When a user requests MKL as the blas library, we do this:
  macro(custommkl_interface_target enable_var target)
    if("${${enable_var}}" AND NOT TARGET "${target}")
      message(STATUS "${target}")
      add_library(${target} INTERFACE IMPORTED)
      # Everything is packed in MKL::MKL
      target_link_libraries(${target} INTERFACE MKL::MKL)
      foreach(arg_var IN ITEMS ${ARGN})
        set(${arg_var} TRUE)
      endforeach()
    endif()
  endmacro()

  custommkl_interface_target(ENABLE_BLAS95 BLAS::BLAS
    BLAS_FOUND)
  custommkl_interface_target(ENABLE_LAPACK95 LAPACK::LAPACK
    LAPACK_FOUND)
  custommkl_interface_target(ENABLE_SCALAPACK SCALAPACK::SCALAPACK
    SCALAPACK_FOUND)
  if(SCALAPACK_FOUND)
    # Correct such that MKL::MKL relies on MPI
    # We can't only do this on SCALAPACK since *everything*
    # is packed into MKL::MKL. This means that basic BLAS
    # linking won't work as blacs_* is also linked
    # together. It complicates things, but the way
    # MKL works, means this is necessary.
    target_link_libraries(MKL::MKL
      INTERFACE MPI::MPI_Fortran
    )
  endif()

  # TODO, add _THREAD/OPENMP_LIB_FOUND variables if required
  custommkl_interface_target(ENABLE_DFT FFTW::Float
    FFTW_FOUND FFTW_FLOAT_LIB_FOUND FFTW_FLOAT_MPI_LIB_FOUND)
  custommkl_interface_target(ENABLE_DFT FFTW::Double
    FFTW_FOUND FFTW_DOUBLE_LIB_FOUND FFTW_DOUBLE_MPI_LIB_FOUND)
  if(FFTW_FOUND)
    # The FFTW include directories are not added, so let's do that
    # TODO do a better check/search for fftw3.f03
    message(CHECK_START "Searching for fftw3.f03")
    find_file(
      _mkl_fftw_fortran_interface
      NAMES fftw3.f03
      HINTS ${MKL_INCLUDE}
      PATH_SUFFIXES fftw modules fftw/modules
      DOC "Location of MKL fftw3.f03 file searched in MKL_INCLUDE"
      NO_DEFAULT_PATH
    )
    if( _mkl_fftw_fortran_interface )
      message(CHECK_PASS "found ${_mkl_fftw_fortran_interface}")
      cmake_path(GET _mkl_fftw_fortran_interface
        PARENT_PATH _mkl_fftw_fortran_include
      )
      # Strip the file so we get the directory
      target_include_directories(FFTW::Float
        BEFORE INTERFACE
        "${_mkl_fftw_fortran_include}"
      )
      target_include_directories(FFTW::Double
        BEFORE INTERFACE
        "${_mkl_fftw_fortran_include}"
      )
    else()
      # Forcefully set fftw to not be found!
      set(FFTW_FOUND FALSE)
      set(FFTW_FLOAT_LIB_FOUND FALSE)
      set(FFTW_FLOAT_MPI_LIB_FOUND FALSE)
      set(FFTW_DOUBLE_LIB_FOUND FALSE)
      set(FFTW_DOUBLE_MPI_LIB_FOUND FALSE)
      message(CHECK_FAIL "not found, checked in ${MKL_INCLUDE}")
    endif()
  endif()
endif()

# Clean input variables for MKL
unset(ENABLE_BLAS95)
unset(ENABLE_LAPACK95)
unset(ENABLE_SCALAPACK)
unset(ENABLE_DFT)
foreach(com IN ITEMS C CXX Fortran)
  if(DEFINED CMAKE_${com}_COMPILER_ID)
    set(CMAKE_${com}_COMPILER_ID "${_old_CMAKE_${com}_COMPILER_ID}")
    unset(_old_CMAKE_${com}_COMPILER_ID)
  endif()
endforeach()

list(POP_BACK CMAKE_MESSAGE_INDENT)
list(POP_BACK CMAKE_MESSAGE_INDENT)
