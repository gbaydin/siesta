#
#
# -- Search for ELSI using pkg-config data by default
#

option(SEARCH_ELSI_PKGCONF "Use ELSI pkg-conf file" TRUE)

if(SEARCH_ELSI_PKGCONF)

 # This seems to work better with external libraries (including CUDA), since somehow all the pieces
 # for the link are specified in the elsi.pc file.
 # (see https://gitlab.com/elsi_project/elsi_interface/-/issues/57)

 find_package(PkgConfig REQUIRED)
 pkg_check_modules(ELSI REQUIRED elsi>=2.9.1)
 message(STATUS "Found ELSI library (pkg-conf file) Version: ${ELSI_VERSION}")

 message(DEBUG "ELSI Libdir: ${ELSI_LIBDIR}")
 message(DEBUG "ELSI Libraries: ${ELSI_LIBRARIES}")
 message(STATUS "ELSI Link libraries: ${ELSI_LINK_LIBRARIES}")
 message(DEBUG "ELSI_INCLUDEDIR: ${ELSI_INCLUDEDIR}")
 message(STATUS "ELSI_INCLUDE_DIRS: ${ELSI_INCLUDE_DIRS}")

 add_library(elsi::elsi INTERFACE IMPORTED)
 target_link_libraries(elsi::elsi INTERFACE  ${ELSI_LINK_LIBRARIES})
 target_include_directories(elsi::elsi INTERFACE ${ELSI_INCLUDE_DIRS})

 # Check for PEXSI support in this ELSI library
 
 set(ELSI_WITH_PEXSI FALSE)
 if(ELSI_LINK_LIBRARIES MATCHES "pexsi")
  message(STATUS "The ELSI library seems to offer PEXSI (as seen in the linking string)")
  set(ELSI_WITH_PEXSI TRUE)
 endif()

else(SEARCH_ELSI_PKGCONF)

  set(ELSI_MIN_VERSION "2.5.0")
  find_package(elsi ${ELSI_MIN_VERSION} REQUIRED)
  message(STATUS "Found ELSI library (CMake package) Version: ${elsi_VERSION}")

  if(NOT TARGET elsi::elpa)
     # ELSI uses an external ELPA library
     # To link it properly, we need to add the right ELPA directory,
     # as the CMake-based ELSI package just links "-lelpa".

     message(STATUS "The found ELSI library needs an external ELPA library")
     message(STATUS "If the following does not work, re-enable SEARCH_ELSI_PKGCONF...")

     if(NOT ELPA_LIBDIR)
       # We have not searched for ELPA...
       # Since Siesta can use a native interface to ELPA, we just suggest to
       # the user to set -DSIESTA_WITH_ELPA=ON. Alternatively, the user should provide
       # the right value in ELPA_LIBDIR
       message(STATUS "**")
       message(STATUS "The found ELSI library needs an external ELPA library")
       message(STATUS "Either set -DSIESTA_WITH_ELPA=ON")
       message(STATUS "  (recommended, and you get also the native Siesta interface to ELPA)")
       message(STATUS "or set -DELPA_LIBDIR=/path/to/elpa/libdir")
       message(STATUS "  (this might not work with all compilers)")
       message(FATAL_ERROR "**")
     else()
       message(STATUS "The found ELSI library needs an external ELPA library")
       message(STATUS "Adding ELPA directory for ELSI linking: ${ELPA_LIBDIR}")
       target_link_directories(elsi::elsi INTERFACE "${ELPA_LIBDIR}")
       #
       # Note: Some compilers (e.g., maybe the NEC one) migh need access to
       # the full chain of modules. In that case we would also need:
       #     target_include_directories(elsi::elsi INTERFACE ${ELPA_FORTRAN_INC_DIRS})
       # It might be better to just 'include(search_for_elpa)' here
       # and use the variables. 
     endif()
  endif()

  if(TARGET elsi::pexsi)
    message(STATUS "The found ELSI library contains a built-in PEXSI component")
    set(ELSI_WITH_PEXSI TRUE)
  else()
    set(ELSI_WITH_PEXSI FALSE)
  endif()


endif(SEARCH_ELSI_PKGCONF)


include(CheckFortranSourceRuns)
include(CheckFortranSourceCompiles)

  set(CMAKE_REQUIRED_LIBRARIES elsi::elsi MPI::MPI_Fortran)

  # Check first whether we can link a very simple program with an "external" call
  # without adding the C++ runtime or any other libraries (e.g. MPI)
  
  check_fortran_source_compiles("program p; call elsi_get_pexsi_enabled(i); end"
    ELSI_LINKS_OK SRC_EXT F90)
  unset(CMAKE_REQUIRED_LIBRARIES)
    
  if (ELSI_LINKS_OK)
    set(CMAKE_REQUIRED_LIBRARIES elsi::elsi MPI::MPI_Fortran)
      check_fortran_source_runs("program p; call elsi_get_pexsi_enabled(i); if (i == 0) ERROR STOP 1; end"
      ELSI_WITH_PEXSI_ALT SRC_EXT F90)
    check_fortran_source_runs("program p; call elsi_get_magma_enabled(i); if (i == 0) ERROR STOP 1; end"
      ELSI_WITH_MAGMA SRC_EXT F90)
    check_fortran_source_runs("program p; call elsi_get_eigenexa_enabled(i); if (i == 0) ERROR STOP 1; end"
      ELSI_WITH_EIGENEXA SRC_EXT F90)
    check_fortran_source_runs("program p; call elsi_get_sips_enabled(i); if (i == 0) ERROR STOP 1; end"
      ELSI_WITH_SIPS SRC_EXT F90)
    unset(CMAKE_REQUIRED_LIBRARIES)

    message(STATUS "Compiled check for PEXSI: ${ELSI_WITH_PEXSI_ALT}")
    set(ELSI_WITH_PEXSI ${ELSI_WITH_PEXSI_ALT})
  else()
     message(STATUS "ELSI library does not link properly for simple tests. Falling back to textual check")
     # These to be implemented if needed (can use the calls in the client program)
     set(ELSI_WITH_MAGMA FALSE)
     set(ELSI_WITH_EIGENEXA FALSE)
     set(ELSI_WITH_SIPS FALSE)
  endif()

if(ELSI_WITH_PEXSI)

  # PEXSI is written in C++, so we need this
  # ... and maybe also to search for MPI_CXX??

  enable_language(CXX)
  # Avoid to link everything associated with PEXSI with C++
  set(CMAKE_CXX_LINKER_PREFERENCE_PROPAGATES 0)
  # We still need to link with the C++ runtime

  # This works unless ELSI is built with an external PEXSI library
  # It is also not very pretty.
  # A more portable solution involves adding a dummy C++ library to the top link step

    #- # This is a kludge to make PEXSI link with the C++ runtime
    #- # See https://cmake.cmake.narkive.com/THgbc5It/fortran-program-linked-with-c-library
    #- # We assume that ELSI links statically (it does so far)
    #- add_library(elsi-pexsi-dummy STATIC IMPORTED)
    #- set_target_properties(elsi-pexsi-dummy PROPERTIES
    #-   IMPORTED_LOCATION "${ELSI_LIBDIR}/libpexsi.a"
    #-   IMPORTED_LINK_INTERFACE_LANGUAGES "CXX"
    #- )
    #- target_link_libraries(elsi::elsi INTERFACE elsi-pexsi-dummy)

endif()

