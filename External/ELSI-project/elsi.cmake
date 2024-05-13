 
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

 # Variables for subproject:
 
 set(ELSI_USE_FIND_PACKAGE_MPI ON)
 set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
 #
 # Options
 #
 if(ELSI_WITH_PEXSI)
   set(ENABLE_PEXSI ON)
   set(ELSI_HAS_PEXSI ON)

   enable_language(CXX)
   set(CMAKE_CXX_LINKER_PREFERENCE_PROPAGATES 0)
 endif()
 #

if(EXISTS "External/ELSI-project/elsi_interface/CMakeLists.txt")
 add_subdirectory("External/ELSI-project/elsi_interface")
 set(ELSI_FOUND TRUE)
else()
 # Use FetchContent... to be implemented
 list(POP_BACK CMAKE_MESSAGE_CONTEXT)
 return()
endif()

 if (NOT TARGET elsi::elsi)
    add_library(elsi::elsi ALIAS elsi)
 endif()

list(POP_BACK CMAKE_MESSAGE_CONTEXT)
 
