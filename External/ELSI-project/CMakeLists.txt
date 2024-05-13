 ##include(search_for_elsi)
list(APPEND CMAKE_MESSAGE_CONTEXT elsi)

set(ELSI_USE_FIND_PACKAGE_MPI ON)
 set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
 #
 # Options
 #
 if(ELSI_WITH_PEXSI)
   set(ENABLE_PEXSI ON)
   set(ELSI_HAS_PEXSI ON PARENT_SCOPE)
 endif()
 #
 add_subdirectory("./elsi_interface")

 if (NOT TARGET elsi::elsi)
    add_library(elsi::elsi ALIAS elsi)
 endif()

list(POP_BACK CMAKE_MESSAGE_CONTEXT)
 
