if( NOT (SIESTA_WITH_MPI AND NOT SIESTA_WITH_NO_MPI_INTERFACES) )
  # this package should not be added
  message(WARNING "${CMAKE_CURRENT_SOURCE_DIR} skipped due to missing MPI support")
  return()
endif()

set(top_srcdir "${PROJECT_SOURCE_DIR}/Src")

# ProtoNEB: Uses the MPI dispatch
#
siesta_add_executable(SIESTA_protoNEB_exe
  CUSTOM_TARGET protoNEB
  NAMESPACE_TARGET protoNEB_exe

   ${top_srcdir}/reinit_m.F90
   ${top_srcdir}/siesta_cmlsubs.F90
   ${top_srcdir}/siesta_init.F
   ${top_srcdir}/m_io_yaml.F90
   ${top_srcdir}/siesta_end.F
   ${top_srcdir}/fsiesta_mpi.F90
   ${top_srcdir}/init_output.f90

    protoNEB.F90
)

target_link_libraries(
  SIESTA_protoNEB_exe
  PRIVATE
  SIESTA_libsiesta
  )

if( SIESTA_INSTALL )
  install(
    TARGETS SIESTA_protoNEB_exe
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
endif()

