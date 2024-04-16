add_executable( orbmol_proj orbmol_proj.f90)

if( SIESTA_INSTALL )
  install(
    TARGETS orbmol_proj
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
endif()

