if( NOT SIESTA_WITH_PEXSI )
  return()
endif()

add_executable(intdos2eig intdos2eig.f90)

if( SIESTA_INSTALL )
  install(
    TARGETS intdos2eig
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
endif()

