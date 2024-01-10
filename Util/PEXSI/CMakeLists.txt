
add_executable(intdos2eig intdos2eig.f90)

install(
  TARGETS intdos2eig
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  )


