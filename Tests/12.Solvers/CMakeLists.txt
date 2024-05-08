# 
siesta_subtest(si_default)
siesta_subtest(si_procy)
siesta_subtest(si_mrrr)
siesta_subtest(si_omm1)
siesta_subtest(si_omm2)
siesta_subtest(si_on)

if(SIESTA_WITH_ELSI)
 siesta_subtest(si-qdot-elsi-elpa LABELS long)
 siesta_subtest(sih-elsi LABELS simple)
 if(ELSI_WITH_PEXSI)
   siesta_subtest(si-qdot-elsi-pexsi LABELS long)
 endif()
endif()

if(SIESTA_WITH_PEXSI)
  siesta_subtest(si-qdot-pexsi-native EXTRA_FILES coords.Si987H372.fdf LABELS long)
endif()

