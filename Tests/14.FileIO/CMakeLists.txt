#

siesta_subtest(save_outs LABELS simple)
siesta_subtest(save_init_rho)
siesta_subtest(s_only)
siesta_subtest(write_ncdf
  NAME_ALTER write_ncdf_unpolarized
)
siesta_subtest(write_ncdf
  NAME_ALTER write_ncdf_non-collinear
  EXEC_ARGS
    "-fdf Spin:non-collinear"
)
siesta_subtest(write_ncdf
  NAME_ALTER write_ncdf_soc_off
  EXEC_ARGS
    "-fdf Spin:spin-orbit"
)
siesta_subtest(write_ncdf
  NAME_ALTER write_ncdf_soc_on
  EXEC_ARGS
    "-fdf Spin:spin-orbit+onsite"
)
siesta_subtest(denchar)
siesta_subtest(kp_file FILES_SETUP kp_file.KP)
siesta_subtest(save_dm FILES_SETUP save_dm.DM LABELS simple)
