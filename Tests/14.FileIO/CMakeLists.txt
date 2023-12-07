#

siesta_subtest(save_outs IS_SIMPLE LABELS simple)
siesta_subtest(save_init_rho)
siesta_subtest(s_only)
siesta_subtest(write_ncdf)
siesta_subtest(denchar)
siesta_subtest(kp_file EXTRA_FILES kp_file.KP)
siesta_subtest(save_dm EXTRA_FILES save_dm.DM IS_SIMPLE LABELS simple)
