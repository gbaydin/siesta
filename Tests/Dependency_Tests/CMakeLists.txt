
if(WITH_DFTD3)
  siesta_subtest(dftd3)
endif()

# This test might fail if LUA is not present.
if(WITH_FLOOK)
  siesta_subtest(lua_h2o EXTRA_FILES siesta.lua)
endif()