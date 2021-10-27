#!/bin/bash

cd work

echo "test
DOS
CurveAll
Fe " > test.mpr

cp fe_cohp.fullBZ.WFSX test.WFSX
cp fe_cohp.HSX test.HSX

~/../../../Util/COOP/mprop test
