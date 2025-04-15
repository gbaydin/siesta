#!/bin/sh

driver=$1
driverfdf=$2
driverout=$3

siestaps=$4
siesta=$5
siestafdf=$6
siestaout=$7

siestapre=$8
siestapost=$9

echo "Running as:"
echo "${driver} < ${driverfdf} > ${driverout} &"
echo "SIESTA_PS_PATH=${siestaps} ${siestapre} ${siesta} -out ${siestaout} ${siestafdf} ${siestapost}"

rm -f ${driverout} *.lst *.XV
${driver} < ${driverfdf} > ${driverout} &
SIESTA_PS_PATH=${siestaps} ${siestapre} ${siesta} -out ${siestaout} ${siestafdf} ${siestapost}