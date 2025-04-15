#!/bin/sh

driver=$1
driverfdf=$2
driverout=$3

echo "Running as:"
echo "${driver} < ${driverfdf} > ${driverout}"

rm -f ${driverout} *.lst *.XV
${driver} < ${driverfdf} > ${driverout}