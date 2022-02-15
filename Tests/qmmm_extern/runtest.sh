#!/bin/bash

# Compiles the driver.
cd driver_src
make
cd ..

cp driver_src/driver .
./driver &
make
