#!/bin/bash
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$PWD/../
name='h2o_qmmm'

# Compiles the driver.
echo ">>>> Compiling driver..."
cd driver_src
make clean && make
cd ..

echo ">>>> Running MM driver test..."
for label in 'pipe' 'socket'
do
  if [ -d $label ]; then rm -rf $label; fi
  mkdir $label
  ln -s ../driver_src/driver  $label/.
  ln -s ../siestaqmmm.fdf     $label/.
  ln -s ../h2o_$label.fdf     $label/h2o_qmmm.fdf
  ln -s ../../../../siesta    $label/.

  for ps in `cat $name.pseudos`
  do
    echo "  ==> Copying pseudopotential file $ps ..."
    ln ../../../Tests/Pseudos/$ps $label/$ps
  done
  cd $label
  ./driver && touch completed_$label

  if [ -f completed_$label ]; then
    echo "  ==> $label test finished successfully"
  else
    echo " **** Test $label did not complete successfully"
  fi
  cd ..

done
