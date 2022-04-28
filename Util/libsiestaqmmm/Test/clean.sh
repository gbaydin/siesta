echo "Cleaning test folder."
cd driver_src
make clean 
cd ..

for label in 'pipe' 'socket'
do
  if [ -d $label ]; then rm -rf $label; fi
  if [ -f completed_$label ]; then rm -rf completed_$label; fi
done

