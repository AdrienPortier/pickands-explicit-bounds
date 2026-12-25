# mesh dependence, one output file per run (several processes must not append to one file)
export OMP_NUM_THREADS=1
mkdir -p mesh
for d in .2 .1 .05 .02 .01 .005; do
 for a in 1.5 1.9; do python bridge_mc.py $a $d 12000 2 > mesh/$a-$d.txt; done
done
cat mesh/*.txt | tr -d '\r' > bridge-mesh.csv
