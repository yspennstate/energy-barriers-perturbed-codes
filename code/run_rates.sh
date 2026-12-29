#!/bin/sh
# decay rates of Section 8; PY is the python command (numpy and scipy needed)
PY=${PY:-python}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
$PY storage_rate.py toric 2,3,4,5,6,7,8 0,0.02,0.05,0.1 > rates.txt
$PY storage_rate.py ising 0.5,0.75,1,1.25,1.5,1.75,2,2.5 0,0.2,0.4,0.6 >> rates.txt
