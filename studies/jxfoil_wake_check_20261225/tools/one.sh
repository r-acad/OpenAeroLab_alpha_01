c=$1; re=$2; tag=$3; p=$4
julia --startup-file=no --threads=1 --project=$p scan.jl $c $re $tag 2>&1 | tail -3
n=$(printf "n%04d.dat" $c)
[ -s xf_${c}_$re.txt ] || bash ../../../validation/jxfoil_parity_20261207/xfoil_case.sh $n $re 0 1 1 seq 0 -1 -2 -3 -4 -5 -6 0 1 2 3 4 5 6 7 8 9 10 11 12 > xf_${c}_$re.txt 2>&1
