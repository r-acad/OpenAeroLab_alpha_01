for f in $1_*.txt; do k=${f#$1_}; k=${k%.txt}; awk -v k=$k -f cmp.awk xf_$k.txt $f; done
