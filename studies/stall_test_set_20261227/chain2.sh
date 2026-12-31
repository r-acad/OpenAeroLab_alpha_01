#!/bin/bash
# chain2.sh: after P and Q: the third candidate (a1' = 0.29, admitted by rules G2 and G3) on the four new sections (R), two more angles of the default on the S814 (S), and the third candidate on cases 3 and 1 (set Y of the correction study)
cd "$(dirname "$0")"; until grep -q "finished P Q$" results/run.log; do sleep 20; done; bash run.sh R S; cd ../stall_correction_20261227 && bash run2.sh Y
