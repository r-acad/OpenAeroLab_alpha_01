#!/bin/bash
# chain1.sh: each point at the hydrofoil solver's incidence and at JXfoil's (section frame), turned into the section file's frame; trips at 0.01 c
cd "$(dirname "$0")"; free(){ while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done; }
# point: Re on the file's chord, then the two incidences + frame turn (sections.jl)
go(){ free; bash run.sh p$1_a sections/p$1.dat "$3:$2:0:0.01/0.01,$4:$2:0:0.01/0.01"; sleep 20; }
go 1 3.4980e6 1.491410 2.558751
go 6 8.0059e6 -0.187893 -0.069575
go 4 4.0008e6 1.004516 1.477966
go 2 5.0028e6 0.508947 0.766870
go 3 6.0035e6 -0.108439 0.102499
go 5 6.0039e6 -0.032747 0.150370
echo "chain1 done $(date '+%F %T')" >> results/chain.txt
