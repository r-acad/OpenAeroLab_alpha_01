#!/bin/bash
# chain_drag2.sh: after chain_unsteady.sh, the hot-wire condition again, climbing from 11 degrees one degree at a time (the start from the coarser mesh ran away at 13.87 with the tunnel's trips)
cd "$(dirname "$0")"; until grep -q "^unsteady ended" results/done.txt 2>/dev/null; do sleep 15; done; exec bash chain_drag.sh cw_plain_up cw_griffin_up
