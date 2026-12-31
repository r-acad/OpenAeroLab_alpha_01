#!/bin/bash
# chain3.sh: the default on the NACA 0012 again (set U), after P and Q
cd "$(dirname "$0")"; until grep -q "finished P Q$" results/run.log; do sleep 20; done; bash run.sh U
