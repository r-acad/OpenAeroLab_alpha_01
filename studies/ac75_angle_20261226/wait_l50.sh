#!/bin/bash
# wait_l50.sh: after c50's last point, l50 (0.5 degrees at the present thickness with the required lifts x 0.9) by verify.sh; it takes turns on the card with c25
cd "$(dirname "$0")"; until grep -q "c50_p4 exit" results/verify.log; do sleep 10; done; bash verify.sh l50:1 l50:3 l50:5 l50:6 l50:2 l50:4
