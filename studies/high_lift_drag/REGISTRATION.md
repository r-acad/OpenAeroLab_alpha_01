# HL1 · Study registration

23 December 2026, 00:50:25 Madrid. Accepted after [independent review](PLAN_REVIEW.md), [binding correction](RESOLUTION.md) and [implementation review](BUILD_REVIEW.md). [Protocol](PLAN.md) and 203 frozen inputs in [registered.sha256](registered.sha256), digest `6791f58618c47fffb89015202600e7a126b0df4976fa576a8cd92ea1333a9bf4`. [Registration log](registration.out) and [process record](pids.txt). No new solver observations or comparative scores preceded registration. The 22 December findings, historical A2 reading and original problem angles were already known.

The first software check had a false failure from searching parsed syntax as text, which matched the test itself. It is retained in smoke.out. The corrected test walks expression heads and passed [30/30 checks](smoke2.out) including a previously published record and intentionally corrupted copies in memory. That issue affected the test harness alone. Older protocols and data are unchanged.

Run each registered branch under run.sh. Freeze both mesh preflights before a GPU march, seal each result before its numerical admission or scoring, and review and freeze the separate analysis implementation before comparisons. Retain the same criteria on incomplete results. Use the log and manifest digests to identify all records.
