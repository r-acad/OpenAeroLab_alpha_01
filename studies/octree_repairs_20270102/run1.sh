# runs one Julia script on the octree worktree with one thread, below normal priority: env.sh <script> [args]
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=${THREADS:-1} CUDA_VISIBLE_DEVICES=-1 JULIA_NUM_PRECOMPILE_TASKS=1
OQ="<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/${TREE:-oq1}"
exec nice -n 10 julia --startup-file=no --threads=$JULIA_NUM_THREADS --project="$OQ/src/octree_q19" "$@"
