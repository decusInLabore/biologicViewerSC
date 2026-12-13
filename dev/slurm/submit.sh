#!/usr/bin/env bash
# Submit an sbatch job over SSH from a sandbox without Slurm client and wait for it.
#   USERNAME=boeings dev/slurm/submit.sh <dir to submit from> <job script> [sbatch args...]
set -euo pipefail
LOGIN=${LOGIN:-login007.nemo.thecrick.org}
USERNAME=${USERNAME:?set USERNAME (cluster user)}
KEY=${KEY:-$HOME/.ssh/id_rsa}
POLL=${POLL:-20}
DIR=${1:?submit dir}; shift; JOB=${1:?job script}; shift
SSH="ssh -i $KEY -o BatchMode=yes -o ConnectTimeout=15 $USERNAME@$LOGIN"
jid=$($SSH "cd '$DIR' && sbatch --parsable $* '$JOB'")
echo "submitted job $jid"
while :; do
  st=$($SSH "squeue -h -j $jid -o '%T %M'" 2>/dev/null || true)
  [ -z "$st" ] && break
  sleep "$POLL"
done
$SSH "sacct -j $jid --format=JobID,State,Elapsed,MaxRSS -P -n" | head -3
