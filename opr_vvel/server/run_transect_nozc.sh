#!/bin/bash
# Build the camp-to-McMurdo transect sections (transect_lines.m) end to end:
# combine_passes input, then the three surface-coupled multipass stages
# (shift estimate, equalization, product) - each in a fresh MATLAB session,
# because combine_passes.m and multipass.m are scripts and their workspaces
# must not leak between stages or sections. A failed stage stops that
# section; the others still run.
#
# Outputs: /kucresis/scratch/hoffmana_sta/vvel/2023_Antarctica_Ground/
#   CSARP_multipass_nozc/<section>{.mat,_calib.mat,_multipass03.mat}
#
# Sections default to all four; pass names to do fewer:
#   nohup bash .../opr_vvel/server/run_transect_nozc.sh EW_MCM_S2 \
#     > /kucresis/scratch/hoffmana_sta/vvel/transect_nozc.log 2>&1 &
set -u
CODE=${CODE:-/kucresis/scratch/hoffmana_sta/vvel/code_ls_review}
SECTIONS=${*:-EW_MCM_S1 EW_MCM_S2 EW_MCM_S3 EW_MCM_S4}
ML=/opt/sw/matlab/2024b/bin/matlab

for p in $SECTIONS; do
  echo "=== $p combine start $(date) ==="
  $ML -batch "section='$p'; run('$CODE/opr_vvel/server/run_combine_passes_scratch.m')"
  rc=$?
  echo "=== $p combine exit=$rc $(date) ==="
  if [ $rc -ne 0 ]; then echo "*** $p stopped at combine"; continue; fi
  for s in coreg equalize product; do
    echo "=== $p $s start $(date) ==="
    $ML -batch "product='$p'; zmotion_off=true; stage='$s'; run('$CODE/opr_vvel/server/run_multipass_scratch.m')"
    rc=$?
    echo "=== $p $s exit=$rc $(date) ==="
    if [ $rc -ne 0 ]; then echo "*** $p stopped at stage $s"; break; fi
  done
done
echo "=== all done $(date) ==="
