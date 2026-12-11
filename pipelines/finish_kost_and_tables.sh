#!/bin/bash
# Wait for the kost reruns (Results/Benchmark/rerun_kost_jobs.txt) and the ST3 build, then: evaluate robust vs kost,
# rebuild ST2, and replace the release package's Supplementary_Tables with the manuscript ST1-ST8 (old folder archived).
B=${HPA_ROOT:-$PWD}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
jobs=$(cat $B/Results/Benchmark/rerun_kost_jobs.txt | tr ' ' ',')
while squeue -h -j "$jobs" 2>/dev/null | grep -q . || pgrep -u $USER -f "tables/make_supplementary_tables.py ST3" > /dev/null; do sleep 60; done
echo "kost DONE: $(grep -l '^DONE' $B/Results/Rerun_kost/Benchmark/*/*/*/STATUS 2>/dev/null | wc -l); FAILED: $(grep -l '^FAILED' $B/Results/Rerun_kost/Benchmark/*/*/*/STATUS 2>/dev/null | wc -l)"
cd ${HPA_CODE:-$PWD} && python3 2_benchmark/rule_variants/rerun_eval_robust_vs_brown.py kost > $B/Results/Benchmark/rerun_robust_vs_kost/run.log 2>&1
tail -3 $B/Results/Benchmark/rerun_robust_vs_kost/run.log
cd ${HPA_CODE:-$PWD} && python3 tables/make_supplementary_tables.py ST2
REL=$B/Results/BaitInteractomes/release/HumanProximityAtlas_v1.0
A=$B/Results/BaitInteractomes/archive/2026-11-19_release_SupplementaryTables_ST1-7
mkdir -p $A && mv $REL/Supplementary_Tables/* $A/ 2>/dev/null
cp -p $B/Results/BaitInteractomes/Manuscript/Supplementary_Tables/ST*.xlsx $REL/Supplementary_Tables/
ls -la $REL/Supplementary_Tables
echo ALLDONE
