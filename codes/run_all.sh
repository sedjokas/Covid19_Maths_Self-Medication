#!/bin/sh
# Full pipeline. Run from the codes/ directory:  sh run_all.sh
# The two AR(1) calibrations and the profile likelihoods dominate the run time
# (several hours on 8 cores); every script can also be run on its own.
set -e
run() { echo "===== $*  $(date +%H:%M:%S)"; python3 "$@"; }

# Mathematical analysis
run bifurcation_analysis.py
run phase_plane.py

# Main analysis: calibration to Uganda's Delta wave and decision analyses
run calibrate_ar1.py
run calibrate_ar1.py redistrib
run finalize_uganda.py
run capacity_analysis.py
run uganda_scenarios.py
run optimal_control.py
run sensitivity_prcc.py
run transfer_countries.py
run benchmark_ar1.py
run profile_ar1.py
run oc_weight_sweep.py

# Sensitivity: negative-binomial likelihood on raw daily and weekly counts
run calibrate_nb.py
run calibrate_nb.py redistrib
run benchmark_nb.py
run weekly_nb.py

# Sensitivity: hospital exit rates from Ugandan length-of-stay data (Supplementary S2)
for s in calibrate_ar1.py finalize_uganda.py capacity_analysis.py uganda_scenarios.py optimal_control.py; do
  echo "===== LOS_SENSITIVITY=1 $s  $(date +%H:%M:%S)"; LOS_SENSITIVITY=1 python3 $s
done
echo "===== done $(date +%H:%M:%S)"
