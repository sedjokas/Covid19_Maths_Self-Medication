"""
Runs the whole analysis in order and regenerates every result file in
codes/results/ and every computed figure in figures/.

    python run_all.py              # full pipeline (about 30-60 minutes on 2 cores)
    python run_all.py --skip-fits  # reuse existing calibration and benchmark fits
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FITS = ['calibrate_uganda.py', 'benchmark_models.py', 'transfer_countries.py']
STEPS = ['calibrate_uganda.py',      # Section 4.2
         'finalize_uganda.py',       # Section 4.3, Figures 5-6, Table 3
         'benchmark_models.py',      # Section 4.4, Table 4
         'sensitivity_prcc.py',      # Section 4.5, Figure 7
         'transfer_countries.py',    # Section 4.6, Figure 8
         'bifurcation_analysis.py',  # Sections 3.4-3.5, Figures 2-3
         'capacity_analysis.py',     # Section 3.6, Figure 4
         'uganda_scenarios.py',      # Section 5.1, Table 5, Figure 9
         'optimal_control.py']       # Sections 5.2-5.3, Table 6, Figure 10

if __name__ == '__main__':
    skip = '--skip-fits' in sys.argv
    for step in STEPS:
        if skip and step in FITS and step != 'calibrate_uganda.py':
            continue
        if skip and step == 'calibrate_uganda.py' and (HERE / 'results' / 'uganda_fit_results.json').exists():
            continue
        print(f"\n===== {step} =====", flush=True)
        subprocess.run([sys.executable, step], cwd=HERE, check=True)
