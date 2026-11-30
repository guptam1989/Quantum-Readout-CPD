"""A10 note 7(c): fetch the calibration data that IBM published for the fixed layouts at the time of every real job (no circuit, no quantum
time) through hw8.props, for ibm_kingston and ibm_fez. Run through PBS: qsub -v SCRIPTS=props10 scripts/a8_analyse.pbs
"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.argv = [sys.argv[0]]
import hw8

for b in ("ibm_kingston", "ibm_fez"):
    hw8.props(b)
