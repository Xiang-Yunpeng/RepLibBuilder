#!/usr/bin/env python3
"""
T* re-verification scorer.  Imports the EXACT redo_flynn score_dimA_flynn.py
module (same Flynn four-tier logic, same thresholds, FLYNN_EXACT_LENGTH=False)
and only redirects RM_ROOT / SCORE_ROOT / LIB_ORDER to the redo_flynn_Tstar
workspace.  Nothing about the scoring convention is changed.
"""
import importlib.util

SRC = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/"
       "test/Model_Organism/Work/2_eval/1_evalA/redo_flynn/score_dimA_flynn.py")
spec = importlib.util.spec_from_file_location("sflynn", SRC)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)   # __name__ != "__main__", so main() does NOT auto-run

REDO = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/"
        "test/Model_Organism/Work/2_eval/0_threshold_select/redo_flynn_Tstar")
m.RM_ROOT   = f"{REDO}/RM"
m.SCORE_ROOT = f"{REDO}/2_score"
m.LIB_ORDER = ["no_cluster", "strat_80-95-95", "strat_80-80-80"]

assert m.FLYNN_EXACT_LENGTH is False, "must match §5 (FASTA lengths)"
print(f"[score_Tstar] FLYNN_EXACT_LENGTH={m.FLYNN_EXACT_LENGTH}  "
      f"PERFECT_COV={m.PERFECT_COV} GOOD_COV={m.GOOD_COV} PRESENT_COV={m.PRESENT_COV}")
m.main()
