"""Return word and seed digit checks, using the companion polynomial formulas."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'research/cubic-transfers'))
from check_returns import points, seed, run, chart

a = (3, 2, 0, 4, 2, 1)
assert {run(chart(a,0,0,5), a, 5, i) for i in range(21)} == points(a, 5)
assert len(points(a, 5)) == 21
for x in range(0, 25, 5):
    for y in range(0, 25, 5):
        v = chart(a, x, y, 125)
        X,Y,_ = run(v,a,125,21)
        assert ((X-x)%25,(Y-y-x)%25)==(15,15)
        X,Y,_ = run(v,a,125,105)
        assert (X-x)%125==100 and (Y-y)%25==0
print("All 21 residues and 25 two-digit inputs passed.")
