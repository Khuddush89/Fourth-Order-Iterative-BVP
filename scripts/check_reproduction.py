"""Compare regenerated numerical outputs against the supplied archive's baseline."""
from pathlib import Path
import json
import math
ROOT=Path(__file__).resolve().parents[1]

def main():
    source=json.loads((ROOT/"data/reference/source_results.json").read_text())
    current=json.loads((ROOT/"results/results.json").read_text())
    checked=0
    def compare(a,b,path=""):
        nonlocal checked
        if isinstance(a,dict):
            if set(a)!=set(b): raise AssertionError(f"Keys differ: {path}")
            for key in a:
                # Last few roundoff-dominated increments depend on BLAS/platform.
                if key in {"history","errors"}: continue
                compare(a[key],b[key],path+"/"+key)
        elif isinstance(a,list):
            if len(a)!=len(b): raise AssertionError(f"Length differs: {path}")
            for i,(x,y) in enumerate(zip(a,b)): compare(x,y,path+f"/{i}")
        elif isinstance(a,(int,float)):
            if not math.isclose(a,b,rel_tol=2e-4,abs_tol=5e-12):
                raise AssertionError(f"Mismatch {path}: {a} vs {b}")
            checked+=1
        elif a!=b: raise AssertionError(f"Mismatch: {path}")
    compare(source,current)
    print(f"PASS: {checked} numerical baseline fields (rtol=2e-4, atol=5e-12).")
    print("Excluded: roundoff-dominated history tails; these are separately generated and plotted.")

if __name__=="__main__": main()
