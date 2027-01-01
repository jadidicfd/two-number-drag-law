"""drag_law.py A CHI RE_K [RE_K ...] - two-number drag law of section 6 of the paper.

dp/dp_Darcy = 1 + x^2/[1 + (x/x0)^2]^(1/2), x = A^(1/2) Re_K, x0 = 0.45 exp(-1.25 chi), Re_K = U K^(1/2)/nu.
A: onset coefficient (creeping_onset.py, or (dp/dp_Darcy - 1)/Re_K^2 of one run at low Reynolds number).
chi: line-of-sight share (line_of_sight.py). Accuracy and limits are given in section 6."""
import sys
import numpy as np


def drag_ratio(A, chi, Re_K, a=0.45, k=1.25):
    x = np.sqrt(A) * np.asarray(Re_K, float); x0 = a * np.exp(-k * np.asarray(chi, float))
    return 1 + x ** 2 / np.sqrt(1 + (x / x0) ** 2)


if __name__ == "__main__":
    A, chi, *Re = map(float, sys.argv[1:])
    for r in Re: print(f"Re_K = {r:g}: dp/dp_Darcy = {drag_ratio(A, chi, r):.5g}")
