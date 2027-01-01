"""predict_drag.py FAMILY EPS [--lam 1] [--axis x] [--Re 10 30 100 300] [--N 32] - pressure drop of a TPMS lattice without an inertial simulation.

Two creeping-flow solutions give the permeability K and the onset coefficient A, the geometry gives the line-of-sight share chi,
and the two-number drag law (equation 6.2 of the paper) gives the pressure drop.

  FAMILY  G Gyroid, D Diamond, S Fischer-Koch S, P Primitive, I I-WP, V Neovius
  EPS     porosity, 0.35 to 0.90
  --lam   stretch of the cell along z, 0.5 to 2
  --axis  direction of the flow, x (across the stretch) or z (along it)
  --Re    cell Reynolds numbers U L / nu, with the superficial velocity U and the edge L of the cube of equal cell volume
  --N     grid cells per edge of the creeping-flow solver

Example: python examples/predict_drag.py G 0.65 --Re 30 100 300"""
import argparse
import sys
from math import sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "code"))
from creeping_onset import onset
from drag_law import drag_ratio
from line_of_sight import line_of_sight

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("family", choices=list("GDSPIV"))
p.add_argument("eps", type=float)
p.add_argument("--lam", type=float, default=1.0)
p.add_argument("--axis", choices=("x", "z"), default="x")
p.add_argument("--Re", type=float, nargs="+", default=[10, 30, 100, 300])
p.add_argument("--N", type=int, default=32)
q = p.parse_args()
if not (0.35 <= q.eps <= 0.90 and 0.5 <= q.lam <= 2 and 0 < max(q.Re) <= 2000):
    sys.exit("Outside the range of the paper: porosity 0.35 to 0.90, stretch 0.5 to 2, Re up to 2000.")

K, A = onset(q.family, q.eps, q.lam, q.N)[q.axis]
chi = line_of_sight(q.family, q.eps, q.lam, {"x": 0, "z": 2}[q.axis])
print(f"permeability K/L^2 = {K:.5g}, onset coefficient A = {A:.4g}, line-of-sight share chi = {chi:.3f}")
print("      Re   dp/dp_Darcy   friction factor dp L/(rho U^2)")
for Re in q.Re:
    R = float(drag_ratio(A, chi, Re * sqrt(K)))
    print(f"{Re:8g}   {R:11.3f}   {R / (K * Re):10.3f}")
