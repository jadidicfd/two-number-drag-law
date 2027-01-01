"""reproduce_abstract_numbers.py - recompute the numbers of the abstract from the published tables.

  python examples/reproduce_abstract_numbers.py

Needs only the Python standard library. The equation and section numbers are those of the paper."""
import csv
from math import exp, sqrt
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parent.parent / "data"


def table(name):
    with open(DATA / name, newline="") as fh:
        return list(csv.DictReader(fh))


def law(A, chi, Re_K, a=0.45, k=1.25):
    """Two-number drag law, equation (6.2): pressure drop divided by its Darcy value."""
    x = sqrt(A) * Re_K
    return 1 + x ** 2 / sqrt(1 + (x / (a * exp(-k * chi))) ** 2)


def ergun(eps, Re_K):
    """Ergun law written with the permeability of the medium."""
    return 1 + 1.75 / (sqrt(150) * eps ** 1.5) * Re_K


lattice_creeping, lattice_runs = table("S1_tpms_creeping.csv"), table("S2_tpms_inertial.csv")
media_runs, cases = table("S4_media_inertial.csv"), table("S8_drag_law_cases.csv")
creeping_media = 765  # solves behind the 311 rows of S3, several flow directions per row
print(f"simulations: {len(lattice_creeping) + len(lattice_runs) + creeping_media + len(media_runs)}")

# weak inertia: onset coefficient from two creeping-flow solutions against slow inertial runs
onset = [abs(float(c["A_creeping"]) / float(c["A_low_Re"]) - 1) for c in cases if c["A_creeping"] and c["A_low_Re"]]
print(f"onset coefficient from creeping flow: median error {100 * median(onset):.0f} % ({len(onset)} cases)")

# strong inertia: every family or medium predicted with constants fitted to all the others, Re_L above 27
def find_case(r):
    """Row of table S8 with the geometry and flow direction of a run. Several samples of one random medium differ in K."""
    K = (float(r["Re_K"]) / float(r["Re_L"])) ** 2
    same = [c for c in cases if c["family"] == r.get("family", r.get("group")) and float(c["eps"]) == float(r["eps"])
            and c["flow_axis"] == r["flow_axis"] and (not r.get("lam") or float(c["lam"]) == float(r["lam"]))]
    return min(same, key=lambda c: abs(float(c["K_over_L2"]) - K), default=None)


tested, creeping = [], []
for r in lattice_runs + media_runs:
    flagged = any(r.get(f) == "True" for f in ("flag_rescued", "flag_mach", "flag_grid", "flag_grid_iwp"))
    if flagged or not r["Re_K"] or float(r["Re_L"]) <= 27:
        continue
    c = find_case(r)
    if c is None:
        continue
    Re_L, Re_K, drag, chi = float(r["Re_L"]), float(r["Re_K"]), float(r["dp_over_darcy"]), float(c["chi"])
    a, k = float(c["a_left_out"]), float(c["k_left_out"])
    # runs of the other media with the subgrid-scale model above Re_L = 700 (or with a constant of 0.2) are not in the test of the paper
    in_paper = "family" in r or (Re_L < 700 and float(r["smagorinsky"]) < 0.2)
    tested.append((in_paper, abs(law(float(c["A"]), chi, Re_K, a, k) / drag - 1), abs(ergun(float(r["eps"]), Re_K) / drag - 1), "family" in r))
    if "family" in r:
        Re_K_row = Re_L * sqrt(float(c["K_over_L2"]))  # A_creeping refers to the permeability of its row
        creeping.append(abs(law(float(c["A_creeping"]), chi, Re_K_row, a, k) / drag - 1))

paper = [t for t in tested if t[0]]
print(f"two-number drag law, unseen media: median error {100 * median(t[1] for t in paper):.0f} % ({len(paper)} runs), "
      f"Ergun law {100 * median(t[2] for t in paper):.0f} %")
print(f"two-number drag law, lattices from creeping flow and geometry alone: median error {100 * median(creeping):.0f} % ({len(creeping)} runs)")
print(f"with {len(tested) - len(paper)} further runs of the other media, most of them above Re_L = 700: "
      f"{100 * median(t[1] for t in tested):.0f} %, Ergun law {100 * median(t[2] for t in tested):.0f} %")
