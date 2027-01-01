# The origin and growth of inertial drag in porous media

[![arXiv](https://img.shields.io/badge/arXiv-2612.49286-b31b1b.svg)](https://arxiv.org/abs/2612.49286)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25660796.svg)](https://doi.org/10.5281/zenodo.25660796)
[![Hugging Face](https://img.shields.io/badge/Hugging%20Face-dataset-ffcc4d.svg)](https://huggingface.co/datasets/m-jadidi/two-number-drag-law)
[![Code: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA.txt)

Data, drag law and code of the paper

> M. Jadidi, *The origin and growth of inertial drag in porous media*, [arXiv:2612.49286](https://arxiv.org/abs/2612.49286) (2026).

Inertial drag in porous media is usually described by a coefficient that is fitted to each medium. This repository provides 4025 pore-resolved
simulations of six lattices based on triply periodic minimal surfaces (TPMS) and of 17 classic and random media. It also provides the two-number
drag law, which estimates the pressure drop of a new lattice from creeping flow and geometry, before any inertial flow is computed.

![The six networks, the sizes of their pores and throats, and a stretched cell](docs/figure_1.png)

*Figure 1 of the paper. The six networks at a porosity of 0.65, with the terms used in the paper.*

## What you can do with it

- **Predict** the pressure drop of a Gyroid, Diamond, Fischer-Koch S, Primitive, I-WP or Neovius lattice, cubic or stretched, with one command.
- **Apply** the drag law to your own medium, from one slow-flow simulation and its geometry.
- **Compare** your simulations, experiments or drag laws with the 4025 simulations, from creeping flow to a cell Reynolds number of about 2000.

## Quick start

Python 3.8 or later, numpy and scipy are needed.

```bash
git clone https://github.com/jadidicfd/two-number-drag-law.git
cd two-number-drag-law
pip install -r requirements.txt

# pressure drop of a Gyroid of porosity 0.65 at three cell Reynolds numbers
python examples/predict_drag.py G 0.65 --Re 30 100 300

# Diamond of porosity 0.70, stretched by 1.5 along the flow
python examples/predict_drag.py D 0.70 --lam 1.5 --axis z --Re 30 100 300

# the numbers of the abstract, recomputed from the tables
python examples/reproduce_abstract_numbers.py
```

For the Gyroid at Re = 300, the first command gives a pressure drop of 4.39 times the Darcy value. The simulation gives 4.77 at Re = 291.

## The two-number drag law

The pressure drop `dp`, divided by its Darcy value `dp_D`, is

```
dp/dp_D = 1 + x^2 / sqrt(1 + (x/x0)^2),     x = sqrt(A) Re_K,     x0 = 0.45 exp(-1.25 chi)
```

Here `Re_K = U sqrt(K) / nu`, with the superficial velocity `U` and the permeability `K`. The law uses two numbers of the medium.

- `A` is the onset coefficient. It gives the first rise of the drag, `dp/dp_D - 1 = A Re_K^2`, and follows from two creeping-flow solutions (`code/creeping_onset.py`) or from one simulation at low Reynolds number.
- `chi` is the line-of-sight share. It is the share of the pore space from which a straight path of two cell lengths along the flow stays in the fluid (`code/line_of_sight.py`).

![The drag law against the simulations](docs/figure_13_drag_law.png)

*Figure 13 of the paper. (a) Excess pressure drop against the permeability Reynolds number, (b) the same data against x, (c) effect of the line-of-sight share, (d) test on media that were not used in the fit.*

## Main findings

- The inertial drag equals the viscous dissipation of two motions, the departure of the mean flow from the Stokes flow and the fluctuations. This relation was known for ducts and is applied here to porous media.
- This dissipation is distributed along the channels in the tortuous lattices (Gyroid, Diamond, Fischer-Koch S). In the pore-throat lattices (Primitive, I-WP, Neovius) it is concentrated near the throats.
- Two creeping-flow solutions predict the drag at weak inertia with a median error of 3 %.
- For media outside its fit, the two-number drag law has a median error of 10 %, compared with 47 % for the Ergun law. For the lattices, it is 11 % from creeping flow and geometry alone.
- Against two experiments on printed lattices, the median error is 14 to 33 %.

## Contents

| folder | content |
|---|---|
| `examples/predict_drag.py` | pressure drop of a lattice with one command |
| `examples/reproduce_abstract_numbers.py` | the numbers of the abstract, recomputed from the tables |
| `code/drag_law.py` | the two-number drag law |
| `code/creeping_onset.py`, `stokes_series.py` | permeability and onset coefficient from creeping flow |
| `code/line_of_sight.py` | line-of-sight share |
| `code/tpms_geom.py` | voxel geometry of every TPMS cell |
| `code/lbm_budget.c`, `budget.py` | solver and averaging of the drag balance (section 3.3 of the paper) |
| `data/S1_*.csv` to `data/S4_*.csv` | the simulations, lattices (S1, S2) and other media (S3, S4) |
| `data/S5_*.csv` to `data/S11*.csv` | permeability laws, grid and box tests, drag law, drag balance, published experiments |
| `data/figures/` | medians and ranges drawn in figures 7, 9, 13, 14 and 15 |
| `data/README_tables.md` | every column, unit and flag |

## Range and limits

- The simulations cover lattices with porosities of 0.35 to 0.90, stretches of 0.5 to 2 and cell Reynolds numbers up to about 2000.
- The median error of 10 % is not a bound. One run in ten differs by more than 37 %.
- In the Primitive and the I-WP at Reynolds numbers of 100 to 300, steady jets pass through the chambers and the law can overpredict the drag by up to a factor of two.
- The law underpredicts the drag of pore arrays with body- and face-centred cells by up to about half.
- All media are periodic. Side walls and samples of only a few cells are not included.
- The solver of the inertial simulations and the flow fields are not part of this repository. The fields of the runs shown in the figures are available from the author on request.

## Citation

Please cite the paper, and the Zenodo record if you use the data or the code.

```bibtex
@misc{Jadidi2026origin,
  author        = {Jadidi, Mohammad},
  title         = {The origin and growth of inertial drag in porous media},
  year          = {2026},
  eprint        = {2612.49286},
  archivePrefix = {arXiv},
  primaryClass  = {physics.flu-dyn},
  doi           = {10.48550/arXiv.2612.49286},
  url           = {https://arxiv.org/abs/2612.49286}
}

@misc{Jadidi2026origindata,
  author    = {Jadidi, Mohammad},
  title     = {The origin and growth of inertial drag in porous media: data and code},
  year      = {2026},
  publisher = {Zenodo},
  version   = {1.0.0},
  doi       = {10.5281/zenodo.25660796},
  url       = {https://doi.org/10.5281/zenodo.25660796}
}
```

## Related work

The companion paper treats rotated and graded lattices, [arXiv:2612.42999](https://arxiv.org/abs/2612.42999), with its own [data and code](https://github.com/jadidicfd/tpms-rotated-graded-lattices).

## Licence

The code (folders `code` and `examples`) is under the [MIT licence](LICENSE). The data and the figures (folders `data` and `docs`) are under
[CC BY 4.0](LICENSE-DATA.txt). The folders `code` and `data` are identical to version 1.0.0 of the [Zenodo record](https://doi.org/10.5281/zenodo.25660796).
The tables can also be browsed on [Hugging Face](https://huggingface.co/datasets/m-jadidi/two-number-drag-law).

## Contact

Mohammad Jadidi, University of Bristol, [ORCID 0000-0001-5104-1505](https://orcid.org/0000-0001-5104-1505). Questions and comparisons with other data are welcome as [issues](https://github.com/jadidicfd/two-number-drag-law/issues).
