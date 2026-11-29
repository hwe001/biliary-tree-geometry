# Subject-specific biliary-tree geometry and hydraulic-network code

Geometry, one-dimensional source files and analysis code for a subject-specific intrahepatic biliary tree, released with the paper:

> Ho H, Bartlett A. *A subject-specific anatomical hydraulic-network model of intrahepatic bile flow, with an open biliary-tree geometry.* Medical Engineering & Physics (under review, manuscript MEP-100981).

Release 1.1.0 corresponds to the revised manuscript and is archived on Zenodo: [doi:10.5281/zenodo.24640840](https://doi.org/10.5281/zenodo.24640840) (all versions: [doi:10.5281/zenodo.24640839](https://doi.org/10.5281/zenodo.24640839)).

## Contents

- `data/exnode-exelem/FLOW.exnode`, `FLOW.exelem`: one-dimensional cubic-Hermite representation of the visible biliary tree (52 nodes, 51 elements, 14 peripheral endpoints, one common-duct outlet). Each node carries coordinates with derivatives, a radius, a flow scalar and a speed scalar.
- `data/libzinc-json/S01_bile_1.json`: biliary-tree surface mesh exported from LibZinc (Three.js-compatible JSON).
- `data/libzinc-json/S01_surface_1.json`: corresponding liver-surface mesh.
- `data/libzinc-json/*_view.json`: legacy camera/view metadata for the two JSON assets.
- `viewer/index.html`: Three.js viewer for the biliary tree within the liver surface.
- `code/`: Python code that reproduces the tables and Figure 3 of the paper (see below).
- `metadata/geometry_manifest.json`: file roles, provenance and units.

## Units

The units were identified in the paper (Section 3.1) from internal relations of the files:

| Quantity | Unit |
|---|---|
| Coordinates | mm (z-coordinates are multiples of the 2 mm CT slice increment at 40 of 52 nodes) |
| Radius | mm, lumen radius of the contrast-opacified duct, entered in 0.05 mm steps |
| Flow scalar | µL/min (conserved at every node; the 14 endpoint values sum to 312.043, the outlet value) |
| Speed scalar | mm/s (equals flow/(60πr²) at 51 of 52 nodes) |

Sixteen nodes, the 14 peripheral endpoints and 2 internal nodes, carry a radius of 0.40 mm. This is the smallest duct radius that could be digitised, about 1.2 CT pixels in diameter: a reconstruction floor and modelling assumption, not a direct measurement. The flow field is an imported field whose total matches fasting bile output; it is a model boundary condition, not a measurement for this subject.

Note: `FLOW.exnode` is kept exactly as archived. Its last radius line is followed by the literal text `\nGroup name: tree` and an empty node group; the parser in `code/` stops at that marker.

## Code

Requirements: Python 3.11 or later with numpy, scipy and matplotlib (`pip install -r code/requirements.txt`). Run the scripts from the `code/` folder:

| Script | Reproduces |
|---|---|
| `biliary_solver_rebuild.py` | FLOW parser and network solver; baseline values (Sections 3.1–3.2) and Table 2 |
| `endpoint_radius_analysis.py` | Floor-node radius sweep and sampling (Table 3); retrograde filling (Section 3.6) |
| `redistribution_model.py` | Secretory-pressure redistribution model (Section 3.4) |
| `monte_carlo_and_stenosis.py` | Monte Carlo radius error (Table 4) and combined stenoses (Table 5) |
| `physics_checks.py` | Resolved and sub-resolved geometry (Section 3.3); neglected physics (Table 7) |
| `fig3.py` | Figure 3, written to `code/output/fig3.png` |

## Viewer

Serve the repository directory over HTTP and open `viewer/index.html`. The viewer supports rotation, panning, zooming, surface opacity and wireframe display, and shows an illustrative meal-related influx animation. The animation is a visual aid, not a calibrated simulation.

## Provenance

The S01 assets were first published in [`hwe001/hyu754.github.io`](https://github.com/hwe001/hyu754.github.io) under `models/`. The geometry derives from the subject-specific imaging described in Ho, Bartlett and Hunter (2012), *Geometric modelling of patient-specific hepatic structures using cubic Hermite elements*, Abdominal Imaging, Springer, pp. 264–271.

## Citation

Please cite the paper above and this release (see `CITATION.cff`; DOI for all versions: 10.5281/zenodo.24640839).

## License

MIT; see `LICENSE`.
