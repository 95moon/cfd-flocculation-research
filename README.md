# CFD-Based Mixing and Flocculation Research

An independent, ongoing CFD learning and research project focused on hydrodynamics in mechanically mixed flocculation systems and the identification of potential floc-breakage risk regions.

## Research focus

- Build and validate simplified stirred-tank geometries and CFD cases.
- Examine velocity fields, flow structures and spatial distributions of velocity gradients.
- Compare rotating-flow treatments, including Multiple Reference Frame (MRF) and Sliding Mesh.
- Develop a two-dimensional baseline case for systematic study of fluid mechanics, finite-volume discretisation and solver behaviour.
- Progress toward local shear-rate and turbulent-dissipation analysis relevant to flocculation and floc-breakage risk.

## Current project status

This repository records an ongoing independent study. The existing three-dimensional stirred-tank case is a prototype used for learning OpenFOAM and ParaView workflows. Its rotating-zone definition and physical setup still require verification; current outputs should not be interpreted as validated predictions or final research conclusions.

The next development milestone is a well-defined two-dimensional baseline model, followed by controlled extension to transient rotating-impeller simulations.

## Tools

- OpenFOAM
- Gmsh
- ParaView
- Python
- WSL2 / Ubuntu
- Git

## Repository structure

- `geometry/` — Gmsh geometry definitions.
- `case/` — OpenFOAM case dictionaries and initial/boundary conditions.
- `mesh/` — mesh-generation notes; generated mesh files are excluded from Git.
- `scripts/` — Python inspection and post-processing utilities.
- `postprocess/` — post-processing workspace.
- `figures/` — selected project figures.
- `documentation/` — project plan and local setup notes.

## Reproducibility notes

Generated meshes, processor partitions, time directories and large solver outputs are intentionally excluded from the initial repository snapshot. Regenerate them using the documented geometry and case setup. Large datasets and validated reference results may be published separately when appropriate.

## Disclaimer

This is a personal learning and research-development project, not a completed or experimentally validated flocculation model. Numerical assumptions, mesh independence, turbulence treatment and model validation remain part of the ongoing work.

## Development milestones
- Cavity-flow setup: initial finite-volume workflow.
- Stirred-tank V1/V2: early 3D geometry and MRF prototypes; V1 and V2-MRF are partial archival configurations.
- Stirred-tank V3: approximately 361,000 cells and 3 s of simulated time; the rotating-cell zone selection requires correction before quantitative interpretation.
- Next: a 2D baseline, then a verified transient rotating mesh.
- Each completed example will be recorded in a separate Git commit with its setup, limitations, and selected verified results.
