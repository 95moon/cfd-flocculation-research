# CFD-Based Mixing and Flocculation Research

An independent, ongoing CFD learning and research project focused on hydrodynamics in mechanically mixed flocculation systems and the identification of potential floc-breakage risk regions.

## Research focus

- Build and validate simplified stirred-tank geometries and CFD cases.
- Examine velocity fields, flow structures and spatial distributions of velocity gradients.
- Compare rotating-flow treatments, including Multiple Reference Frame (MRF) and Sliding Mesh.
- Develop a two-dimensional baseline case for systematic study of fluid mechanics, finite-volume discretisation and solver behaviour.
- Progress toward local shear-rate and turbulent-dissipation analysis relevant to flocculation and floc-breakage risk.

## Current project status

The [V3 hybrid MRF baseline](case/v3-baseline/README.md) now covers 15 s from rest in a closed, rigid-lid tank at 60 rpm. The 176,588-cell mesh has a localized rotor zone. The original 361k-cell prototype assigned the whole tank to the rotor and is excluded from quantitative comparisons.

The new baseline supports preliminary comparisons of bulk circulation. Wall treatment, grid sensitivity and transient blade passage still require separate studies. The case includes a checksummed input mesh and compact diagnostics. Full time directories and solver logs remain local.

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
- Stirred-tank V3 hybrid baseline with a fixed blade position under MRF. See [run details](case/v3-baseline/README.md) and the [parameter history](documentation/V3_MRF_审核与参数台账.md).
- Next steps include near-wall comparisons, mesh sensitivity and transient sliding mesh.
- Each completed example will be recorded in a separate Git commit with its setup, limitations, and selected verified results.
