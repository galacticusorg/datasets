# Galacticus datasets

Static and dynamically-generated data files used by [Galacticus](https://github.com/galacticusorg/galacticus).

AI coding agents (and humans) should read [`AGENTS.md`](AGENTS.md) before changing data here.

## Layout

| Path        | Purpose |
| ----------- | ------- |
| `static/`   | Curated input data shipped with the repo. Read-only at run time. |
| `dynamic/`  | Populated at run time by Galacticus (and by analysis/post-processing) with derived datasets. Git-ignored. |
| `scripts/`  | Maintenance scripts run from CI (e.g. workflow status reporter). |
| `.github/`  | CI workflows that update and validate the Local Group satellite database, diff HDF5 files in PRs, and report workflow status to Slack. |

`static/` is organised by physics topic — `darkMatter/`, `cooling/`, `chemicalState/`, `stellarPopulations/`, `filters/`, `observations/`, `surveyGeometry/`, etc. Each subdirectory holds the data files (typically HDF5 or XML) referenced from the corresponding Galacticus modules.

## How Galacticus consumes it

Galacticus locates this tree via the `GALACTICUS_DATA_PATH` environment variable (or its build-time default). At run time it reads files from `static/` and writes any derived/cached data into `dynamic/`. Renaming files or directories here therefore requires a matching change in the [`galacticus`](https://github.com/galacticusorg/galacticus) repository.

## Working with the data

Two git diff drivers are configured in `.gitattributes` so that PRs show meaningful diffs of binary HDF5 and large XML files:

* `*.hdf5` → `h5diff -r -c` (requires `hdf5-tools`)
* `*.xml`  → `xdiff` (Galacticus' XML differ)

Enable them locally with:

```sh
git config --local include.path ../.gitconfig
```

The `HDF5-Diff` GitHub Actions workflow runs the same diff on PRs and posts the output as a comment, with links to a hosted HDF5 viewer.

## Local Group satellite database

`static/observations/localGroup/localGroupSatellites.xml` is validated against `localGroupSatellites.xsd` on every PR (`Validate-Local-Group-DB` workflow), and its bibliographic references are refreshed weekly against NASA ADS by `Update-Local-Group-DB`. Python dependencies for both workflows are pinned in `static/observations/localGroup/requirements.txt`.

### Which galaxies are included

The database covers the Local Group and the surrounding Local Volume out to **3 Mpc from the Milky Way**. This keeps the
Local Group's own Hubble flow, which ends at about 2.6 Mpc, and stops short of the nearest neighboring groups (IC 342, M81,
NGC 253 and Centaurus A, at 3.3-3.7 Mpc). It also matches the "within 3 Mpc" sample of McConnachie (2012), from which
the database was built.

- **Distance limit.** A galaxy is included if the central value of its distance from the Milky Way (`distanceMilkyWay`) is
  at most 3 Mpc. The limit is measured from the Milky Way rather than from the Local Group barycenter, whose published
  positions differ by about 0.1 Mpc depending on the assumed M31/Milky Way mass ratio.
- **Distance quality.** A galaxy is added only once it has a distance measured from resolved stars: the tip of the red
  giant branch, RR Lyrae stars, Cepheids, the horizontal branch, or fitting of the color-magnitude diagram. Galaxies with
  only Hubble-flow, surface-brightness-fluctuation or morphological distances wait for one.
- **Stability.** A galaxy already in the database stays if a revised distance moves it slightly beyond 3 Mpc; record the
  revision in a comment. This avoids entries churning at the boundary.
- **Same treatment.** Galaxies beyond the Local Group are recorded with the same properties and conventions as satellites.
  Analyses that need only satellites select them by distance (Galacticus' Local Group analyses select on
  `distanceMilkyWay`).

## License and upstream sources

This repository is released under the MIT License (see `LICENSE`).

A substantial fraction of the files under `static/` are *redistributions* of data originally published elsewhere — for example BC2003 SSP spectra, ULTRAVISTA completeness tables (see `static/surveyGeometry/ULTRAVISTA/README`), the Wilms (2000) ISM absorption table, McConnell &amp; Ma black-hole kinematics, FSPS source patches, etc. The MIT License grant in this repository covers the curated *compilation* and any genuinely-original content (such as `localGroupSatellites.xml` and the Galacticus-generated cosmological parameter files); it does **not** override whatever terms each upstream source attached to the underlying data. Users who plan to redistribute individual files should consult the original publication or data release for terms applying to that file.
