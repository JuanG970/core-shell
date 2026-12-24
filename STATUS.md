# Status, 2026-12-24

Scope set by the repository owner: minimal model, one video, focus on nucleation and
growth kinetics, no DFT.

| stage | state | check |
|---|---|---|
| audit and solver | done | 66 tests pass (exact solutions, limits, mass balance) |
| sweep and video | done | MP4 and GIF open: 30.8 s, 1280x720; mesh error < 0.12 meV |
| nucleation and growth | done | 507 scenarios and 11 sensitivity variants; sulfur balance exact to 1e-6 |
| report | done | `REPORT_24H.md` |

## Changes to be aware of

- Python 3.11 or newer is now required (was 3.8); `uv.lock` was re-resolved.
- The 21 original tests asserted the old model and were replaced.

## Left out from TODO.md

- Excitons, offset modes M1/M2, shape and electrostatics (section 3 beyond the sweep).
- Surface chemistry, sulfur sites, defects, ligand scenarios, second video (5, B-C).
- Coincidence supercells and CIF/POSCAR export (most of 4; mismatch and strain are in).
- Optoelectronic dynamics, characterisation importers, uncertainty fits (7, 8).
- 3D, DFT, devices. No DFT program was installed or run, GPAW included (GPAW is one).

## Open

- Values marked "assumed" or "scanned" in `data/parameters.csv` decide the kinetics.
- Videos are generated but not committed (`results/*.mp4`, `*.gif`).
