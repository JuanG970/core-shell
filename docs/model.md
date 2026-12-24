# Model

Kept as small as possible on purpose. Nothing is calibrated on core/shell data.

## Electronic states

Two materials with fixed band edges (vacuum = 0), sphere of volume equal to the
10 nm cube (R = 6.20 nm), PbS shell of thickness t, hard wall at R + t. s states:

    -(hbar^2/2) r^-2 d/dr [ r^2/m(E) dR/dr ] + U(r) R = E R

U = Ec for the electron and -Ev for the hole; psi and psi'/m continuous at the
interface. Gap reported: E_e - E_v,eff (single particle, no exciton).

- Band offsets (PbS minus CsPbBr3): dEc = -1.36 eV, dEv = +0.59 eV. Locally type I
  with PbS as the well for both carriers. Where the states actually sit changes
  with thickness because of confinement.
- Two-band mass m(E) = m (1 + (E - U)/Eg). Constant masses miss measured PbS dots
  and sheets by up to 1.9 eV; two-band stays within about 0.15 eV for dots of
  2.9-6.7 nm (check made with the earlier explainer solver, same equations).
- Hard wall: a finite ligand barrier with m = m0 put PbS dots 0.3-0.6 eV too low
  (same earlier check, in which screening also changed).
- Accuracy: refining the mesh 0.02 -> 0.01 nm moves energies < 0.12 meV and
  probabilities < 1.3e-4 (`results/convergence.csv`).
- Below about 3 PbS layers (0.9 nm) a continuum model is outside its domain.

## Nucleation and growth

PbS units of volume v = a^3/4 reach the particles by diffusion.
dmu = kB T ln(c / c_eq).

- Homogeneous: r* = 2 gamma v / dmu, dG* = 16 pi gamma^3 v^2 / (3 dmu^2),
  J = Z (4 pi r* D c) c exp(-dG*/kT), Z = sqrt(dG*/(3 pi kT)) / n*.
- On a core: dmu is reduced by the coherent strain energy (6.5 meV per PbS on
  (100), mismatch +1.19 %), and dG* is multiplied by Fletcher's factor
  f(theta, x = R/r*) for a cap on a sphere:

      m = cos(theta),  g = sqrt(1 + x^2 - 2 m x),  h = (x - m)/g
      f = 1/2 {1 + ((1 - m x)/g)^3 + x^3 (2 - 3h + h^3) + 3 m x^2 (h - 1)}

  x -> infinity gives (2 + m)(1 - m)^2/4; theta = 0 with x < 1 gives
  1 - 3x^2 + 2x^3, the barrier of a uniform shell.
- Prefactor on a core: monomers adsorbed on the surface (a one-monomer layer at
  concentration c, enriched by gamma (1 + cos theta) per monomer area), never more
  than the surface sites. Classical theory does not fix this; the alternative
  "every surface site" is a sensitivity row and changes the intermediate angles.
- Complete wetting: when the critical cluster is below one monomer, monomers above
  the film's solubility deposit at the diffusion limit 4 pi D R dc.
- Growth: dR/dt = v D (c - c_R) / R, c_R = c_eq exp((2 gamma v / R + strain)/kT).
  A core with a single island is given the diffusion flux of the whole core: an
  upper bound on island growth, which favours "few cores".
- The flask is perfectly mixed: every core sees the same concentration, however
  fast the precursor releases.
- Balance: precursor releases at a first-order rate; first nucleus on a core at
  rate J (dp/dt = J (1 - p)); further nuclei only on bare surface; each population
  described by its mean size. D from Stokes-Einstein in 1-octadecene.
- Free particles do not redissolve unless `ripening` is switched on.

**What "shell" means in the maps.** At theta = 0 a uniform film is built into the
model; the result there is only that free particles do not outcompete it. At
theta > 0 every "shell" cell has a critical cluster below one PbS unit
(f n* < 1 at the peak supersaturation): monomers deposit with no barrier, which
is outside classical nucleation theory. The theory speaks where there is a
barrier: "few cores", "mixed" and "separate particles".

Outcomes: "separate particles" (> 50 % of the PbS free), "mixed" (10-50 %),
"few cores" (< 90 % of cores have PbS), "islands" (all have PbS, < 90 % of the
surface), "shell".

## Not modelled

Excitons, ligand chemistry, defects, sulfur adsorption sites, core dissolution or
ion exchange, Pb limitation, size distributions, Ostwald ripening of the
deposits, faceting, misfit dislocations. No DFT of any kind.
