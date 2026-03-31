# Physical Interpretation of Results

## Quantum Confinement in Core/Shell Nanoparticles

The CsPbBr3/PbS core/shell system confines charge carriers (electrons and holes) within nanoscale regions. The key physics governing the simulation results are:

### 1. Energy Levels vs Shell Thickness

As the PbS shell thickness increases, the total nanoparticle size grows, reducing quantum confinement. This manifests as:

- **Electron ground-state energy decreases** with increasing shell thickness — the particle-in-a-box effect weakens as the confining volume enlarges.
- **Hole ground-state energy** also shifts, with the magnitude depending on the band alignment and effective masses.
- The rate of change is strongest for thin shells where the confinement correction (∝ 1/L²) is largest.

### 2. Effective Bandgap Tunability

The effective bandgap of the heterostructure (E_electron − E_hole) changes with shell thickness due to two combined effects:

- **Geometric confinement**: larger total size → lower kinetic energy → smaller bandgap contribution from confinement.
- **Thickness-dependent PbS bandgap**: the empirical model Eg(t) = Eg_bulk + A/t² increases the PbS bandgap for thin shells, modifying the potential landscape.

This dual tunability is a hallmark of core/shell quantum dots and enables bandgap engineering by controlling shell thickness during synthesis.

### 3. Band Alignment: Type-I vs Type-II Character

The relative positions of the conduction and valence bands in CsPbBr3 and PbS determine whether:

- **Type-I**: both electron and hole are confined in the same region (typically the core), leading to strong spatial overlap and efficient radiative recombination.
- **Type-II**: electron and hole are spatially separated (one in core, one in shell), leading to longer lifetimes and reduced overlap.

The band offsets (DELTA_EC, DELTA_EV) and their interplay with the thickness-dependent PbS bandgap determine the crossover between these regimes.

### 4. Carrier Localisation

The integrated probability densities P_core and P_shell quantify where the carriers reside:

- For the default parameters, the electron ground state is predominantly localised in the **core** (P_core ≈ 0.99), consistent with a Type-I-like alignment where the CsPbBr3 conduction band minimum is lower than that of PbS.
- The shell probability increases (slowly) with shell thickness as the wavefunction tail extends further into the shell.
- Adjusting the band offsets can shift the system towards Type-II behaviour, where significant carrier density migrates to the shell.

### 5. Practical Implications

These results are relevant for:

- **Photovoltaics**: tuning absorption onset via bandgap engineering.
- **LEDs and lasers**: controlling emission wavelength through shell thickness.
- **Photocatalysis**: engineering charge separation by adjusting Type-I/II character.
- **Biological imaging**: designing quantum dots with specific emission properties.

The simulation provides a computational framework for predicting these properties before experimental synthesis, guiding rational nanoparticle design.
