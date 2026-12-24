# Reading the results

## Electronic states (R = 6.20 nm)

| PbS thickness | electron | hole | single-particle gap |
|---|---|---|---|
| none | core | core | 2.44 eV |
| 1 layer (0.30 nm) | core | core | 2.42 eV |
| 2-3 layers (0.59-0.89 nm) | PbS | core | 2.13-1.77 eV |
| 4 layers and more | PbS | PbS | 1.47 -> 0.54 eV |

The electron passes 50 % in PbS at 0.56 nm, the hole at 1.06 nm. These two numbers
depend on the choices below (`results/sensitivity_electronic.csv`):

| variant | electron (nm) | hole (nm) |
|---|---|---|
| base | 0.56 | 1.06 |
| constant masses | 0.92 | 1.46 |
| 3 eV ligand wall | 0.36 | 0.68 |
| CsPbBr3 valence band -5.4 eV | 0.51 | 1.41 |
| CsPbBr3 valence band -5.8 eV | 0.63 | 0.86 |
| CsPbBr3 valence band -6.0 eV | 0.73 | 0.73 |

At the recipe's 0.88 nm the variants disagree: separated in three, both carriers in
PbS in three, both in the core with constant masses
(`results/kinetics_summary.json`). At -6.0 eV the separated stage disappears. The valence band offset is the number
worth measuring. All of this happens at one to five layers, where the continuum
model is weakest.

## Growth

See `REPORT_24H.md` (Spanish) and `results/kinetics_map.png`.
