# Scale file entries (`scale_RNA.dat`, `SCORE_RNA(1..31)`)

| id | value | name in code | what it is |
|---|---|---|---|
| 1 | 1.0 | | scale of the bond force constants (`mod_bonds`) |
| 2 | 1.0 | | scale of the angle force constants (`mod_angles`) |
| 3 | 1.0 | | scale of the quartic-angle term (`mod_angles`) |
| 4 | 1.0 | | scale of the torsion term vEPW/vDF in the dihedral routine (`mod_dihedrals`) |
| 5 | 13.998 | `EXCLV_SCALING` | excluded-volume scaling (`mod_excludedV`) |
| 6 | 0.11988 | `EPSHB` | H-bond strength |
| 7 | 3.0 | `CTIT` | titration cutoff for hydrogen bonds |
| 8 | 2 | `P` | integer power of the angular product (ANGA*ANGB)^P in the H-bond energy |
| 9 | 0.155 | `Y` | width of the Gaussian in the H-bond distance |
| 10 | 0.529 | `ALPHA` | planarity factor exp(-ALPHA (ZA^2 + ZB^2)) |
| 11 | 0.5 | `INTSCALE` | interaction scaling (reference H-bond energy and a planarity term in `mod_hbonds`) |
| 12 | 0.8348 | `SCALE_STACKING` | global stacking scale (`mod_stacking`) |
| 13 | 0.0 | `SB_SCALE` | sugar-base term multiplier; 0 switches the term off (Esb = 0 in the edecomp logs) |
| 14 | 3.692 | `ALJ12` | r^-12 coefficient of the sugar-base Lennard-Jones term |
| 15 | 4.327 | `BLJ6` | r^-6 coefficient of the sugar-base Lennard-Jones term |
| 16 | 3.04 | `DL` | Debye length of the Debye-Hueckel term (`mod_debyehueckel`) |
| 17 | 1.8 | `TIT` | parameter of the DNA H-bond table (`FILL_DNA_HB_PARAMS`, charged base)*; not exercised in the RNA runs, not tested |
| 18 | 0.8 | `noWCq` | DNA H-bond parameter for charged bases (same routine as 17) |
| 19 | 0.0 | `KSAXS` | SAXS restraint strength; 0 = off (Esaxs = 0 in the logs) |
| 20 | 3 | `MINSEP_HB` | minimum sequence separation for the many-body H-bond terms |
| 21 | 3.0 | `KSAT` | saturation strength |
| 22 | 1.2 | `NSAT0` | saturation reference occupancy |
| 23 | 7.2 | `EPSCOOP` | single cooperativity strength; fallback when a class value (28-30) is 0 |
| 24 | 4.0 | `SIGM` | exponent of the soft saturation of the H-bond occupancy (acts on Esat/Ecoop, not on pair geometry) |
| 25 | 0.6 | `SKSCALE_PYRPUR` | stacking scale, pyrimidine-purine steps (0 is read as 1.0) |
| 26 | 0.8 | `SKSCALE_PURPUR` | stacking scale, purine-purine steps (0 is read as 1.0) |
| 27 | 0.05 | `SKSCALE_PYRPYR` | stacking scale, pyrimidine-pyrimidine steps (0 is read as 1.0) |
| 28 | **6.84** | `EPSCOOP_CLS(0)` | EPSCOOP for steps with 0 G-C pairs (3-class code) |
| 29 | **8.28** | `EPSCOOP_CLS(1)` | EPSCOOP for steps with 1 G-C pair (3-class code) |
| 30 | **7.56** | `EPSCOOP_CLS(2)` | EPSCOOP for steps with 2 G-C pairs (3-class code) |
| 31 | **0.01** | `HBREG_EPS` | regularisation of the H-bond angular term near base-plane normals; 0 or absent = off (3-class/HBREG code) |

If only 28 is given, 29 and 30 default to it.
