### Energy, forces and stress tensor: largest difference between PME and SPME

| System | energy, master | energy, charges_only | energy, full_implementation | forces, master | forces, charges_only | forces, full_implementation | stress (bar), full_implementation |
|---|---|---|---|---|---|---|---|
| Cr2O3_30_atoms | crash | 7.1E-15 | 7.1E-15 | crash | 4.5E-05 | 1.0E-13 | 0.0E+00 |
| H2O_dimer | crash | 1.0E-13 | 1.0E-13 | crash | 2.7E-03 | 1.0E-12 | 1.0E-09 |
| SiO2_molecule | crash | 1.1E-13 | 1.1E-13 | crash | 7.6E-02 | 0.0E+00 | 1.0E-07 |
| UO2_cubic_12_atoms | crash | 6.5E-13 | 6.5E-13 | crash | 2.7E-04 | 1.0E-12 | 1.1E-06 |
| UO2_cubic_96_atoms | crash | 3.6E-12 | 3.6E-12 | crash | 1.1E-03 | 1.0E-12 | 8.8E-07 |
| UO2_sheared_768_atoms | crash | 1.6E-09 | 1.6E-09 | crash | 5.1E-03 | 1.7E-09 | 2.2E-05 |
| UO2_sheared_96_atoms | crash | 3.4E-12 | 3.4E-12 | crash | 1.5E-03 | 1.0E-11 | 8.0E-07 |
| UO_pair | crash | 1.3E-11 | 1.3E-11 | crash | 8.0E-02 | 2.0E-12 | 1.0E-08 |
| U_ion | crash | 3.0E-12 | 3.0E-12 | crash | 1.0E-12 | 1.0E-12 | 2.0E-09 |
| ZrO2_monoclinic_12_atoms | crash | 1.2E-13 | 1.2E-13 | crash | 2.0E-04 | 1.0E-14 | 4.0E-07 |
| ZrO2_monoclinic_96_atoms | crash | 5.7E-13 | 5.7E-13 | crash | 7.6E-04 | 1.0E-12 | 3.0E-07 |
| ZrO2_triclinic_96_atoms | crash | 8.7E-13 | 8.7E-13 | crash | 1.0E-03 | 1.0E-12 | 4.0E-07 |

### Real-space grid distributed over two MPI ranks (Ewald parameter 1.2 1/Angstrom; cells that are too small keep the replicated grid): largest difference from PME on one rank with this pull request

| System | grid | energy, master | energy, charges_only | energy, full_implementation | forces, master | forces, charges_only | forces, full_implementation |
|---|---|---|---|---|---|---|---|
| Cr2O3_30_atoms | distributed | crash | 6.7E-01 | 7.1E-15 | crash | 1.2E-02 | 0.0E+00 |
| H2O_dimer | distributed | crash | 1.6E+00 | 0.0E+00 | crash | 1.0E-01 | 0.0E+00 |
| SiO2_molecule | replicated | crash | 1.1E-15 | 1.1E-15 | crash | 9.1E-01 | 1.0E-14 |
| UO2_cubic_12_atoms | replicated | crash | 1.4E-14 | 1.4E-14 | crash | 3.2E-01 | 0.0E+00 |
| UO2_cubic_96_atoms | replicated | crash | 2.3E-13 | 2.3E-13 | crash | 4.5E-01 | 1.0E-15 |
| UO2_sheared_768_atoms | distributed | crash | 1.9E+03 | 7.3E-12 | crash | 4.9E-01 | 1.0E-12 |
| UO2_sheared_96_atoms | replicated | crash | 1.0E-12 | 1.0E-12 | crash | 5.1E-01 | 0.0E+00 |
| UO_pair | distributed | crash | 1.8E+00 | 3.0E-15 | crash | 9.1E-02 | 0.0E+00 |
| U_ion | distributed | crash | 2.0E-15 | 2.0E-15 | crash | 0.0E+00 | 0.0E+00 |
| ZrO2_monoclinic_12_atoms | replicated | crash | 1.8E-14 | 1.8E-14 | crash | 3.8E-01 | 0.0E+00 |
| ZrO2_monoclinic_96_atoms | replicated | crash | 5.7E-14 | 5.7E-14 | crash | 4.4E-01 | 0.0E+00 |
| ZrO2_triclinic_96_atoms | replicated | crash | 2.8E-14 | 2.8E-14 | crash | 4.1E-01 | 0.0E+00 |

### PME with the pull request against references that do not use SPME

| System | energy, plain Ewald | forces, plain Ewald | force on a core, finite differences | force on a shell, finite differences | virial, finite differences | the same for SPME |
|---|---|---|---|---|---|---|
| Cr2O3_30_atoms | 3.2E-06 | 4.0E-06 | 2.1E-08 | 1.9E-07 | 2.8E-07 | 2.8E-07 |
| H2O_dimer | not run | not run | 6.9E-07 | 1.7E-07 | 1.3E-07 | 1.3E-07 |
| SiO2_molecule | not run | not run | 1.6E-07 | 1.5E-06 | 1.4E-06 | 1.4E-06 |
| UO2_cubic_12_atoms | 1.1E-04 | 4.1E-04 | 5.4E-08 | 5.4E-08 | 5.3E-07 | 5.3E-07 |
| UO2_cubic_96_atoms | 9.2E-04 | 5.0E-04 | 2.9E-08 | 2.7E-08 | 5.2E-06 | 5.2E-06 |
| UO2_sheared_768_atoms | not run | not run | 7.9E-08 | 6.8E-08 | 1.3E-03 | 1.3E-03 |
| UO2_sheared_96_atoms | 9.2E-04 | 8.8E-04 | 5.2E-08 | 5.6E-08 | 1.5E-03 | 1.5E-03 |
| UO_pair | 2.7E-05 | 4.1E-04 | 1.1E-08 | 2.5E-08 | 5.0E-10 | 2.7E-11 |
| U_ion | 2.1E-05 | 2.0E-04 | 3.9E-10 | 3.9E-10 | 8.0E-11 | 1.4E-10 |
| ZrO2_monoclinic_12_atoms | 1.4E-05 | 7.5E-05 | 1.3E-07 | 3.2E-07 | 1.1E-06 | 1.1E-06 |
| ZrO2_monoclinic_96_atoms | 1.1E-04 | 1.6E-04 | 1.4E-07 | 3.1E-07 | 9.8E-05 | 9.8E-05 |
| ZrO2_triclinic_96_atoms | 1.1E-04 | 1.6E-04 | 2.1E-07 | 7.0E-07 | 8.5E-05 | 8.5E-05 |

### Atomic energies with PME: difference between their sum and the total energy, and largest difference from SPME

| System | sum, master | sum, charges_only | sum, full_implementation | single atoms, full_implementation |
|---|---|---|---|---|
| Cr2O3_30_atoms | crash | 7.0E-03 | 2.0E-13 | 0.0E+00 |
| H2O_dimer | crash | 4.6E-03 | 0.0E+00 | 0.0E+00 |
| SiO2_molecule | crash | 6.4E-03 | 0.0E+00 | 0.0E+00 |
| UO2_cubic_12_atoms | crash | 1.3E-02 | 0.0E+00 | 0.0E+00 |
| UO2_cubic_96_atoms | crash | 6.2E-02 | 2.0E-13 | 0.0E+00 |
| UO2_sheared_768_atoms | crash | 5.4E-01 | 1.2E-11 | 4.2E-09 |
| UO2_sheared_96_atoms | crash | 5.8E-02 | 4.1E-13 | 1.0E-10 |
| UO_pair | crash | 1.1E+00 | 1.0E-13 | 0.0E+00 |
| U_ion | crash | 1.3E+00 | 1.0E-13 | 0.0E+00 |
| ZrO2_monoclinic_12_atoms | crash | 1.1E-02 | 0.0E+00 | 0.0E+00 |
| ZrO2_monoclinic_96_atoms | crash | 9.1E-02 | 8.5E-14 | 0.0E+00 |
| ZrO2_triclinic_96_atoms | crash | 1.1E-01 | 1.2E-12 | 0.0E+00 |
