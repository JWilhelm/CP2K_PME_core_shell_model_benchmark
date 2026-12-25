# Particle-mesh Ewald (PME) with the core-shell model of polarisable force fields in CP2K

Test cases for the CP2K pull request [cp2k/cp2k#7434](https://github.com/cp2k/cp2k/pull/7434).

**What the pull request does:** `EWALD_TYPE PME` with the core-shell model crashes in every run of the current CP2K master. CP2K now stops with the message "PME is not implemented with the core-shell model, use EWALD_TYPE SPME." SPME supports this model and is the recommended method. `abort_of_the_pull_request.md` shows the result for all 12 systems, `outputs/pull_request/` the outputs, `pull_request.patch` the change.

**What else is here:** a complete implementation for PME (`full_implementation_not_used.patch`). It agrees with SPME in all systems, but is not part of the pull request, because SPME does the same. The rest of this page describes it.

In the core-shell model an ion consists of two charged particles, a core and an extra particle, joined by a spring. With `EWALD_TYPE PME` and this model, `src/pme.F` had four errors:

1. The charges of the extra particles were added to a grid that is not allocated at this point, and not to the charge density. Every run crashes.
2. PME treats the particles in pairs. The force on the second core of a pair was calculated with the charge of the first one.
3. If the real-space grid is distributed over the MPI ranks, `set_list` in `src/pme_tools.F` skipped ions that have an extra particle.
4. The atomic energies were calculated with the total charge of the ion at the position of the atom, not with the two charges at their own positions.

Errors 2 to 4 only become visible when error 1 is fixed. The tables therefore have three columns:

- `master`: CP2K master of 25 December 2026 (commit e10e6d6),
- `charges_only`: the same with only error 1 fixed,
- `full_implementation`: the same with `full_implementation_not_used.patch`.

`table_of_all_cases.md` has all results. No case was removed.

## Test cases

12 crystals, molecules and ions, chosen by hand from CP2K's own force-field regtests with the core-shell model: UO₂ (12, 96, 96 sheared, 768 sheared atoms), ZrO₂ (12 and 96 atoms monoclinic, 96 atoms triclinic), Cr₂O₃ (30 atoms; only O has an extra particle), H₂O dimer, SiO₂ molecule, a U-O pair and one U ion. All cores and extra particles are displaced at random by up to 0.04 Å in each direction (fixed seed), so that no force is zero by symmetry.

For each case (`inputs/<case>/`):

- `spme`, `pme`: energy, forces, stress. SPME already supports the core-shell model and is the reference.
- `pme_narrow_one_rank`, `pme_narrow_distributed`: Ewald parameter 1.2 Å⁻¹, on one MPI rank and on two ranks with a distributed grid. Cells that are too small for two ranks keep the replicated grid (column "grid").
- `spme_atomic_energies`, `pme_atomic_energies`: energies of the single atoms.
- `pme_moved`: energies with one core or extra particle moved by ±0.002 Å along x, y, z, for the forces from finite differences.
- `pme_stress_finite_differences`, `spme_stress_finite_differences`: `RUN_TYPE DEBUG`.
- `ewald`: plain Ewald sum. CP2K stops with "Core-Shell model not yet implemented within Ewald sums", so cores and extra particles are entered as atoms of their own, joined by a harmonic bond. Not done for H₂O and SiO₂, which have bonds of their own.

## What the numbers mean

- **PME against plain Ewald**: 3E-6 to 9E-4 Ha. This is the error of the plain Ewald runs, not of PME: CP2K uses a polynomial with an error of about 1E-7 for the error function, and here it is divided by the very short distance between core and extra particle. `scripts/independent_ewald_sum_U_ion.py` calculates the U ion without CP2K: -0.395767634 Ha; PME gives -0.395767632 Ha, plain Ewald in CP2K -0.395746769 Ha. The run for 768 atoms stops ("Geometry check failed due to close atomic contacts"), because a core and its extra particle are too close for two atoms.
- **Stress of large sheared cells**: up to 1.5E-3 Ha from finite differences, with SPME exactly as with PME. The analytical stress of PME and SPME agrees within 3E-5 bar.
- **Another error, corrected in the same pull request**: in cells that are not orthorhombic and have different numbers of grid points along the three axes, PME is less accurate also for ions without extra particles (ZrO₂, 96 atoms, Ewald parameter 1.2 Å⁻¹: 4E-3 Ha; test cases: [CP2K_PME_monoclinic_triclinic_benchmark](https://github.com/JWilhelm/CP2K_PME_monoclinic_triclinic_benchmark)). The distributed runs are therefore compared with PME on one rank and the same Ewald parameter.

## Files

- `scripts/make_inputs.py <CP2K source tree> <folder>`: makes the inputs. `scripts/run_set.sh`: runs them (one MPI rank and one thread, two ranks for the distributed grid). `scripts/table.py outputs`: makes the tables.
- `outputs/`: all outputs; `run.err` holds the crash of the current CP2K master.
