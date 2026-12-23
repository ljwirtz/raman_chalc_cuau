# Data for "Understanding Raman spectra from zone-folding: chalcopyrite and CuAu phases of CuInSe₂ and CuInS₂"

J. Serrano, S. Kumar, A. Hidalgo, L. Wirtz

This directory contains the computed data behind the paper: the HSE06 structures, the zone-center dynamical
matrices with dielectric tensors, Born effective charges and atomic Raman tensors, the real-space force constants,
the phonon dispersions, the Raman spectra, and the Python scripts used to post-process the data and to
make the figures. The interactive viewer of the Supplemental Material is at
https://ljwirtz.github.io/raman_chalc_cuau/ch_ca_interactive_viewer.html.

During the review of the paper, the data are available in the directory `data/` of
https://github.com/ljwirtz/raman_chalc_cuau. The final version will be deposited on Zenodo.

## Systems

| Name in file names | System | Cell |
|---|---|---|
| `ZnSe_prim`, `ZnS_prim` | zinc-blende ZnSe, ZnS | 2-atom primitive cell |
| `ZnSe_Au`, `ZnS_Au` | zinc-blende ZnSe, ZnS | 4-atom CuAu (CA) cell |
| `ZnSe_CH`, `ZnS_CH` | zinc-blende ZnSe, ZnS | 8-atom chalcopyrite (CH) cell |
| `CuInSe2_Au`, `CuInS2_Au`, `CuGaSe2_Au`, `CuGaS2_Au` | CuAu-ordered (CA, *P*-4*m*2) | 4-atom cell |
| `CuInSe2_CH`, `CuInS2_CH`, `CuGaSe2_CH`, `CuGaS2_CH` | chalcopyrite (CH, *I*-42*d*) | 8-atom body-centred cell |

`Au` stands for the CuAu (CA) ordering throughout. The parents in the CA and CH cells have the same
orientation and atom order as the ternary compounds, so that eigenvectors can be compared one to one.

## Methods (summary; details in Appendix A of the paper)

* **DFT:** FHI-aims, all-electron, numeric atom-centred orbitals, "intermediate" basis settings, HSE06
  (ω = 0.20 Å⁻¹, 25 % exact exchange). k meshes 6×6×6 (CH) and 8×8×6 (CA). Lattice parameters and internal
  coordinates fully relaxed (forces < 10⁻³ eV/Å).
* **Force constants:** finite displacements (0.01 Å) with phonopy, 64-atom supercells, Γ-centred 2×2×2 k mesh.
* **Atomic Raman tensors:** finite differences (±0.01 Å) of the HSE06 high-frequency dielectric tensor (RPA),
  k meshes 18×18×18 (2-atom cells), 12×12×12 (CH), 16×16×11 (CA).
* **Born effective charges:** HSE06, finite differences of the Berry-phase polarization (`BEC.py` of FHI-aims).
* **Dispersions and Γ modes:** `matdyn.x` and `dynmat.x` of Quantum ESPRESSO (7.4.1) from the files below,
  which are written in Quantum ESPRESSO format.
* **ε∞ used in the paper:** experimental values for the parents (5.75 for ZnSe, 5.1 for ZnS); 1.3 × HSE06 for
  the ternary compounds. Born charges and atomic Raman tensors are the unscaled HSE06 values. Files with the
  original HSE06 ε∞ are provided as well (directories `*_hse06_eps`).

## Contents

```
01_fhi-aims/
  relaxed_geometries/   FHI-aims geometry.in of the relaxed HSE06 structures (In compounds and parents;
                        the Ga structures are contained in their .dyn files)
  README.md             what is not included yet
02_gamma_point/
  dyn/                  Γ-point dynamical matrix, ε∞ (as used), Born charges, atomic Raman tensors dχ/du;
                        Quantum ESPRESSO ph.x/dynmat.x format, one file per system
  dyn_hse06_eps/        the same with the original HSE06 ε∞
  dynmat/               dynmat.x inputs and outputs: Γ frequencies (.frequs), eigenvectors (.modes),
                        IR and Raman activities (.out)
  raman_tensors_readable/  Raman tensors of each Γ mode in plain text, with activities
03_force_constants/
  fc/                   real-space interatomic force constants (q2r.x format) with ε∞ as used
  fc_hse06_eps/         the same with the original HSE06 ε∞
04_phonon_dispersions/  matdyn.x inputs and dispersions (.freq.gp: path coordinate, frequencies in cm⁻¹)
                        along Γ-X-U|K-Γ-L-W-X (2-atom), Γ-X-M-Γ-Z (CA), Γ-X-P-N-Γ-M (CH)
05_raman_spectra/       powder Raman spectra (backscattering, average over the direction of q, parallel +
                        crossed polarization, 300 K, Lorentzians of 4 cm⁻¹ FWHM, per atom):
                        *_nac.dat with the long-range (non-analytic) field, *_to.dat with all polar modes at
                        their TO frequencies. Columns: frequency (cm⁻¹), intensity (arb. units).
06_scripts/
  force_constants/      swap_eps.py (change ε∞ in a .fc file while keeping the dynamical matrices on the
                        q grid unchanged), make_eps_exp.py, make_matdyn_inputs.py
  raman/                dyn_powder.py (powder spectra straight from a .dyn file), powder_lib.py,
                        make_powder_data.py
  figures/              the scripts that made the figures of the paper
```

### Notes on the file formats

* `.dyn` files follow the Quantum ESPRESSO `ph.x` output format and can be read by `dynmat.x`. Units: dynamical
  matrix in Ry/bohr², Born charges in e, atomic Raman tensors in Å² (dχ/du, per unit cell volume as written by ph.x).
* `.fc` files follow the `q2r.x` format; with `matdyn.x` they give the dispersions in `04_phonon_dispersions`.
  The short-range force constants in `fc/` were corrected with `swap_eps.py` so that the full dynamical
  matrices on the q grid are exactly those of `fc_hse06_eps/`; only the long-range (dipole) part changes.

## Reproducing the results

```bash
# Γ modes, IR and Raman activities (Quantum ESPRESSO)
cd 02_gamma_point/dyn && dynmat.x < ../dynmat/dynmat_CuInSe2_CH.in
# dispersions
cd 03_force_constants/fc && matdyn.x < ../../04_phonon_dispersions/matdyn_CuInSe2_CH.GXPNGM.in
# powder Raman spectra (Python 3, numpy)
python3 06_scripts/raman/dyn_powder.py 02_gamma_point/dyn/CuInSe2_CH.dyn CuInSe2_CH
```

`dyn_powder.py` reproduces the spectra in `05_raman_spectra` from the `.dyn` files alone. The figure scripts
in `06_scripts/figures` are given as used; they expect the directory layout of the original project and
may need their input paths adjusted. Required Python packages: numpy, scipy, matplotlib, spglib, seekpath.

## License

Data: CC BY 4.0. Scripts: MIT. See `LICENSE.md`.

## Citation

Please cite the paper (reference to be added on publication).
