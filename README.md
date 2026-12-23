# Supplemental Material: Understanding Raman spectra from zone-folding

Interactive Supplemental Material to the article *Understanding Raman spectra from zone-folding: chalcopyrite and CuAu
phases of CuInSe₂ and CuInS₂* by J. Serrano, S. Kumar, A. Hidalgo, and L. Wirtz.

## Web application

All interactive material is in one page that runs directly in the browser:

- **[Open the interactive viewer](https://ljwirtz.github.io/raman_chalc_cuau/ch_ca_interactive_viewer.html)**

`ch_ca_interactive_viewer.html` is a self-contained HTML file (about 2.6 MB), so it can also be downloaded and opened locally in any web browser (no installation, no server). Clicking an `.html` file in the file list above shows its source code, not the page. Four tabs at the top, Sec. 1–4, switch between the views; each can also be opened directly with `#zonefolding`, `#raman` or `#ingallium` after the address.

| Section (tab) | Content |
|---|---|
| Sec. 1: Supercells and Phonons | The CA and CH supercells, their Brillouin zones and k-paths, and the HSE06 phonon dispersions of CuInSe₂, CuInS₂, CuGaSe₂ and CuGaS₂ with those of the parents ZnSe and ZnS. Clicking any point of a dispersion animates that phonon mode and links to the same mode in the phonon website. The animations use every second q point of the dispersions in `phonons/` (high-symmetry points always included); the link opens the full-resolution file at the same q point. The tables of the zone-center modes of CuInSe₂ and CuInS₂ are clickable as well. |
| Sec. 2: Zone Folding | Zone-Folding Raman Explorer: sliders move the atomic Raman tensors, masses and force constants from the parent (ZnSe, ZnS) to the ternary compound (CuInSe₂, CuInS₂) in the CuAu (CA) and chalcopyrite (CH) cells, following the Raman spectrum along the way. HSE06 phonons and atomic Raman tensors (FHI-aims + phonopy). |
| Sec. 3: Raman Spectra of Oriented Samples | Polarized Raman spectra of single crystals or epitaxial films of the four ternary compounds for any direction of the light, compared with the powder spectrum; clicking a line animates that phonon for the wave vector of the chosen geometry. |
| Sec. 4: From Indium to Gallium | Sliders move the masses, the force constants (with Born charges and ε∞) and the atomic Raman tensors from CuInSe₂ to CuGaSe₂ (or CuInS₂ to CuGaS₂), one at a time or together, in the CH and CA cells; HSE06 at both ends. The intermediate stages are a diagnostic, not a model of disordered Cu(In,Ga)X₂ alloys. |

Secs. 2 and 3 are also available as a separate page, `zone_folding_explorer.html`.

## Phonon dispersions with eigenvectors

The files in `phonons/` contain the HSE06 phonon dispersions shown in Sec. 1 of the interactive viewer, with frequencies and
eigenvectors (displacement patterns) at every q point, in the JSON format of the
[phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html) by H. Miranda.
The links below open each file there; click on any branch to animate the mode.

| File | Dispersion | Link |
|---|---|---|
| `phonons/ZnSe_prim.json` | ZnSe, zinc-blende primitive cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/ZnSe_prim.json) |
| `phonons/ZnS_prim.json` | ZnS, zinc-blende primitive cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/ZnS_prim.json) |
| `phonons/CuInSe2_CH.json` | CuInSe2, chalcopyrite (CH) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/CuInSe2_CH.json) |
| `phonons/ZnSe_CH.json` | ZnSe, chalcopyrite (CH) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/ZnSe_CH.json) |
| `phonons/CuInSe2_Au.json` | CuInSe2, CuAu (CA) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/CuInSe2_Au.json) |
| `phonons/ZnSe_Au.json` | ZnSe, CuAu (CA) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/ZnSe_Au.json) |
| `phonons/CuInS2_CH.json` | CuInS2, chalcopyrite (CH) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/CuInS2_CH.json) |
| `phonons/ZnS_CH.json` | ZnS, chalcopyrite (CH) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/ZnS_CH.json) |
| `phonons/CuInS2_Au.json` | CuInS2, CuAu (CA) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/CuInS2_Au.json) |
| `phonons/ZnS_Au.json` | ZnS, CuAu (CA) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/ZnS_Au.json) |
| `phonons/CuGaSe2_CH.json` | CuGaSe2, chalcopyrite (CH) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/CuGaSe2_CH.json) |
| `phonons/CuGaSe2_Au.json` | CuGaSe2, CuAu (CA) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/CuGaSe2_Au.json) |
| `phonons/CuGaS2_CH.json` | CuGaS2, chalcopyrite (CH) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/CuGaS2_CH.json) |
| `phonons/CuGaS2_Au.json` | CuGaS2, CuAu (CA) cell | [open in the phonon website](https://henriquemiranda.github.io/phononwebsite/phonon.html?json=https://raw.githubusercontent.com/ljwirtz/raman_chalc_cuau/main/phonons/CuGaS2_Au.json) |

Details: force constants from FHI-aims + phonopy (HSE06), interpolated with `matdyn.x` (Quantum ESPRESSO); the LO–TO
splitting uses the HSE06 Born effective charges and, for the high-frequency dielectric constant, the experimental values
for ZnSe (5.75) and ZnS (5.1) and 1.3 times the HSE06 tensors for the ternary compounds. Each Γ point
of a path is computed slightly off Γ (1e-4 · 2π/a) along its own segment, so that each side of Γ carries the LO–TO
limit of its own direction. The field `marked_modes` lists the modes marked with circles in the dispersions of the
interactive viewer: the anion-only modes at X and W of the parents, which fold onto the A₁ Raman modes of the CA and CH
cells, and the A₁ Raman modes themselves.

## Calculated data and scripts

The directory [`data/`](data) contains the data behind the paper: relaxed HSE06 structures, zone-center dynamical matrices
with dielectric tensors, Born effective charges and atomic Raman tensors, real-space force constants, phonon dispersions,
powder Raman spectra, and the Python scripts for the post-processing and the figures. The files, their formats and the steps
to reproduce the results are described in [`data/README.md`](data/README.md). The raw FHI-aims input and output files are
not included yet. The final version of the data will be deposited on Zenodo.

## Licence

The contents of this repository are licensed under the
[Creative Commons Attribution 4.0 International licence (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/);
see `LICENSE`. The scripts in `data/06_scripts` are under the MIT License (see `data/LICENSE.md`). If you use these data or tools, please cite the article above.
