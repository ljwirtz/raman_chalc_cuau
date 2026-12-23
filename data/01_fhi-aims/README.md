# FHI-aims calculations

`relaxed_geometries/` contains the FHI-aims `geometry.in` files of the relaxed HSE06 structures of
CuInSe₂, CuInS₂ (CH and CA) and of ZnSe and ZnS (2-atom cell and the CA and CH cells). The structures of
CuGaSe₂ and CuGaS₂ are contained in their `.dyn` files (`02_gamma_point/dyn`).

Not included yet: the raw FHI-aims input and output files of
* the structural relaxations (`control.in`, `geometry.in`, `aims.out`),
* the phonopy finite-displacement calculations (`phonopy_disp.yaml`, displaced `geometry.in`, `aims.out`
  or `FORCE_SETS`),
* the finite-difference calculations of the dielectric tensor (Raman tensors),
* the Born-effective-charge calculations (`BEC.py`).

The results of these calculations (dynamical matrices, force constants, dielectric tensors, Born charges and
atomic Raman tensors) are in `02_gamma_point` and `03_force_constants`.
