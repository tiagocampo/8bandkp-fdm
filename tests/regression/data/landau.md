# Landau regression references

The `landau_bulk_GaAs`, `landau_bulk_InAs` and `landau_bulk_InAs_Bsweep`
eigenvalue files were generated on 2026-12-12 using the matching TOML files
under `tests/regression/configs`, `bandStructure` from `7c374a9`, RelWithDebInfo,
dense LAPACK, sequential MKL and two OpenMP threads. The first two fixtures
sample ten ky points at 5 T. The third records the initial k=0 levels at 0.5 T.
The regression also checks the separate 20-point fan against the initial
levels and the 5 T InAs Gamma spectrum.

Commit `7c374a9` switched the Landau Zeeman term from a diagonal |B| table
to the signed eight-band bare-spin block in `compute_zeeman_block_8band`.
The old `52743b3` binary reproduced all three original files byte for byte.
For that build the CMake FFTW imported-target fallback was applied without
changing Fortran sources. Setting only `[b_field].g_factor = 0.0` in both
builds preserved the orbital field. All three spectra and all 20 field rows
then matched byte for byte across builds.

The `vector_zeeman_landau` matrix test checks signed field reversal,
Hermiticity and the pure CB splitting. The InAs analytical regression at 5 T
gave −0.152600 eV for the lowest CB state versus −0.149470 eV in the
parabolic estimate. The equivalent GaAs values were 0.727934 and 0.728130 eV.
The InAs DENSE/INDEX and FEAST/ENERGY runs agreed for all 80 printed
eigenvalues. The application log confirmed FEAST dispatch.
These are discrete-model regression checks, with no
claim of grid convergence or material calibration.

The separately named `landau_InAs.toml` exercises bulk Gamma with no orbital
quantization. Its 0.0005 eV scalar shift moves the center of the CB doublet
to 0.4175 eV. The expected splitting is g μB B, or 0.00057883818 eV at 5 T.
