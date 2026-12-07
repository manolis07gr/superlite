# Comparisons with observed spectra

- `extract.py`: Open Supernova Catalog JSON (`https://raw.githubusercontent.com/astrocatalogs/<repo>/master/<SN>.json`,
  saved in `/home/user/obs/raw`) to text spectra in `/home/user/obs/spec` (observed wavelength, flux).
- `common.py`: CCM89 dereddening (UV to NIR), rest frame, smoothing to R = 600, readers for SuperLite
  `output.fi_spectrum` and CMFGEN `.fl` spectra.
- `iin_obs.py`: model A (Dessart et al. 2016) at 20 d against SN 1998S and SN 2010jl.
- `ibn_obs.py`: the he4p0 dense-shell Ibn models (SuperLite and CMFGEN) against SN 2006jc, 2010al, 2011hw, 2015U.

Reddening is the Milky Way E(B-V) of the catalog only (SN 1998S 0.15 total); SN 2015U has a large
host extinction, so only its line morphology is compared. Observed data are not committed.
