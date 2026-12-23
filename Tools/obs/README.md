# Comparisons with observed spectra

- `extract.py`: Open Supernova Catalog JSON (`https://raw.githubusercontent.com/astrocatalogs/<repo>/master/<SN>.json`,
  saved in `/home/user/obs/raw`) to text spectra in `/home/user/obs/spec` (observed wavelength, flux).
- `common.py`: CCM89 dereddening (UV to NIR), rest frame, smoothing to R = 600, readers for SuperLite
  `output.fi_spectrum` and CMFGEN `.fl` spectra.
- `iin_obs.py`: model A (Dessart et al. 2016) at 20 d against SN 1998S and SN 2010jl.
- `ibn_obs.py`: the he4p0 dense-shell Ibn models (SuperLite and CMFGEN) against SN 2006jc, 2010al, 2011hw, 2015U.
- `icn_obs.py`: the he12p0 dense-shell Icn model (SuperLite D22U12N, CMFGEN Fig. 8 of Dessart et al. 2022) against SN 2019hgp and SN 2021csp.
  Besides the obs/model band medians it prints continuum-only ratios (running 10 % quantile within
  ±250 Å at R = 300, band means over the 5300–5900 Å continuum), which line flux in the normalisation band
  does not bias. If a local copy of the SN 2019hgp LT griz photometry (Gal-Yam et al. 2022, Supp. Table 1)
  and SDSS filter curves exist (`/home/user/obs/2019hgp_LT_griz.txt`, `/home/user/obs/filters/`), it also
  prints synthetic g − r, r − i, r − z of each model and LT − model at +22 and +26 d; otherwise it says so.
- `wiserep_fetch.sh <name>`: all public WISeREP spectra of an object (into `<name>/`).

Reddening is the Milky Way E(B-V) of the catalog only (SN 1998S 0.15 total); SN 2015U has a large
host extinction, so only its line morphology is compared. Observed data are not committed.
