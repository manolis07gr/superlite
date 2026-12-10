# Analog regression record

`analogs.json` holds each analog's band ratios, L(3500-10000 A) and diagnostic-line
EW/peak, computed by `Tools/regress_analogs.py` from its reference spectrum.
Before a change to physics or numerics is merged into csm-physics, rerun the FI on
each analog's saved state (`in_fi_only`, the state named in the analog's README)
and run

    python3 Tools/regress_analogs.py check NAME output.fi_spectrum

Every analog must PASS.  Default tolerances: bands and L 3 %; line EW
15 % + 1 A.  Noise check: D16A20H runH4 vs runH5 (two runs from the same
state, 6 iterations apart) passes, with He II 4686 the closest to the
limit (8.8 vs 11.0 A).

A change that is meant to improve an analog will FAIL by design.  In that case,
record the new reference in the same commit, put the before/after in the analog's
README, and check the other analogs again.

E06t vs E06u (6 more iterations) fails in O I 7774 (EW 3.9 -> 11.3 A) and in
the red bands (3-5 %).  So the Icn analog's lines are not converged at the 15 %
level, even though its bands relative to the data are stable to 0.07.
