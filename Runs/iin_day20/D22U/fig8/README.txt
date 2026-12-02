Fig. 8 of Dessart, Hillier & Kuncarayakti (2022, A&A 658, A130; arXiv:2111.13360)
extracted from the vector graphics of page 9 of the paper (SVG; Tools/dessart/fig8_extract.py)
==================================================================================

FILES
  fig8_<model>_full.txt  thick line = full spectrum
  fig8_<model>_he1.txt   thin line  = continuum + He I bound-bound only
     model in {he2p9, he3p3, he3p5, he4p0, he4p5, he5p0, he6p0, he7p0, he8p0, he12p0}
     col 1 = wavelength [A], col 2 = plotted y in the figure's own units (see below), sorted by
     wavelength. '#' header gives the source path colour/width and the curve's zero level.
     ~600-700 vertices per thick curve, 195-420 per thin curve, covering 1010-9990 A (full frame).
  fig8_check.png         left: all 20 curves re-plotted (compare with the paper figure);
                         right: he4p0 validation against the Zenodo spectrum.
  extract_fig8.py        extraction (writes all txt files, prints calibration);
  validate_he4p0.py, smooth_test.py, check_plot.py   validation / plot scripts.
  src8.svg               copy of the Fig. 8 XObject (lines 21528-22057 of p9.svg), for reference.
  Re-run: python3 -I extract_fig8.py  (light, single-threaded, < 1 s).

NOTE: the figure has 10 models, not 11 -- there is no he2p6 curve. The legend (2 rows x 5) and
the paths both contain exactly 10 colours: he2p9, he3p5, he4p5, he6p0, he8p0 (row 1) /
he3p3, he4p0, he5p0, he7p0, he12p0 (row 2).

FRAME IDENTIFICATION
  p9.svg has two figure XObjects in <defs>: source-5 (used at translate(36,56), left column) is
  Fig. 7 (top spectrum + grayscale map); source-8 (used at translate(302,56), right column,
  256 x 332 pt) is Fig. 8. Everything below uses source-8 only. All its curve and tick paths carry
  the same transform matrix(0.35389,0,0,-0.35389,0.938553,331.441748), so calibration is done in
  the untransformed path coordinates (X,Y) ("internal units"; Y increases upwards).
    page_x = 302 + 0.938553 + 0.35389 X ;  page_y = 56 + 331.441748 - 0.35389 Y   (pt, SVG page frame)
  Plot frame: X 57.604593 .. 712.801009, Y 93.603608 .. 926.645043.
  Paths are M/L only (no curves). Each curve is a single <path>; none had non-monotonic X.

X CALIBRATION (from tick paths + label glyphs)
  Major x ticks (stroke-width 2, length 5 internal units) at X = 129.837575, 202.799068, ...,
  640.568027 (8 ticks, exactly equidistant, 72.961493 units). Each is followed by a 4-glyph label
  centred on it; glyph patterns (A,B,B,B), (C,B,B,B), ... = 2000, 3000, ..., 9000, consistent with
  the rendered page (labels 2000..9000). Minor ticks every 7.296 units (= 100 A).
    lambda[A] = 13.705859851 * X + 220.464394     (fit residual at ticks < 1e-5 A; linear axis)
    = 38.729 A per page pt.  Frame edges -> 1009.98 A and 9990.02 A.
  The plotting tool quantised vertex X to a ~0.651-0.662 internal-unit grid (~9 A), so individual
  vertex wavelengths carry +-4.5 A quantisation; spectra were also decimated (only ~650 vertices).

Y CALIBRATION / OFFSETS
  The y axis has major ticks (no numeric labels printed) at Y = 93.603608 + n*154.2677, n=0..5.
  Each model colour also has a short horizontal stub (X 676.32-712.80, clipped to the right edge)
  at its zero level: Y = 93.603608 + k*77.13388 (k = 0 for he12p0 ... 9 for he2p9; one step is
  77.1228, an 0.011-unit rounding). The bottom curve's zero level coincides with the frame bottom.
  Defining y = (Y - 93.603608)/77.132649 gives:
    zero levels (shifts) exactly 0,1,...,9   (he12p0=0, he8p0=1, he7p0=2, he6p0=3, he5p0=4,
                                              he4p5=5, he4p0=6, he3p5=7, he3p3=8, he2p9=9)
    y major ticks exactly at 0,2,4,6,8,10 ; frame top at 10.80
    max(full curve) - shift = 1.000 for every one of the 10 models (to 1e-4)
  => the figure plots F_lambda / max(F_lambda over the plotted range) + shift, shift = 1 per
  model. These are the units of column 2. Thin (He I-only) curves are scaled by the SAME factor
  as the corresponding full spectrum (their maxima are 0.24-1.007, not 1), so thin/full ratios are
  physical. To get the normalised spectrum subtract the shift given in the header.
  Y vertex quantisation is 0.011 internal units = 1.4e-4 y units (negligible).

WHICH CURVE IS WHICH
  Unambiguous on three independent counts: (1) colour of each path = colour of the legend sample
  line drawn next to the corresponding legend label (Paul Tol "muted" palette: he2p9 #332288,
  he3p3 #88CCEE, he3p5 #44AA99, he4p0 #117733, he4p5 #999933, he5p0 #DDCC77, he6p0 #661100,
  he7p0 #CC6677, he8p0 #882255, he12p0 #AA4499); (2) drawing order in the PDF follows the legend
  order; (3) the vertical order (he2p9 top -> he12p0 bottom) matches the caption. Thick vs thin
  is the stroke-width (2 vs 1 in internal units). The legend label glyphs were not decoded
  character-by-character; the label->colour mapping relies on legend layout + caption order,
  which also matches the physical trend (He I lines weaken downwards, he4p0 validates below).

he4p0 VALIDATION (Zenodo pwr2e42_he4p0_CDS_3e15.fl)
  Both normalised to their max over 1010-9990 A; figure shift (6) removed.
  * Raw (unsmoothed) model vs figure: wavelength cross-correlation peak at 0.0 A shift
    (3000-9900 A, 0.5 A steps), r = 0.985; but the figure lies systematically above the raw
    model (best scale 1.52-1.59; rms resid 0.13): the raw model's maximum (He I 3889 complex,
    3866.7 A) is a narrow spike, while the figure's spectrum is smoother.
  * Model smoothed with a Gaussian of FWHM ~3000 km/s (best of 0-5000 km/s scan) then /max:
      rms residual 0.019 (median +0.001, max |r| 0.13), xcorr shift 0.0 A, r = 0.997;
      band rms: 1010-3000 A 0.010, 3000-5000 0.012, 5000-7000 0.024, 7000-9990 0.023;
      band mean flux ratio fig/model 1.007-1.017.
      Peak positions of the strong emission features agree within +-6 A (= quantisation level),
      e.g. 3877 vs 3876, 4021 vs 4021, 4120 vs 4120, 4264 vs 4260, 4470 vs 4464, 5855 vs 5860;
      peak heights agree within ~1-4 % (3500-4550 A), EXCEPT He I 5876 (fig 0.701 vs 0.579,
      +21 %), and similarly the narrow He I 7065 / Si-O-ish lines near 7000-7800 A and 9200 A are
      somewhat stronger in the figure (visible in fig8_check.png right panel).
  Conclusion: line positions and the overall SED / relative strengths agree; the published curve
  is evidently a smoothed (or coarser-resolution) version of the Zenodo spectrum. A single
  Gaussian of ~3000 km/s reproduces the blue blends but over-smooths the isolated He I lines,
  so the actual smoothing kernel (or spectral resolution of the plotted model) is not exactly
  known; it may also be that the Zenodo file is a slightly different run. Use the extracted
  tables as "what the figure shows", i.e. effectively smoothed spectra.

UNCERTAINTIES / CAVEATS
  * wavelength: +-4.5 A per vertex (plotting-grid quantisation), calibration itself exact.
  * flux: vertex values are exact plotted values (~1e-4); but the curves are decimated to ~650
    points over 9000 A (linear interpolation between vertices is what the figure shows) and are
    smoothed relative to the raw model (see above).
  * The normalisation range is inferred (max over the plotted 1010-9990 A range gives exactly 1
    for all full curves); it is the figure's own normalisation, not an absolute flux.
  * The short-wavelength part (1010-~2700 A) of the thin lines of he2p9-he5p0 is a nearly straight
    line in the PDF itself (few vertices) -- not an extraction artefact.
  * Absolute flux scaling between models is lost (each is normalised to its own max).
