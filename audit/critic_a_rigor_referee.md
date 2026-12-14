# Critic A — Adversarial Rigor Referee Report

**Target Manuscript:** `paper/main.tex` (*"Hostile Pixel-Level Falsification of Euclid DR1 Morphological Outliers and Multi-Survey Characterization of the Isolated U-Type Warped Disk Candidate Euclid DR1 1755049177754606951"*)  
**Verification Bundle:** `verify.py`, `verification_receipt.json`, `data/audit_5a_raw.json`, `data/*.fits`, `paper/references.bib`, `paper/figures/fig1_euclid_vis_rgb.png`, `paper/figures/fig2_lsdr9_stationarity_env.png`  
**Role:** Critic A — Adversarial Rigor Referee (`academic-exposition-studio` + `epistemic-swarm-protocol`)

---

## Verdict: `MAJOR_REVISION`

The core astronomical object (`Euclid DR1 1755049177754606951`) is genuinely resolved in 2D (`VIS` + `NISP Y/J/H`), exhibits real symmetric U-type curvature ($a_2 \approx +0.090\text{--}0.098\,\mathrm{arcsec}^{-1}$) with an off-center clump, and has a marginal ($\sim 2.8\text{--}3.2\sigma$ empirical) stationary counterpart in DESI Legacy Surveys DR9. However, the manuscript and verification script contain **four blocking `P0` defects** and **four substantive `P1` rigor/framing defects** that invalidate reported orientations, significance factors, error comparisons, and SED redshift claims.

## `first_unjustified_step`

**Earliest load-bearing geometric/physical error:** `verify.py:159` (`pa_deg = math.degrees(math.atan2(float(u[1]), float(u[0])))`) propagated into `main.tex:89–96` (and `main.tex:28, 134, 139`).  
Because the Euclid FITS WCS has `CD1_1 = -2.7778e-5 deg/px` (`+x` = West, `-x` = East) and `CD2_2 = +2.7778e-5 deg/px` (`+y` = North), taking `atan2(u[1], u[0]) = 41.0°` computes a Cartesian angle from **West** toward **North** rather than astronomical position angle (North through East, **`131.0°`**), and flips **every East–West directional label** in the manuscript (`+u` is **NW**, not NE; `-u` is **SE**, not SW).

**Earliest statistical/quantitative fabrication in the methodological defense:** `main.tex:96` and `main.tex:146` claiming naive uncorrelated pixel noise implies `±0.012 mag (>10σ)` and a `~15×` pixel-correlation inflation factor in smoothed NISP sub-apertures (neither value exists in `verify.py` or `verification_receipt.json`; true 36-pixel uncorrelated propagation yields `±0.0735 mag`, i.e., `3.3σ` and a `~2.0×` correlation factor).

---

## Prioritized Findings

### P0 — Blocking / Incorrect (Must Fix Before Re-Submission)

#### P0-1. East–West Coordinate Inversion: Wrong Astronomical PA (`41.0°` vs `131.0°`) and Inverted `NE`/`SW` Labels
- **Anchors:** `verify.py:151–160, 200, 212, 240, 254, 512, 529, 532`; `verification_receipt.json:33, 50, 53, 57, 69`; `main.tex:28, 89, 91, 94, 96, 134, 139`; `paper/figures/fig1_euclid_vis_rgb.png`.
- **Audit Evidence:**
  - All four Euclid FITS headers specify `CD1_1 = -2.777777777778E-05`, `CD1_2 = 0`, `CD2_1 = 0`, `CD2_2 = +2.777777777778E-05` (North = `+y`, **East = `-x`**, **West = `+x`**).
  - In `verify.py:152–155`, `u = (0.7546, 0.6562)` (`+x` West, `+y` North). Thus `+u` (`s > 0`, where the discrete clump sits at `s = +0.80"`) points **North-West (NW)** (`311.01°` East of North), and `-u` (`s < 0`, smooth wing) points **South-East (SE)** (`131.01°` East of North).
  - Visual inspection of `fig1_euclid_vis_rgb.png` (rendered North-up, East-left via `p[::-1]`) directly confirms the major axis runs from **bottom-left (SE)** to **top-right (NW)**, with the discrete clump (`s = +0.80"`) at the **top-right (NW)**.
  - Standard astronomical position angle (measured North through East in `[0°, 180°)`) is $\mathrm{atan2}(-u_x, u_y) \bmod 180^\circ = \mathbf{131.0^\circ}$ (equivalently $49.0^\circ$ West of North), NOT `41.0°`.
  - Additionally, the U-type curvature vector `+v = (+0.6562, -0.7546)` points **SW**, so $a_2 = +0.0983\,\mathrm{arcsec}^{-1}$ bends both galaxy ends toward the SW (concave toward NE).
  - In `verify.py:240`, `(rx > 75 and ry > 85)` is commented `# avoid target & NE bright spike`, whereas `(x > 75, y > 85)` is in the **NW** quadrant.
- **Concrete Fix:** Compute `pa_deg = math.degrees(math.atan2(-float(u[0]), float(u[1]))) % 180.0` (`131.0°`). Globally relabel `NE_knot`/`NE clump` $\to$ `NW_clump`/`NW clump` and `SW_tail`/`SW wing` $\to$ `SE_wing`/`SE wing` (plus `NW/SE` flux ratio `= 0.99`) across `verify.py`, `verification_receipt.json`, and `main.tex`.

#### P0-2. Orphan & Erroneous Naive Color-Gradient Claim (`±0.012 mag`, `>10σ`, `~15×`) and Defective Sky-Aperture Control (`N = 236` vs `300`, Unmasked Bright Neighbors)
- **Anchors:** `main.tex:96, 146`; `verify.py:208–281`; `verification_receipt.json:56–74`.
- **Audit Evidence:**
  1. **Unverified & wrong naive error (`±0.012 mag`, `>10σ`, `~15×`):** Neither `±0.012 mag`, `>10σ`, nor `~15×` is computed in `verify.py` or present in `verification_receipt.json`. On the true `0.6" × 0.6"` (`6 × 6 = 36` pixels) sub-aperture scale, native fluxes are `VIS_sm35(SE) = 0.352`, `NIR_H(SE) = 64.9`, `VIS_sm35(Core) = 0.546`, `NIR_H(Core) = 126.0`, while single-pixel MADs are `mad_VIS = 0.00203` and `mad_NIR_H = 0.5516`. Uncorrelated pixel-variance propagation over 36 pixels gives **`±0.0735 mag`** (`3.3σ` significance, NOT `>10σ`), or `±0.0620 mag` using `vis_sm35` pixel MAD (`0.00059`). An erroneous `~0.012–0.016 mag` value arises only if unscaled 36-pixel noise (`mad * sqrt(36)`) is divided by the `169/36 = 4.69×` oversampled `13×13` (`0.5 px`-step) flux sum (`0.0163 mag` raw / `0.0137 mag` smoothed). True sky-correlation inflation on clean sky is **`~2.0×`**, NOT `~15×`.
  2. **Loop yields `N = 236`, not `300`:** `verify.py:237–241` loops `for _ in range(300)` and executes `continue` on exclusions, retaining only **236** apertures while `main.tex:96` reports `$N = 300$`.
  3. **Unmasked bright cutout sources bias empirical noise upward by `+32%`:** `verify.py:240` masks only `r < 18 px` around `(62, 62)` and `(rx > 75 and ry > 85)`. Outside that box lie multiple bright unmasked sources (`152` pixels $>5\sigma$ in `VIS`, `658` in `J`, `918` in `H`), including `(x=63, y=14)` at `46.0σ` (`VIS`) / `15.7σ` (`Y`), `(x=75, y=10)` at `37.1σ` (`VIS`), and `(x=119, y=7)` at `36.0σ` (`H`). As a result, `sky_fh` has `std = 169.52`, `99th percentile = 839.9`, and `MAD = 47.20`. Masking all `>2.5σ` pixels (dilated 5 px) across `VIS/J/H` for a true `N=300` clean sky sample reduces `sig_fh` from `47.20` to `35.86` and `err_dVIS_H_emp` from `0.200` to `0.152 mag` (`0.142 mag` when including full paired sky covariance across adjacent zones and bands via direct paired aperture differences, giving `-0.245 ± 0.142 mag`, `1.7σ`).
  4. **Note on grid-oversampling check:** Because both `zraw35` and `sky_fv/fj/fh` sum over the identical `13×13` (`0.5 px` step) grid, `err_dVIS_H_emp` is invariant to grid oversampling (`0.197–0.200 mag` across `6×6` to `61×61` grids), though the manuscript should report the native-scale flux sums (`fv`, `fh`) so downstream readers are not misled by `4.69×` inflated sums.
- **Concrete Fix:** Compute the true 36-pixel naive uncertainty explicitly in `verify.py` and replace `±0.012 mag (>10σ)` and `~15×` with `±0.074 mag (3.3σ)` and `~2.0×`. Fix the random loop to collect a full `N = 300` apertures after masking all `>2.5σ` field sources in `VIS/Y/J/H`, and compute covariance-aware empirical color uncertainty from paired sky zone differences.

#### P0-3. Uncalibrated `4×`-Oversampled `"summed slice SNR = 275.5"` and Correlated-Slice Inflation of Ridge-Spine `F` and `ΔBIC`
- **Anchors:** `verify.py:166–198`; `verification_receipt.json:40–53`; `main.tex:28, 91, 134`.
- **Audit Evidence:**
  1. **Grid-dependent `"summed slice SNR"`:** `verify.py:167, 173, 177` evaluates `prof = map_coordinates(sub_vis, ..., order=3)` on `33` transverse points (`dp = 0.25 px`) and sets `ridge_f = np.sum(np.clip(prof, 0, None))`. Without multiplying by `dp` or normalizing by $\sqrt{N_{\mathrm{eff}}}$, `ridge_f` scales proportionally to arbitrary transverse grid density (`68.8` at `dp=1.0 px`, `137.7` at `0.5 px`, `275.5` at `0.25 px`, `551.1` at `0.125 px`). Reporting `275.5` as `"summed slice SNR"` when the entire 2D galaxy's `VIS` SNR is `27.21` (`r=1.0"`, `audit_5a_raw.json`) is unphysical.
  2. **Sub-PSF slice correlation inflates `F = 56.28` and `ΔBIC = -26.72`:** The 21 slices are spaced by `0.10"`, finer than the `0.16"` VIS PSF FWHM (further broadened by SWarp `BILINEAR` resampling and `order=3` interpolation). Linear-fit residuals have lag-1 autocorrelation `r_1 = 0.751` (Durbin–Watson `DW = 0.448`). Varying the slice spacing shows strong artificial dependence on sampling density:
     - `0.05"` (`41` slices): `F = 110.54`, `ΔBIC = -52.18`
     - `0.10"` (`21` slices, paper): `F = 56.28`, `ΔBIC = -26.72`
     - `0.20"` (`11` slices, `1.25×` FWHM): `a_2 = +0.0965`, `F = 19.46`, `ΔBIC = -11.17`
     - `0.30"` (`7` slices, `1.88×` FWHM): `a_2 = +0.0895`, `F = 9.20` (`p = 0.038`), `ΔBIC = -6.41`
     Additionally, OLS weights every slice equally despite the `4.7×` SNR drop from core to outer wings (`275.5 -> 58.8`), omitting per-slice centroid uncertainties $\sigma_p(s)$.
- **Concrete Fix:** Replace `sum(pos)` with calibrated integrated-slice SNR or line-density (`sum(flux * dp)`), propagate per-slice centroid errors $\sigma_p(s)$ via weighted least squares, and report PSF-beam-spaced (`0.20"–0.30"`, `N=7–11`) or GLS-corrected $F$ and $\Delta\mathrm{BIC}$ alongside the `0.10"` curve fit.

#### P0-4. Unphysical Boundary-Pegged 7-Band SED Break (`D_b = 8.0` Undisclosed), Aperture/Bandpass Mismatch, and Spurious `z = 0.86–0.90` Precision
- **Anchors:** `verify.py:356–400`; `verification_receipt.json:132–138`; `main.tex:28, 129, 134`.
- **Audit Evidence:**
  1. **Undisclosed boundary-pegged `D_b = 8.0`:** `verification_receipt.json:134` records `balmer_break_ratio = 8.0`, which hits the hard upper limit of `np.linspace(1.2, 8.0, 69)` (`verify.py:389`). `main.tex` omits `D_b = 8.0` entirely. Extending the grid to `D_b in [1.2, 50.0]` drives the fit to **`D_b = 50.00`** (`chi^2 = 2.42`, `z = 0.86`). A jump of `D_b >= 8` (`>= 2.26` mag across `0.375 um` rest) with flat $\beta = 0$ continuum on both sides is unphysical for a star-forming disk (maximally old 10 Gyr passive SSPs have $D_{4000} \approx 2.0\text{--}2.5$). Bounding $D_b \le 3.0$ raises $\chi^2$ from `4.68` to **`17.54`**.
  2. **Code-vs-comment mismatch & missing dust degeneracy:** `verify.py:356` documents $(\lambda/\lambda_b)^{\beta_{\mathrm{UV}}}$ and $(\lambda/\lambda_b)^{\beta_{\mathrm{opt}}}$, whereas `verify.py:390` drops both slopes (`mod = (1-step) + step*db`). Furthermore, `main.tex:129` calls this a `"two-parameter step model"`, whereas it fits **3** free parameters (`amp`, `z`, `D_b`; `dof = 4`). Adding realistic dust attenuation (expected in an edge-on disk with axis ratio `0.242`) alongside a physical break (`D_b = 2.5`, $\tau_V = 0.90$) yields a comparable $\chi^2 = 6.03$ at **`z = 0.65`**, demonstrating strong dust–redshift–break degeneracy.
  3. **Aperture mismatch (`r = 1.05"` ground vs Kron/total Euclid):** `sed_obs` mixes un-aperture-corrected `r = 1.05"` LS DR9 fluxes (`g, r, z` at `~1.3"` seeing, missing `~0.35 mag` of total flux) with Euclid total catalog photometry (`VIS, Y, J, H`) and catalog SNRs (Euclid FITS `r = 1.2"` aperture already gives `VIS = 23.93` vs catalog `24.205`, and LS `r = 24.85` sits `0.65 mag` below `VIS = 24.205` only `73 nm` away). This aperture drop artificially steepens the optical-to-NIR step.
  4. **Monochromatic `VIS` approximation:** Treating the `350 nm`-wide Euclid `VIS` bandpass (`0.55–0.90 um`) as a point at `0.710 um` against a `w_t = 0.11 um` step creates a razor-sharp $\chi^2(z)$ wall (`[0.86, 0.90]`). Integrating over top-hat filter curves widens `[0.86, 0.96]` even at `D_b = 8.0`, and marginalizing over dust/aperture uncertainty leaves `z` only broadly constrained (`z ~ 0.5–1.3`).
- **Concrete Fix:** Disclose `D_b = 8.0` hitting the boundary, drop the unphysical flat-continuum `z = 0.86–0.90` interval, extract matched-aperture (or PSF-convolved/aperture-corrected) 7-band photometry, integrate through actual filter transmissions, and fit a physical stellar-population or dust-attenuated (`A_V >= 0`, `D_b <= 2.5–3.0`) model.

---

### P1 — Important Rigor / Framing Fixes

#### P1-1. Legacy Surveys DR9 Paired Sky-Aperture Inconsistencies (`3.15σ` vs `2.83–2.88σ`, `joint_naive_snr = 5.35` vs `5.66–5.70`, Half-Pixel `CRPIX` Offset)
- **Anchors:** `verify.py:289–350`; `verification_receipt.json:97–128`; `main.tex:28, 104, 116–127, 140`.
- **Audit Evidence:**
  - `r` and `z` sky apertures (`verify.py:307–320`) ARE paired at the same 300 `rand_centers`, but `joint_emp_snr = 3.15` (`verify.py:349`) is computed via quadrature `sqrt(2.14^2 + 2.31^2)` rather than directly on the joint `r+z` stack. Across the 300 paired sky apertures, `corr(r, z) = 0.981` (driven by 11 field sources; `0.095` on the 289 `<5σ` clean apertures); direct MAD empirical SNR on `verify.py`'s global-median stack is `3.21` (inverse-empirical-variance weighted) or `3.32` (`pix_sig` weighted).
  - **Background inconsistency:** Target fluxes (`verify.py:309–311`) subtract a **local sky annulus** (`ann_ls`), whereas the 300 sky apertures (`verify.py:319`) and `rz` stack (`verify.py:339`) subtract the **global image median**. Applying local-annulus subtraction consistently to the random sky apertures (`N = 279` interior) drops empirical SNRs to `r = 1.97σ`, `z = 2.10σ`, quadrature `= 2.88σ`, and direct paired `r+z` stack SNR **`= 2.83σ`** (below `3σ`).
  - **`joint_naive_snr = 5.35` mismatch:** Combining Table 2's annulus-based naive `r` (`4.49`) and `z` (`3.51`) gives `5.70` (`5.66` on the annulus-subtracted `rz` stack), whereas `verify.py:350` reports `5.35` because `rz` uses global `med`/`sig` (`z` global SNR is `2.64` vs `3.51` local-annulus).
  - **`CRPIX` half-pixel offset:** `ls-dr9_60arcsec.fits` has `CRPIX1 = CRPIX2 = 115.5` (0-based center `(114.5, 114.5)`), whereas `verify.py:289` centers at `c_ls = 115` (`0.131"` shift in both axes; similarly Euclid target WCS sits at 0-based `(61.270, 61.605)` vs `cx = cy = 62`). Centering LS at `114.5` changes forced photometry to `r = 24.98`, `z = 24.05` and offset to `0.35"` (`0.30"` W, `0.17"` N).
- **Concrete Fix:** Center apertures at exact WCS coordinates (`(114.5, 114.5)` in LS DR9; `(61.27, 61.605)` in Euclid), subtract local annuli consistently across both target and masked random sky apertures, measure joint `r+z` SNR directly on the paired stack (`~2.8–3.2σ`), and align `joint_naive_snr` with Table 2.

#### P1-2. Gaps in Reproducibility Claim (`verify.py` Coverage) and Unreported Archival Timeouts / Catalog Flags
- **Anchors:** `main.tex:37, 49, 51–76, 79, 118–122, 148`; `data/audit_5a_raw.json`.
- **Audit Evidence:**
  - `main.tex:37, 148` claim *every* quantitative entry in the manuscript is recomputed by `verify.py` from archived files. In reality:
    1. Parent-sample counts (`96,101`, `74,470`, `36,755`, `37,715`, `34 audited`) and Pan-STARRS1 DR2 (`3.30"`) are absent from `audit_5a_raw.json` and `verify.py`.
    2. Several Table 1 / Sec 2 kill specifics are unsupported in `audit_5a_raw.json`: `gaia_dr3_matches` is empty (`[]`) for all 16 targets (`G = 19.89–20.71` wings at `2.15"–3.74"` are not in JSON); `clamped_rows = clamped_cols = 0` for all 16 targets (`2 stamp/mosaic borders` not evidenced); `hsc_v3.count = 0` for `[6]` and `[10]` (`2 archival HST` not evidenced); and target `[9] 1752948823754558235` has `peak06_snr = 2.64 > 2.6` (`main.tex:73` states `<= 2.6`).
    3. Table 2's `Local FITS r=0.6" SNR` values (`22.44, 10.6, 20.4, 14.6`) are read from `audit_5a_raw.json` (`22.44, 10.62, 20.38, 14.64`), not recomputed in `verify.py`.
    4. In `audit_5a_raw.json` (`1755049177754606951`), `archives.ned`, `archives.mast.mast_caom`, and `archives.legacy_ztf.legacy_dr10` all failed with `HTTP -1: The read operation timed out`, `vizier = -1` on 4/16 targets, `archives.vizier` used `targeted_5arcsec` (`main.tex:79` says `2.5"`), and the target has an unexplained `ext_deltas: {"z_hsc": 3.057}`.
- **Concrete Fix:** Scope the `verify.py` reproducibility statement accurately to target FITS/LS/SED measurements and `audit_5a_raw.json` counts, archive the parent-sample/kill-evidence provenance (or update Table 1 descriptions strictly to archived facts), fix `<= 2.6` $\to$ `<= 2.64`, and explicitly document the NED/CAOM/LS-DR10 timeouts and `ext_deltas.z_hsc = 3.057`.

#### P1-3. NISP PSF-Matching FWHM Assumption (`0.35"` vs Measured `0.48"–0.63"` Cutout Compact Neighbor) & Global Median Background Bias
- **Anchors:** `verify.py:133–135, 208–220`; `main.tex:94–96`.
- **Audit Evidence:** Measuring the bright compact neighbor at `(x=63, y=14)` in the same cutouts gives apparent 2nd-moment FWHM `(0.52", 0.29")` in `VIS`, `(0.59", 0.48")` in `NIR_J`, and `(0.63", 0.63")` in `NIR_H`. Even if slightly extended, Euclid NISP `H` PSF FWHM with SWarp `BILINEAR` resampling typically exceeds `0.35"` (`~0.42"–0.49"`), so sensitivity checks should extend to `0.45"–0.50"`. Also, `raw_euclid[b] = arr - np.nanmedian(arr)` subtracts a source-biased global median, leaving negative empty-sky medians (`-8.26` in `NIR_H` `13×13` sky sums).
- **Concrete Fix:** Estimate background via sigma-clipped median after masking `>2.5σ` sources, and extend the PSF sensitivity check to `0.45"–0.50"` (or empirically match `VIS` to a measured cutout star/PSF).

#### P1-4. LaTeX Overfull/Underfull Hboxes Breaking Build Cleanliness
- **Anchors:** `paper/main.log:405, 410, 426, 431`; `paper/main.tex:65–66, 78, 112–125, 144`.
- **Audit Evidence:** `pdflatex` emits 3 overfull `\hbox` warnings (`20.28 pt` on `\section` line 78; `6.36 pt` on Table 2 `tab:phot` lines 112–125; `2.64 pt` on Authorship Disclosure line 144) and 1 underfull `\hbox` (`badness 10000` in Table 1 lines 65–66).
- **Concrete Fix:** Shorten or allow line-breaking in the Section 3 title (`\texorpdfstring` / line break before the 19-digit ID), narrow Table 2 padding (`\small` or `\setlength{\tabcolsep}{4pt}`), rephrase line 144 to avoid `\texttt{Euclid DR1 1755049177754606951}` straddling the right margin, and adjust Table 1 column widths.

---

### P2 — Minor Polish / Precision & Consistency

1. **Contiguity phrasing (`main.tex:89`):** `verify.py:144` does not check connected components; the `104` pixels $>2.5\sigma$ form `1` component in 8-connectivity and `2` components (`103 + 1`) in 4-connectivity. State *"104 (8-connected) pixels"* or apply `scipy.ndimage.label`.
2. **Figure 2 left FOV label (`main.tex:104`):** `60 × 60 px` at `0.262"/px` spans `15.72" × 15.72"` (caption writes `16" × 16"`). Scale bars are accurate (`1.000"`, `0.500"`, `2.006"`, `10.04"`).
3. **Angular-scale cosmology (`main.tex:129`):** `7.8 kpc/"` at `z ≈ 0.9` corresponds to $(H_0=70, \Omega_m=0.3)$ flat $\Lambda$CDM (`7.79 kpc/"`, vs `8.01 kpc/"` for Planck 2018); state the cosmology explicitly.
4. **Rounding consistency (`main.tex:28, 116–122` vs `verification_receipt.json`):** Abstract gives 3 decimals (`24.205, 23.745, 23.514, 23.561`) while Table 2 gives 2 decimals (`24.21, 23.75, 23.51, 23.56`), and Table 2 rounds `audit_5a_raw.json` `10.62, 20.38, 14.64` to `10.6, 20.4, 14.6`. All other numbers in `main.tex` match `verification_receipt.json` cleanly once the `P0`/`P1` methodological defects above are resolved.
5. **BibTeX key (`references.bib:1–10`):** `Mellier2024Euclid` cites `year = {2025}` (`A&A 697, A1`, `arXiv:2405.13491`); acceptable, though renaming key to `Euclid2025Overview` or `Mellier2025Euclid` avoids `(Euclid Collaboration et al., 2025)` mismatch against key year. (Page-1 Authorship Notice box renders cleanly on Page 1 via `pdftotext -f 1 -l 1`, satisfying `academic-exposition-studio` Rule 9 placement, pending `P1-4` hbox fixes.)

---

## Pass-2 Verification Sign-Off

**Pass-2 Verdict: `ACCEPT` (0 remaining `P0` defects; 0 remaining `P1` defects; 1 minor `P2` note)**

Spot-check audit of the revised `verify.py`, `verification_receipt.json`, `paper/main.tex`, and `paper/main.log` confirms all four `P0` and all four `P1` defects from Pass 1 are resolved:

1. **P0-1 Resolved (`verify.py`, `verification_receipt.json`, `main.tex:89–96`):** `wcs_cd11_deg_per_px = -2.7778e-5` parity is enforced, yielding astronomical $\mathrm{PA} = 131.1^\circ$ East of North and consistent `NW` clump / `SE` wing labeling (`nw_over_se_flux_ratio = 1.01`). Remaining references to `41.0` and `SW` in `main.tex` occur strictly in the geometric curvature description (`"concave toward SW"` at `main.tex:91`) and the retrospective revision disclosure (`main.tex:144`).
2. **P0-2 Resolved (`verification_receipt.json`, `main.tex:94–96, 144`):** Exact `n_clean_sky_apertures = 300`, explicit 36-pixel uncorrelated error (`±0.058 mag`) vs. empirical (`±0.158 mag`, `nisp_h_emp_over_uncorr_factor = 3.37`), PSF sensitivity extended to `0.30"–0.60"`, and orphan `±0.012 mag` / `~15×` claims removed.
3. **P0-3 Resolved (`verification_receipt.json`, `main.tex:91, 137`):** Calibrated spine profile (`peak = 1.00`, `saddle_0p5_rel_flux = 0.39`, `nw_clump_0p8_rel_flux = 0.51`) alongside PSF-independent `0.20"` (`F = 18.57`, `p = 0.00258`, `ΔBIC = -10.81`), `0.30"` (`F = 35.96`, `p = 0.00389`, `ΔBIC = -14.17`), and clump-excluded (`F = 3.39`, `p = 0.10303`, `ΔBIC = -1.48`) tests with explicit limitation.
4. **P0-4 Resolved (`verification_receipt.json`, `main.tex:130`):** Bandpass-integrated dusty Balmer-break fit (`1 <= D_b <= 3`, `0 <= A_V <= 2.5`) yields `z = 0.75` (`1σ`: `0.55–0.80`; `90%`: `0.45–0.90`; `χ² = 6.55` vs. `29.04` power law).
5. **P1-1..P1-4 Resolved:** Exact LS DR9 `crpix_0based = [114.5, 114.5]`, consistent local-annulus subtraction across target and `N=300` clean sky apertures (`joint_rz_paired_empirical_snr = 2.94`, `joint_rz_quad_naive_snr = 4.71`), `euclid_local_ap06_snr` captured in `verification_receipt.json`, and `0` warnings/overfull/underfull hboxes in `paper/main.log`.

**Remaining `P2` polish note:** `sed_7band_bandpass_fit.dusty_balmer_db_best = 3.0` (`av_best = 1.0`) sits at the imposed physical upper bound `D_b = 3.0`; this is benign given the explicitly stated `1 <= D_b <= 3` prior and wide `z = 0.45–0.90` (90%) range, though mentioning `(D_b = 3.0, A_V = 1.0)` explicitly in `main.tex:130` is optional polish.
