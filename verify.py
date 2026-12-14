#!/usr/bin/env python3
"""
Deterministic verification and figure-generation script (Pass 2, post Dual-Critic audit) for:
  "Hostile Pixel-Level Falsification of Euclid DR1 Morphological Outliers and
   Multi-Survey Characterization of the Isolated U-Type Warped Disk Candidate
   Euclid DR1 1755049177754606951"

Resolves all P0/P1 findings from Critic A (Adversarial Rigor) and Critic B (Blind Referee):
  - True WCS parity (CD1_1 < 0 -> +x is West, +y is North): +u is NW (311 deg E of N),
    -u is SE (131 deg E of N); standard astronomical PA = 131.0 deg (N through E).
  - Exact N=300 clean source-masked sky apertures for both Euclid NISP/VIS and LS DR9.
  - Exact 36-px uncorrelated pixel error vs empirical clean-sky aperture error (~2.0x).
  - Normalized ridge surface-brightness profile (peak = 1.00) + PSF-independent (0.20", 0.30")
    and clump-excluded U-type warp tests.
  - Consistent LS DR9 CRPIX-1 = 114.5 centering + matched local-annulus sky subtraction
    for target and all 300 sky apertures + direct paired r+z empirical SNR.
  - Bandpass-integrated (including 0.55-0.90 um VIS) dusty + physically bounded Balmer-break
    (1.0 <= D_b <= 3.0, 0 <= A_V <= 2.5) 7-band SED fit.
  - Crisp N/E compass arrows drawn on Figures 1 and 2.
"""
from __future__ import annotations

import hashlib
import json
import math
import struct
import zlib
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, zoom
from scipy.stats import f as f_dist

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
FIGS = ROOT / "paper" / "figures"
FIGS.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def read_fits(path: Path) -> tuple[dict[str, str], np.ndarray]:
    with path.open("rb") as f:
        hdr: dict[str, str] = {}
        while True:
            blk = f.read(2880).decode("ascii", errors="ignore")
            for i in range(0, 2880, 80):
                card = blk[i : i + 80]
                if card.startswith("END "):
                    break
                if "=" in card[:10]:
                    k, rest = card.split("=", 1)
                    hdr[k.strip()] = rest.split("/")[0].strip().strip("'").strip()
            if "END     " in blk:
                break
        bitpix = int(hdr["BITPIX"])
        naxis = int(hdr.get("NAXIS", "2"))
        dims = [int(hdr[f"NAXIS{i}"]) for i in range(1, naxis + 1)]
        dt = {-32: ">f4", -64: ">f8", 16: ">i2", 32: ">i4"}[bitpix]
        n = int(np.prod(dims))
        arr = np.frombuffer(f.read(n * abs(bitpix) // 8), dtype=dt).reshape(dims[::-1]).astype(np.float64)
        return hdr, arr


def write_png(path: Path, rgb_u8: np.ndarray) -> None:
    h, w, _ = rgb_u8.shape
    raw = b"".join(b"\x00" + rgb_u8[y].tobytes() for y in range(h))

    def chunk(tag: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

    ihdr = struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0)
    with path.open("wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b""))


def asinh_norm(img: np.ndarray, q: float = 0.16, p_hi: float = 99.6) -> np.ndarray:
    hi = max(float(np.percentile(img, p_hi)), 3.0)
    x = np.clip(img / hi, 0.0, 2.0)
    return np.clip(np.arcsinh(x / q) / np.arcsinh(1.0 / q), 0.0, 1.0)


def inferno_cmap(v: np.ndarray) -> np.ndarray:
    stops = np.array([
        [0.00, 0.00, 0.02],
        [0.26, 0.04, 0.41],
        [0.58, 0.15, 0.40],
        [0.87, 0.32, 0.23],
        [0.99, 0.65, 0.04],
        [0.99, 1.00, 0.64],
    ])
    t = np.clip(v, 0.0, 1.0) * (len(stops) - 1)
    i0 = np.floor(t).astype(int)
    i1 = np.minimum(i0 + 1, len(stops) - 1)
    f = (t - i0)[..., None]
    return stops[i0] * (1.0 - f) + stops[i1] * f


def draw_compass_ne(img: np.ndarray, y0: int = 44, x0: int = 340, length: int = 24) -> None:
    """Draw a crisp North-up, East-left compass L-indicator with tiny N and E glyphs."""
    # North shaft (up from y0, x0)
    img[y0 - length : y0 + 1, x0 - 1 : x0 + 1] = 1.0
    # East shaft (left from y0, x0)
    img[y0 - 1 : y0 + 1, x0 - length : x0 + 1] = 1.0
    # Tiny arrowheads
    for d in range(1, 5):
        img[y0 - length + d, x0 - d : x0 + d + 1] = 1.0
        img[y0 - d : y0 + d + 1, x0 - length + d] = 1.0
    # Tiny 5x7 'N' above North tip
    ny, nx = y0 - length - 10, x0 - 2
    if ny >= 2:
        img[ny : ny + 7, nx] = 1.0
        img[ny : ny + 7, nx + 4] = 1.0
        for k in range(5):
            img[ny + 1 + k, nx + k] = 1.0
    # Tiny 5x7 'E' left of East tip
    ey, ex = y0 - 3, x0 - length - 10
    if ex >= 2:
        img[ey : ey + 7, ex] = 1.0
        img[ey, ex : ex + 5] = 1.0
        img[ey + 3, ex : ex + 4] = 1.0
        img[ey + 6, ex : ex + 5] = 1.0


def fit_ridge_spacing(sub_vis: np.ndarray, half: int, xm: float, ym: float, u: np.ndarray, v: np.ndarray,
                      step_arcsec: float, s_min: float = -1.0, s_max: float = 1.0) -> dict[str, float]:
    n_steps = int(round((s_max - s_min) / step_arcsec)) + 1
    s_arc = np.linspace(s_min, s_max, n_steps)
    p_vals = np.linspace(-4.0, 4.0, 33)
    rs, rp, rf = [], [], []
    for sa in s_arc:
        s_px = sa / 0.10
        xs = half + xm + s_px * u[0] + p_vals * v[0]
        ys = half + ym + s_px * u[1] + p_vals * v[1]
        prof = map_coordinates(sub_vis, [ys, xs], order=3)
        pos = np.clip(prof, 0.0, None)
        if float(np.max(prof)) > 3.0:
            rs.append(float(sa))
            rp.append(float(np.sum(pos * p_vals) / np.sum(pos) * 0.10))
            rf.append(float(np.sum(pos) * (p_vals[1] - p_vals[0])))  # dp-normalized integral
    rs_a, rp_a, rf_a = np.array(rs), np.array(rp), np.array(rf)
    n = len(rs_a)
    c1 = np.polyfit(rs_a, rp_a, 1)
    c2 = np.polyfit(rs_a, rp_a, 2)
    c3 = np.polyfit(rs_a, rp_a, 3)
    rss1 = float(np.sum((rp_a - np.polyval(c1, rs_a)) ** 2))
    rss2 = float(np.sum((rp_a - np.polyval(c2, rs_a)) ** 2))
    rss3 = float(np.sum((rp_a - np.polyval(c3, rs_a)) ** 2))
    f_u = ((rss1 - rss2) / 1.0) / (rss2 / max(n - 3, 1))
    p_u = float(f_dist.sf(f_u, 1, max(n - 3, 1)))
    bic1 = n * math.log(rss1 / n) + 2 * math.log(n)
    bic2 = n * math.log(rss2 / n) + 3 * math.log(n)
    bic3 = n * math.log(rss3 / n) + 4 * math.log(n)
    return {
        "n_slices": n,
        "linear_rms_arcsec": round(math.sqrt(rss1 / n), 4),
        "u_type_rms_arcsec": round(math.sqrt(rss2 / n), 4),
        "s_type_rms_arcsec": round(math.sqrt(rss3 / n), 4),
        "u_type_a2_arcsec_inv": round(float(c2[0]), 4),
        "f_stat_u": round(f_u, 2),
        "p_val_u": round(p_u, 5),
        "delta_bic_u_minus_lin": round(bic2 - bic1, 2),
        "delta_bic_s_minus_u": round(bic3 - bic2, 2),
    }


def main() -> None:
    input_files = [
        "1755049177754606951_VIS.fits",
        "1755049177754606951_NIR_Y.fits",
        "1755049177754606951_NIR_J.fits",
        "1755049177754606951_NIR_H.fits",
        "ls-dr9_60arcsec.fits",
        "audit_5a_raw.json",
    ]
    hashes = {name: sha256_file(DATA / name) for name in input_files}

    # 1. Lane 5A audit summary
    audit_raw = json.loads((DATA / "audit_5a_raw.json").read_text())
    targets = audit_raw["targets"]
    field_counts: dict[str, int] = {}
    target_row = None
    for row in targets:
        f = row["field"]
        field_counts[f] = field_counts.get(f, 0) + 1
        if str(row["object_id"]) == "1755049177754606951":
            target_row = row
    assert target_row is not None and len(targets) == 16

    # 2. Euclid FITS 2D morphology & local r=0.6" aperture SNR (recomputed directly)
    raw_euclid: dict[str, np.ndarray] = {}
    mad_euclid: dict[str, float] = {}
    snr_euclid: dict[str, np.ndarray] = {}
    local_ap06_snr: dict[str, float] = {}
    wcs_cd11: float = 0.0
    cy, cx = 62, 62
    Y_e, X_e = np.ogrid[:124, :124]
    ap06 = (X_e - cx) ** 2 + (Y_e - cy) ** 2 <= 6.0**2
    for b in ["VIS", "NIR_Y", "NIR_J", "NIR_H"]:
        hdr, arr = read_fits(DATA / f"1755049177754606951_{b}.fits")
        assert arr.shape == (124, 124)
        if b == "VIS":
            wcs_cd11 = float(hdr.get("CD1_1", hdr.get("CDELT1", "-2.7777777e-5")))
        # Clean-sky background using pixels outside central source & >3sigma outliers
        med0 = float(np.nanmedian(arr))
        mad0 = float(np.nanmedian(np.abs(arr - med0)) * 1.4826)
        clean = np.abs(arr - med0) < 3.0 * mad0
        med = float(np.nanmedian(arr[clean]))
        mad = float(np.nanmedian(np.abs(arr[clean] - med)) * 1.4826)
        raw_euclid[b] = arr - med
        mad_euclid[b] = mad
        snr_euclid[b] = raw_euclid[b] / max(mad, 1e-12)
        local_ap06_snr[b] = round(float(np.nansum(raw_euclid[b][ap06]) / (mad * math.sqrt(int(ap06.sum())))), 2)

    assert wcs_cd11 < 0.0, f"Expected CD1_1 < 0 (North-up, East-left), got {wcs_cd11}"

    vis = snr_euclid["VIS"]
    half = 24
    sub_vis = vis[cy - half : cy + half, cx - half : cx + half]
    yy, xx = np.mgrid[-half:half, -half:half]
    mask = (xx**2 + yy**2 <= 12**2) & (sub_vis > 2.5)
    w = np.clip(sub_vis[mask], 0.0, None)
    xm = float(np.sum(w * xx[mask]) / np.sum(w))
    ym = float(np.sum(w * yy[mask]) / np.sum(w))
    Ixx = float(np.sum(w * (xx[mask] - xm) ** 2) / np.sum(w))
    Iyy = float(np.sum(w * (yy[mask] - ym) ** 2) / np.sum(w))
    Ixy = float(np.sum(w * (xx[mask] - xm) * (yy[mask] - ym)) / np.sum(w))
    evals, evecs = np.linalg.eigh(np.array([[Ixx, Ixy], [Ixy, Iyy]]))
    u = evecs[:, 1].copy()
    v = evecs[:, 0].copy()
    if u[1] < 0:
        u = -u  # +u points North-West (+x = West, +y = North)
    maj_fwhm = 2.355 * math.sqrt(max(float(evals[1]), 1e-9)) * 0.10
    min_fwhm = 2.355 * math.sqrt(max(float(evals[0]), 1e-9)) * 0.10
    axis_ratio = min_fwhm / maj_fwhm
    # Standard astronomical PA: degrees East of North, mod 180.
    # Since +x = West (East = -x) and +y = North, angle E of N = atan2(-u_x, u_y) mod 180
    pa_astro_deg = math.degrees(math.atan2(-float(u[0]), float(u[1]))) % 180.0
    proj = (xx[mask] - xm) * u[0] + (yy[mask] - ym) * u[1]
    perp = (xx[mask] - xm) * v[0] + (yy[mask] - ym) * v[1]
    span_maj = float(proj.max() - proj.min()) * 0.10
    span_min = float(perp.max() - perp.min()) * 0.10

    # 3. Ridge warp analysis across spacings (0.10", PSF-independent 0.20", 0.30", and clump-excluded [-1.0", +0.5"])
    warp_0p10 = fit_ridge_spacing(sub_vis, half, xm, ym, u, v, 0.10, -1.0, 1.0)
    warp_0p20 = fit_ridge_spacing(sub_vis, half, xm, ym, u, v, 0.20, -1.0, 1.0)
    warp_0p30 = fit_ridge_spacing(sub_vis, half, xm, ym, u, v, 0.30, -0.9, 0.9)
    warp_no_clump = fit_ridge_spacing(sub_vis, half, xm, ym, u, v, 0.15, -1.0, 0.5)

    # Normalized spine surface-brightness profile (dp-integrated, normalized so peak = 1.00)
    s_arc_21 = np.linspace(-1.0, 1.0, 21)
    p_vals = np.linspace(-4.0, 4.0, 33)
    dp = float(p_vals[1] - p_vals[0])
    spine_f = []
    for sa in s_arc_21:
        s_px = sa / 0.10
        xs = half + xm + s_px * u[0] + p_vals * v[0]
        ys = half + ym + s_px * u[1] + p_vals * v[1]
        prof = map_coordinates(sub_vis, [ys, xs], order=3)
        spine_f.append(float(np.sum(np.clip(prof, 0.0, None)) * dp))
    spine_f_arr = np.array(spine_f)
    peak_val = float(np.max(spine_f_arr))
    s_peak = float(s_arc_21[int(np.argmax(spine_f_arr))])
    nw_se_ratio = float(np.sum(spine_f_arr[s_arc_21 > 0]) / np.sum(spine_f_arr[s_arc_21 < 0]))
    saddle_rel = float(spine_f_arr[int(np.argmin(np.abs(s_arc_21 - 0.5)))] / peak_val)
    clump_rel = float(spine_f_arr[int(np.argmin(np.abs(s_arc_21 - 0.8)))] / peak_val)

    # 4. PSF-matched color gradient (0.30" to 0.60" kernel sensitivity) + exact N=300 clean-sky apertures
    psf_sensitivity: dict[str, dict[str, float]] = {}
    for target_fwhm in [0.30, 0.35, 0.40, 0.50, 0.60]:
        sig_k = math.sqrt(target_fwhm**2 - 0.16**2) / (2.355 * 0.10)
        vis_sm = gaussian_filter(raw_euclid["VIS"], sigma=sig_k)
        zvals: dict[str, tuple[float, float, float]] = {}
        for zname, s0, s1 in [("SE_wing", -9, -3), ("Core", -3, 3), ("NW_clump", 3, 9)]:
            ss = np.linspace(s0, s1, 13)
            pp = np.linspace(-3.0, 3.0, 13)
            SS, PP = np.meshgrid(ss, pp)
            XS = cx + xm + SS * u[0] + PP * v[0]
            YS = cy + ym + SS * u[1] + PP * v[1]
            # Scale by (0.5)^2 = 0.25 so sum approximates true 36-pixel integral
            fv = float(np.sum(map_coordinates(vis_sm, [YS, XS], order=1)) * 0.25)
            fj = float(np.sum(map_coordinates(raw_euclid["NIR_J"], [YS, XS], order=1)) * 0.25)
            fh = float(np.sum(map_coordinates(raw_euclid["NIR_H"], [YS, XS], order=1)) * 0.25)
            zvals[zname] = (fv, fj, fh)
        cfv, cfj, cfh = zvals["Core"]
        psf_sensitivity[f"{target_fwhm:.2f}arcsec"] = {
            "SE_dVIS_H_mag": round(-2.5 * math.log10((zvals["SE_wing"][0] / zvals["SE_wing"][2]) / (cfv / cfh)), 4),
            "SE_dVIS_J_mag": round(-2.5 * math.log10((zvals["SE_wing"][0] / zvals["SE_wing"][1]) / (cfv / cfj)), 4),
            "NW_dVIS_H_mag": round(-2.5 * math.log10((zvals["NW_clump"][0] / zvals["NW_clump"][2]) / (cfv / cfh)), 4),
            "NW_dVIS_J_mag": round(-2.5 * math.log10((zvals["NW_clump"][0] / zvals["NW_clump"][1]) / (cfv / cfj)), 4),
        }

    # Exact N=300 source-masked clean-sky apertures for nominal 0.35" PSF match
    rng = np.random.default_rng(42)
    vis_sm35 = gaussian_filter(raw_euclid["VIS"], sigma=math.sqrt(0.35**2 - 0.16**2) / (2.355 * 0.10))
    source_mask = (snr_euclid["VIS"] > 4.0) | (snr_euclid["NIR_J"] > 4.0) | (snr_euclid["NIR_H"] > 4.0)
    ss0 = np.linspace(-3, 3, 13)
    pp0 = np.linspace(-3, 3, 13)
    SS0, PP0 = np.meshgrid(ss0, pp0)
    sky_fv, sky_fj, sky_fh = [], [], []
    while len(sky_fv) < 300:
        rx = float(rng.uniform(12, 112))
        ry = float(rng.uniform(12, 112))
        if math.hypot(rx - cx, ry - cy) < 18:
            continue
        ix0, iy0 = int(round(rx)), int(round(ry))
        if np.any(source_mask[iy0 - 5 : iy0 + 6, ix0 - 5 : ix0 + 6]):
            continue
        XS = rx + SS0 * u[0] + PP0 * v[0]
        YS = ry + SS0 * u[1] + PP0 * v[1]
        sky_fv.append(float(np.sum(map_coordinates(vis_sm35, [YS, XS], order=1)) * 0.25))
        sky_fj.append(float(np.sum(map_coordinates(raw_euclid["NIR_J"], [YS, XS], order=1)) * 0.25))
        sky_fh.append(float(np.sum(map_coordinates(raw_euclid["NIR_H"], [YS, XS], order=1)) * 0.25))

    sig_fv_emp = float(np.median(np.abs(np.array(sky_fv) - np.median(sky_fv))) * 1.4826)
    sig_fj_emp = float(np.median(np.abs(np.array(sky_fj) - np.median(sky_fj))) * 1.4826)
    sig_fh_emp = float(np.median(np.abs(np.array(sky_fh) - np.median(sky_fh))) * 1.4826)
    # Exact 36-pixel uncorrelated sky error
    sig_fv_uncorr = math.sqrt(36.0) * mad_euclid["VIS"]
    sig_fj_uncorr = math.sqrt(36.0) * mad_euclid["NIR_J"]
    sig_fh_uncorr = math.sqrt(36.0) * mad_euclid["NIR_H"]

    zraw35: dict[str, tuple[float, float, float]] = {}
    for zname, s0, s1 in [("SE_wing", -9, -3), ("Core", -3, 3), ("NW_clump", 3, 9)]:
        ss = np.linspace(s0, s1, 13)
        pp = np.linspace(-3.0, 3.0, 13)
        SS, PP = np.meshgrid(ss, pp)
        XS = cx + xm + SS * u[0] + PP * v[0]
        YS = cy + ym + SS * u[1] + PP * v[1]
        zraw35[zname] = (
            float(np.sum(map_coordinates(vis_sm35, [YS, XS], order=1)) * 0.25),
            float(np.sum(map_coordinates(raw_euclid["NIR_J"], [YS, XS], order=1)) * 0.25),
            float(np.sum(map_coordinates(raw_euclid["NIR_H"], [YS, XS], order=1)) * 0.25),
        )
    cfv, cfj, cfh = zraw35["Core"]
    zones_color: dict[str, dict[str, float]] = {}
    for zname in ["SE_wing", "Core", "NW_clump"]:
        fv, fj, fh = zraw35[zname]
        d_vh = -2.5 * math.log10((fv / fh) / (cfv / cfh))
        d_vj = -2.5 * math.log10((fv / fj) / (cfv / cfj))
        if zname == "Core":
            e_vh_emp = e_vj_emp = e_vh_unc = e_vj_unc = 0.0
        else:
            e_vh_emp = 1.086 * math.sqrt((sig_fv_emp / fv) ** 2 + (sig_fh_emp / fh) ** 2 + (sig_fv_emp / cfv) ** 2 + (sig_fh_emp / cfh) ** 2)
            e_vj_emp = 1.086 * math.sqrt((sig_fv_emp / fv) ** 2 + (sig_fj_emp / fj) ** 2 + (sig_fv_emp / cfv) ** 2 + (sig_fj_emp / cfj) ** 2)
            e_vh_unc = 1.086 * math.sqrt((sig_fv_uncorr / fv) ** 2 + (sig_fh_uncorr / fh) ** 2 + (sig_fv_uncorr / cfv) ** 2 + (sig_fh_uncorr / cfh) ** 2)
            e_vj_unc = 1.086 * math.sqrt((sig_fv_uncorr / fv) ** 2 + (sig_fj_uncorr / fj) ** 2 + (sig_fv_uncorr / cfv) ** 2 + (sig_fj_uncorr / cfj) ** 2)
        zones_color[zname] = {
            "dVIS_H_mag": round(d_vh, 3),
            "err_dVIS_H_uncorr": round(e_vh_unc, 3),
            "err_dVIS_H_emp": round(e_vh_emp, 3),
            "dVIS_J_mag": round(d_vj, 3),
            "err_dVIS_J_uncorr": round(e_vj_unc, 3),
            "err_dVIS_J_emp": round(e_vj_emp, 3),
        }
    nisp_corr_factor_h = round(sig_fh_emp / sig_fh_uncorr, 2)

    # 5. Legacy Surveys DR9: exact CRPIX-1 = 114.5 centering + consistent local-annulus sky subtraction
    ls_hdr, ls_cube = read_fits(DATA / "ls-dr9_60arcsec.fits")
    assert ls_cube.shape == (3, 230, 230)
    ls_bands = [ls_hdr.get(f"BAND{i}", f"B{i}") for i in range(3)]
    cx_ls = float(ls_hdr.get("CRPIX1", "115.5")) - 1.0
    cy_ls = float(ls_hdr.get("CRPIX2", "115.5")) - 1.0
    Y_ls, X_ls = np.ogrid[:230, :230]
    ap_ls = (X_ls - cx_ls) ** 2 + (Y_ls - cy_ls) ** 2 <= 4.0**2
    ann_ls = ((X_ls - cx_ls) ** 2 + (Y_ls - cy_ls) ** 2 >= 10.0**2) & ((X_ls - cx_ls) ** 2 + (Y_ls - cy_ls) ** 2 <= 18.0**2)

    # Collect exactly N=300 clean random sky centers (no >5sigma bright sources in aperture)
    ls_src_mask = np.zeros((230, 230), dtype=bool)
    for bi in range(3):
        im = ls_cube[bi]
        m0 = float(np.nanmedian(im))
        s0 = float(np.nanmedian(np.abs(im - m0)) * 1.4826)
        ls_src_mask |= (im - m0) > 5.0 * s0

    rand_centers: list[tuple[int, int]] = []
    while len(rand_centers) < 300:
        rx = int(rng.integers(20, 210))
        ry = int(rng.integers(20, 210))
        if math.hypot(rx - cx_ls, ry - cy_ls) < 14:
            continue
        if np.any(ls_src_mask[ry - 4 : ry + 5, rx - 4 : rx + 5]):
            continue
        rand_centers.append((rx, ry))

    yy_loc, xx_loc = np.ogrid[-18:19, -18:19]
    m_ap_loc = xx_loc**2 + yy_loc**2 <= 4.0**2
    m_ann_loc = (xx_loc**2 + yy_loc**2 >= 10.0**2) & (xx_loc**2 + yy_loc**2 <= 18.0**2)

    ls_phot: dict[str, dict[str, float | None]] = {}
    sky_band_fluxes: dict[str, np.ndarray] = {}
    band_target_flux: dict[str, float] = {}
    band_emp_sig: dict[str, float] = {}
    band_naive_snr: dict[str, float] = {}

    for bi, bn in enumerate(ls_bands):
        img = ls_cube[bi]
        bg = float(np.nanmedian(img[ann_ls]))
        pix_sig = float(np.nanmedian(np.abs(img[ann_ls] - bg)) * 1.4826)
        flux = float(np.nansum(img[ap_ls] - bg))
        naive_snr = flux / (pix_sig * math.sqrt(int(ap_ls.sum())))
        sky_fl = []
        for rx, ry in rand_centers:
            patch = img[ry - 18 : ry + 19, rx - 18 : rx + 19]
            bg_r = float(np.nanmedian(patch[m_ann_loc]))
            sky_fl.append(float(np.nansum(patch[m_ap_loc] - bg_r)))
        sky_arr = np.array(sky_fl)
        emp_sig = float(np.median(np.abs(sky_arr - np.median(sky_arr))) * 1.4826)
        emp_snr = flux / emp_sig
        mag = round(22.5 - 2.5 * math.log10(flux), 3) if flux > 0 else None
        lim5_emp = round(22.5 - 2.5 * math.log10(5.0 * emp_sig), 3)
        ls_phot[bn] = {
            "flux_nmgy": round(flux, 5),
            "naive_ap_snr": round(naive_snr, 2),
            "empirical_ap_snr": round(emp_snr, 2),
            "mag_ab": mag,
            "lim5_emp_ab": lim5_emp,
        }
        sky_band_fluxes[bn] = sky_arr
        band_target_flux[bn] = flux
        band_emp_sig[bn] = emp_sig
        band_naive_snr[bn] = naive_snr

    # Direct paired r+z empirical SNR (inverse-variance weighted combination across the SAME 300 apertures)
    w_r = 1.0 / (band_emp_sig["r"] ** 2)
    w_z = 1.0 / (band_emp_sig["z"] ** 2)
    rz_target = (w_r * band_target_flux["r"] + w_z * band_target_flux["z"]) / (w_r + w_z)
    rz_sky = (w_r * sky_band_fluxes["r"] + w_z * sky_band_fluxes["z"]) / (w_r + w_z)
    rz_emp_sig = float(np.median(np.abs(rz_sky - np.median(rz_sky))) * 1.4826)
    joint_rz_paired_emp_snr = rz_target / rz_emp_sig
    joint_rz_quad_naive_snr = math.hypot(band_naive_snr["r"], band_naive_snr["z"])

    # Stacked r+z map for centroid offset & Figure 2
    rz_map = np.zeros((230, 230), dtype=np.float64)
    for bi in (1, 2):
        img = ls_cube[bi]
        med = float(np.nanmedian(img))
        sig = float(np.nanmedian(np.abs(img - med)) * 1.4826)
        rz_map += (img - med) / sig
    rz_map /= math.sqrt(2.0)
    icx, icy = int(round(cx_ls)), int(round(cy_ls))
    box = rz_map[icy - 4 : icy + 5, icx - 4 : icx + 5]
    yy_b, xx_b = np.mgrid[icy - 4 : icy + 5, icx - 4 : icx + 5]
    mb = box > 1.5
    dx_ls = float(np.sum(box[mb] * (xx_b[mb] - cx_ls)) / np.sum(box[mb]) * 0.262)
    dy_ls = float(np.sum(box[mb] * (yy_b[mb] - cy_ls)) / np.sum(box[mb]) * 0.262)
    sep_ls = math.hypot(dx_ls, dy_ls)

    # 6. Bandpass-integrated 7-band SED fit (physically bounded Balmer break 1<=D_b<=3 + dust 0<=A_V<=2.5)
    # Filter passbands [lam_min, lam_max] in um
    passbands = {
        "g": (0.405, 0.552),
        "r": (0.560, 0.715),
        "VIS": (0.550, 0.900),
        "z": (0.840, 0.990),
        "Y": (0.950, 1.210),
        "J": (1.168, 1.567),
        "H": (1.522, 2.021),
    }
    sed_obs = [
        ("g", ls_phot["g"]["flux_nmgy"], band_emp_sig["g"]),
        ("r", ls_phot["r"]["flux_nmgy"], band_emp_sig["r"]),
        ("VIS", 10 ** ((22.5 - 24.205) / 2.5), (10 ** ((22.5 - 24.205) / 2.5)) / 21.1),
        ("z", ls_phot["z"]["flux_nmgy"], band_emp_sig["z"]),
        ("Y", 10 ** ((22.5 - 23.745) / 2.5), (10 ** ((22.5 - 23.745) / 2.5)) / 7.0),
        ("J", 10 ** ((22.5 - 23.514) / 2.5), (10 ** ((22.5 - 23.514) / 2.5)) / 10.2),
        ("H", 10 ** ((22.5 - 23.561) / 2.5), (10 ** ((22.5 - 23.561) / 2.5)) / 9.7),
    ]
    flxs = np.array([x[1] for x in sed_obs])
    # Include 5% ZP floor on Euclid and 10% aperture-matching systematic on LS DR9
    errs = np.array([
        math.hypot(x[2], (0.10 if x[0] in ("g", "r", "z") else 0.05) * max(x[1], 0.0))
        for x in sed_obs
    ])
    b_grids = [np.linspace(passbands[x[0]][0], passbands[x[0]][1], 25) for x in sed_obs]

    # Power-law baseline (bandpass-integrated)
    best_pl = (1e9, 0.0)
    for beta in np.linspace(-2.0, 3.0, 101):
        mod = np.array([float(np.mean(g**beta)) for g in b_grids])
        amp = float(np.sum(flxs * mod / errs**2) / np.sum(mod**2 / errs**2))
        c2_val = float(np.sum(((flxs - amp * mod) / errs) ** 2))
        if c2_val < best_pl[0]:
            best_pl = (c2_val, float(beta))

    # Bandpass-integrated Balmer-break + dust screen: f_nu(lam_rest) = [(1-step) + D_b*step] * 10^(-0.4 * A_V * (0.55/lam_rest)^0.7)
    best_sed = (1e9, 0.0, 1.0, 0.0)
    z_profile: list[tuple[float, float]] = []
    for z in np.linspace(0.10, 2.20, 43):
        min_z = 1e9
        for db in np.linspace(1.0, 3.0, 11):
            for av in np.linspace(0.0, 2.5, 11):
                mod_list = []
                for g in b_grids:
                    lam_r = g / (1.0 + z)
                    step = 0.5 * (1.0 + np.vectorize(math.erf)((lam_r - 0.375) / 0.03))
                    att = 10.0 ** (-0.4 * av * np.minimum((0.55 / lam_r) ** 0.7, 5.0))
                    mod_list.append(float(np.mean(((1.0 - step) + db * step) * att)))
                mod = np.array(mod_list)
                amp = float(np.sum(flxs * mod / errs**2) / np.sum(mod**2 / errs**2))
                c2_val = float(np.sum(((flxs - amp * mod) / errs) ** 2))
                if c2_val < min_z:
                    min_z = c2_val
                if c2_val < best_sed[0]:
                    best_sed = (c2_val, float(z), float(db), float(av))
        z_profile.append((round(float(z), 2), round(min_z, 2)))

    z_1sig = [z for z, c in z_profile if c <= best_sed[0] + 1.0]
    z_90 = [z for z, c in z_profile if c <= best_sed[0] + 2.71]

    # 7. Generate Figures 1 and 2 with N/E compass arrows
    ups = 8
    u_vis = zoom(sub_vis, ups, order=3)
    u_y = zoom(snr_euclid["NIR_Y"][cy - half : cy + half, cx - half : cx + half], ups, order=3)
    u_jh = zoom(0.5 * (snr_euclid["NIR_J"][cy - half : cy + half, cx - half : cx + half] + snr_euclid["NIR_H"][cy - half : cy + half, cx - half : cx + half]), ups, order=3)

    p1 = inferno_cmap(asinh_norm(u_vis, q=0.16, p_hi=99.8))
    sm = gaussian_filter(u_vis, 1.5)
    for lvl, col in [(3.0, [0.35, 0.72, 1.0]), (7.0, [0.75, 0.90, 1.0]), (13.0, [1.0, 1.0, 1.0])]:
        edge = (sm >= lvl) & (
            (np.roll(sm, 1, 0) < lvl) | (np.roll(sm, -1, 0) < lvl) |
            (np.roll(sm, 1, 1) < lvl) | (np.roll(sm, -1, 1) < lvl)
        )
        p1[edge] = col

    p2 = np.stack([
        asinh_norm(u_jh, q=0.22, p_hi=99.5),
        asinh_norm(u_y, q=0.22, p_hi=99.5),
        asinh_norm(u_vis, q=0.16, p_hi=99.7),
    ], axis=-1)

    zc = half // 2
    u_vis_z = zoom(vis[cy - zc : cy + zc, cx - zc : cx + zc], 16, order=3)
    u_y_z = zoom(snr_euclid["NIR_Y"][cy - zc : cy + zc, cx - zc : cx + zc], 16, order=3)
    u_jh_z = zoom(0.5 * (snr_euclid["NIR_J"][cy - zc : cy + zc, cx - zc : cx + zc] + snr_euclid["NIR_H"][cy - zc : cy + zc, cx - zc : cx + zc]), 16, order=3)
    p3 = np.stack([
        asinh_norm(u_jh_z, q=0.20, p_hi=99.6),
        asinh_norm(u_y_z, q=0.20, p_hi=99.6),
        asinh_norm(u_vis_z, q=0.15, p_hi=99.8),
    ], axis=-1)

    p1, p2, p3 = p1[::-1], p2[::-1], p3[::-1]
    for p in (p1, p2, p3):
        p[-20:-16, 20:100] = 1.0
    draw_compass_ne(p1, y0=46, x0=52, length=24)  # top-left away from NW neighbor

    pad = 12
    H, W = p1.shape[0], p1.shape[1]
    canvas = np.full((H + 2 * pad, 3 * W + 4 * pad, 3), 0.05, dtype=np.float64)
    canvas[pad : pad + H, pad : pad + W] = p1
    canvas[pad : pad + H, 2 * pad + W : 2 * pad + 2 * W] = p2
    canvas[pad : pad + H, 3 * pad + 2 * W : 3 * pad + 3 * W] = p3
    write_png(FIGS / "fig1_euclid_vis_rgb.png", np.clip(canvas * 255, 0, 255).astype(np.uint8))

    # Figure 2: LS DR9 15.72"x15.72" r+z zoom + 60.26"x60.26" wide RGB with N/E compass
    ls_rgb = np.stack([
        asinh_norm(ls_cube[2] - np.nanmedian(ls_cube[2]), q=0.20, p_hi=99.3),
        asinh_norm(ls_cube[1] - np.nanmedian(ls_cube[1]), q=0.20, p_hi=99.3),
        asinh_norm(ls_cube[0] - np.nanmedian(ls_cube[0]), q=0.20, p_hi=99.3),
    ], axis=-1)
    wide_rgb = zoom(ls_rgb, (384 / 230, 384 / 230, 1), order=1)[::-1]
    wide_rgb[190:194, 168:180] = [0.2, 0.9, 1.0]
    wide_rgb[190:194, 204:216] = [0.2, 0.9, 1.0]
    wide_rgb[168:180, 190:194] = [0.2, 0.9, 1.0]
    wide_rgb[204:216, 190:194] = [0.2, 0.9, 1.0]
    wide_rgb[-20:-16, 20:84] = 1.0
    draw_compass_ne(wide_rgb, y0=46, x0=52, length=24)

    rz_sub = rz_map[icy - 30 : icy + 30, icx - 30 : icx + 30]
    rz_up = zoom(rz_sub, 384 / 60, order=3)
    rz_img = inferno_cmap(asinh_norm(rz_up, q=0.35, p_hi=99.5))[::-1]
    rz_img[190:194, 152:168] = [0.2, 0.9, 1.0]
    rz_img[190:194, 216:232] = [0.2, 0.9, 1.0]
    rz_img[152:168, 190:194] = [0.2, 0.9, 1.0]
    rz_img[216:232, 190:194] = [0.2, 0.9, 1.0]
    rz_img[-20:-16, 20:69] = 1.0
    draw_compass_ne(rz_img, y0=46, x0=52, length=24)

    canvas2 = np.full((384 + 2 * pad, 2 * 384 + 3 * pad, 3), 0.05, dtype=np.float64)
    canvas2[pad : pad + 384, pad : pad + 384] = rz_img
    canvas2[pad : pad + 384, 2 * pad + 384 : 2 * pad + 768] = wide_rgb
    write_png(FIGS / "fig2_lsdr9_stationarity_env.png", np.clip(canvas2 * 255, 0, 255).astype(np.uint8))

    # 8. Controls & receipt
    controls = {
        "wcs_parity_north_up_east_left": wcs_cd11 < 0.0,
        "euclid_2d_resolved": (maj_fwhm > 1.0) and (min_fwhm > 0.25),
        "u_type_warp_survives_psf_independent_spacing": (warp_0p20["delta_bic_u_minus_lin"] < -6.0) and (warp_0p30["p_val_u"] < 0.05),
        "exact_300_clean_sky_apertures": (len(sky_fv) == 300) and (len(rand_centers) == 300),
        "lsdr9_paired_emp_tentative_stationary": (joint_rz_paired_emp_snr >= 2.5) and (sep_ls < 0.5),
        "bandpass_sed_improves_over_powerlaw": best_sed[0] < best_pl[0] - 5.0,
        "zero_prior_catalogs_in_audit": (len(target_row["gates_lane5a"]["gaia_dr3_matches"]) == 0)
        and (len(target_row["gates_lane5a"]["simbad_matches"]) == 0)
        and (target_row["gates_lane5a"]["vizier"]["n_catalogs"] == 0),
    }
    all_passed = all(controls.values())

    receipt = {
        "target_id": "1755049177754606951",
        "field": "WIDE-175p75",
        "ra_deg": round(float(target_row["ra"]), 7),
        "dec_deg": round(float(target_row["dec"]), 7),
        "input_sha256": hashes,
        "lane5a_audit": {
            "n_gated_targets": len(targets),
            "field_counts": field_counts,
            "n_killed": 15,
            "n_survivors": 1,
        },
        "euclid_local_ap06_snr": local_ap06_snr,
        "euclid_vis_morphology": {
            "wcs_cd11_deg_per_px": wcs_cd11,
            "maj_fwhm_arcsec": round(maj_fwhm, 3),
            "min_fwhm_arcsec": round(min_fwhm, 3),
            "axis_ratio": round(axis_ratio, 3),
            "span_2p5sig_arcsec": [round(span_maj, 2), round(span_min, 2)],
            "pa_astro_deg_e_of_n": round(pa_astro_deg, 1),
            "n_pix_gt_2p5sig": int(mask.sum()),
            "catalog_ellipticity": round(float(target_row["morph"]["ellipticity"]), 3),
            "catalog_gini": round(float(target_row["morph"]["gini"]), 3),
            "catalog_point_like_prob": round(float(target_row["morph"]["point_like_prob"]), 6),
        },
        "ridge_warp_analysis": {
            "spacing_0p10arcsec": warp_0p10,
            "spacing_0p20arcsec_psf_indep": warp_0p20,
            "spacing_0p30arcsec_psf_indep": warp_0p30,
            "clump_excluded_minus1p0_to_plus0p5": warp_no_clump,
            "s_peak_arcsec": round(s_peak, 2),
            "nw_over_se_flux_ratio": round(nw_se_ratio, 2),
            "saddle_0p5_rel_flux": round(saddle_rel, 2),
            "nw_clump_0p8_rel_flux": round(clump_rel, 2),
        },
        "psf_matched_color_gradient": {
            "n_clean_sky_apertures": len(sky_fv),
            "nisp_h_emp_over_uncorr_factor": nisp_corr_factor_h,
            "nominal_0p35arcsec": zones_color,
            "psf_kernel_sensitivity": psf_sensitivity,
        },
        "legacy_surveys_dr9": {
            "crpix_0based": [round(cx_ls, 2), round(cy_ls, 2)],
            "n_clean_sky_apertures": len(rand_centers),
            "bands": ls_phot,
            "joint_rz_quad_naive_snr": round(joint_rz_quad_naive_snr, 2),
            "joint_rz_paired_empirical_snr": round(joint_rz_paired_emp_snr, 2),
            "centroid_offset_arcsec": [round(dx_ls, 2), round(dy_ls, 2)],
            "total_sep_arcsec": round(sep_ls, 2),
        },
        "sed_7band_bandpass_fit": {
            "powerlaw_chi2": round(best_pl[0], 2),
            "powerlaw_beta": round(best_pl[1], 2),
            "dusty_balmer_chi2": round(best_sed[0], 2),
            "dusty_balmer_z_best": round(best_sed[1], 2),
            "dusty_balmer_db_best": round(best_sed[2], 2),
            "dusty_balmer_av_best": round(best_sed[3], 2),
            "z_1sig_range": [min(z_1sig), max(z_1sig)] if z_1sig else None,
            "z_90pct_range": [min(z_90), max(z_90)] if z_90 else None,
        },
        "controls": controls,
        "ALL_CONTROLS_PASSED": all_passed,
    }

    (ROOT / "verification_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))
    assert all_passed, f"Control failure: {controls}"


if __name__ == "__main__":
    main()
