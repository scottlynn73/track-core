# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

import math
import os

import numba
import numpy as np

R_EARTH = 6371000  # Earth's radius in meters
DIS2LAT = 180 / (math.pi * R_EARTH)  # Constant to convert meters to latitude degrees
CONST={'a':R_EARTH,'dis2lat':DIS2LAT}

# ---------------------------------------------------------------------------
# HYSPLIT-style particle integration
# ---------------------------------------------------------------------------
# Mean motion (as in HYSPLIT, Draxler & Hess 1998):
#   * winds interpolated linearly in space (horizontal bilinear on the WRF
#     grid, U/V taken at their staggered points, linear between levels) and
#     in time (between hourly WRF outputs); heights are metres above ground,
#     so levels are found in the terrain-following WRF column;
#   * grid-relative WRF winds rotated to east/north with COSALPHA/SINALPHA;
#   * Petterssen predictor-corrector step:
#       P' = P + V(P, t) dt;  P(t+dt) = P + 0.5 [V(P, t) + V(P', t+dt)] dt;
#   * adaptive time step: at most 0.75 of a grid cell per step (HYSPLIT's
#     TRATIO), no longer than the user's maximum step, never less than 1 min;
#   * a particle leaving the WRF domain is terminated (NaN from then on).
#
# Turbulence (HYSPLIT particle mode, default settings), added after the mean
# step and scaled by the user's turbulence multiplier (0 = pure trajectories).
# References: Draxler & Hess, NOAA Tech. Memo ERL ARL-224 (rev. 2004), and the
# current HYSPLIT User's Guide namelist defaults (KBLT=2, KDEF=0, VSCALEU=200,
# VSCALES=5, HSCALE=10800, KMIX0=150, TRATIO=0.75):
#   * boundary-layer velocity variances from Kantha & Clayson (KBLT=2,
#     ARL-224 eqs. 61-66, 71-74), using WRF PBLH, UST, HFX (-> w*, L); the
#     surface layer is the lowest 10 % of the boundary layer;
#       stable/neutral: w'2 = 3.0 u*2 (1-z/zi)^1.5, u'2 = 4.0 u*2 (..), v'2 = 4.5 u*2 (..)
#                       (surface layer: without the (1-z/zi) factor). ARL-224 rev.
#                       2020 eqs. 71-76 give 1.7 and 5.0 for w'2 and v'2, but against
#                       HYSPLIT v5.2.2 itself (tests/hysplit_equivalence) those values
#                       made the stable Arctic case worse and no case better, so these
#                       are kept;
#       unstable:       w'2 = w*2 (z/zi)^2/3 (1-z/zi)^2/3 (1 + 0.5 R^2/3), R = 0.2
#                       (surface layer: w'2 = 1.74 u*2 (1 - 3 z/L)^2/3)
#                       u'2 = v'2 = 0.36 w*2;
#   * above the boundary layer: vertical diffusivity from mixing-length theory
#     (ARL-224 eqs. 51-54: Blackadar length, local shear and Richardson number,
#     Beljaars-Holtslag stability function); horizontal turbulence in
#     proportion to the vertical (KDEF=0; ARL-224 section 4.6: with the
#     velocity-variance schemes the horizontal turbulence replaces the
#     deformation diffusivity of eq. 55): u'2 = v'2 = ABOVE_PBL_H_RATIO x
#     w'2, with w'2 = K / T_L (eq. 68, T_L = VSCALES);
#   * turbulent velocities with memory (eqs. 56-58): u'(t+dt) = R u'(t) +
#     sqrt(1-R^2) sigma lambda, R = exp(-dt/T_L); the vertical is updated in
#     HYSPLIT's normalised form (eq. 57, Wilson et al. 1983):
#       (w'/sw)(t+dt) = R (w'/sw)(t) + sqrt(1-R^2) lambda + T_L (1-R) dsw/dz,
#     so particles slow down as the turbulence fades towards the boundary-layer
#     top; T_L = 200 s (unstable boundary layer), 5 s
#     (stable), 10800 s (horizontal). Where T_L is shorter than the vertical
#     sub-step (stable layers, and the diffusivity-based mixing above the
#     boundary layer) the equivalent random-displacement form is used:
#     dz = dK/dz dt + sqrt(2 K dt) lambda, K = sigma_w^2 T_L;
#   * reflection at the ground (and nowhere else: the Kantha-Clayson
#     turbulence falls to zero at the boundary-layer top).
T_L_W_UNSTABLE = 200.0  # s (HYSPLIT VSCALEU)
T_L_W_STABLE = 5.0      # s (HYSPLIT VSCALES)
T_L_H = 10800.0         # s (HYSPLIT HSCALE)
KC_R = 0.2              # inversion / surface heat-flux ratio
SURFACE_LAYER = 0.1     # surface layer = z/zi below this
ABOVE_PBL_H_RATIO = 1.0  # u'2 / w'2 above the boundary layer (see the header)
MIXING_LENGTH_MAX = 150.0  # m, Blackadar asymptotic length
PRANDTL_NEUTRAL = 0.923
K_FREE_MIN = 0.01       # m2/s, floor on the above-boundary-layer diffusivity
TRATIO = 0.75           # max fraction of a grid cell moved per step
# Engine change (28 Oct 2026; validation/prairie_grass): TRACK_CORE_DT_MIN sets the floor on the step
# (numerics only). The original code had 60 s. Since 2 Dec 2026 the default is 1 s: with 60 s, particles near a
# source crossed fine concentration cells and the lowest layers in a few long steps, so the nearest samplers were
# missed (Prairie Grass, Sagebrush) and stack plumes reached the ground as thin streaks with arc maxima 5 to 13
# times too high (Indianapolis, Kincaid). The floor acts only where 0.75 of a cell at the local wind is under
# 60 s, so coarse grids are unchanged (validation/REPORT.md sections 8.1 and 9; validation/step_floor/bench.py).
DT_MIN = float(os.environ.get("TRACK_CORE_DT_MIN", "1.0"))  # s
if DT_MIN != 1.0 and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_DT_MIN other than 1 needs a NUMBA_CACHE_DIR of its own")
DT_VERT = 60.0          # s, max vertical turbulence sub-step
# Engine change (28 Oct 2026; validation/prairie_grass): TRACK_CORE_DT_VERT_MIN sets the floor on the HYSPLIT
# vertical step rule (numerics only, default 2 s as the original code). Near the ground the rule asks for
# milliseconds, so the floor sets the vertical sub-step there.
DT_VERT_MIN = float(os.environ.get("TRACK_CORE_DT_VERT_MIN", "2.0"))  # s
if DT_VERT_MIN != 2.0 and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_DT_VERT_MIN other than 2 needs a NUMBA_CACHE_DIR of its own")
# Engine change (19 Oct 2026; validation/REPORT.md section 7.9): the floor on zi is 200 m (original code
# and HYSPLIT's KMIX0: 150 m). TRACK_CORE_PBL_MIN sets it; the parity test uses 150.
PBL_MIN_HEIGHT = float(os.environ.get("TRACK_CORE_PBL_MIN", "200.0"))  # m
USTAR_MIN = 0.01        # m/s

# Engine change (19 Oct 2026; validation/REPORT.md): the top of the turbulent boundary layer.
# TRACK_CORE_PBL_TOP selects how particles meet it:
#   entrain (default): an entrainment zone of depth TRACK_CORE_ENTRAIN_DEPTH x zi (default 0.2; Deardorff
#     et al. 1980 give 0.2-0.4 zi for convective layers) above the diagnosed top. The Kantha-Clayson
#     profiles are taken over zi (1 + depth), so turbulence fades smoothly through the zone instead of
#     stopping at zi, and tracer mixes up into it; turbulent steps reflect at the top of the zone.
#   reflect: no zone; turbulent steps from inside the boundary layer reflect at zi (as FLEXPART).
#   original: the original code's scheme: no zone, no reflection (a Langevin step can carry particles across zi,
#     by an amount that depends on the model layer depth there).
# A non-default setting needs a NUMBA_CACHE_DIR of its own: the numba cache does not see the switch.
PBL_TOP_MODE = os.environ.get("TRACK_CORE_PBL_TOP", "entrain")
ENTRAIN_DEPTH = float(os.environ.get("TRACK_CORE_ENTRAIN_DEPTH", "0.2"))
if PBL_TOP_MODE not in ("entrain", "reflect", "original"):
    raise ValueError(f"TRACK_CORE_PBL_TOP={PBL_TOP_MODE!r}: use entrain, reflect or original")
if (PBL_TOP_MODE, ENTRAIN_DEPTH) != ("entrain", 0.2) and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_PBL_TOP/TRACK_CORE_ENTRAIN_DEPTH other than the defaults need a NUMBA_CACHE_DIR of "
                       "their own (the numba cache ignores the switch)")
PBL_TOP_REFLECT = PBL_TOP_MODE != "original"
ZI_SCALE = 1.0 + ENTRAIN_DEPTH if PBL_TOP_MODE == "entrain" else 1.0
# Engine change (19 Oct 2026): below the lowest model level the wind comes from WRF's 10 m wind
# (U10, V10; HYSPLIT's U10M, V10M): the 10 m wind below 10 m, linear between it and the lowest level
# above. Off by default (no measurable effect on CAPTEX or the HYSPLIT comparison, REPORT section 7.7):
# the lowest level's wind all the way down, as the original code did. TRACK_CORE_WIND10=on switches it on.
WIND10 = os.environ.get("TRACK_CORE_WIND10", "off") == "on"
if WIND10 and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_WIND10=on needs a NUMBA_CACHE_DIR of its own (the numba cache ignores the switch)")
# Test switch (2 Dec 2026; validation/mvk/copenhagen_shear.py): TRACK_CORE_SUBSTEP_WIND=on moves a
# turbulent particle with the mean wind inside each vertical sub-step, at the sub-step's height, in place of the
# Petterssen horizontal move at the step's starting height. Off by default. It tested whether the wind at the
# starting height, through the shear of a long step, caused the 60 s floor's ground-layer difference at Copenhagen;
# it did not (60 s / 1 s 1.22 with it, 1.27 without). The cause was end-of-step scoring (SUBSTEP_SAMPLE below).
SUBSTEP_WIND = os.environ.get("TRACK_CORE_SUBSTEP_WIND", "off") == "on"
if SUBSTEP_WIND and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_SUBSTEP_WIND=on needs a NUMBA_CACHE_DIR of its own (the numba cache ignores the switch)")
# Engine change (2 Dec 2026; validation/REPORT.md section 8.3): concentration is scored at the end of every
# vertical turbulence sub-step, each with its own share of the step, in place of once at the end of the step with
# the whole step's time. The step length follows the local wind (0.75 of a concentration cell), so where the wind
# changes fast with height, steps that start near the ground are long, and scoring them only at their end height
# booked ground-level time to the layers above: about 20 % of the bottom 10 m in Copenhagen's shear at the 1 s
# floor (validation/verification/surface_layer_floor.py, validation/mvk/copenhagen_shear.py). TRACK_CORE_SUBSTEP_SAMPLE
# =off restores end-of-step scoring (the scores made before this date); it needs a NUMBA_CACHE_DIR of its own.
SUBSTEP_SAMPLE = os.environ.get("TRACK_CORE_SUBSTEP_SAMPLE", "on") == "on"
if not SUBSTEP_SAMPLE and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_SUBSTEP_SAMPLE=off needs a NUMBA_CACHE_DIR of its own (the numba cache ignores the switch)")
# Stable-layer vertical variance: sigma_w^2 = TRACK_CORE_STABLE_SIGW2 x u*^2 (1 - z/zi)^1.5 when L > 0.
# 3.0 is Kantha-Clayson as in the original code (and neutral layers keep it); a test setting, REPORT section 7.8.
STABLE_SIGW2 = float(os.environ.get("TRACK_CORE_STABLE_SIGW2", "3.0"))
if STABLE_SIGW2 != 3.0 and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_STABLE_SIGW2 other than 3.0 needs a NUMBA_CACHE_DIR of its own")
# Nighttime mixing depth tests (REPORT section 7.9): TRACK_CORE_ENTRAIN_STABLE=off applies the entrainment
# zone only when the surface layer is unstable (L < 0).
ENTRAIN_STABLE = os.environ.get("TRACK_CORE_ENTRAIN_STABLE", "on") != "off"
if (not ENTRAIN_STABLE or PBL_MIN_HEIGHT != 200.0) and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_ENTRAIN_STABLE/TRACK_CORE_PBL_MIN other than the defaults need a NUMBA_CACHE_DIR of their own")
# Residual-layer test (REPORT section 7.9): TRACK_CORE_KFREE_SCALE multiplies the vertical diffusivity above the
# boundary layer (mixing length, Richardson number); the horizontal turbulence above it is left unchanged.
KFREE_SCALE = float(os.environ.get("TRACK_CORE_KFREE_SCALE", "1.0"))
if KFREE_SCALE != 1.0 and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_KFREE_SCALE other than 1 needs a NUMBA_CACHE_DIR of its own")
# Boundary-layer lid test (REPORT section 7.10): the Kantha-Clayson diffusivity falls to zero at zi, a lid
# between the boundary layer and the air above. TRACK_CORE_PBL_LID=ramp floors it, in the random-displacement
# steps, at the diffusivity just above zi times z/zi (zero at the ground, continuous at zi).
PBL_LID_RAMP = os.environ.get("TRACK_CORE_PBL_LID", "off") == "ramp"
if PBL_LID_RAMP and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_PBL_LID=ramp needs a NUMBA_CACHE_DIR of its own")
# Bulk-shear test (REPORT section 7.10): TRACK_CORE_KFREE_DEPTH > 0 takes the wind shear and Richardson number
# above the boundary layer between the model levels at least that depth apart (m) around the particle,
# instead of between the two levels around it; a negative value takes them from the lowest level up to
# the particle.
KFREE_DEPTH = float(os.environ.get("TRACK_CORE_KFREE_DEPTH", "0"))
if KFREE_DEPTH != 0.0 and "NUMBA_CACHE_DIR" not in os.environ:
    raise RuntimeError("TRACK_CORE_KFREE_DEPTH needs a NUMBA_CACHE_DIR of its own")

# ---------------------------------------------------------------------------
# Dispersion (advanced mode): HYSPLIT particle-model deposition, decay and
# concentration sampling (Draxler & Hess, ARL-224 section 4.7 and chapter 5;
# HYSPLIT User's Guide, concentration setup S312-S314).
#   * gravitational settling (eqs. 89-92): Stokes with the Cunningham slip
#     correction and dynamic shape factor, Vs = Vg Cc / alpha; with a negative
#     shape the Ganser (1993) drag law is used instead (sphericity |shape|);
#     settling is applied to the particle's vertical position every step;
#   * dry deposition (eqs. 93-94, 102-114): beta_dry = Vd / dZp for particles
#     in the lowest model layer (depth dZp); Vd explicit, equal to the settling
#     velocity (particles), or from the resistance method for particles;
#   * wet removal (eqs. 95-99) where it rains and a cloud layer exists (base
#     where RH first reaches 80 %, top where it drops below 60 %): in-cloud
#     S P / cloud depth (S > 1: scavenging ratio) or S (S < 1: rate, 1/s),
#     below-cloud a constant rate; gases H R T P / cloud-top height, below the
#     cloud top;
#   * mass lost over a step: m (1 - exp(-dt sum(beta))) (eq. 88), split between
#     dry and wet deposition; radioactive decay m exp(-dt ln2 / T1/2) (eqs.
#     100-101), with deposits decayed to the end of their output period;
#   * air concentration (eq. 87): each step a particle adds m dt to the cell
#     and layer it is in; the period average is sum(m dt) / (cell volume x
#     period length). Steps never cross a period boundary and are limited to
#     0.75 of a concentration cell as well as a WRF cell (eq. 20).
# pp (per-particle parameters) layout:
PP_DIAM = 0       # m (0 = gas)
PP_RHO = 1        # particle density, kg/m3
PP_SHAPE = 2      # dynamic shape factor (<0: Ganser, sphericity |shape|)
PP_VD_MODE = 3    # 0 none, 1 explicit, 2 settling velocity, 3 resistance
PP_VD = 4         # explicit dry deposition velocity, m/s
PP_HENRY = 5      # Henry's constant, M/atm (gases)
PP_INCLOUD = 6    # in-cloud: > 1 scavenging ratio (L/L), < 1 rate (1/s)
PP_BELOW = 7      # below-cloud rate, 1/s (particles)
PP_DECAY = 8      # radioactive decay constant ln2 / T1/2, 1/s (0 = none)
PP_DRATIO = 9     # gases, resistance method: diffusivity ratio D(H2O) / D(gas)
PP_SIZE = 10
MU_AIR = 1.789e-5          # Pa s (ARL-224)
MFP_STP = 6.53e-8          # m, mean free path at STP
RHO_STP = 1.2929           # kg/m3 at 0 C, 1 atm
MASS_MIN_FRACTION = 1e-5   # particles below this fraction of their mass are dropped
RE_STOKES_MAX = 0.1        # particle Reynolds number above which drag is non-Stokes


@numba.njit(nogil=True, cache=True)
def _nearest_cell(lat, lon, lat2d, lon2d, j0, i0):
    """Nearest mass point (row j, column i): windowed search from (j0, i0), full search otherwise."""
    ny = lat2d.shape[0]
    nx = lat2d.shape[1]
    if j0 >= 0:
        w = 3
        ja = max(0, j0 - w)
        jb = min(ny, j0 + w + 1)
        ia = max(0, i0 - w)
        ib = min(nx, i0 + w + 1)
        best = 1.0e30
        bj = j0
        bi = i0
        for jj in range(ja, jb):
            for ii in range(ia, ib):
                d = (lat2d[jj, ii] - lat) ** 2 + (lon2d[jj, ii] - lon) ** 2
                if d < best:
                    best = d
                    bj = jj
                    bi = ii
        interior_j = (bj > ja or ja == 0) and (bj < jb - 1 or jb == ny)
        interior_i = (bi > ia or ia == 0) and (bi < ib - 1 or ib == nx)
        if interior_j and interior_i:
            return bj, bi
    best = 1.0e30
    bj = 0
    bi = 0
    for jj in range(ny):
        for ii in range(nx):
            d = (lat2d[jj, ii] - lat) ** 2 + (lon2d[jj, ii] - lon) ** 2
            if d < best:
                best = d
                bj = jj
                bi = ii
    return bj, bi


@numba.njit(nogil=True, cache=True)
def _locate(lat, lon, lat2d, lon2d, j0, i0):
    """Fractional mass-grid position (y, x) of lat/lon, plus the nearest cell (j, i).

    Inverts the local (linear) mapping from grid index to lat/lon around the
    nearest mass point.
    """
    ny = lat2d.shape[0]
    nx = lat2d.shape[1]
    j, i = _nearest_cell(lat, lon, lat2d, lon2d, j0, i0)
    ja = max(j - 1, 0)
    jb = min(j + 1, ny - 1)
    ia = max(i - 1, 0)
    ib = min(i + 1, nx - 1)
    dlat_dj = (lat2d[jb, i] - lat2d[ja, i]) / (jb - ja)
    dlon_dj = (lon2d[jb, i] - lon2d[ja, i]) / (jb - ja)
    dlat_di = (lat2d[j, ib] - lat2d[j, ia]) / (ib - ia)
    dlon_di = (lon2d[j, ib] - lon2d[j, ia]) / (ib - ia)
    det = dlat_dj * dlon_di - dlat_di * dlon_dj
    dlat = lat - lat2d[j, i]
    dlon = lon - lon2d[j, i]
    dj = (dlat * dlon_di - dlat_di * dlon) / det
    di = (dlat_dj * dlon - dlon_dj * dlat) / det
    return j + dj, i + di, j, i


@numba.njit(nogil=True, cache=True)
def _bil(a, t, k, y, x):
    """Bilinear sample of a[t, k, :, :] at fractional (y, x), clamped to the array."""
    ny = a.shape[2]
    nx = a.shape[3]
    y = min(max(y, 0.0), ny - 1.0)
    x = min(max(x, 0.0), nx - 1.0)
    y0 = min(int(y), ny - 2)
    x0 = min(int(x), nx - 2)
    fy = y - y0
    fx = x - x0
    return ((1.0 - fy) * ((1.0 - fx) * a[t, k, y0, x0] + fx * a[t, k, y0, x0 + 1])
            + fy * ((1.0 - fx) * a[t, k, y0 + 1, x0] + fx * a[t, k, y0 + 1, x0 + 1]))


@numba.njit(nogil=True, cache=True)
def _bil2(a, t, y, x):
    """Bilinear sample of a 2-D field a[t, :, :]."""
    ny = a.shape[1]
    nx = a.shape[2]
    y = min(max(y, 0.0), ny - 1.0)
    x = min(max(x, 0.0), nx - 1.0)
    y0 = min(int(y), ny - 2)
    x0 = min(int(x), nx - 2)
    fy = y - y0
    fx = x - x0
    return ((1.0 - fy) * ((1.0 - fx) * a[t, y0, x0] + fx * a[t, y0, x0 + 1])
            + fy * ((1.0 - fx) * a[t, y0 + 1, x0] + fx * a[t, y0 + 1, x0 + 1]))


@numba.njit(nogil=True, cache=True)
def _field2(a, t0, t1, tf, y, x):
    """2-D field a[t, y, x] interpolated in space and time."""
    return (1.0 - tf) * _bil2(a, t0, y, x) + tf * _bil2(a, t1, y, x)


@numba.njit(nogil=True, cache=True)
def _mass_level(z3d, t0, t1, tf, y, x, h, nzm):
    """Fractional mass-level index for a height h (m above ground), and the
    height of the lowest mass level. Mass level k lies midway between the
    staggered (w) levels k and k+1 of z3d."""
    zs = (1.0 - tf) * _bil(z3d, t0, 0, y, x) + tf * _bil(z3d, t1, 0, y, x)
    zlo = (1.0 - tf) * _bil(z3d, t0, 1, y, x) + tf * _bil(z3d, t1, 1, y, x)
    zm_prev = 0.5 * (zs + zlo) - zs
    zm0 = zm_prev
    if h <= zm_prev:
        return 0.0, zm0, 2.0 * zm0
    for k in range(1, nzm):
        zhi = (1.0 - tf) * _bil(z3d, t0, k + 1, y, x) + tf * _bil(z3d, t1, k + 1, y, x)
        zm = 0.5 * (zlo + zhi) - zs
        if zm >= h:
            return (k - 1) + (h - zm_prev) / (zm - zm_prev), zm0, zm - zm_prev
        zm_prev = zm
        zlo = zhi
    return nzm - 1.0, zm0, 2.0 * zm0


@numba.njit(nogil=True, cache=True)
def _lev(a, t, kf, y, x):
    """Sample a[t, :, :, :] at fractional level kf and position (y, x)."""
    nk = a.shape[1]
    kf = min(max(kf, 0.0), nk - 1.0)
    k0 = min(int(kf), nk - 2)
    fk = kf - k0
    return (1.0 - fk) * _bil(a, t, k0, y, x) + fk * _bil(a, t, k0 + 1, y, x)


@numba.njit(nogil=True, cache=True)
def _wind(lat, lon, h, t, lat2d, lon2d, z3d, u3d, v3d, w3d, cosa, sina, state, wind10):
    """Earth-relative (u, v, w) in m/s at lat/lon, h (m AGL), t (hours from
    the first WRF time). state = [j, i] warm start for the grid search.
    Returns ok=False outside the domain."""
    ny = lat2d.shape[0]
    nx = lat2d.shape[1]
    y, x, j, i = _locate(lat, lon, lat2d, lon2d, state[0], state[1])
    state[0] = j
    state[1] = i
    if y < 0.0 or y > ny - 1.0 or x < 0.0 or x > nx - 1.0:
        return 0.0, 0.0, 0.0, False
    nt = u3d.shape[0]
    t = min(max(t, 0.0), nt - 1.0)
    t0 = min(int(t), nt - 1)
    t1 = min(t0 + 1, nt - 1)
    tf = t - t0
    nzm = u3d.shape[1]
    kf, zm0, dzl = _mass_level(z3d, t0, t1, tf, y, x, h, nzm)
    # U is staggered in x, V in y (mass point x sits at U index x + 0.5).
    ug = (1.0 - tf) * _lev(u3d, t0, kf, y, x + 0.5) + tf * _lev(u3d, t1, kf, y, x + 0.5)
    vg = (1.0 - tf) * _lev(v3d, t0, kf, y + 0.5, x) + tf * _lev(v3d, t1, kf, y + 0.5, x)
    # Below the lowest mass level: WRF's 10 m wind (grid-relative, at the mass points) below 10 m, and
    # linear between it and the lowest level above (engine change; wind10 is empty without U10/V10)
    if WIND10 and wind10.shape[0] == 2 and h < zm0 and zm0 > 10.0:
        u10 = (1.0 - tf) * _bil2(wind10[0], t0, y, x) + tf * _bil2(wind10[0], t1, y, x)
        v10 = (1.0 - tf) * _bil2(wind10[1], t0, y, x) + tf * _bil2(wind10[1], t1, y, x)
        f10 = max(h - 10.0, 0.0) / (zm0 - 10.0)
        ug = u10 + f10 * (ug - u10)
        vg = v10 + f10 * (vg - v10)
    # W is on the staggered levels: mass level k is w level k + 0.5; below the
    # lowest mass level, w goes linearly to 0 at the ground.
    if h < zm0:
        kw = 0.5 * max(h, 0.0) / max(zm0, 1.0)
    else:
        kw = kf + 0.5
    w = (1.0 - tf) * _lev(w3d, t0, kw, y, x) + tf * _lev(w3d, t1, kw, y, x)
    ca = _bil2(cosa, 0, y, x)
    sa = _bil2(sina, 0, y, x)
    return ug * ca - vg * sa, vg * ca + ug * sa, w, True


@numba.njit(nogil=True, cache=True)
def _move(lat, lon, dx, dy):
    """Displace lat/lon by dx (east) and dy (north) metres."""
    lat_new = lat + dy * (180.0 / (math.pi * 6371000.0))
    lon_new = lon + dx * 180.0 / (math.pi * 6371000.0 * math.cos(math.radians(lat)))
    return lat_new, lon_new


@numba.njit(nogil=True, cache=True)
def _kc_variances(z, zi, ust, wst, linv):
    """Kantha-Clayson (HYSPLIT KBLT=2) velocity variances (w'2, u'2, v'2) in
    m2/s2 at height z (m AGL) inside the boundary layer, and whether the
    layer is unstable."""
    zr = min(max(z / zi, 0.0), 1.0)
    if linv < 0.0 and wst > 0.0:
        if zr < SURFACE_LAYER:
            zl = max(z * linv, -2.0)  # z/L, limited as in HYSPLIT
            w2 = 1.74 * ust * ust * (1.0 - 3.0 * zl) ** (2.0 / 3.0)
        else:
            w2 = (wst * wst * zr ** (2.0 / 3.0) * (1.0 - zr) ** (2.0 / 3.0)
                  * (1.0 + 0.5 * KC_R ** (2.0 / 3.0)))
        h2 = 0.36 * wst * wst
        return w2, h2, h2, True
    f = 1.0 if zr < SURFACE_LAYER else (1.0 - zr) ** 1.5
    u2 = ust * ust * f
    sw2 = STABLE_SIGW2 if linv > 0.0 else 3.0  # stable-layer coefficient (test switch)
    return sw2 * u2, 4.0 * u2, 4.5 * u2, False


@numba.njit(nogil=True, cache=True)
def _phi_h_stable(zl):
    """Beljaars-Holtslag stability function for heat (ARL-224 eq. 37)."""
    a = 1.0
    b = 2.0 / 3.0
    c = 5.0
    d = 0.35
    return PRANDTL_NEUTRAL * (1.0 + zl * (a * math.sqrt(1.0 + a * b * zl)
                                          + b * math.exp(-d * zl) * (1.0 - d * zl + c)))


@numba.njit(nogil=True, cache=True)
def _k_free(h, kf, t0, t1, tf, y, x, z3d, u3d, v3d, theta):
    """Vertical diffusivity above the boundary layer (m2/s), from mixing-length
    theory (ARL-224 eqs. 51-54) with the local wind shear and Richardson number
    between the mass levels around height h."""
    nk = u3d.shape[1]
    k0 = min(max(int(kf), 0), nk - 2)
    zs = (1.0 - tf) * _bil(z3d, t0, 0, y, x) + tf * _bil(z3d, t1, 0, y, x)
    za = 0.5 * ((1.0 - tf) * (_bil(z3d, t0, k0, y, x) + _bil(z3d, t0, k0 + 1, y, x))
                + tf * (_bil(z3d, t1, k0, y, x) + _bil(z3d, t1, k0 + 1, y, x))) - zs
    zb = 0.5 * ((1.0 - tf) * (_bil(z3d, t0, k0 + 1, y, x) + _bil(z3d, t0, k0 + 2, y, x))
                + tf * (_bil(z3d, t1, k0 + 1, y, x) + _bil(z3d, t1, k0 + 2, y, x))) - zs
    dz = max(zb - za, 1.0)
    du = ((1.0 - tf) * (_bil(u3d, t0, k0 + 1, y, x + 0.5) - _bil(u3d, t0, k0, y, x + 0.5))
          + tf * (_bil(u3d, t1, k0 + 1, y, x + 0.5) - _bil(u3d, t1, k0, y, x + 0.5)))
    dv = ((1.0 - tf) * (_bil(v3d, t0, k0 + 1, y + 0.5, x) - _bil(v3d, t0, k0, y + 0.5, x))
          + tf * (_bil(v3d, t1, k0 + 1, y + 0.5, x) - _bil(v3d, t1, k0, y + 0.5, x)))
    th_a = (1.0 - tf) * _bil(theta, t0, k0, y, x) + tf * _bil(theta, t1, k0, y, x)
    th_b = (1.0 - tf) * _bil(theta, t0, k0 + 1, y, x) + tf * _bil(theta, t1, k0 + 1, y, x)
    shear2 = max((du * du + dv * dv) / (dz * dz), 1.0e-8)
    ri = 9.81 / (0.5 * (th_a + th_b)) * (th_b - th_a) / dz / shear2
    # Mixing-length ratio R/Lo (eqs. 49-50); unstable aloft treated as neutral.
    if ri <= 0.0:
        zl = 0.0
    elif ri <= 0.001:
        zl = 1.0893 * ri
    else:
        ri = min(ri, 20.0)
        zl = 0.2828e-3 + ri * (0.8049 + ri * (1.6583 + ri * (0.5090e-2 - 1.0063e-3 * ri)))
    length = 1.0 / (1.0 / (0.4 * max(h, 1.0)) + 1.0 / MIXING_LENGTH_MAX)
    return max(length * length * math.sqrt(shear2) / _phi_h_stable(zl), K_FREE_MIN)


@numba.njit(nogil=True, cache=True)
def _k_free_bulk(h, t0, t1, tf, y, x, z3d, u3d, v3d, theta):
    """_k_free with the shear and Richardson number taken between the mass levels at least KFREE_DEPTH
    apart around height h (test switch TRACK_CORE_KFREE_DEPTH)."""
    nk = u3d.shape[1]
    zs = (1.0 - tf) * _bil(z3d, t0, 0, y, x) + tf * _bil(z3d, t1, 0, y, x)
    # KFREE_DEPTH < 0: from the lowest level up to the particle (shear relative to the surface layer)
    lo = 0.0 if KFREE_DEPTH < 0.0 else max(h - 0.5 * KFREE_DEPTH, 0.0)
    hi = h if KFREE_DEPTH < 0.0 else h + 0.5 * KFREE_DEPTH
    kl = 0
    ku = nk - 1
    for k in range(nk):
        zk = 0.5 * ((1.0 - tf) * (_bil(z3d, t0, k, y, x) + _bil(z3d, t0, k + 1, y, x))
                    + tf * (_bil(z3d, t1, k, y, x) + _bil(z3d, t1, k + 1, y, x))) - zs
        if zk <= lo:
            kl = k
        if zk >= hi:
            ku = k
            break
    if ku <= kl:
        ku = min(kl + 1, nk - 1)
        kl = ku - 1
    za = 0.5 * ((1.0 - tf) * (_bil(z3d, t0, kl, y, x) + _bil(z3d, t0, kl + 1, y, x))
                + tf * (_bil(z3d, t1, kl, y, x) + _bil(z3d, t1, kl + 1, y, x))) - zs
    zb = 0.5 * ((1.0 - tf) * (_bil(z3d, t0, ku, y, x) + _bil(z3d, t0, ku + 1, y, x))
                + tf * (_bil(z3d, t1, ku, y, x) + _bil(z3d, t1, ku + 1, y, x))) - zs
    dz = max(zb - za, 1.0)
    du = ((1.0 - tf) * (_bil(u3d, t0, ku, y, x + 0.5) - _bil(u3d, t0, kl, y, x + 0.5))
          + tf * (_bil(u3d, t1, ku, y, x + 0.5) - _bil(u3d, t1, kl, y, x + 0.5)))
    dv = ((1.0 - tf) * (_bil(v3d, t0, ku, y + 0.5, x) - _bil(v3d, t0, kl, y + 0.5, x))
          + tf * (_bil(v3d, t1, ku, y + 0.5, x) - _bil(v3d, t1, kl, y + 0.5, x)))
    th_a = (1.0 - tf) * _bil(theta, t0, kl, y, x) + tf * _bil(theta, t1, kl, y, x)
    th_b = (1.0 - tf) * _bil(theta, t0, ku, y, x) + tf * _bil(theta, t1, ku, y, x)
    shear2 = max((du * du + dv * dv) / (dz * dz), 1.0e-8)
    ri = 9.81 / (0.5 * (th_a + th_b)) * (th_b - th_a) / dz / shear2
    if ri <= 0.0:
        zl = 0.0
    elif ri <= 0.001:
        zl = 1.0893 * ri
    else:
        ri = min(ri, 20.0)
        zl = 0.2828e-3 + ri * (0.8049 + ri * (1.6583 + ri * (0.5090e-2 - 1.0063e-3 * ri)))
    length = 1.0 / (1.0 / (0.4 * max(h, 1.0)) + 1.0 / MIXING_LENGTH_MAX)
    return max(length * length * math.sqrt(shear2) / _phi_h_stable(zl), K_FREE_MIN)


@numba.njit(nogil=True, cache=True)
def _terrain(z3d, t, lat, lon, lat2d, lon2d, state):
    """Terrain height (m MSL) under lat/lon at time t (hours)."""
    y, x, j, i = _locate(lat, lon, lat2d, lon2d, state[0], state[1])
    nt = z3d.shape[0]
    tt = min(max(t, 0.0), nt - 1.0)
    t0 = min(int(tt), nt - 1)
    t1 = min(t0 + 1, nt - 1)
    tf = tt - t0
    return (1.0 - tf) * _bil(z3d, t0, 0, y, x) + tf * _bil(z3d, t1, 0, y, x)


@numba.njit(nogil=True, cache=True)
def _air_density(z_msl):
    """Air density (kg/m3) of the US Standard Atmosphere at z_msl (m)."""
    z = max(z_msl, 0.0)
    if z < 11000.0:
        t = 288.15 - 0.0065 * z
        p = 101325.0 * (t / 288.15) ** 5.2559
    else:
        t = 216.65
        p = 22632.0 * math.exp(-9.81 * (z - 11000.0) / (287.05 * t))
    return p / (287.05 * t)


@numba.njit(nogil=True, cache=True)
def _drag_correction(re):
    """Sphere drag relative to Stokes drag, Cd Re / 24 (Ganser 1993, sphericity 1)."""
    return 1.0 + 0.1118 * re ** 0.6567 + 0.4305 * re / 24.0 / (1.0 + 3305.0 / re)


@numba.njit(nogil=True, cache=True)
def _settling(d, rho_p, shape, rho_a):
    """(settling velocity m/s, Cunningham correction) for a particle of diameter
    d (m) and density rho_p (kg/m3) in air of density rho_a (ARL-224 eqs. 89-92;
    Ganser 1993 drag when shape < 0)."""
    if d <= 0.0:
        return 0.0, 1.0
    g = 9.81
    mfp = MFP_STP * RHO_STP / rho_a
    cc = 1.0 + 2.0 * mfp / d * (1.26 + 0.4 * math.exp(-1.1 * d / (2.0 * mfp)))
    drho = max(rho_p - rho_a, 0.0)
    vg = d * d * g * drho / (18.0 * MU_AIR)
    if shape >= 0.0:
        alpha = shape if shape > 0.0 else 1.0
        v = vg * cc / alpha
        # Large particles (Reynolds number above 0.1): Stokes drag is too low,
        # so the velocity is reduced by the ratio of the sphere drag correction
        # (Ganser 1993 with sphericity 1) at Re to its value at Re = 0.1. Below
        # Re = 0.1 this is HYSPLIT's Stokes settling unchanged; above, it joins
        # it smoothly and follows the full drag law to within ~2.5 %.
        re = rho_a * v * d / MU_AIR
        if re > RE_STOKES_MAX:
            v_stokes = v
            g_ref = _drag_correction(RE_STOKES_MAX)
            for _ in range(50):
                v_new = v_stokes * g_ref / _drag_correction(max(rho_a * v * d / MU_AIR, RE_STOKES_MAX))
                if abs(v_new - v) < 1e-7 * v_new:
                    v = v_new
                    break
                v = 0.5 * (v + v_new)
        return v, cc
    psi = min(max(-shape, 0.05), 1.0)
    k1 = 3.0 / (1.0 + 2.0 / math.sqrt(psi))
    k2 = 10.0 ** (1.8148 * (-math.log10(psi)) ** 0.5743) if psi < 1.0 else 1.0
    v = vg * cc
    for _ in range(50):
        re = max(rho_a * v * d / MU_AIR, 1e-9)
        rek = re * k1 * k2
        cd = k2 * (24.0 / rek * (1.0 + 0.1118 * rek ** 0.6567) + 0.4305 / (1.0 + 3305.0 / rek))
        v_new = math.sqrt(4.0 * g * d * drho / (3.0 * cd * rho_a))
        if abs(v_new - v) < 1e-6 * v_new + 1e-12:
            v = v_new
            break
        v = 0.5 * (v + v_new)
    return v, cc


@numba.njit(nogil=True, cache=True)
def _psi_h(zl):
    """Integrated stability function for heat (ARL-224 eqs. 106-108)."""
    zl = min(max(zl, -2.0), 10.0)
    if zl >= 0.0:
        a = 1.0
        b = 2.0 / 3.0
        c = 5.0
        d = 0.35
        return -(1.0 + a * b * zl) ** 1.5 - b * (zl - c / d) * math.exp(-d * zl) - b * c / d + 1.0
    if zl >= -0.001:
        return -2.7283 * zl
    return 0.1164e-4 + zl * (-2.7188 + zl * (-2.1551 + zl * (-0.9859 - 0.1765 * zl)))


@numba.njit(nogil=True, cache=True)
def _aerodynamic_resistance(z, z0, us, linv):
    """Ra (s/m) between height z and the surface (ARL-224 eq. 105)."""
    z0 = min(max(z0, 1e-5), 0.5 * z)
    ra = PRANDTL_NEUTRAL * (math.log(z / z0) - _psi_h(z * linv)) / (0.4 * us)
    return max(ra, 0.0)


@numba.njit(nogil=True, cache=True)
def _resistance_vd(z, z0, us, linv, vs, cc, d, t_air, rho_a):
    """Particle dry deposition velocity (m/s) from the resistance method
    (ARL-224 eqs. 102-114; the canopy resistance is zero for particles)."""
    us = max(us, USTAR_MIN)
    ra = _aerodynamic_resistance(z, z0, us, linv)
    nu = MU_AIR / rho_a
    diff = 1.38e-23 * t_air * cc / (3.0 * math.pi * MU_AIR * d)  # Brownian diffusivity
    sc = nu / diff
    st = 2.0 * vs * us * us / (nu * 9.81 * cc)
    rb = PRANDTL_NEUTRAL / (0.4 * us / (2.0 * sc ** (2.0 / 3.0)) + us * (st / (st + 0.8)) ** 2)
    return 1.0 / (ra + rb + ra * rb * vs) + vs


@numba.njit(nogil=True, cache=True)
def _gas_resistance_vd(z, z0, us, linv, rc, dratio, t_air, rho_a):
    """Gas dry deposition velocity (m/s), 1 / (Ra + Rb + Rc): Rb = 2 (Sc/Pr)^(2/3)
    / (k u*) (Wesely and Hicks 1977) with the gas diffusivity D(H2O) / dratio
    (D(H2O) from Massman 1998); Rc from wesely.resistance_fields."""
    us = max(us, USTAR_MIN)
    ra = _aerodynamic_resistance(z, z0, us, linv)
    d_h2o = 2.178e-5 * (max(t_air, 200.0) / 273.15) ** 1.81
    sc = MU_AIR / rho_a * dratio / d_h2o
    rb = 2.0 / (0.4 * us) * (sc / 0.72) ** (2.0 / 3.0)
    return 1.0 / (ra + rb + rc)


@numba.njit(nogil=True, cache=True)
def _cell_field(a, t0, t1, tf, y, x):
    """a[t, y, x] at the nearest grid cell, interpolated in time (for fields
    such as Rc that change abruptly between land-use categories)."""
    j = min(max(int(math.floor(y + 0.5)), 0), a.shape[1] - 1)
    i = min(max(int(math.floor(x + 0.5)), 0), a.shape[2] - 1)
    return (1.0 - tf) * a[t0, j, i] + tf * a[t1, j, i]


@numba.njit(nogil=True, cache=True)
def _integrate_particle(
    out, t_out, t_rel, lat, lon, h,
    lat2d, lon2d, z3d, u3d, v3d, w3d, theta, cosa, sina, mapfac, wind10,
    pblh, ust, wstar, linv, dx_grid,
    turb, dt_max, sgn,
    disp, pp, own, mass0, mass_out, src, binid, conv,
    precip, cbase, ctop, t2m, z0, rcg,
    gridp, level_tops, period_edges, conc, dep, res,
):
    """Integrate one particle released at t_rel (hours) from lat/lon, h (m AGL),
    writing [lat, lon, h] into out[k] for every output time t_out[k] at or
    after t_rel in the direction of integration. Rows before the release (or
    after leaving the domain) are left as they are (the caller fills them with
    NaN). A release between output times has no row of its own.

    sgn = 1 integrates forward in time; sgn = -1 integrates backward (back
    trajectories, as HYSPLIT with negative run hours): t_out then runs
    downwards from t_rel, time decreases and the mean wind is reversed. Time
    steps stay positive, so every step limit applies unchanged. Turbulence is
    left as it is: its random terms are symmetric in time, and the drift terms
    (dsigma_w/dz, dK/dz) keep their sign, since a well-mixed boundary layer
    must stay well mixed whichever way the particles run (Flesch et al. 1995,
    Boundary-Layer Meteorol. 72; tests/test_backward.py checks it). Backward
    runs are trajectory runs: disp must be False.

    With disp (dispersion mode) the particle carries a mass of each pollutant
    s (mass0[s]; HYSPLIT's MAXDIM), settles with the size of pollutant own,
    and each pollutant deposits and decays according to pp[s] (see PP_*);
    conv rows [from, to, rate 1/s, mass factor] convert mass between
    pollutants. Each step adds to the concentration and deposition grids of
    the particle's source group src: conc[s, src, period, level, row, col] +=
    mass x seconds, and dep[s, src, 0 dry / 1 wet, period, row, col] += mass.
    If res has periods (shape[1] > 0), the mass of particles deposited is also
    added to res[binid[s], period, row, col] (the ground reservoir for
    resuspension).
    gridp = [lat of row 0, lon of column 0, dlat, dlon, cell size in m];
    level_tops are layer tops (m AGL); period_edges are the averaging period
    boundaries (hours). mass_out[k] is the fraction of the particle's total
    mass left at output time k. Without disp the extra arguments are ignored
    and the particle moves exactly as a plain trajectory particle."""
    n_out = t_out.shape[0]
    state = np.array([-1, -1], dtype=np.int64)
    k = 0
    while k < n_out and sgn * (t_out[k] - t_rel) < -1e-9:
        k += 1
    if k < n_out and abs(t_out[k] - t_rel) <= 1e-9:
        out[k, 0] = lat
        out[k, 1] = lon
        out[k, 2] = h
        if disp:
            mass_out[k] = 1.0
        k += 1
    t = t_rel
    nt = u3d.shape[0]
    up = 0.0
    vp = 0.0
    wp = 0.0
    first = True
    langevin = False  # vertical turbulent velocity currently carried over?
    n_spec = pp.shape[0]
    mass = mass0.copy()
    mass_total0 = 0.0
    for s in range(n_spec):
        mass_total0 += mass0[s]
    n_per = period_edges.shape[0] - 1
    diam = pp[own, PP_DIAM]
    reservoir = res.shape[1] > 0
    # sub-step positions and lengths for scoring at every sub-step (n_sub = 0: score at the step's end only)
    n_buf = int(math.ceil(max(dt_max, DT_MIN) / min(DT_VERT_MIN, DT_VERT))) + 2 if (SUBSTEP_SAMPLE and disp) else 1
    sub_lat = np.empty(n_buf)
    sub_lon = np.empty(n_buf)
    sub_h = np.empty(n_buf)
    sub_dt = np.empty(n_buf)
    while k < n_out:
        t_target = t_out[k]
        while sgn * (t_target - t) > 1e-9:
            u1, v1, w1, ok = _wind(lat, lon, h, t, lat2d, lon2d, z3d, u3d, v3d, w3d, cosa, sina, state, wind10)
            if not ok:
                return
            j = state[0]
            i = state[1]
            dxm = dx_grid / mapfac[0, j, i]
            speed = math.sqrt(u1 * u1 + v1 * v1)
            dt = dt_max
            if speed > 1e-6:
                dt = min(dt, TRATIO * dxm / speed)
                if disp:
                    dt = min(dt, TRATIO * gridp[4] / speed)
            dt = max(dt, DT_MIN)
            dt = min(dt, sgn * (t_target - t) * 3600.0)
            vs = 0.0
            cc = 1.0
            rho_a = RHO_STP
            n_sub = 0
            if disp:
                # Steps end on averaging period boundaries.
                for e in range(period_edges.shape[0]):
                    if period_edges[e] > t + 1e-9:
                        dt = min(dt, (period_edges[e] - t) * 3600.0)
                        break
                if diam > 0.0:
                    zs = _terrain(z3d, t, lat, lon, lat2d, lon2d, state)
                    rho_a = _air_density(zs + h)
                    vs, cc = _settling(diam, pp[own, PP_RHO], pp[own, PP_SHAPE], rho_a)
            # ---- Petterssen predictor-corrector (mean wind) ----
            sdt = sgn * dt
            lat_p, lon_p = _move(lat, lon, u1 * sdt, v1 * sdt)
            h_p = max(h + w1 * sdt - vs * dt, 0.0)
            u2, v2, w2, ok = _wind(lat_p, lon_p, h_p, t + sdt / 3600.0,
                                   lat2d, lon2d, z3d, u3d, v3d, w3d, cosa, sina, state, wind10)
            if not ok:
                return
            if not (SUBSTEP_WIND and turb > 0.0):
                lat, lon = _move(lat, lon, 0.5 * (u1 + u2) * sdt, 0.5 * (v1 + v2) * sdt)
            h = max(h + 0.5 * (w1 + w2) * sdt - vs * dt, 0.0)

            # ---- turbulence (HYSPLIT particle mode) ----
            if turb > 0.0:
                tt = min(max(t, 0.0), nt - 1.0)
                t0 = min(int(tt), nt - 1)
                t1 = min(t0 + 1, nt - 1)
                tf = tt - t0
                y, x, j, i = _locate(lat, lon, lat2d, lon2d, state[0], state[1])
                state[0] = j
                state[1] = i
                if y < 0.0 or y > lat2d.shape[0] - 1.0 or x < 0.0 or x > lat2d.shape[1] - 1.0:
                    return
                # top of the turbulent layer: the diagnosed top plus the entrainment zone (engine change)
                li = _field2(linv, t0, t1, tf, y, x)
                zi = max(_field2(pblh, t0, t1, tf, y, x), PBL_MIN_HEIGHT) * (ZI_SCALE if ENTRAIN_STABLE or li < 0.0 else 1.0)
                us = max(_field2(ust, t0, t1, tf, y, x), USTAR_MIN)
                ws = max(_field2(wstar, t0, t1, tf, y, x), 0.0)
                li = _field2(linv, t0, t1, tf, y, x)
                kf, zm0, dzl = _mass_level(z3d, t0, t1, tf, y, x, h, u3d.shape[1])
                # Diffusivity above the boundary layer, taken at the start of the step.
                if KFREE_DEPTH != 0.0:
                    k_above = KFREE_SCALE * turb * turb * _k_free_bulk(max(h, zi), t0, t1, tf, y, x, z3d, u3d, v3d, theta)
                else:
                    k_above = KFREE_SCALE * turb * turb * _k_free(max(h, zi), kf, t0, t1, tf, y, x, z3d, u3d, v3d, theta)
                # Horizontal: Kantha-Clayson inside the boundary layer, in
                # proportion to the vertical above it; one Langevin step over dt.
                if h < zi:
                    w2, u2, v2, unstable = _kc_variances(h, zi, us, ws, li)
                    su = turb * math.sqrt(u2)
                    sv = turb * math.sqrt(v2)
                else:
                    su = math.sqrt(ABOVE_PBL_H_RATIO * k_above / KFREE_SCALE / T_L_W_STABLE)
                    sv = su
                if first:
                    up = su * np.random.standard_normal()
                    vp = sv * np.random.standard_normal()
                    first = False
                rh = math.exp(-dt / T_L_H)
                qh = math.sqrt(1.0 - rh * rh)
                up = rh * up + qh * su * np.random.standard_normal()
                vp = rh * vp + qh * sv * np.random.standard_normal()
                lat, lon = _move(lat, lon, up * dt, vp * dt)
                # Vertical: sub-steps of at most DT_VERT.
                # Vertical step (HYSPLIT eq. 55): dt = dz^2 / (8 sw^2 T_L), so the
                # plume grows by less than half a model layer per step.
                t2 = turb * turb
                dt_rule = DT_VERT
                if h < zi and t2 > 0.0:
                    w2s, u2s, v2s, uns = _kc_variances(h, zi, us, ws, li)
                    tls = T_L_W_UNSTABLE if uns else T_L_W_STABLE
                    wmax = t2 * max(w2s, 1.0e-6)
                    if uns:
                        # largest variance in a convective layer (about 0.4 zi)
                        wmax = max(wmax, t2 * ws * ws * 0.4 ** (2.0 / 3.0) * 0.6 ** (2.0 / 3.0)
                                   * (1.0 + 0.5 * KC_R ** (2.0 / 3.0)))
                    dt_rule = min(DT_VERT, max(DT_VERT_MIN, dzl * dzl / (8.0 * wmax * tls)))
                nv = int(math.ceil(dt / dt_rule))
                dtv = dt / nv
                for iv in range(nv):
                    if SUBSTEP_WIND:
                        us_, vs_, ws_, ok = _wind(lat, lon, h, t + sgn * (iv + 0.5) * dtv / 3600.0, lat2d, lon2d,
                                                  z3d, u3d, v3d, w3d, cosa, sina, state, wind10)
                        if not ok:
                            return
                        lat, lon = _move(lat, lon, us_ * sgn * dtv, vs_ * sgn * dtv)
                    inside = h < zi
                    if h < zi:
                        w2, u2, v2, unstable = _kc_variances(h, zi, us, ws, li)
                        tl = T_L_W_UNSTABLE if unstable else T_L_W_STABLE
                    else:
                        w2 = 0.0
                        unstable = False
                        tl = 0.0
                    if h < zi and tl > dtv:
                        # Normalised Langevin step with the drift term (eq. 57);
                        # wp holds w'/sigma_w here.
                        za = max(h - 5.0, 0.0)
                        zb = h + 5.0
                        if zb < zi:
                            wb, ub, vb, fb = _kc_variances(zb, zi, us, ws, li)
                        else:
                            wb = k_above / t2 / tl
                        wa, ua, va, fa = _kc_variances(za, zi, us, ws, li)
                        sw = turb * math.sqrt(w2)
                        dsw = turb * (math.sqrt(wb) - math.sqrt(wa)) / (zb - za)
                        if not langevin:
                            wp = np.random.standard_normal()
                            langevin = True
                        rv = math.exp(-dtv / tl)
                        wp = rv * wp + math.sqrt(1.0 - rv * rv) * np.random.standard_normal() + tl * (1.0 - rv) * dsw
                        h = h + wp * sw * dtv
                    else:
                        # Random-displacement form: dz = dK/dz dt + sqrt(2 K dt) lambda.
                        langevin = False
                        kz = t2 * w2 * tl if h < zi else k_above
                        za = max(h - 5.0, 0.0)
                        zb = h + 5.0
                        if za < zi:
                            wa, ua, va, fa = _kc_variances(za, zi, us, ws, li)
                            ka = t2 * wa * (T_L_W_UNSTABLE if fa else T_L_W_STABLE)
                        else:
                            ka = k_above
                        if zb < zi:
                            wb, ub, vb, fb = _kc_variances(zb, zi, us, ws, li)
                            kb = t2 * wb * (T_L_W_UNSTABLE if fb else T_L_W_STABLE)
                        else:
                            kb = k_above
                        if PBL_LID_RAMP:
                            # no lid at zi: diffusivity at least that above zi times z/zi (test)
                            if h < zi:
                                kz = max(kz, k_above * h / zi)
                            if za < zi:
                                ka = max(ka, k_above * za / zi)
                            if zb < zi:
                                kb = max(kb, k_above * zb / zi)
                        h = h + (kb - ka) / (zb - za) * dtv + math.sqrt(2.0 * kz * dtv) * np.random.standard_normal()
                    if PBL_TOP_REFLECT and inside and h > zi:
                        h = 2.0 * zi - h
                        wp = -wp  # reflected at the top of the turbulent layer (engine change)
                    if h < 0.0:
                        h = -h
                        wp = -wp  # (normalised) velocity reverses on reflection
                    if SUBSTEP_SAMPLE and disp and n_sub < n_buf:
                        sub_lat[n_sub] = lat
                        sub_lon[n_sub] = lon
                        sub_h[n_sub] = h
                        sub_dt[n_sub] = dtv
                        n_sub += 1

            # ---- dispersion: deposition, decay, concentration sampling ----
            if disp:
                t_end = t + dt / 3600.0
                tm = min(max(t, 0.0), nt - 1.0)
                t0 = min(int(tm), nt - 1)
                t1 = min(t0 + 1, nt - 1)
                tf = tm - t0
                y, x, j, i = _locate(lat, lon, lat2d, lon2d, state[0], state[1])
                state[0] = j
                state[1] = i
                if y < 0.0 or y > lat2d.shape[0] - 1.0 or x < 0.0 or x > lat2d.shape[1] - 1.0:
                    return
                kf, zm0, dzl = _mass_level(z3d, t0, t1, tf, y, x, h, u3d.shape[1])
                dzp = 2.0 * zm0
                tw = min(int(max(t, 0.0)), precip.shape[0] - 1)
                pr = precip[tw, j, i]
                cb = cbase[tw, j, i]
                ct = ctop[tw, j, i]
                # Averaging period of this step, and the grid cell.
                per = -1
                for e in range(n_per):
                    if period_edges[e] <= t + 1e-9 and t_end <= period_edges[e + 1] + 1e-9:
                        per = e
                        break
                gj = int(math.floor((lat - gridp[0]) / gridp[2] + 0.5))
                gi = int(math.floor((lon - gridp[1]) / gridp[3] + 0.5))
                in_grid = per >= 0 and gj >= 0 and gj < conc.shape[4] and gi >= 0 and gi < conc.shape[5]
                lev = -1
                for lv in range(level_tops.shape[0]):
                    if h < level_tops[lv]:
                        lev = lv
                        break
                for s in range(n_spec):
                    if mass[s] <= 0.0:
                        continue
                    d_s = pp[s, PP_DIAM]
                    vs_s = vs
                    cc_s = cc
                    if s != own and d_s > 0.0:
                        # Converted (secondary) particles settle at their own size
                        # for deposition; the particle itself moves with pollutant own.
                        if diam <= 0.0:
                            rho_a = _air_density(_terrain(z3d, t, lat, lon, lat2d, lon2d, state) + h)
                        vs_s, cc_s = _settling(d_s, pp[s, PP_RHO], pp[s, PP_SHAPE], rho_a)
                    beta_dry = 0.0
                    beta_wet = 0.0
                    # Dry deposition in the lowest model layer.
                    mode = int(pp[s, PP_VD_MODE])
                    if mode > 0 and h < dzp:
                        vd = 0.0
                        if mode == 1:
                            vd = pp[s, PP_VD]
                        elif mode == 2:
                            vd = vs_s
                        elif d_s > 0.0:
                            vd = _resistance_vd(
                                dzp, _field2(z0, t0, t1, tf, y, x),
                                _field2(ust, t0, t1, tf, y, x), _field2(linv, t0, t1, tf, y, x),
                                vs_s, cc_s, d_s, _field2(t2m, t0, t1, tf, y, x), rho_a)
                        else:
                            if diam <= 0.0:
                                rho_a = _air_density(_terrain(z3d, t, lat, lon, lat2d, lon2d, state) + h)
                            vd = _gas_resistance_vd(
                                dzp, _field2(z0, t0, t1, tf, y, x),
                                _field2(ust, t0, t1, tf, y, x), _field2(linv, t0, t1, tf, y, x),
                                _cell_field(rcg[s], t0, t1, tf, y, x), pp[s, PP_DRATIO],
                                _field2(t2m, t0, t1, tf, y, x), rho_a)
                        beta_dry = vd / dzp
                    # Wet removal where it rains and a cloud layer is defined
                    # (precip in m/s over the WRF output interval; cloud heights m AGL).
                    if pr > 0.0 and cb >= 0.0 and ct > cb:
                        if d_s > 0.0:
                            if h >= cb and h <= ct:
                                sc_in = pp[s, PP_INCLOUD]
                                beta_wet = sc_in * pr / (ct - cb) if sc_in > 1.0 else sc_in
                            elif h < cb:
                                beta_wet = pp[s, PP_BELOW]
                        elif pp[s, PP_HENRY] > 0.0 and h <= ct:
                            tk = _field2(t2m, t0, t1, tf, y, x)
                            beta_wet = pp[s, PP_HENRY] * 0.082 * tk * pr / max(ct, 1.0)
                    beta = beta_dry + beta_wet
                    if beta > 0.0:
                        dm = mass[s] * (1.0 - math.exp(-dt * beta))
                        mass[s] -= dm
                        if in_grid:
                            f_decay = 1.0
                            if pp[s, PP_DECAY] > 0.0:
                                f_decay = math.exp(-pp[s, PP_DECAY] * (period_edges[per + 1] - t_end) * 3600.0)
                            dep[s, src, 0, per, gj, gi] += dm * (beta_dry / beta) * f_decay
                            dep[s, src, 1, per, gj, gi] += dm * (beta_wet / beta) * f_decay
                            if reservoir and d_s > 0.0:
                                res[binid[s], per, gj, gi] += dm * f_decay
                    if pp[s, PP_DECAY] > 0.0:
                        mass[s] *= math.exp(-pp[s, PP_DECAY] * dt)
                # Chemical conversion between pollutants (first-order, rate 1/s).
                for c in range(conv.shape[0]):
                    a = int(conv[c, 0])
                    b = int(conv[c, 1])
                    if mass[a] > 0.0 and conv[c, 2] > 0.0:
                        dm = mass[a] * (1.0 - math.exp(-conv[c, 2] * dt))
                        mass[a] -= dm
                        mass[b] += dm * conv[c, 3]
                total = 0.0
                for s in range(n_spec):
                    total += mass[s]
                if SUBSTEP_SAMPLE and n_sub > 0 and per >= 0:
                    # every sub-step at its own position, with its own length (they add up to dt; any
                    # remainder, which a full buffer would leave, goes to the step's end as before)
                    rem = dt
                    for q in range(n_sub):
                        rem -= sub_dt[q]
                        qj = int(math.floor((sub_lat[q] - gridp[0]) / gridp[2] + 0.5))
                        qi = int(math.floor((sub_lon[q] - gridp[1]) / gridp[3] + 0.5))
                        if qj < 0 or qj >= conc.shape[4] or qi < 0 or qi >= conc.shape[5]:
                            continue
                        ql = -1
                        for lv in range(level_tops.shape[0]):
                            if sub_h[q] < level_tops[lv]:
                                ql = lv
                                break
                        if ql < 0:
                            continue
                        for s in range(n_spec):
                            conc[s, src, per, ql, qj, qi] += mass[s] * sub_dt[q]
                    if rem > 1e-6 * dt and in_grid and lev >= 0:
                        for s in range(n_spec):
                            conc[s, src, per, lev, gj, gi] += mass[s] * rem
                else:
                    for s in range(n_spec):
                        if in_grid and lev >= 0:
                            conc[s, src, per, lev, gj, gi] += mass[s] * dt
                if total < mass_total0 * MASS_MIN_FRACTION:
                    return
            t += sgn * dt / 3600.0
        out[k, 0] = lat
        out[k, 1] = lon
        out[k, 2] = h
        if disp:
            total = 0.0
            for s in range(n_spec):
                total += mass[s]
            mass_out[k] = total / mass_total0 if mass_total0 > 0.0 else 0.0
        k += 1


@numba.njit(parallel=True, nogil=True, cache=True)
def _trajectory_batch_kernel(
    lat0, lon0, h0, t_rel, t_out,
    lat2d, lon2d, z3d, u3d, v3d, w3d, theta, cosa, sina, mapfac, wind10,
    pblh, ust, wstar, linv, dx_grid,
    turb, dt_max, sgn, out,
):
    """Integrate every particle in one parallel loop. out has shape
    (n_particles, n_times, 3) and is filled with NaN where a particle has no
    position (before its release, or after it leaves the WRF domain). sgn = -1
    runs back trajectories: t_out must then run downwards (see
    _integrate_particle)."""
    # Placeholders for the (unused) dispersion arguments.
    no_pp = np.zeros((1, PP_SIZE))
    no_1d = np.zeros(1)
    no_int = np.zeros(1, dtype=np.int64)
    no_2d = np.zeros((1, 4))
    no_3d = np.zeros((1, 1, 1))
    no_4d = np.zeros((1, 1, 1, 1))
    no_6d = np.zeros((1, 1, 1, 1, 1, 1))
    no_res = np.zeros((1, 0, 1, 1))
    for p in numba.prange(lat0.shape[0]):
        for k in range(out.shape[1]):
            out[p, k, 0] = np.nan
            out[p, k, 1] = np.nan
            out[p, k, 2] = np.nan
        _integrate_particle(
            out[p], t_out, t_rel[p], lat0[p], lon0[p], h0[p],
            lat2d, lon2d, z3d, u3d, v3d, w3d, theta, cosa, sina, mapfac, wind10,
            pblh, ust, wstar, linv, dx_grid,
            turb, dt_max, sgn,
            False, no_pp, 0, no_1d, no_1d, 0, no_int, no_2d,
            no_3d, no_3d, no_3d, no_3d, no_3d, no_4d,
            no_1d, no_1d, no_1d, no_6d, no_6d, no_res,
        )


@numba.njit(parallel=True, nogil=True, cache=True)
def _dispersion_batch_kernel(
    lat0, lon0, h0, t_rel, t_out,
    lat2d, lon2d, z3d, u3d, v3d, w3d, theta, cosa, sina, mapfac, wind10,
    pblh, ust, wstar, linv, dx_grid,
    turb, dt_max,
    pp, own, mass0, src, binid, conv,
    precip, cbase, ctop, t2m, z0, rcg,
    gridp, level_tops, period_edges, conc, dep, res,
    out, mass_out,
):
    """Dispersion-mode version of _trajectory_batch_kernel. Per particle p:
    pp[p] (n_pollutants, PP_SIZE), own[p] (the pollutant it was released as),
    mass0[p] (n_pollutants), src[p] (source group), binid[p] (n_pollutants,
    reservoir row per pollutant). conc, dep and res have a leading axis of one
    grid per block of particles (blocks run in parallel, so each writes only
    to its own grids; the caller sums them). mass_out[p, k] is the fraction of
    the particle's mass left at output time k (NaN where out is NaN)."""
    n = lat0.shape[0]
    nb = conc.shape[0]
    for b in numba.prange(nb):
        for p in range(b, n, nb):
            for k in range(out.shape[1]):
                out[p, k, 0] = np.nan
                out[p, k, 1] = np.nan
                out[p, k, 2] = np.nan
                mass_out[p, k] = np.nan
            _integrate_particle(
                out[p], t_out, t_rel[p], lat0[p], lon0[p], h0[p],
                lat2d, lon2d, z3d, u3d, v3d, w3d, theta, cosa, sina, mapfac, wind10,
                pblh, ust, wstar, linv, dx_grid,
                turb, dt_max, 1.0,
                True, pp[p], own[p], mass0[p], mass_out[p], src[p], binid[p], conv,
                precip, cbase, ctop, t2m, z0, rcg,
                gridp, level_tops, period_edges, conc[b], dep[b], res[b],
            )


def boundary_layer_fields(pblh, ust, hfx, t2, psfc):
    """(friction velocity, convective velocity w*, 1/Obukhov length) per
    (time, y, x) from WRF UST, HFX (W/m2), T2 (K) and PSFC (Pa)."""
    g, kappa, cp, rd = 9.81, 0.4, 1004.0, 287.05
    t2 = np.maximum(t2, 200.0)
    rho = psfc / (rd * t2)
    us = np.maximum(ust, USTAR_MIN)
    wt = hfx / (rho * cp)  # kinematic heat flux, K m/s (positive upward)
    linv = -kappa * g * wt / (t2 * us ** 3)
    wstar = np.cbrt(np.maximum(g / t2 * wt * np.maximum(pblh, PBL_MIN_HEIGHT), 0.0))
    return us, wstar, linv


# AirParcel class definition
class AirParcel:
    def __init__(self):
        self.lat = np.array([])  # NumPy array for latitude
        self.lon = np.array([])  # NumPy array for longitude
        self.h = np.array([])    # NumPy array for altitude
        self.ix = []  # Grid indices can remain as Python lists
        self.iy = []
        self.iz = []
        self.u1d = None  # 3D wind field (U)
        self.v1d = None  # 3D wind field (V)
        self.w1d = None  # 3D wind field (W)
        self.t=[0]
        # Fast scalar state for the optimised trajectory integrator
        self._lat = 0.0
        self._lon = 0.0
        self._h = 0.0
        self._t = 0.0
        self._ix = 0
        self._iy = 0
        self._iz = 0

    def update(self, new_lat, new_lon, new_h, new_time):
        # "Append" new values by concatenating arrays
        self.lat = np.concatenate((self.lat, [new_lat]))
        self.lon = np.concatenate((self.lon, [new_lon]))
        self.h = np.concatenate((self.h, [new_h]))
        self.t.append(new_time)
        # Keep scalar cache in sync
        self._lat = float(new_lat)
        self._lon = float(new_lon)
        self._h = float(new_h)
        self._t = float(new_time)

def get_closest_idx_xy(lat2d, lon2d, airp):
    """
    Find the nearest x, y grid indices in lat2d and lon2d for the air parcel's current latitude and longitude.
    Uses a windowed search around the previous position for speed, with fallback to full grid.
    """
    lat_val = airp._lat
    lon_val = airp._lon

    ny, nx = lat2d.shape

    # Try windowed search around previous XY index
    if airp.ix:
        prev_ix = airp.ix[-1]
        prev_iy = airp.iy[-1]
        window = 6
        i0 = max(0, prev_ix - window)
        i1 = min(ny, prev_ix + window + 1)
        j0 = max(0, prev_iy - window)
        j1 = min(nx, prev_iy + window + 1)
        sub_lat = lat2d[i0:i1, j0:j1]
        sub_lon = lon2d[i0:i1, j0:j1]
        dis = (sub_lat - lat_val) ** 2 + (sub_lon - lon_val) ** 2
        local_idx = np.unravel_index(np.argmin(dis), dis.shape)
        best_ix = i0 + local_idx[0]
        best_iy = j0 + local_idx[1]
        # If the best match is on the window edge, fall back to full search
        if (local_idx[0] == 0 and i0 > 0) or (local_idx[0] == dis.shape[0] - 1 and i1 < ny) or \
           (local_idx[1] == 0 and j0 > 0) or (local_idx[1] == dis.shape[1] - 1 and j1 < nx):
            dis_full = (lat2d - lat_val) ** 2 + (lon2d - lon_val) ** 2
            idx = np.unravel_index(np.argmin(dis_full), dis_full.shape)
            best_ix, best_iy = idx[0], idx[1]
    else:
        # First call – full grid search
        dis = (lat2d - lat_val) ** 2 + (lon2d - lon_val) ** 2
        idx = np.unravel_index(np.argmin(dis), dis.shape)
        best_ix, best_iy = idx[0], idx[1]

    airp.ix.append(best_ix)
    airp.iy.append(best_iy)
    airp._ix = best_ix
    airp._iy = best_iy

def get_closest_idx_z(z3d, airp,i):
    """
    Find the nearest z (vertical) grid index in z3d for the air parcel's current altitude.
    """
    h0 = airp._h  # Current altitude from scalar cache

    # Ensure that ix and iy are within bounds
    ix = airp._ix
    iy = airp._iy

    # Extract the column of vertical levels at the current ix, iy
    col_z = z3d[i, :, ix, iy]

    # Calculate the difference between the air parcel's altitude and the heights at each vertical level
    dis = np.abs(col_z - h0)

    # Append the closest vertical level (z index)
    closest_z_index = int(np.argmin(dis))

    airp.iz.append(closest_z_index)
    airp._iz = closest_z_index

# Resolve current grid indices for X, Y, and Z
def resolve_curr_xyz(airp, lat2d, lon2d, z3d, i):
    get_closest_idx_xy(lat2d, lon2d, airp)
    get_closest_idx_z(z3d, airp, i)


def lagrange_march(airp, u1d, v1d, w1d, dts):
    # Convert time step from hours to seconds
    dts_seconds = dts * 3600  # Convert hours to seconds
    
    # Displacement in meters (east-west and north-south)
    dx = u1d * dts_seconds
    dy = v1d * dts_seconds
    dz = w1d * dts_seconds

    # Convert displacements to degrees using scalar state
    lat_cur = airp._lat
    dlat = dy * DIS2LAT
    dlon = dx * 180.0 / (R_EARTH * math.sin(math.pi / 2.0 - math.radians(lat_cur)) * math.pi)

    new_lat = round(lat_cur + dlat, 2)
    new_lon = round(airp._lon + dlon, 2)
    new_alt = round(max(airp._h + dz, 0.0), 2)
    new_time = round(airp._t + dts, 2)

    # Update both the legacy arrays and the fast scalar cache
    airp.update(new_lat, new_lon, new_alt, new_time)

# !!!!!!!!!!!!
# Placeholder- integrating particle mass/deposition would happen in this function but 
# using a couple of conditionals to handle whether its an air parcel run or a particle run
#
# We might need more arguments here to allow passing in sizes, masses of particles 
# to support 'particle mode'.
# !!!!!!!!!!!!
def substep_settings(t_span, dt_minutes):
    """(dt_sub in hours, substeps per output step) for a uniformly spaced t_span."""
    dt = np.abs(t_span[1] - t_span[0])  # Time step in hours

    # If dt_minutes is specified, use sub-timestep integration
    if dt_minutes is not None and dt_minutes < 60:
        dt_sub = dt_minutes / 60.0  # Convert minutes to hours
        n_substeps = max(1, int(dt / dt_sub))
    else:
        dt_sub = float(dt)
        n_substeps = 1
    return dt_sub, n_substeps


def interpolate_trajectory(t_span, trajectory, num_points=1000):
    """
    Interpolates the trajectory data over the given time span.
    
    Parameters:
    - t_span: The original time span array.
    - trajectory: The original trajectory array.
    - num_points: The number of points for the interpolated trajectory.
    
    Returns:
    - interpolated_trajectory: The interpolated trajectory array.
    """
    from scipy.interpolate import interp1d

    # Create a new time span for interpolation
    t_new = np.linspace(t_span[0], t_span[-1], num_points)
    
    # Interpolate latitude, longitude, and altitude separately
    lat_interp = interp1d(t_span, trajectory[:, 0], kind='linear')
    lon_interp = interp1d(t_span, trajectory[:, 1], kind='linear')
    alt_interp = interp1d(t_span, trajectory[:, 2], kind='linear')
    
    # Generate the interpolated trajectory
    lat_new = lat_interp(t_new)
    lon_new = lon_interp(t_new)
    alt_new = alt_interp(t_new)
    
    # Combine the interpolated data into a single array
    interpolated_trajectory = np.vstack((lat_new, lon_new, alt_new)).T
    
    return interpolated_trajectory
