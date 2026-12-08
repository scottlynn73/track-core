# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""
Particle Flow Calculator Module

Calculates trajectories for multiple particles using existing trajectory_utils.
Pre-calculates all particle paths and stores them as arrays.

Based on easy-wrf-trck approach but using our superior tri-linear interpolation.

Author: Dr Scott Hamilton
Date: November 6, 2025
"""

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from typing import List, Optional, Tuple
import time
import os
import threading

from .trajectory_utils import (
    AirParcel,
    boundary_layer_fields,
    PP_DIAM,
    PP_VD_MODE,
    _dispersion_batch_kernel,
    _trajectory_batch_kernel,
)
from .particle_emission import EmissionSchedule


# ---------------------------------------------------------------------------
# WRF array cache
# ---------------------------------------------------------------------------
# Reading U/V/W/PH/PHB from a multi-GB wrfout file takes ~1 s warm and several
# seconds cold, on every run. Keep the most recently used file's arrays in
# memory (~0.5 GB for the Middle East d01 file), shared by every run in the process
# in the process. Keyed on path + mtime + size so a replaced file is re-read.
# The arrays are made read-only because they are shared.
_WRF_CACHE_LOCK = threading.Lock()
_WRF_CACHE: dict = {}

# Numba's default (workqueue) threading layer must not run two parallel
# kernels at once, so concurrent runs take turns on the batch kernel.
_BATCH_KERNEL_LOCK = threading.Lock()


def _wind10(m: dict) -> np.ndarray:
    """WRF's 10 m wind as one (2, time, y, x) array for the kernels, or an empty array when the
    meteorology has none (engine change)."""
    if 'u10' in m and 'v10' in m:
        if '_wind10' not in m:
            m['_wind10'] = np.ascontiguousarray(np.stack([m['u10'], m['v10']]), dtype=np.float64)
        return m['_wind10']
    return np.zeros((0, 1, 1, 1))


def _wrf_times(ncfile) -> list:
    if 'Times' not in ncfile.variables:
        return []
    return [bytes(np.asarray(t)).decode('ascii', 'ignore').strip('\x00 ') for t in ncfile.variables['Times'][:]]


def _parse_wrf_time(text: str):
    from datetime import datetime
    for fmt in ("%Y-%m-%d_%H:%M:%S", "%Y-%m-%d %H:%M:%S"):
        try:
            return datetime.strptime(text, fmt)
        except ValueError:
            pass
    return None


def wrf_file_plan(wrf_files) -> Tuple[list, list, list]:
    """For consecutive WRF files: (files, time slices to keep from each, the
    WRF times kept). Files are put in time order; a time repeated at the start
    of the next file is dropped. The kept times must be hourly without gaps."""
    files = [wrf_files] if isinstance(wrf_files, str) else list(wrf_files)
    if not files:
        raise ValueError("Select a WRF file.")
    info = []
    for f in files:
        with Dataset(f, 'r') as nc:
            times = _wrf_times(nc)
            nt = nc.variables['U'].shape[0]
            shape = nc.variables['XLAT'].shape[1:]
            corner = (float(nc.variables['XLAT'][0, 0, 0]), float(nc.variables['XLONG'][0, 0, 0]))
        info.append((f, times, nt, shape, corner))
    if len(info) > 1:
        if any(not i[1] for i in info):
            raise ValueError("Combining WRF files needs their Times variable.")
        info.sort(key=lambda i: i[1][0])
        if any(i[3] != info[0][3] or abs(i[4][0] - info[0][4][0]) > 1e-3 or abs(i[4][1] - info[0][4][1]) > 1e-3
               for i in info):
            raise ValueError("The selected WRF files are on different grids (domains).")
    kept_files, slices, times = [], [], []
    for f, ft, nt, _, _ in info:
        start = 0
        if times and ft and ft[0] <= times[-1]:
            # Overlap: keep only times after the last one already used.
            while start < nt and ft[start] <= times[-1]:
                start += 1
        if start >= nt:
            continue
        kept_files.append(f)
        slices.append(slice(start, nt))
        times.extend(ft[start:nt] if ft else [str(k) for k in range(start, nt)])
    parsed = [_parse_wrf_time(t) for t in times]
    if len(kept_files) > 1 and all(parsed):
        steps = {(b - a).total_seconds() for a, b in zip(parsed, parsed[1:])}
        if steps != {3600.0}:
            raise ValueError("The selected WRF files must follow on hourly without gaps.")
    return kept_files, slices, times


def _read_wrf_arrays(wrf_files) -> dict:
    files, slices, times = wrf_file_plan(wrf_files)
    nt = len(times)
    arrays: dict = {}
    off = 0
    for f, keep in zip(files, slices):
        ft = keep.stop - keep.start
        ncfile = Dataset(f, 'r')
        try:
            v = ncfile.variables
            if off == 0:
                arrays.update({
                    'lat2d': v['XLAT'][0, :, :],
                    'lon2d': v['XLONG'][0, :, :],
                    'HGT': v['HGT'][0, :, :],
                })
                shape2 = arrays['HGT'].shape

                def static(name, default):
                    if name in v:
                        return np.asarray(np.ma.getdata(v[name][:1]), dtype=np.float64)
                    print(f"Warning: {os.path.basename(f)} has no {name}; using {default}.")
                    return np.full((1,) + shape2, float(default))

                # Grid-relative -> earth-relative wind rotation, and map scale factor.
                arrays['cosa'] = static('COSALPHA', 1.0)
                arrays['sina'] = static('SINALPHA', 0.0)
                arrays['mapfac'] = static('MAPFAC_M', 1.0)
                arrays['dx'] = float(getattr(ncfile, 'DX'))
            shape2 = arrays['HGT'].shape

            def field(name, default):
                # 2-D surface field for every time, or a constant if the file lacks it.
                if name in v:
                    return np.asarray(np.ma.getdata(v[name][keep]), dtype=np.float64)
                print(f"Warning: {os.path.basename(f)} has no {name}; using {default}.")
                return np.full((ft,) + shape2, float(default))

            part = {
                # 3D height (geopotential)
                'z3d': (v['PH'][keep] + v['PHB'][keep]) / 9.81,
                'u': v['U'][keep],
                'v': v['V'][keep],
                'w': v['W'][keep],
                # Potential temperature (K) on mass levels, for mixing above the boundary layer.
                'theta': v['T'][keep] + np.float32(300.0),
            }
            # Boundary-layer inputs for the turbulence (see trajectory_utils).
            pblh = field('PBLH', 1000.0)
            ust, wstar, linv = boundary_layer_fields(
                pblh, field('UST', 0.3), field('HFX', 0.0), field('T2', 288.0), field('PSFC', 101325.0),
            )
            part.update(pblh=pblh, ust=ust, wstar=wstar, linv=linv)
            if 'U10' in v and 'V10' in v:
                # 10 m wind (grid-relative, mass points), used below the lowest level (engine change)
                part.update(u10=np.asarray(np.ma.getdata(v['U10'][keep]), dtype=np.float64),
                            v10=np.asarray(np.ma.getdata(v['V10'][keep]), dtype=np.float64))
        finally:
            ncfile.close()
        for key, arr in part.items():
            arr = np.ma.getdata(arr)
            if key not in arrays:
                arrays[key] = np.empty((nt,) + arr.shape[1:], dtype=arr.dtype)
            arrays[key][off:off + ft] = arr
        off += ft
    for key, arr in list(arrays.items()):
        if isinstance(arr, np.ndarray):
            # Plain contiguous ndarrays: exactly what the Numba kernel was given
            # before (np.ascontiguousarray of the masked arrays' data), done once.
            arr = np.ascontiguousarray(np.ma.getdata(arr))
            arr.flags.writeable = False
            arrays[key] = arr
    arrays['files'] = files
    arrays['file_slices'] = slices
    arrays['times'] = times
    arrays['start_time'] = times[0] if times else ''
    return arrays


def load_wrf_arrays(wrf_files) -> dict:
    """Return the WRF arrays for one file or a list of consecutive files (read
    as one record), from the in-memory cache when current."""
    files = [wrf_files] if isinstance(wrf_files, str) else list(wrf_files)
    key = []
    for f in files:
        st = os.stat(f)
        key.append((os.path.realpath(f), st.st_mtime_ns, st.st_size))
    key = tuple(sorted(key))
    with _WRF_CACHE_LOCK:
        cached = _WRF_CACHE.get(key)
        if cached is not None:
            return cached
        # Drop the old file before reading the new one, to cap memory at one file set.
        _WRF_CACHE.clear()
        arrays = _read_wrf_arrays(files)
        _WRF_CACHE[key] = arrays
        return arrays


class ParticleFlowCalculator:
    """
    Calculates trajectories for multiple particles with efficient storage.
    
    Uses pre-calculation approach: compute all trajectories first, then animate.
    This matches the proven easy-wrf-trck architecture.
    """
    
    def __init__(
        self,
        wrf_file,
        t_span: np.ndarray,
        noise_scale: float = 1.0,
        dt_minutes: int = 60
    ):
        """
        Initialize calculator with WRF data and time span.
        
        Args:
            wrf_file: path to a WRF NetCDF file, or a list of consecutive
                files read as one record
            t_span: Time points for trajectory calculation (hours)
            noise_scale: turbulence multiplier (1 = HYSPLIT-style turbulence from
                the WRF boundary layer, 0 = none: pure trajectories)
            dt_minutes: maximum integration time step in minutes; steps are
                shortened automatically so no step crosses more than 0.75 grid cells
        """
        self.wrf_file = wrf_file
        self.t_span = t_span
        self.noise_scale = noise_scale
        self.dt_minutes = dt_minutes
        
        # Load WRF data (cached in memory across runs; see load_wrf_arrays)
        print(f"Loading WRF data from {wrf_file}...")
        t0 = time.time()
        arrays = load_wrf_arrays(wrf_file)

        # 2D grids
        self.lat2d = arrays['lat2d']
        self.lon2d = arrays['lon2d']
        self.HGT = arrays['HGT']

        # 3D height (geopotential)
        self.z3d = arrays['z3d']

        # Initialize AirParcel with wind fields
        self.airp = AirParcel()
        self.airp.u1d = arrays['u']
        self.airp.v1d = arrays['v']
        self.airp.w1d = arrays['w']
        self.met = arrays

        n_wrf_times = self.airp.u1d.shape[0]
        if len(t_span) > n_wrf_times:
            names = ", ".join(os.path.basename(f) for f in arrays['files'])
            raise ValueError(
                f"Requested {len(t_span)} hours but {names} "
                f"only {'has' if len(arrays['files']) == 1 else 'have'} {n_wrf_times} time steps."
            )
        print(f"WRF data loaded in {time.time() - t0:.2f} s. Grid size: {self.lat2d.shape}")
    
    def calculate_single_particle(
        self,
        particle_info: dict,
        mode: str = 'forward'
    ) -> np.ndarray:
        """
        Calculate trajectory for a single particle.
        
        Args:
            particle_info: Dict with keys: lat, lon, height, emission_time
            mode: 'forward' or 'backward' (a back trajectory arriving at the
                point at emission_time; see _integrate)
        
        Returns:
            Trajectory array with shape (n_timesteps, 3) containing [lat, lon, height]
        """
        one = pd.DataFrame([particle_info])
        return self._integrate(one, mode=mode)[0]

    def _integrate(self, particles_df: pd.DataFrame, progress=None, mode: str = 'forward') -> np.ndarray:
        """Run the parallel kernel for every row of particles_df (lat, lon, height, emission_time).

        mode 'backward' runs back trajectories: each particle is at its point
        at emission_time (its arrival) and is followed back to the start of
        t_span. Rows stay in t_span order (earliest first), so a back
        trajectory has positions up to its arrival and NaN after it.

        The particles are integrated in chunks so progress can be reported:
        progress(done, total) is called after each chunk (and progress(0, total,
        waiting=True) while another run holds the kernel). Each chunk takes every
        n-th particle, so chunks mix sources and release times and take about
        the same time.
        """
        m = self.met
        lat0 = particles_df['lat'].to_numpy(dtype=np.float64)
        lon0 = particles_df['lon'].to_numpy(dtype=np.float64)
        h0 = particles_df['height'].to_numpy(dtype=np.float64)
        t_rel = particles_df['emission_time'].to_numpy(dtype=np.float64)
        n = len(particles_df)
        if mode not in ('forward', 'backward'):
            raise ValueError(f"Unknown trajectory mode {mode!r}: use 'forward' or 'backward'.")
        sgn = -1.0 if mode == 'backward' else 1.0
        t_out = np.asarray(self.t_span, dtype=np.float64)
        if sgn < 0:
            t_out = np.ascontiguousarray(t_out[::-1])   # the kernel walks t_out in integration order
        out = np.empty((n, len(self.t_span), 3))
        n_chunks = max(1, min(50, n // 500)) if progress is not None else 1

        if not _BATCH_KERNEL_LOCK.acquire(blocking=False):
            if progress is not None:
                progress(0, n, waiting=True)
            _BATCH_KERNEL_LOCK.acquire()
        try:
            done = 0
            for c in range(n_chunks):
                idx = np.arange(c, n, n_chunks)
                chunk = np.empty((len(idx), len(self.t_span), 3))
                _trajectory_batch_kernel(
                    lat0[idx], lon0[idx], h0[idx], t_rel[idx], t_out,
                    m['lat2d'], m['lon2d'], m['z3d'], m['u'], m['v'], m['w'], m['theta'],
                    m['cosa'], m['sina'], m['mapfac'], _wind10(m),
                    m['pblh'], m['ust'], m['wstar'], m['linv'], float(m['dx']),
                    float(self.noise_scale), float(self.dt_minutes) * 60.0, sgn, chunk,
                )
                out[idx] = chunk
                done += len(idx)
                if progress is not None:
                    progress(done, n)
        finally:
            _BATCH_KERNEL_LOCK.release()
        if sgn < 0:
            out = np.ascontiguousarray(out[:, ::-1, :])
        return out
    
    def calculate_dispersion(self, ps, conv: np.ndarray, grid, nres: int = 0, progress=None,
                             grids=None, rcg=None):
        """Dispersion-mode integration (see dispersion.py): like _integrate, and
        the particles of ``ps`` (a ParticleSet) carry mass into the
        concentration and deposition grids of ``grid`` (a ConcentrationGrid),
        kept per pollutant and source group; with nres > 0 the deposits of
        particles also go to a ground reservoir per particle kind (nres kinds,
        for resuspension). ``grids`` continues accumulating into the grids of an
        earlier call (its return value's last item). Returns (trajectories,
        mass_fraction, conc_sum, dep_sum, res_sum, lats, lons, level_tops,
        period_edges, grids); the sums are raw kernel totals (see
        dispersion.finish). ``rcg`` is the gas surface resistance per
        (pollutant, time, y, x) from dispersion.gas_resistance_fields, needed
        when a gas uses the resistance method."""
        from .dispersion import accumulation_grids, dispersion_met

        m = self.met
        dm = dispersion_met(m)
        npol = ps.pp.shape[1]
        if grids is None:
            grids = accumulation_grids(grid, float(self.t_span[-1]), npol, len(ps.groups), nres)
        gridp, tops, edges, conc, dep, res, (lats, lons) = grids
        df = ps.df
        lat0 = df['lat'].to_numpy(dtype=np.float64)
        lon0 = df['lon'].to_numpy(dtype=np.float64)
        h0 = df['height'].to_numpy(dtype=np.float64)
        t_rel = df['emission_time'].to_numpy(dtype=np.float64)
        n = len(df)
        t_out = np.asarray(self.t_span, dtype=np.float64)
        out = np.empty((n, len(self.t_span), 3))
        mass_out = np.empty((n, len(self.t_span)))
        n_chunks = max(1, min(50, n // 500)) if progress is not None else 1
        conv = np.ascontiguousarray(conv, dtype=np.float64).reshape(-1, 4)
        gas_res = (ps.pp[:, :, PP_VD_MODE] == 3) & (ps.pp[:, :, PP_DIAM] <= 0)
        if rcg is None:
            if gas_res.any():
                raise ValueError("Gas resistance dry deposition needs rcg (dispersion.gas_resistance_fields).")
            rcg = np.zeros((1, 1, 1, 1))
        rcg = np.ascontiguousarray(rcg, dtype=np.float64)

        if not _BATCH_KERNEL_LOCK.acquire(blocking=False):
            if progress is not None:
                progress(0, n, waiting=True)
            _BATCH_KERNEL_LOCK.acquire()
        try:
            done = 0
            for c in range(n_chunks):
                idx = np.arange(c, n, n_chunks)
                chunk = np.empty((len(idx), len(self.t_span), 3))
                chunk_mass = np.empty((len(idx), len(self.t_span)))
                _dispersion_batch_kernel(
                    lat0[idx], lon0[idx], h0[idx], t_rel[idx], t_out,
                    m['lat2d'], m['lon2d'], m['z3d'], m['u'], m['v'], m['w'], m['theta'],
                    m['cosa'], m['sina'], m['mapfac'], _wind10(m),
                    m['pblh'], m['ust'], m['wstar'], m['linv'], float(m['dx']),
                    float(self.noise_scale), float(self.dt_minutes) * 60.0,
                    np.ascontiguousarray(ps.pp[idx]), np.ascontiguousarray(ps.own[idx]),
                    np.ascontiguousarray(ps.mass0[idx]), np.ascontiguousarray(ps.src[idx]),
                    np.ascontiguousarray(ps.binid[idx]), conv,
                    dm['precip'], dm['cbase'], dm['ctop'], dm['t2'], dm['z0'], rcg,
                    gridp, tops, edges, conc, dep, res,
                    chunk, chunk_mass,
                )
                out[idx] = chunk
                mass_out[idx] = chunk_mass
                done += len(idx)
                if progress is not None:
                    progress(done, n)
        finally:
            _BATCH_KERNEL_LOCK.release()
        return (out, mass_out, conc.sum(axis=0), dep.sum(axis=0), res.sum(axis=0),
                lats, lons, tops, edges, grids)
    
    def calculate_all_particles(
        self,
        emission_schedule: EmissionSchedule,
        mode: str = 'forward',
        use_multiprocessing: bool = True,
        n_processes: int = None,
        progress=None,
        particles_df: Optional[pd.DataFrame] = None,
    ) -> Tuple[np.ndarray, pd.DataFrame]:
        """
        Calculate trajectories for all particles in emission schedule.
        
        All particles are integrated in one parallel Numba kernel.
        
        Args:
            emission_schedule: EmissionSchedule defining particle sources
            mode: 'forward', or 'backward' for back trajectories: each particle
                arrives at its point at its emission time (see _integrate)
            use_multiprocessing: kept for compatibility; the kernel is always parallel
            n_processes: kept for compatibility (Numba uses all cores)
            progress: optional callable(done, total, waiting=False), see _integrate
            particles_df: the particles to integrate, if already generated from
                emission_schedule (e.g. with plume rise applied)
        
        Returns:
            Tuple of:
                - trajectories: np.ndarray with shape (n_particles, n_timesteps, 3)
                - particle_info: pd.DataFrame with particle metadata
        """
        # Generate particle list
        if particles_df is None:
            particles_df = emission_schedule.generate_particles()
        n_particles = len(particles_df)
        n_timesteps = len(self.t_span)
        
        print(f"\nCalculating trajectories for {n_particles} particles...")
        print(f"Time span: {self.t_span[0]:.1f} to {self.t_span[-1]:.1f} hours ({n_timesteps} steps)")
        print(f"Noise scale: {self.noise_scale}")
        print(f"Mode: {mode}")
        
        start_time = time.time()
        
        # One parallel Numba loop over every particle (see trajectory_utils).
        print(f"Using parallel Numba kernel ({n_particles} particles)...")
        trajectories = self._integrate(particles_df, progress=progress, mode=mode)
        
        elapsed = time.time() - start_time
        print(f"\nTrajectory calculation complete!")
        print(f"  Total time: {elapsed:.2f} seconds")
        print(f"  Time per particle: {elapsed/n_particles:.3f} seconds")
        print(f"  Trajectories shape: {trajectories.shape}")
        
        return trajectories, particles_df
    
    def save_trajectories(
        self,
        trajectories: np.ndarray,
        particles_df: pd.DataFrame,
        output_file: str
    ):
        """
        Save trajectories to an .npz file.
        
        Uses numpy's compressed format for efficiency.
        
        Args:
            trajectories: Trajectory array [n_particles, n_timesteps, 3]
            particles_df: Particle metadata
            output_file: Output file path (.npz format)
        """
        print(f"\nSaving trajectories to {output_file}...")
        
        np.savez_compressed(
            output_file,
            trajectories=trajectories,
            t_span=self.t_span,
            particle_ids=particles_df['particle_id'].values,
            particle_lats=particles_df['lat'].values,
            particle_lons=particles_df['lon'].values,
            particle_heights=particles_df['height'].values,
            emission_times=particles_df['emission_time'].values,
            source_names=particles_df['source_name'].values
        )
        
        file_size = os.path.getsize(output_file) / (1024 * 1024)  # MB
        print(f"  File size: {file_size:.2f} MB")
        print(f"  Saved successfully!")
    
    @staticmethod
    def load_trajectories(input_file: str) -> Tuple[np.ndarray, np.ndarray, pd.DataFrame]:
        """
        Load previously calculated trajectories.
        
        Args:
            input_file: Path to .npz file
        
        Returns:
            Tuple of (trajectories, t_span, particles_df)
        """
        print(f"Loading trajectories from {input_file}...")
        
        data = np.load(input_file, allow_pickle=True)
        
        trajectories = data['trajectories']
        t_span = data['t_span']
        
        # Reconstruct particle dataframe
        particles_df = pd.DataFrame({
            'particle_id': data['particle_ids'],
            'lat': data['particle_lats'],
            'lon': data['particle_lons'],
            'height': data['particle_heights'],
            'emission_time': data['emission_times'],
            'source_name': data['source_names']
        })
        
        print(f"  Loaded {len(particles_df)} particles")
        print(f"  Trajectories shape: {trajectories.shape}")
        
        return trajectories, t_span, particles_df
