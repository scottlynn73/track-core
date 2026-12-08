# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Dr Scott Hamilton
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
# General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License (LICENSE, or <https://www.gnu.org/licenses/agpl-3.0.html>) for details.

"""
Particle Emission Configuration Module

Defines emission sources and their release schedules.
Similar to easy-wrf-trck's input.csv but with more flexibility.

Author: Dr Scott Hamilton
Date: November 6, 2025
"""

import numpy as np
import pandas as pd
from dataclasses import dataclass
from typing import List, Optional, Tuple


@dataclass
class EmissionSource:
    """
    Defines a single emission source for particles.
    
    Attributes:
        lat: Latitude of emission point
        lon: Longitude of emission point
        height: Height above ground level (meters)
        name: Descriptive name for this source
        emission_rate: Number of particles to emit per time interval
        emission_times: List of times (hours) when particles are emitted
        emission_counts: Optional particles per entry of emission_times; when
            set it overrides emission_rate (used for sub-hourly releases, where
            an hour's particles are spread unevenly over several release times)
        height_top: Optional top of a vertical line source (m above ground):
            each release's particles are spread evenly from height to height_top
        mass_rate: Optional pollutant emission rate (mass units per hour) for
            dispersion runs; None uses the run's pollutant emission rate. A
            dict {pollutant index: rate} sets several pollutants
        area: Optional (lat_min, lat_max, lon_min, lon_max): an area source,
            each release's particles placed at random (uniformly) in the box
        group: Optional source group for per-source results (default: name)
        heat_mw: Optional heat release (MW) for buoyant plume rise
        window_hours: Optional hours between this source's releases; each
            release then carries mass_rate x window_hours. None uses the
            run's emission frequency
    """
    lat: float
    lon: float
    height: float
    name: str
    emission_rate: int = 1
    emission_times: List[float] = None
    emission_counts: Optional[List[int]] = None
    height_top: Optional[float] = None
    mass_rate: Optional[object] = None
    area: Optional[Tuple[float, float, float, float]] = None
    group: Optional[str] = None
    heat_mw: Optional[float] = None
    window_hours: Optional[float] = None
    
    def __post_init__(self):
        """Initialize default emission times if not provided."""
        if self.emission_times is None:
            # Default: emit once at the beginning
            self.emission_times = [0.0]

    def counts(self) -> List[int]:
        """Particles released at each entry of emission_times."""
        if self.emission_counts is not None:
            return list(self.emission_counts)
        return [self.emission_rate] * len(self.emission_times)


class EmissionSchedule:
    """
    Manages multiple emission sources and generates particle release schedule.
    """
    
    def __init__(self, sources: List[EmissionSource] = None):
        """
        Initialize emission schedule.
        
        Args:
            sources: List of EmissionSource objects
        """
        self.sources = sources if sources is not None else []
    
    def add_source(self, source: EmissionSource):
        """Add a new emission source."""
        self.sources.append(source)
    
    def generate_particles(self) -> pd.DataFrame:
        """
        Generate complete particle list with emission times and locations.
        
        Returns:
            DataFrame with columns: particle_id, lat, lon, height, emission_time, source_name
        """
        particles = []
        particle_id = 0
        # Area sources: fixed seed so a run is reproducible.
        rng = np.random.default_rng(12345)
        
        for source in self.sources:
            line = source.height_top is not None and source.height_top > source.height
            group = source.group or source.name
            for emission_time, count in zip(source.emission_times, source.counts()):
                if source.area is not None:
                    la0, la1, lo0, lo1 = source.area
                    lats = min(la0, la1) + abs(la1 - la0) * rng.random(count)
                    lons = min(lo0, lo1) + abs(lo1 - lo0) * rng.random(count)
                for k in range(count):
                    height = source.height
                    if line:
                        height = source.height + (source.height_top - source.height) * (k + 0.5) / count
                    particles.append({
                        'particle_id': particle_id,
                        'lat': source.lat if source.area is None else float(lats[k]),
                        'lon': source.lon if source.area is None else float(lons[k]),
                        'height': height,
                        'emission_time': emission_time,
                        'source_name': source.name,
                        'group': group,
                    })
                    particle_id += 1
        
        return pd.DataFrame(particles)
    
    def get_total_particles(self) -> int:
        """Calculate total number of particles to be emitted."""
        total = 0
        for source in self.sources:
            total += sum(source.counts())
        return total
    
    def summary(self) -> str:
        """Generate summary string of emission schedule."""
        lines = [f"Emission Schedule Summary:"]
        lines.append(f"  Total sources: {len(self.sources)}")
        lines.append(f"  Total particles: {self.get_total_particles()}")
        lines.append("")
        
        for i, source in enumerate(self.sources, 1):
            lines.append(f"  Source {i}: {source.name}")
            lines.append(f"    Location: ({source.lat:.2f}°N, {source.lon:.2f}°E)")
            lines.append(f"    Height: {source.height}m")
            lines.append(f"    Emission rate: {source.emission_rate} particles/timestep")
            lines.append(f"    Emission times: {len(source.emission_times)} timesteps")
            lines.append(f"    Total from source: {sum(source.counts())} particles")
            lines.append("")
        
        return "\n".join(lines)


# ----------------------------------------------
# Grid of sources
# ----------------------------------------------

def create_custom_grid_emissions(
    lat_range: Tuple[float, float],
    lon_range: Tuple[float, float],
    grid_size: int = 10,
    height: float = 100,
    particles_per_point: int = 3,
    emission_frequency_hours: int = 4
) -> EmissionSchedule:
    """
    Create a regular grid of emission sources over a specified region.
    
    Args:
        lat_range: (min_lat, max_lat) tuple
        lon_range: (min_lon, max_lon) tuple
        grid_size: Number of points in each direction (total = grid_size^2)
        height: Emission height in meters
        particles_per_point: Particles emitted from each grid point
        emission_frequency_hours: Emit particles every N hours
    
    Returns:
        EmissionSchedule with grid pattern
    """
    lats = np.linspace(lat_range[0], lat_range[1], grid_size)
    lons = np.linspace(lon_range[0], lon_range[1], grid_size)
    
    lat_grid, lon_grid = np.meshgrid(lats, lons)
    
    emission_times = list(np.arange(0, 24, emission_frequency_hours))
    
    schedule = EmissionSchedule()
    
    for i, (lat, lon) in enumerate(zip(lat_grid.flatten(), lon_grid.flatten())):
        source = EmissionSource(
            lat=lat,
            lon=lon,
            height=height,
            name=f"Grid_Point_{i+1}",
            emission_rate=particles_per_point,
            emission_times=emission_times
        )
        schedule.add_source(source)
    
    return schedule
