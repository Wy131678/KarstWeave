"""Regular 3-D lithology volumes and edge-wise material integration.

Axes are x, y, z in that order.  ``codes[i,j,k]`` labels the voxel
``origin + (i,j,k)*spacing`` through ``origin + (i+1,j+1,k+1)*spacing``.
The file describes geology, not an observed conduit network.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np


def resolve_path(name: str) -> Path:
    path = Path(name).expanduser()
    if path.is_absolute():
        return path
    local = Path(__file__).resolve().parent / path
    return local if local.exists() else Path.cwd() / path


@lru_cache(maxsize=3)
def _read(path: str, stamp: int):
    with np.load(path, allow_pickle=False) as archive:
        missing = {'codes', 'origin_m', 'spacing_m'} - set(archive.files)
        if missing:
            raise ValueError(f'The lithology grid is missing these fields: {", ".join(sorted(missing))}')
        codes = np.asarray(archive['codes'])
        origin = np.asarray(archive['origin_m'], dtype=float)
        spacing = np.asarray(archive['spacing_m'], dtype=float)
        world_origin = (np.asarray(archive['world_origin_m'], dtype=float)
                        if 'world_origin_m' in archive else None)
    if codes.ndim != 3 or not np.issubdtype(codes.dtype, np.integer):
        raise ValueError('codes must be a three-dimensional integer array with axes ordered x, y, z.')
    if origin.shape != (3,) or spacing.shape != (3,) or np.any(spacing <= 0):
        raise ValueError('origin_m and spacing_m must each contain three values. Voxel sizes must be positive.')
    if not np.all(np.isfinite(origin)) or not np.all(np.isfinite(spacing)):
        raise ValueError('Lithology grid coordinates and voxel sizes must be finite.')
    codes.setflags(write=False)
    return codes, origin, spacing, world_origin


def load_volume(spec, extent_m):
    name = str(spec.get('path', '')).strip()
    if not name:
        return None
    path = resolve_path(name)
    if not path.is_file() or path.suffix.lower() != '.npz':
        raise ValueError(f'The lithology grid must be an existing .npz file: {path}')
    codes, origin, spacing, world_origin = _read(str(path.resolve()), path.stat().st_mtime_ns)
    bounds = origin + spacing * np.asarray(codes.shape)
    extent = np.asarray(extent_m, dtype=float)
    if np.any(origin > 1e-7) or np.any(bounds < extent - 1e-7):
        raise ValueError(f'The lithology grid does not cover the domain from 0 to {extent.tolist()} m. '
                         f'The grid extends from {origin.tolist()} to {bounds.tolist()} m.')
    rules = spec.get('units', {})
    if not isinstance(rules, dict):
        raise ValueError('Lithology unit rules (units) must be a JSON object.')
    present = set(map(int, np.unique(codes)))
    missing = present - set(map(int, rules))
    if missing:
        raise ValueError(f'The unit rules do not define lithology codes {sorted(missing)}.')
    for code in present:
        rule = rules[str(code)]
        if not isinstance(rule.get('karstifiable'), bool):
            raise ValueError(f'karstifiable must be true or false for unit {code}.')
        if rule['karstifiable']:
            for field in ('hydraulic_factor', 'dissolution_factor',
                          'initial_radius_factor', 'route_cost_factor'):
                value = float(rule.get(field, 1.0))
                if not np.isfinite(value) or value <= 0:
                    raise ValueError(f'{field} must be positive for unit {code}.')
    return dict(path=path, codes=codes, origin=origin, spacing=spacing,
                world_origin=world_origin, units=rules, present=present)


def lookup_codes(volume, points):
    points = np.asarray(points, dtype=float)
    indices = np.floor((points - volume['origin']) / volume['spacing']).astype(int)
    indices = np.clip(indices, 0, np.asarray(volume['codes'].shape) - 1)
    return volume['codes'][indices[..., 0], indices[..., 1], indices[..., 2]]


def edge_materials(volume, xyz, pair, chord, chunk_size=16000):
    """Integrate material effects over each candidate segment.

    Midpoint quadrature uses at least four samples per smallest voxel width.
    Non-karstifiable voxels remove an edge.  Hydraulic multipliers enter as
    series resistance; reaction multipliers enter through the integral of k ds.
    """
    n = len(pair)
    allowed = np.ones(n, dtype=bool)
    hydraulic = np.ones(n)
    dissolution = np.ones(n)
    radius = np.ones(n)
    route = np.ones(n)
    dominant = np.full(n, -1, dtype=np.int32)
    node_codes = lookup_codes(volume, xyz).astype(np.int32)
    good_nodes = np.isin(node_codes,
                        [int(k) for k, v in volume['units'].items() if v['karstifiable']])
    allowed &= good_nodes[pair[:, 0]] & good_nodes[pair[:, 1]]
    width = float(np.min(volume['spacing']))
    # Batches avoid a large edges x quadrature-points x xyz allocation.
    for start in range(0, n, chunk_size):
        stop = min(start + chunk_size, n)
        m = stop - start
        samples = max(1, int(np.ceil(float(np.max(chord[start:stop])) / (width / 4))))
        fractions = (np.arange(samples, dtype=float) + .5) / samples
        left = xyz[pair[start:stop, 0]]
        delta = xyz[pair[start:stop, 1]] - left
        positions = left[:, None, :] + fractions[None, :, None] * delta[:, None, :]
        codes = lookup_codes(volume, positions)
        flat = codes.ravel()
        good = np.zeros(flat.shape, dtype=bool)
        resistance = np.zeros(flat.shape)
        reaction = np.zeros(flat.shape)
        log_radius = np.zeros(flat.shape)
        travel = np.zeros(flat.shape)
        for key, rule in volume['units'].items():
            where = flat == int(key)
            if not np.any(where):
                continue
            if rule['karstifiable']:
                good[where] = True
                resistance[where] = 1.0 / float(rule.get('hydraulic_factor', 1))
                reaction[where] = float(rule.get('dissolution_factor', 1))
                log_radius[where] = np.log(float(rule.get('initial_radius_factor', 1)))
                travel[where] = float(rule.get('route_cost_factor', 1))
        good = good.reshape(m, samples)
        allowed[start:stop] &= np.all(good, axis=1)
        hydraulic[start:stop] = 1 / np.maximum(resistance.reshape(m, samples).mean(axis=1), 1e-30)
        dissolution[start:stop] = reaction.reshape(m, samples).mean(axis=1)
        radius[start:stop] = np.exp(log_radius.reshape(m, samples).mean(axis=1))
        route[start:stop] = travel.reshape(m, samples).mean(axis=1)
        midpoint_codes = codes[:, samples // 2]
        dominant[start:stop] = midpoint_codes
    return dict(allowed=allowed, hydraulic=hydraulic, dissolution=dissolution,
                radius=radius, route=route, edge_code=dominant, node_code=node_codes)
