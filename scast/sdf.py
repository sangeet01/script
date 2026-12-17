"""Analytic signed distance functions for all scast primitives.

Every primitive is an SDF: negative inside, zero on the surface, positive
outside. These SDFs are used in two ways:

  1. Live mode (Windows / macOS ARM): wrapped in an IBoundedImplicit
     subclass, voxelized by PicoGK's narrow-band SDF renderer.
  2. Offline preview (any platform): sampled on a coarse numpy grid and
     rendered with matplotlib.

All SDFs are written with numpy operations so they work on both scalars
and arrays (the offline preview passes meshgrids).
"""
from __future__ import annotations

import math
from typing import Callable

import numpy as np


# ----------------------------------------------------------------------
# Basic primitives (numpy-safe: work on scalars and arrays alike)
# ----------------------------------------------------------------------

def sdf_cylinder(x, y, z, *, r=10.0, h=100.0, center=(0, 0, 0)):
    """Cylinder along Z, centered at `center`. Capped (not infinite)."""
    cx, cy, cz = center
    dx, dy, dz = x - cx, y - cy, z - cz
    radial = np.sqrt(dx*dx + dy*dy)
    half_h = h / 2.0
    d_radial = radial - r
    d_height = np.abs(dz) - half_h
    outside = np.sqrt(np.maximum(d_radial, 0)**2
                      + np.maximum(d_height, 0)**2)
    inside = np.minimum(np.maximum(d_radial, d_height), 0)
    return outside + inside


def sdf_sphere(x, y, z, *, r=10.0, center=(0, 0, 0)):
    cx, cy, cz = center
    return np.sqrt((x-cx)**2 + (y-cy)**2 + (z-cz)**2) - r


def sdf_box(x, y, z, *, w=10.0, d=10.0, h=10.0, center=(0, 0, 0)):
    """Axis-aligned box centered at `center` (width X, depth Y, height Z)."""
    cx, cy, cz = center
    qx = np.abs(x - cx) - w / 2
    qy = np.abs(y - cy) - d / 2
    qz = np.abs(z - cz) - h / 2
    outside = np.sqrt(np.maximum(qx, 0)**2
                      + np.maximum(qy, 0)**2
                      + np.maximum(qz, 0)**2)
    inside = np.minimum(np.maximum(qx, np.maximum(qy, qz)), 0)
    return outside + inside


def sdf_pipe(x, y, z, *, r_inner=5.0, r_outer=8.0, h=100.0, center=(0, 0, 0)):
    """Hollow cylinder (pipe) along Z. Wall between r_inner and r_outer."""
    cx, cy, cz = center
    dx, dy, dz = x - cx, y - cy, z - cz
    radial = np.sqrt(dx*dx + dy*dy)
    mid_r = (r_inner + r_outer) / 2
    half_t = (r_outer - r_inner) / 2
    d_radial = np.abs(radial - mid_r) - half_t
    d_height = np.abs(dz) - h / 2
    outside = np.sqrt(np.maximum(d_radial, 0)**2
                      + np.maximum(d_height, 0)**2)
    inside = np.minimum(np.maximum(d_radial, d_height), 0)
    return outside + inside


def sdf_ring(x, y, z, *, ring_r=50.0, tube_r=5.0, center=(0, 0, 0)):
    """Torus in the XY plane centered at `center`."""
    cx, cy, cz = center
    dx, dy, dz = x - cx, y - cy, z - cz
    q = np.sqrt(dx*dx + dy*dy) - ring_r
    return np.sqrt(q*q + dz*dz) - tube_r


def sdf_cone(x, y, z, *, r_start=10.0, r_end=2.0, h=50.0, center=(0, 0, 0)):
    """Truncated cone along Z. Radius interpolates from r_start (bottom)
    to r_end (top)."""
    cx, cy, cz = center
    dz = z - cz
    t = (dz + h / 2) / h
    t = np.clip(t, 0.0, 1.0)
    r_at = r_start + (r_end - r_start) * t
    radial = np.sqrt((x-cx)**2 + (y-cy)**2)
    d_radial = radial - r_at
    d_height = np.abs(dz) - h / 2
    outside = np.sqrt(np.maximum(d_radial, 0)**2
                      + np.maximum(d_height, 0)**2)
    inside = np.minimum(np.maximum(d_radial, d_height), 0)
    return outside + inside


# ----------------------------------------------------------------------
# TPMS (Triply-Periodic Minimal Surfaces) -- approximate SDFs
# ----------------------------------------------------------------------

def _gyroid_value(x, y, z):
    return (np.sin(x) * np.cos(y)
            + np.sin(y) * np.cos(z)
            + np.sin(z) * np.cos(x))


def _schwarz_p_value(x, y, z):
    return np.cos(x) + np.cos(y) + np.cos(z)


def _schwarz_d_value(x, y, z):
    sx, cx_ = np.sin(x), np.cos(x)
    sy, cy_ = np.sin(y), np.cos(y)
    sz, cz_ = np.sin(z), np.cos(z)
    return (sx * sy * sz + sx * cy_ * cz_
            + cx_ * sy * cz_ + cx_ * cy_ * sz)


def _lidinoid_value(x, y, z):
    return (np.cos(x) * np.sin(2*x) * 0.5
            + np.cos(y) * np.sin(2*y) * 0.5
            + np.cos(z) * np.sin(2*z) * 0.5
            + np.cos(x) * np.cos(y) * np.cos(z))


_TPMS_FORMULAS = {
    'gyroid': _gyroid_value,
    'schwarz': _schwarz_p_value,
    'diamond': _schwarz_d_value,
    'lidinoid': _lidinoid_value,
}


def sdf_tpms(x, y, z, *, pattern='gyroid', unit_size=10.0,
             wall_thickness=1.0):
    """Approximate SDF for a TPMS pattern.

    The trigonometric surface value is divided by the gradient magnitude
    (approximately 3) and rescaled to world units. The result is a shell
    SDF: negative inside the wall, positive in the void.
    """
    fn = _TPMS_FORMULAS.get(pattern)
    if fn is None:
        raise ValueError(f'unknown TPMS pattern: {pattern!r}')
    k = 2.0 * math.pi / unit_size
    value = fn(np.asarray(x) * k, np.asarray(y) * k, np.asarray(z) * k)
    distance = value / 3.0 * (unit_size / (2.0 * math.pi))
    return np.abs(distance) - wall_thickness / 2.0


# ----------------------------------------------------------------------
# SDF registry -- maps primitive type name + args to a callable
# ----------------------------------------------------------------------

def make_sdf(prim_type: str, args: dict) -> tuple[Callable, tuple]:
    """Build an SDF function for a primitive type with its args.

    Returns (sdf_fn, bounds) where bounds is (min_xyz, max_xyz).
    """
    if prim_type == 'cylinder':
        r = float(args.get('r', args.get('radius', 10.0)))
        h = float(args.get('h', args.get('height', 100.0)))
        c = tuple(args.get('center', (0, 0, 0)))
        bounds = ((c[0]-r, c[1]-r, c[2]-h/2), (c[0]+r, c[1]+r, c[2]+h/2))
        return (lambda x, y, z: sdf_cylinder(x, y, z, r=r, h=h, center=c)), bounds

    if prim_type == 'sphere':
        r = float(args.get('r', args.get('radius', 10.0)))
        c = tuple(args.get('center', (0, 0, 0)))
        bounds = ((c[0]-r, c[1]-r, c[2]-r), (c[0]+r, c[1]+r, c[2]+r))
        return (lambda x, y, z: sdf_sphere(x, y, z, r=r, center=c)), bounds

    if prim_type == 'box':
        w = float(args.get('w', args.get('width', 10.0)))
        d = float(args.get('d', args.get('depth', 10.0)))
        h = float(args.get('h', args.get('height', 10.0)))
        c = tuple(args.get('center', (0, 0, 0)))
        bounds = ((c[0]-w/2, c[1]-d/2, c[2]-h/2),
                  (c[0]+w/2, c[1]+d/2, c[2]+h/2))
        return (lambda x, y, z: sdf_box(x, y, z, w=w, d=d, h=h, center=c)), bounds

    if prim_type == 'pipe':
        ri = float(args.get('r_inner', 5.0))
        ro = float(args.get('r_outer', 8.0))
        h = float(args.get('h', args.get('height', 100.0)))
        c = tuple(args.get('center', (0, 0, 0)))
        bounds = ((c[0]-ro, c[1]-ro, c[2]-h/2), (c[0]+ro, c[1]+ro, c[2]+h/2))
        return (lambda x, y, z: sdf_pipe(x, y, z, r_inner=ri, r_outer=ro,
                                          h=h, center=c)), bounds

    if prim_type == 'ring':
        rr = float(args.get('ring_r', 50.0))
        tr = float(args.get('tube_r', 5.0))
        c = tuple(args.get('center', (0, 0, 0)))
        bounds = ((c[0]-rr-tr, c[1]-rr-tr, c[2]-tr),
                  (c[0]+rr+tr, c[1]+rr+tr, c[2]+tr))
        return (lambda x, y, z: sdf_ring(x, y, z, ring_r=rr, tube_r=tr,
                                          center=c)), bounds

    if prim_type == 'cone':
        rs = float(args.get('r_start', args.get('r_bottom', 10.0)))
        re_ = float(args.get('r_end', args.get('r_top', 2.0)))
        h = float(args.get('h', args.get('length', 50.0)))
        c = tuple(args.get('center', (0, 0, 0)))
        r_max = max(rs, re_)
        bounds = ((c[0]-r_max, c[1]-r_max, c[2]-h/2),
                  (c[0]+r_max, c[1]+r_max, c[2]+h/2))
        return (lambda x, y, z: sdf_cone(x, y, z, r_start=rs, r_end=re_,
                                           h=h, center=c)), bounds

    if prim_type in ('tpms_gyroid', 'tpms_schwarz', 'tpms_diamond',
                     'tpms_lidinoid'):
        pattern = prim_type.replace('tpms_', '')
        us = float(args.get('unit_size', 10.0))
        wt = float(args.get('wall_thickness', 1.0))
        bbox = args.get('bbox', [[-50, -50, -50], [50, 50, 50]])
        bmin = tuple(bbox[0])
        bmax = tuple(bbox[1])
        return (lambda x, y, z: sdf_tpms(x, y, z, pattern=pattern,
                                           unit_size=us,
                                           wall_thickness=wt)), (bmin, bmax)

    raise ValueError(f'no SDF for primitive type: {prim_type!r}')
