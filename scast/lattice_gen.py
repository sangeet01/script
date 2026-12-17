"""Beam-lattice generators: body-centre cubic + octahedron.

Lattices are represented as a list of beams: (start_xyz, end_xyz,
radius_a, radius_b). These are fed to pycogk's Lattice.add_beam() in live
mode, or rendered as line segments in the offline preview.
"""
from __future__ import annotations

import math
from typing import Iterator


def _cell_bounds(extent):
    """Extent is [ex, ey, ez] -- a half-size box centered at origin.
    Returns (min_xyz, max_xyz)."""
    ex, ey, ez = extent
    return (-ex, -ey, -ez), (ex, ey, ez)


def gen_body_centre_lattice(cell_size=10.0, beam_r=1.0, extent=(50, 50, 50)):
    """Body-centred cubic (BCC) lattice: each unit cell has corners at the
    cube vertices plus one node at the body centre. Beams connect the body
    centre to all 8 corners (and edge beams connect corner to corner).

    Yields (start, end, r_a, r_b) tuples.
    """
    cs = float(cell_size)
    br = float(beam_r)
    ex, ey, ez = extent
    # Number of cells in each direction
    nx = max(1, int(2 * ex // cs))
    ny = max(1, int(2 * ey // cs))
    nz = max(1, int(2 * ez // cs))

    def node(i, j, k):
        """Grid node position."""
        x = (i - nx / 2) * cs
        y = (j - ny / 2) * cs
        z = (k - nz / 2) * cs
        return (x, y, z)

    def centre(i, j, k):
        """Body-centre position of cell (i,j,k)."""
        x = (i - nx / 2 + 0.5) * cs
        y = (j - ny / 2 + 0.5) * cs
        z = (k - nz / 2 + 0.5) * cs
        return (x, y, z)

    # Corner-to-corner edge beams along each axis
    for i in range(nx + 1):
        for j in range(ny + 1):
            for k in range(nz + 1):
                p = node(i, j, k)
                if i < nx:
                    yield (p, node(i+1, j, k), br, br)
                if j < ny:
                    yield (p, node(i, j+1, k), br, br)
                if k < nz:
                    yield (p, node(i, j, k+1), br, br)

    # Body-centre to corner diagonal beams
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                c = centre(i, j, k)
                for di in (0, 1):
                    for dj in (0, 1):
                        for dk in (0, 1):
                            yield (c, node(i+di, j+dj, k+dk), br, br)


def gen_octahedron_lattice(cell_size=10.0, beam_r=1.0, extent=(50, 50, 50)):
    """Octahedron lattice: each cell contains an octahedron whose vertices
    sit at the face centres of the cube. The octahedron edges are the beams.

    Yields (start, end, r_a, r_b) tuples.
    """
    cs = float(cell_size)
    br = float(beam_r)
    ex, ey, ez = extent
    nx = max(1, int(2 * ex // cs))
    ny = max(1, int(2 * ey // cs))
    nz = max(1, int(2 * ez // cs))

    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                # Cube corners
                x0 = (i - nx / 2) * cs
                y0 = (j - ny / 2) * cs
                z0 = (k - nz / 2) * cs
                x1, y1, z1 = x0 + cs, y0 + cs, z0 + cs
                # Octahedron vertices = face centres of the cube
                v = (
                    (x0 + cs/2, y0 + cs/2, z0),        # bottom face
                    (x0 + cs/2, y0 + cs/2, z1),        # top face
                    (x0, y0 + cs/2, z0 + cs/2),        # -x face
                    (x1, y0 + cs/2, z0 + cs/2),        # +x face
                    (x0 + cs/2, y0, z0 + cs/2),        # -y face
                    (x0 + cs/2, y1, z0 + cs/2),        # +y face
                )
                # Octahedron edges: top/bottom connect to the 4 equator
                # vertices; equator vertices connect in a square.
                top, bot = v[1], v[0]
                equator = [v[2], v[4], v[3], v[5]]     # -x, -y, +x, +y
                # Top + bottom to each equator vertex
                for eq in equator:
                    yield (top, eq, br, br)
                    yield (bot, eq, br, br)
                # Equator square
                for idx in range(4):
                    a = equator[idx]
                    b = equator[(idx + 1) % 4]
                    yield (a, b, br, br)


LATTICE_GENERATORS = {
    'lattice_body_centre': gen_body_centre_lattice,
    'lattice_octahedron': gen_octahedron_lattice,
}


def make_lattice_fn(prim_type: str, args: dict):
    """Build a lattice generator function for the given type + args.

    Returns (generator, bounds) where generator yields beam tuples.
    """
    fn = LATTICE_GENERATORS.get(prim_type)
    if fn is None:
        raise ValueError(f'no lattice generator for: {prim_type!r}')
    cell_size = float(args.get('cell_size', args.get('pitch', 10.0)))
    beam_r = float(args.get('beam_r', args.get('beam_thickness', 1.0)))
    extent = tuple(args.get('extent', (50, 50, 50)))
    gen = fn(cell_size=cell_size, beam_r=beam_r, extent=extent)
    ex, ey, ez = extent
    bounds = ((-ex, -ey, -ez), (ex, ey, ez))
    return gen, bounds
