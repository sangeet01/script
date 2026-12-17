"""Viewers: live vedo (Windows / macOS ARM) + offline matplotlib preview.

- `view_live(part)`: runs the pycogk native runtime with the VedoViewer.
  Requires the native lib (win-x64 or osx-arm64). Shows the real mesh.

- `preview_offline(part, path)`: renders a matplotlib 3D preview from the
  SDF payloads stored during a dry-run build. Works on any platform.
  Saves a PNG (and shows interactively if a display is available).
"""
from __future__ import annotations

import math
import os
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .builder import BuiltPart


# ----------------------------------------------------------------------
# Live viewer (Windows / macOS ARM)
# ----------------------------------------------------------------------

def view_live(part: 'BuiltPart', voxel_size: float | None = None,
              title: str | None = None):
    """Run the PicoGK native runtime and show the part in the vedo viewer.

    Requires the PicoGK native runtime (bundled for win-x64 and osx-arm64
    in the `pycogk` pip package). The part must have been built with
    `PartBuilder(dry_run=False)`.
    """
    try:
        from picogk import VedoViewer, go
    except ImportError as e:
        raise RuntimeError(
            'pycogk is not installed. Run: pip install pycogk') from e

    if part.result is None or isinstance(part.result, str):
        raise RuntimeError(
            'Part has no live mesh -- build it with '
            'PartBuilder(dry_run=False).build(spec) first.')

    if voxel_size is None:
        from .materials import material_hints
        voxel_size = material_hints(part.material_script).get('voxel_size', 0.5)

    viewer = VedoViewer(title=title or part.name)
    mesh = part.result
    from .materials import material_hints
    color = material_hints(part.material_script).get('color', 'lightblue')
    # matplotlib hex colors -> vedo color names: just pass the hex
    viewer.add_mesh(mesh, color=color, nGroupID=1)
    viewer.SetViewAngles(30.0, 20.0)
    viewer.RequestUpdate()

    def task():
        viewer.request_render()

    go(voxel_size, task,
       end_on_task_completion=False,
       viewer=viewer)


# ----------------------------------------------------------------------
# Offline preview (any platform)
# ----------------------------------------------------------------------

def preview_offline(part: 'BuiltPart', path: str | None = None,
                    show: bool = False, grid: int = 40):
    """Render a matplotlib 3D preview of the part's primitives.

    Samples each SDF payload on a coarse grid and plots the zero
    isosurface with plot_surface. Lattice payloads are drawn as line
    segments. Works on any platform (no native runtime needed).

    Args:
      part: BuiltPart from PartBuilder(dry_run=True).build(spec)
      path: if given, saves the PNG to this path
      show: if True, calls plt.show() (needs a display)
      grid: samples per axis for the isosurface (default 40)

    Returns the matplotlib figure, or None if there's nothing to plot.
    """
    import matplotlib
    if not show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    if not part.sdf_payloads and not part.lattice_payloads:
        return None

    fig = plt.figure(figsize=(10, 8), constrained_layout=True)
    ax = fig.add_subplot(111, projection='3d')

    color_map = {
        'ceramic': '#d9c8a9', 'metal': '#8fb8d8',
        'polymer': '#a8a8a8', 'unknown': '#cccccc',
    }
    from .materials import material_hints
    m_class = material_hints(part.material_script).get('class', 'unknown')
    base_color = color_map.get(m_class, '#cccccc')

    # --- SDF primitives: isosurfaces ---
    for i, (pid, payload) in enumerate(part.sdf_payloads.items()):
        sdf_fn, bmin, bmax, ptype = payload
        # Build the sampling grid
        xs = np.linspace(bmin[0], bmax[0], grid)
        ys = np.linspace(bmin[1], bmax[1], grid)
        zs = np.linspace(bmin[2], bmax[2], grid)
        X, Y, Z = np.meshgrid(xs, ys, zs, indexing='ij')
        # Vectorized SDF sampling (works because our SDFs use only
        # math.* -- numpy handles the elementwise ops)
        try:
            vals = sdf_fn(X, Y, Z)
            vals = np.asarray(vals)
        except (TypeError, ValueError):
            # Fall back to scalar loop for non-vectorizable SDFs
            V = np.empty(X.shape, dtype=float)
            it = np.nditer(X, flags=['multi_index'])
            for x in it:
                mi = it.multi_index
                V[mi] = sdf_fn(X[mi], Y[mi], Z[mi])
            vals = V

        # Plot the zero isosurface via three orthogonal slices through the
        # middle + a marching-squares contour on each face. A cheap but
        # effective preview: use contourf on the three mid-plane slices.
        mid_i, mid_j, mid_k = grid // 2, grid // 2, grid // 2
        alpha = 0.35 if i == 0 else 0.25
        # XY slice at mid-Z
        cs = ax.contourf(X[:, :, mid_k], Y[:, :, mid_k],
                         vals[:, :, mid_k], zdir='z',
                         offset=float((bmin[2]+bmax[2])/2),
                         levels=[-1e9, 0], colors=[base_color],
                         alpha=alpha)
        # XZ slice at mid-Y
        ax.contourf(X[:, mid_j, :], Z[:, mid_j, :],
                    vals[:, mid_j, :], zdir='y',
                    offset=float((bmin[1]+bmax[1])/2),
                    levels=[-1e9, 0], colors=[base_color],
                    alpha=alpha * 0.7)
        # YZ slice at mid-X
        ax.contourf(Y[mid_i, :, :], Z[mid_i, :, :],
                    vals[mid_i, :, :], zdir='x',
                    offset=float((bmin[0]+bmax[0])/2),
                    levels=[-1e9, 0], colors=[base_color],
                    alpha=alpha * 0.7)

    # --- Lattice primitives: beam segments ---
    for pid, beams in part.lattice_payloads.items():
        # Subsample if there are too many beams to draw
        step = max(1, len(beams) // 400)
        for (a, b, ra, rb) in beams[::step]:
            ax.plot([a[0], b[0]], [a[1], b[1]], [a[2], b[2]],
                    color=base_color, linewidth=max(0.5, ra * 0.4),
                    alpha=0.8)

    # Labels
    ax.set_xlabel('X (mm)')
    ax.set_ylabel('Y (mm)')
    ax.set_zlabel('Z (mm)')
    ax.set_title(f"{part.name}\nmaterial: {part.material_script}",
                 fontsize=11)

    # Equal-ish aspect
    try:
        all_pts = []
        for payload in part.sdf_payloads.values():
            all_pts.extend([payload[1], payload[2]])
        for beams in part.lattice_payloads.values():
            for (a, b, ra, rb) in beams[:10]:
                all_pts.extend([a, b])
        if all_pts:
            mins = np.min(np.array(all_pts), axis=0)
            maxs = np.max(np.array(all_pts), axis=0)
            center = (mins + maxs) / 2
            span = (maxs - mins).max() / 2 * 1.1
            ax.set_xlim(center[0] - span, center[0] + span)
            ax.set_ylim(center[1] - span, center[1] + span)
            ax.set_zlim(center[2] - span, center[2] + span)
    except Exception:
        pass

    if path:
        fig.savefig(path, dpi=120)
    if show:
        plt.show()
    return fig
