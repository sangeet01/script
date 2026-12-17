"""Viewers: live vedo (Windows / macOS ARM) + offline matplotlib previews.

- `view_live(part)`: runs the pycogk native runtime with the VedoViewer.
  Requires the native lib (win-x64 or osx-arm64). Shows the real mesh.

- `preview_offline(part, path)`: renders a matplotlib 3D preview from the
  SDF payloads stored during a dry-run build. Works on any platform.
  Saves a PNG (and shows interactively if a display is available).

- `evaluate_final_field(part)`: evaluates the boolean operation chain on
  a voxel grid (union=min, subtract=max(a,-b), intersect=max) and returns
  the final signed field. Used by the solid preview and by the tests.

- `preview_solid_offline(part, path)`: renders the FINAL solid (operations
  actually applied) via marching cubes + an XZ cross-section -- unlike
  preview_offline, subtractions/intersections are visible. Needs the part
  to be error-free, op-bearing, and lattice-free; returns None otherwise.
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


# ----------------------------------------------------------------------
# Boolean field evaluation (shared by the solid preview and the tests)
# ----------------------------------------------------------------------

def evaluate_final_field(part: 'BuiltPart', grid: int = 120,
                         pad: float = 2.0):
    """Evaluate the boolean op chain on a voxel grid, offline.

    Samples every SDF primitive on a common grid and applies the
    operations with the same rules live mode uses:

        union a b     -> min(a, b)
        subtract a b  -> max(a, -b)
        intersect a b -> max(a, b)

    Returns (field, (xs, ys, zs)) -- the final signed field and the axis
    sample positions -- or None when the part is not grid-evaluable
    (errors, no operations, lattice primitives, unresolvable targets).
    Outside a primitive's own bounds it is empty (LARGE), faithful to
    Voxels.from_implicit.
    """
    if part.errors:
        return None
    if not part.spec.operations:
        return None
    if part.lattice_payloads or not part.sdf_payloads:
        return None
    resolvable = set(part.sdf_payloads)
    op_no = 0
    for op in part.spec.operations:
        op_no += 1
        for t in op.targets:
            if t not in resolvable:
                return None
        resolvable.add(f'op_{op_no}_{op.op}')

    import numpy as np

    LARGE = 1.0e6   # "far outside" -- empty for boolean purposes

    mins = np.min([p[1] for p in part.sdf_payloads.values()], axis=0)
    maxs = np.max([p[2] for p in part.sdf_payloads.values()], axis=0)
    mins = mins - pad
    maxs = maxs + pad
    spans = maxs - mins
    max_span = spans.max()
    ns = [int(max(24, round(grid * s / max_span))) for s in spans]
    xs = np.linspace(mins[0], maxs[0], ns[0])
    ys = np.linspace(mins[1], maxs[1], ns[1])
    zs = np.linspace(mins[2], maxs[2], ns[2])
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing='ij')

    fields: dict[str, np.ndarray] = {}
    for pid, (sdf_fn, bmin, bmax, _ptype) in part.sdf_payloads.items():
        vals = np.asarray(sdf_fn(X, Y, Z), dtype=np.float32)
        # Faithful to Voxels.from_implicit: outside a primitive's own
        # bounds there is no material.
        outside = ((X < bmin[0]) | (X > bmax[0]) |
                   (Y < bmin[1]) | (Y > bmax[1]) |
                   (Z < bmin[2]) | (Z > bmax[2]))
        vals = np.where(outside, LARGE, vals)
        fields[pid] = vals

    combine = {
        'union':     lambda a, b: np.minimum(a, b),
        'subtract':  lambda a, b: np.maximum(a, -b),
        'intersect': lambda a, b: np.maximum(a, b),
    }
    result = None
    op_no = 0
    for op in part.spec.operations:
        op_no += 1
        acc = fields[op.targets[0]]
        for t in op.targets[1:]:
            acc = combine[op.op](acc, fields[t])
        fields[f'op_{op_no}_{op.op}'] = acc
        result = acc
    if result is None:
        return None
    return result, (xs, ys, zs)


# ----------------------------------------------------------------------
# Boolean-solid preview (any platform; evaluates the real op chain)
# ----------------------------------------------------------------------

def preview_solid_offline(part: 'BuiltPart', path: str | None = None,
                          show: bool = False, grid: int = 120,
                          pad: float = 2.0):
    """Render the FINAL solid (operations actually applied), offline.

    Unlike preview_offline (which draws each primitive separately), this
    evaluates the boolean operation chain on a voxel grid via
    evaluate_final_field(), meshes the result with scikit-image's marching
    cubes, and draws it next to an XZ cross-section of the final field, so
    subtract/intersect effects (port holes, bores, throats) are visible.

    Requires: at least one operation, no errors, and no lattice primitives
    in the part (beam lattices have no SDF). Returns None when not
    applicable -- callers should fall back to preview_offline.
    """
    import matplotlib
    if not show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    LARGE = 1.0e6

    evaluated = evaluate_final_field(part, grid=grid, pad=pad)
    if evaluated is None:
        return None
    result, (xs, ys, zs) = evaluated
    ns = (len(xs), len(ys), len(zs))
    mins = np.array([xs[0], ys[0], zs[0]])
    maxs = np.array([xs[-1], ys[-1], zs[-1]])
    spans = maxs - mins
    max_span = spans.max()

    from .materials import material_hints
    m_class = material_hints(part.material_script).get('class', 'unknown')
    color_map = {
        'ceramic': '#d9c8a9', 'metal': '#8fb8d8',
        'polymer': '#a8a8a8', 'unknown': '#cccccc',
    }
    base_color = color_map.get(m_class, '#cccccc')

    fig = plt.figure(figsize=(13.5, 5.6), constrained_layout=True)

    # --- left panel: the meshed final solid ----------------------------
    ax = fig.add_subplot(1, 2, 1, projection='3d')
    have_mesh = False
    try:
        from skimage import measure as _measure
        spacing = (xs[1] - xs[0], ys[1] - ys[0], zs[1] - zs[0])
        verts, faces, _n, _v = _measure.marching_cubes(
            result, level=0.0, spacing=spacing)
        # index space -> world space
        verts = verts + np.array([mins[0], mins[1], mins[2]])
        if len(faces):
            ax.plot_trisurf(verts[:, 0], verts[:, 1], verts[:, 2],
                            triangles=faces, color=base_color,
                            edgecolor='none', alpha=0.95, shade=True)
            have_mesh = True
    except ImportError:
        pass
    if not have_mesh:
        # scikit-image unavailable: three orthographic slices of the final
        # solid instead of a mesh.
        X, Y, Z = np.meshgrid(xs, ys, zs, indexing='ij')
        ax.contourf(X[:, :, ns[2] // 2], Y[:, :, ns[2] // 2],
                    result[:, :, ns[2] // 2], zdir='z',
                    offset=float((mins[2] + maxs[2]) / 2),
                    levels=[-LARGE, 0], colors=[base_color])
        ax.contourf(X[:, ns[1] // 2, :], Z[:, ns[1] // 2, :],
                    result[:, ns[1] // 2, :], zdir='y',
                    offset=float((mins[1] + maxs[1]) / 2),
                    levels=[-LARGE, 0], colors=[base_color])
        ax.contourf(Y[ns[0] // 2, :, :], Z[ns[0] // 2, :, :],
                    result[ns[0] // 2, :, :], zdir='x',
                    offset=float((mins[0] + maxs[0]) / 2),
                    levels=[-LARGE, 0], colors=[base_color])

    ax.set_xlabel('X (mm)')
    ax.set_ylabel('Y (mm)')
    ax.set_zlabel('Z (mm)')
    span = max_span * 1.05 / 2
    ctr = (mins + maxs) / 2
    ax.set_xlim(ctr[0] - span, ctr[0] + span)
    ax.set_ylim(ctr[1] - span, ctr[1] + span)
    ax.set_zlim(ctr[2] - span, ctr[2] + span)
    try:
        ax.set_box_aspect((1, 1, spans[2] / spans[0]))
    except Exception:
        pass
    mode = 'final solid — operations applied'
    ax.set_title(f'{part.name}\nmaterial: {part.material_script}\n{mode}',
                 fontsize=11)

    # --- right panel: XZ cross-section of the final field --------------
    ax2 = fig.add_subplot(1, 2, 2)
    j = ns[1] // 2
    slice_xz = result[:, j, :]          # (x, z)
    ax2.contourf(xs, zs, slice_xz.T,
                 levels=[-LARGE, 0], colors=[base_color])
    ax2.set_xlabel('X (mm)')
    ax2.set_ylabel('Z (mm)')
    ax2.set_aspect('equal')
    ax2.grid(True, alpha=0.25, linewidth=0.5)
    ax2.set_title('XZ cross-section (y = mid-plane)', fontsize=11)

    if path:
        fig.savefig(path, dpi=120)
    if show:
        plt.show()
    return fig
