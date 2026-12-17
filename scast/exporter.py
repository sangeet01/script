"""STL / VDB export (live mode only -- needs the native runtime)."""
from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .builder import BuiltPart


def export_stl(part: 'BuiltPart', path: str, voxel_size: float | None = None):
    """Export the part's mesh to an STL file.

    Requires the part to have been built with PartBuilder(dry_run=False)
    so that part.result is a real pycogk Mesh.
    """
    if part.result is None or isinstance(part.result, str):
        raise RuntimeError(
            'Part has no live mesh -- build it with '
            'PartBuilder(dry_run=False).build(spec) first.')

    # Mesh.SaveToStlFile(path, eUnit=None, vecOffsetMM=None, fScale=1.0)
    part.result.SaveToStlFile(path)
    return path


def export_vdb(part: 'BuiltPart', path: str):
    """Export the part's voxels to an OpenVDB file (live mode only)."""
    vox = None
    for key, val in part.primitives.items():
        if key.startswith('op_') and not isinstance(val, str):
            vox = val
            break
    if vox is None:
        raise RuntimeError('No live voxels found -- build with dry_run=False.')
    vox.SaveToVdbFile(path)
    return path
