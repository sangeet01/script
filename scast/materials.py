"""SCRIPT material validation and rendering hints."""
from __future__ import annotations

from typing import Any

# SCRIPT material strings -> rendering/voxel hints. The material itself is
# the SCRIPT string; this table only guides visualization defaults.
MATERIAL_HINTS: dict[str, dict[str, Any]] = {
    # Metals (high density -> fine voxels)
    'Fe':   {'color': '#7d7d7d', 'voxel_size': 0.4, 'class': 'metal'},
    'Ni':   {'color': '#8db255', 'voxel_size': 0.4, 'class': 'metal'},
    'Cu':   {'color': '#b87333', 'voxel_size': 0.4, 'class': 'metal'},
    'Ti':   {'color': '#b0a8a0', 'voxel_size': 0.4, 'class': 'metal'},
    'Pt':   {'color': '#e5e4e2', 'voxel_size': 0.3, 'class': 'metal'},
    'Pd':   {'color': '#cccccc', 'voxel_size': 0.3, 'class': 'metal'},
    'Al':   {'color': '#d8d8d8', 'voxel_size': 0.4, 'class': 'metal'},
    'Cr':   {'color': '#c1c8cf', 'voxel_size': 0.4, 'class': 'metal'},
    'W':    {'color': '#a9a9a9', 'voxel_size': 0.4, 'class': 'metal'},
    # Ceramics
    'Ti(O)2': {'color': '#ede4d3', 'voxel_size': 0.5, 'class': 'ceramic'},
    'Al2O3':  {'color': '#f5f0e6', 'voxel_size': 0.5, 'class': 'ceramic'},
    'SiO2':   {'color': '#e8e8e8', 'voxel_size': 0.5, 'class': 'ceramic'},
    'Zr(O)2': {'color': '#f0ece0', 'voxel_size': 0.5, 'class': 'ceramic'},
    # Polymers
    'CC':   {'color': '#3b3b3b', 'voxel_size': 0.6, 'class': 'polymer'},
    # Default
    '_default': {'color': '#bababa', 'voxel_size': 0.5, 'class': 'unknown'},
}


def material_hints(script_material: str) -> dict[str, Any]:
    """Extract rendering/voxel hints from a SCRIPT material string.

    Matching is specificity-ordered, never dict-ordered: an exact match
    wins; otherwise the longest (most specific) token that occurs anywhere
    in the material string wins. This keeps e.g. 'Ti(O)2' beating the bare
    metal 'Ti' for the string '[[Rutile]] Ti(O)2', regardless of how the
    hint table is ordered.
    """
    # Exact match first
    if script_material in MATERIAL_HINTS:
        return MATERIAL_HINTS[script_material].copy()

    # Otherwise: the longest matching token (most specific) wins
    best_token = None
    for token in MATERIAL_HINTS:
        if token.startswith('_'):
            continue
        if token in script_material:
            if best_token is None or len(token) > len(best_token):
                best_token = token
    if best_token is not None:
        return MATERIAL_HINTS[best_token].copy()

    return MATERIAL_HINTS['_default'].copy()


def validate_script_material(script_material: str) -> tuple[bool, str]:
    """Parse the material string with the real SCRIPT parser.

    Returns (ok, message). Uses the `script` package (linearscript on PyPI)
    if it's importable; otherwise returns a skip notice.
    """
    try:
        from script.parser import SCRIPTParser
    except ImportError:
        return (False, 'script package not importable -- install linearscript '
                       'or add the SCRIPT source directory to PYTHONPATH')
    try:
        parser = SCRIPTParser()
        result = parser.parse(script_material)
        mol = result.get('molecule')
        if mol:
            return (True, f'OK ({len(mol.atoms)} atoms, {len(mol.bonds)} bonds)')
        return (True, 'parsed (no molecule returned)')
    except Exception as e:
        return (False, f'{type(e).__name__}: {e}')
