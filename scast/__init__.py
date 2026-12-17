"""scast: cast 3D engineering geometry from SCRIPT materials.

scast ("SCRIPT Cast") connects the SCRIPT chemical notation with the PicoGK
geometry kernel. You write a plain-text `.script` file that pairs a SCRIPT
material string (e.g. ``[[bcc]] Fe``) with engineering primitives
(cylinders, TPMS scaffolds, beam lattices); scast builds the 3D part.

Two modes:
  - dry-run (any platform): parse, validate, emit the pycogk API trace,
    and render an offline matplotlib preview.
  - live (Windows / macOS ARM): actually run the PicoGK native runtime,
    voxelize, run booleans, extract a mesh, view it in the vedo viewer,
    and export STL.
"""
__version__ = "0.1.0"

from .spec import PrimitiveSpec, OperationSpec, EngineeringSpec
from .parser import parse_script_text, parse_script_file
from .materials import material_hints, validate_script_material
from .builder import PartBuilder, BuiltPart
from .viewer import (preview_offline, preview_solid_offline,
                     evaluate_final_field, view_live)
from .constrained_gen import ScastGrammar, validate_document, generate_part
from .validate import (validate_trace_against_installed_pycogk,
                       pycogk_available, PycogkNotInstalled)

__all__ = [
    "PrimitiveSpec", "OperationSpec", "EngineeringSpec",
    "parse_script_text", "parse_script_file",
    "material_hints", "validate_script_material",
    "PartBuilder", "BuiltPart",
    "preview_offline", "preview_solid_offline", "evaluate_final_field",
    "view_live",
    "ScastGrammar", "validate_document", "generate_part",
    "validate_trace_against_installed_pycogk",
    "pycogk_available", "PycogkNotInstalled",
    "__version__",
]
