"""PartBuilder: walks an EngineeringSpec and builds 3D geometry.

Two modes:
  - dry_run=True (any platform): emits a trace of the pycogk API calls
    that would be executed, and stores the SDF/lattice generators so the
    offline matplotlib preview can render them.
  - dry_run=False (Windows / macOS ARM): actually executes against the
    PicoGK native runtime -- voxelizes every primitive, runs the boolean
    operations, and extracts a Mesh.

Live mode relies on these pycogk APIs (verified against pycogk 0.3.0):
  Voxels.from_implicit(implicit, bounds_min, bounds_max)
  Voxels.from_lattice(lattice)
  vox.bool_add(other) / bool_subtract(other) / bool_intersect(other)
  Mesh.from_voxels(vox)
  go(voxel_size_mm, task, *, end_on_task_completion, viewer)
"""
from __future__ import annotations

import traceback
from dataclasses import dataclass, field
from typing import Any, Callable, Optional

from .spec import EngineeringSpec, PrimitiveSpec, OperationSpec
from .sdf import make_sdf
from .lattice_gen import make_lattice_fn
from .materials import material_hints


# ----------------------------------------------------------------------
# BuiltPart result
# ----------------------------------------------------------------------

@dataclass
class BuiltPart:
    """The result of building an EngineeringSpec."""
    name: str
    material_script: str
    spec: EngineeringSpec
    api_trace: list[dict[str, Any]] = field(default_factory=list)
    primitives: dict[str, Any] = field(default_factory=dict)
    result: Any = None
    errors: list[str] = field(default_factory=list)
    dry_run: bool = True

    # Offline-preview payloads (populated in dry-run mode)
    sdf_payloads: dict[str, tuple] = field(default_factory=dict)
    lattice_payloads: dict[str, Any] = field(default_factory=dict)

    def summary(self) -> str:
        lines = [
            f"Built part: {self.name}",
            f"  Material:    {self.material_script}",
            f"  Primitives:  {len(self.primitives)}",
            f"  Operations:  {len(self.spec.operations)}",
            f"  API calls:   {len(self.api_trace)}",
            f"  Dry run:     {self.dry_run}",
        ]
        if self.errors:
            lines.append(f"  Errors:      {len(self.errors)}")
            for e in self.errors[:5]:
                lines.append(f"    - {e}")
        return "\n".join(lines)


# ----------------------------------------------------------------------
# IImplicit adapter (live mode only -- imported lazily)
# ----------------------------------------------------------------------

def _make_bounded_implicit(sdf_fn, bmin, bmax):
    """Wrap an SDF callable in pycogk's IBoundedImplicit for live mode."""
    from picogk import IBoundedImplicit

    class _Adapter(IBoundedImplicit):
        def fSignedDistance(self, vecPt):
            x, y, z = vecPt[0], vecPt[1], vecPt[2]
            return float(sdf_fn(x, y, z))

        @property
        def oBounds(self):
            return (tuple(bmin), tuple(bmax))

    return _Adapter()


# ----------------------------------------------------------------------
# PartBuilder
# ----------------------------------------------------------------------

class PartBuilder:
    """Walks an EngineeringSpec and emits pycogk API calls.

    In dry-run mode (default), no native runtime is needed -- the builder
    validates the call sequence, records a trace, and stores the SDF /
    lattice generators for offline preview. With dry_run=False, the calls
    actually fire against the PicoGK native runtime.
    """

    PRIMITIVE_BUILDERS = {
        'cylinder':              '_build_sdf',
        'sphere':                '_build_sdf',
        'box':                   '_build_sdf',
        'pipe':                  '_build_sdf',
        'ring':                  '_build_sdf',
        'cone':                  '_build_sdf',
        'tpms_gyroid':           '_build_sdf',
        'tpms_schwarz':          '_build_sdf',
        'tpms_lidinoid':         '_build_sdf',
        'tpms_diamond':          '_build_sdf',
        'lattice_body_centre':   '_build_lattice',
        'lattice_octahedron':    '_build_lattice',
    }

    def __init__(self, dry_run: bool = True):
        self.dry_run = dry_run
        self._trace_log: list[dict[str, Any]] = []
        self._voxel_size = 0.5

    # ------------------------------------------------------------------
    # Trace helper
    # ------------------------------------------------------------------
    def _emit(self, call: str, args: dict | None = None,
               result_id: str | None = None) -> str:
        self._trace_log.append({'call': call, 'args': args or {},
                            'result_id': result_id})
        return f'<{result_id or call}#{len(self._trace_log)}>'

    # ------------------------------------------------------------------
    # Primitive builders
    # ------------------------------------------------------------------
    def _build_sdf(self, spec: PrimitiveSpec) -> str:
        """Build any SDF-backed primitive (all except lattices)."""
        sdf_fn, (bmin, bmax) = make_sdf(spec.type, spec.args)

        if self.dry_run:
            vox_id = f'vox_{spec.id}'
            self._emit('Voxels.from_implicit',
                        {'implicit': spec.type, 'bounds_min': list(bmin),
                         'bounds_max': list(bmax),
                         'voxel_size': self._voxel_size},
                        vox_id)
            # Store for offline preview
            self._part.sdf_payloads[spec.id] = (sdf_fn, bmin, bmax, spec.type)
            return vox_id

        # LIVE mode: create the IImplicit adapter + voxelize
        from picogk import Voxels
        implicit = _make_bounded_implicit(sdf_fn, bmin, bmax)
        vox = Voxels.from_implicit(implicit, tuple(bmin), tuple(bmax))
        vox_id = f'vox_{spec.id}'
        self._emit('Voxels.from_implicit',
                    {'implicit': spec.type, 'bounds_min': list(bmin),
                     'bounds_max': list(bmax)},
                    vox_id)
        self._part.primitives[vox_id] = vox
        return vox_id

    def _build_lattice(self, spec: PrimitiveSpec) -> str:
        """Build a beam lattice (body-centre or octahedron)."""
        gen, (bmin, bmax) = make_lattice_fn(spec.type, spec.args)
        beams = list(gen)

        if self.dry_run:
            vox_id = f'vox_{spec.id}'
            self._emit('Lattice.add_beam',
                        {'count': len(beams),
                         'first': [list(beams[0][0]), list(beams[0][1]),
                                   beams[0][2], beams[0][3]] if beams else None},
                        f'lat_{spec.id}')
            self._emit('Voxels.from_lattice',
                        {'lattice': f'lat_{spec.id}',
                         'voxel_size': self._voxel_size}, vox_id)
            self._part.lattice_payloads[spec.id] = beams
            return vox_id

        # LIVE mode: build a real Lattice, add every beam, voxelize
        from picogk import Lattice, Voxels
        lat = Lattice()
        for (a, b, ra, rb) in beams:
            lat.add_beam(a, b, ra, rb, True)
        vox = Voxels.from_lattice(lat)
        vox_id = f'vox_{spec.id}'
        self._emit('Lattice.add_beam', {'count': len(beams)}, f'lat_{spec.id}')
        self._emit('Voxels.from_lattice', {'lattice': f'lat_{spec.id}'}, vox_id)
        self._part.primitives[vox_id] = vox
        return vox_id

    # ------------------------------------------------------------------
    # Boolean operations
    # ------------------------------------------------------------------
    def _apply_op(self, op: OperationSpec, target_ids: list[str],
                  result_id: str) -> Optional[str]:
        if not target_ids:
            return None

        if self.dry_run:
            method = {'union': 'Voxels.bool_add',
                      'subtract': 'Voxels.bool_subtract',
                      'intersect': 'Voxels.bool_intersect'}[op.op]
            acc = target_ids[0]
            for tid in target_ids[1:]:
                self._emit(method, {'target': acc, 'tool': tid}, result_id)
                acc = result_id
            return acc

        # LIVE mode
        acc_obj = self._part.primitives.get(target_ids[0])
        if acc_obj is None:
            self._part.errors.append(
                f"Operation {op.op}: missing operand {target_ids[0]!r}")
            return None
        method_map = {'union': 'bool_add',
                      'subtract': 'bool_subtract',
                      'intersect': 'bool_intersect'}
        method = method_map[op.op]
        for tid in target_ids[1:]:
            tool_obj = self._part.primitives.get(tid)
            if tool_obj is None:
                self._part.errors.append(
                    f"Operation {op.op}: missing operand {tid!r}")
                return None
            acc_obj = getattr(acc_obj, method)(tool_obj)
        self._part.primitives[result_id] = acc_obj
        return result_id

    # ------------------------------------------------------------------
    # Top-level build
    # ------------------------------------------------------------------
    def build(self, spec: EngineeringSpec) -> BuiltPart:
        self._trace_log = []
        self._voxel_size = material_hints(spec.material).get('voxel_size', 0.5)
        part = BuiltPart(
            name=spec.name,
            material_script=spec.material,
            spec=spec,
            dry_run=self.dry_run,
        )
        self._part = part

        # 1. Build all primitives
        for prim in spec.geometry:
            builder_name = self.PRIMITIVE_BUILDERS.get(prim.type)
            if builder_name is None:
                part.errors.append(
                    f"Unknown primitive type: {prim.type!r} (id={prim.id})")
                continue
            builder = getattr(self, builder_name)
            try:
                prim_id = builder(prim)
                part.primitives[prim.id] = prim_id
            except Exception as e:
                part.errors.append(
                    f"Primitive {prim.id} ({prim.type}): "
                    f"{type(e).__name__}: {e}")
                part.errors.append(traceback.format_exc()[:600])

        # 2. Run operations
        op_counter = 0
        last_result = None
        for op in spec.operations:
            op_counter += 1
            target_ids = []
            for target in op.targets:
                target_id = part.primitives.get(target, target)
                if not self.dry_run and not isinstance(target_id, str):
                    target_id = target
                target_ids.append(target_id)
            missing = [target for target in op.targets
                       if target not in part.primitives]
            if missing:
                part.errors.append(
                    f"Operation {op.op} references unknown primitives: {missing}")
                continue
            result_id = f'op_{op_counter}_{op.op}'
            last_result = self._apply_op(op, target_ids, result_id)
            if last_result and self.dry_run:
                part.primitives[result_id] = last_result

        # 3. Mesh extraction
        if last_result:
            if self.dry_run:
                self._emit('Mesh.from_voxels',
                            {'voxels': last_result,
                             'smoothing': 'triple_offset(0.4).gaussian(1.0)'},
                            'final_mesh')
                part.result = 'final_mesh'
            else:
                try:
                    from picogk import Mesh
                    vox = part.primitives.get(last_result)
                    if vox is not None:
                        part.result = Mesh.from_voxels(vox)
                        self._emit('Mesh.from_voxels',
                                    {'voxels': last_result}, 'final_mesh')
                except Exception as e:
                    part.errors.append(f"Mesh extraction: {e}")

        part.api_trace = self._trace_log
        return part

    # ------------------------------------------------------------------
    # Trace rendering
    # ------------------------------------------------------------------
    @staticmethod
    def trace_to_text(part: BuiltPart) -> str:
        lines = [f"# Built: {part.name}",
                 f"# Material (SCRIPT): {part.material_script}",
                 f"# Total API calls: {len(part.api_trace)}",
                 ""]
        for i, entry in enumerate(part.api_trace, 1):
            args_str = ', '.join(f"{k}={v!r}" for k, v in entry['args'].items())
            result = f" -> {entry['result_id']}" if entry.get('result_id') else ''
            lines.append(f"{i:3d}. {entry['call']}({args_str}){result}")
        return "\n".join(lines)
