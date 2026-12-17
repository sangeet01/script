"""Spec dataclasses: EngineeringSpec, PrimitiveSpec, OperationSpec."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional


@dataclass
class PrimitiveSpec:
    """One geometric primitive in the engineering spec."""
    id: str
    type: str
    args: dict[str, Any] = field(default_factory=dict)
    transform: dict[str, Any] = field(default_factory=dict)
    material: Optional[str] = None   # optional SCRIPT material override


@dataclass
class OperationSpec:
    """One boolean operation combining primitives."""
    op: str               # 'union' | 'subtract' | 'intersect'
    targets: list[str]    # primitive ids


@dataclass
class EngineeringSpec:
    """Top-level engineering spec pairing a SCRIPT material with geometry."""
    name: str
    material: str         # SCRIPT material string
    geometry: list[PrimitiveSpec]
    operations: list[OperationSpec] = field(default_factory=list)
    metadata: dict[str, Any] = field(default_factory=dict)

    @classmethod
    def from_dict(cls, d: dict) -> 'EngineeringSpec':
        geom = [PrimitiveSpec(
                    id=g['id'], type=g['type'],
                    args=g.get('args', {}),
                    transform=g.get('transform', {}),
                    material=g.get('material'))
                for g in d.get('geometry', [])]
        ops = []
        for op in d.get('operations', []):
            if 'union' in op:
                ops.append(OperationSpec('union', op['union']))
            elif 'subtract' in op:
                ops.append(OperationSpec('subtract', op['subtract']))
            elif 'intersect' in op:
                ops.append(OperationSpec('intersect', op['intersect']))
            else:
                raise ValueError(f"Unknown operation keys: {list(op.keys())}")
        return cls(
            name=d['name'],
            material=d['material'],
            geometry=geom,
            operations=ops,
            metadata=d.get('metadata', {}),
        )

    def to_dict(self) -> dict:
        return {
            'name': self.name,
            'material': self.material,
            'geometry': [
                {'id': g.id, 'type': g.type, 'args': g.args,
                 'transform': g.transform, 'material': g.material}
                for g in self.geometry
            ],
            'operations': [
                {op.op: op.targets} for op in self.operations
            ],
            'metadata': self.metadata,
        }
