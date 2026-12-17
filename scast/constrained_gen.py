"""Constrained generation for scast .script part files.

The molecule side has script/constrained_decoder.py: a grammar-state-aware
mask that lets an ML model emit only valid SCRIPT. This module is the
engineering-side counterpart for .script part files, completing the LLM
loop: an LLM should be able to emit a whole PART, not just a molecule.

Two pieces:

  1. ScastGrammar -- an incremental, line-level validator. Feed it lines (or
     a whole document); anything the line grammar cannot derive is rejected
     with a line-precise error before the parser or builder ever runs. It is
     deliberately STRICTER than scast.parser: the parser is permissive for
     hand-writing; the grammar is strict so that generated text is
     load-bearing. This is the Sandhi-M two-tier idea applied to parts:
       Tier-1 (hard reject): unknown primitive/argument, malformed or
         non-positive dimensions, bad bbox/extent shape, missing material,
         no primitives, duplicate ids, operation with no targets.
       Tier-2-equivalent (checked at finish): operation targets that never
         resolve to a defined primitive or an earlier operation result.

  2. generate_part() -- a reference generator that emits only grammar-valid
     documents. Together with tests/test_scast_generation.py this is the
     generation-validity harness: every document the grammar can produce
     must parse with scast.parser AND build with PartBuilder(dry_run=True)
     without errors.

The same line grammar is encoded for llama.cpp-style token-level constrained
decoding in scast/grammar_scast.gbnf. GBNF keeps a token-level LLM inside
the line grammar; this module is the authoritative value-level check
(radii > 0, bbox shape, reference existence) that no regular grammar can
express.

Usage:
    from scast.constrained_gen import ScastGrammar, validate_document, generate_part

    errs = validate_document(open('part.script').read())     # [] if valid

    g = ScastGrammar()
    for line in text.splitlines():
        ok, err = g.consume_line(line)      # incremental, line-precise
        if not ok:
            print(err)
    ok, errs = g.finish()
"""
from __future__ import annotations

import random
import re
from typing import Any, Optional

from .parser import (_OP_KEYWORDS, _PRIMITIVE_LINE_RE, _parse_kv_pairs,
                     _parse_value, _strip_line_comment)

try:
    from .builder import PartBuilder
    KNOWN_TYPES = frozenset(PartBuilder.PRIMITIVE_BUILDERS)
except Exception:  # pragma: no cover - standalone fallback
    KNOWN_TYPES = frozenset({
        'cylinder', 'sphere', 'box', 'pipe', 'ring', 'cone',
        'tpms_gyroid', 'tpms_schwarz', 'tpms_diamond', 'tpms_lidinoid',
        'lattice_body_centre', 'lattice_octahedron',
    })


# ----------------------------------------------------------------------
# Argument schema per primitive type (value-level Sandhi).
# Key kinds:
#   length  -- a number > 0
#   vec3    -- a [x, y, z] list of finite numbers
#   bbox    -- a [[x,y,z],[x,y,z]] list, min < max on every axis
#   extent  -- a [x, y, z] list of numbers > 0
# Aliases mirror make_sdf()'s args.get() fallbacks exactly (and, for the
# lattice types, make_lattice_fn()'s pitch/beam_thickness fallbacks).
# ----------------------------------------------------------------------
_LENGTH = 'length'
_VEC3 = 'vec3'
_BBOX = 'bbox'
_EXTENT = 'extent'

ARG_KEYS: dict[str, dict[str, str]] = {
    'cylinder': {'r': _LENGTH, 'radius': _LENGTH, 'h': _LENGTH,
                 'height': _LENGTH, 'center': _VEC3},
    'sphere':   {'r': _LENGTH, 'radius': _LENGTH, 'center': _VEC3},
    'box':      {'w': _LENGTH, 'width': _LENGTH, 'd': _LENGTH,
                 'depth': _LENGTH, 'h': _LENGTH, 'height': _LENGTH,
                 'center': _VEC3},
    'pipe':     {'r_inner': _LENGTH, 'r_outer': _LENGTH, 'h': _LENGTH,
                 'height': _LENGTH, 'center': _VEC3},
    'ring':     {'ring_r': _LENGTH, 'tube_r': _LENGTH, 'center': _VEC3},
    'cone':     {'r_start': _LENGTH, 'r_bottom': _LENGTH, 'r_end': _LENGTH,
                 'r_top': _LENGTH, 'h': _LENGTH, 'length': _LENGTH,
                 'center': _VEC3},
}
for _pat in ('tpms_gyroid', 'tpms_schwarz', 'tpms_diamond', 'tpms_lidinoid'):
    ARG_KEYS[_pat] = {'unit_size': _LENGTH, 'wall_thickness': _LENGTH,
                      'bbox': _BBOX}
for _lat in ('lattice_body_centre', 'lattice_octahedron'):
    ARG_KEYS[_lat] = {'cell_size': _LENGTH, 'pitch': _LENGTH,
                      'beam_r': _LENGTH, 'beam_thickness': _LENGTH,
                      'extent': _EXTENT}

_ID_RE = re.compile(r'^[A-Za-z_][A-Za-z0-9_\-]*$')
_META_KEY_RE = re.compile(r'^[A-Za-z_][A-Za-z0-9_\-]*$')


def _is_num(v: Any) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


class ScastGrammar:
    """Incremental line-level validator for .script part files."""

    def __init__(self):
        self.reset()

    def reset(self) -> None:
        self._line_no = 0
        self._name: Optional[str] = None
        self._material: Optional[str] = None
        self._in_metadata = False
        self._id_set: set[str] = set()
        self._op_results: set[str] = set()
        self._op_counter = 0
        # (line_no, target, known_ids_at_that_time) for forward references
        self._deferred_refs: list[tuple[int, str, frozenset[str]]] = []

    # ------------------------------------------------------------------
    # Incremental consumption
    # ------------------------------------------------------------------
    def consume_line(self, raw: str) -> tuple[bool, Optional[str]]:
        """Consume one raw line. Returns (ok, error_message_or_None)."""
        self._line_no += 1
        line_no = self._line_no

        def err(msg: str) -> tuple[bool, Optional[str]]:
            return False, f'Line {line_no}: {msg}'

        if raw.lstrip().startswith('#'):
            return True, None
        stripped = _strip_line_comment(raw).strip()
        if not stripped:
            return True, None

        indented = raw[:len(raw) - len(raw.lstrip())] != ''

        # -- metadata block body (indented) -----------------------------
        if indented:
            if not self._in_metadata:
                return err('indented line outside a metadata block')
            if ':' in stripped:
                key, _, value = stripped.partition(':')
                key = key.strip()
                if not _META_KEY_RE.match(key):
                    return err(f'invalid metadata key {key!r}')
                try:
                    _parse_value(value.strip())
                except ValueError as e:
                    return err(f'bad metadata value: {e}')
            return True, None  # block-scalar continuation (no ':')

        tokens = stripped.split()
        first = tokens[0]

        # -- header lines: part: / material: / metadata: -----------------
        if first.endswith(':'):
            key = first[:-1].lower()
            value = stripped[len(first):].strip()
            if key == 'part':
                if self._name is not None:
                    return err("duplicate 'part:' line")
                if not value:
                    return err("'part:' needs a name")
                self._name = value
                self._in_metadata = False
            elif key == 'material':
                if self._material is not None:
                    return err("duplicate 'material:' line")
                if not value:
                    return err("'material:' needs a SCRIPT string")
                self._material = value
                self._in_metadata = False
            elif key == 'metadata':
                self._in_metadata = True
            else:
                return err(f'unknown header line {stripped!r} '
                           f"(expected part:, material:, metadata:, "
                           f"a primitive, or an operation)")
            return True, None

        # -- operation lines ---------------------------------------------
        if first in _OP_KEYWORDS:
            self._in_metadata = False
            targets = tokens[1:]
            if not targets:
                return err(f"operation {first!r} needs at least one target")
            known_now = frozenset(self._id_set | self._op_results)
            for t in targets:
                if not _ID_RE.match(t):
                    return err(f'invalid id {t!r} in operation')
                if t not in known_now:
                    # May be a primitive defined later in the file (the
                    # builder builds all primitives before running ops);
                    # resolve at finish().
                    self._deferred_refs.append((line_no, t, known_now))
            self._op_counter += 1
            self._op_results.add(f'op_{self._op_counter}_{first}')
            return True, None

        # -- primitive lines ----------------------------------------------
        m = _PRIMITIVE_LINE_RE.match(stripped)
        if m:
            ptype, pid, rest = m.groups()
            self._in_metadata = False
            if ptype not in KNOWN_TYPES:
                return err(f'unknown primitive type {ptype!r}. '
                           f'Known: {sorted(KNOWN_TYPES)}')
            if not _ID_RE.match(pid):
                return err(f'invalid primitive id {pid!r}')
            if pid in self._id_set:
                return err(f'duplicate primitive id {pid!r}')
            args = _parse_kv_pairs(rest)
            if not args:
                return err('primitive needs at least one key=value argument')
            for k, v in args.items():
                if k not in ARG_KEYS[ptype]:
                    return err(f'unknown argument {k!r} for {ptype!r}. '
                               f'Known: {sorted(ARG_KEYS[ptype])}')
                problem = self._check_value(ptype, k, v)
                if problem:
                    return err(problem)
            problem = self._check_cross_keys(ptype, args)
            if problem:
                return err(problem)
            self._id_set.add(pid)
            return True, None

        return err(f'could not parse line: {stripped!r}')

    # ------------------------------------------------------------------
    # Value-level checks
    # ------------------------------------------------------------------
    @staticmethod
    def _check_value(ptype: str, key: str, value: Any) -> Optional[str]:
        kind = ARG_KEYS[ptype][key]
        if kind == _LENGTH:
            if not _is_num(value) or value <= 0:
                return (f"argument {key!r} of {ptype!r} must be a positive "
                        f"number, got {value!r}")
        elif kind == _VEC3:
            if not (isinstance(value, list) and len(value) == 3
                    and all(_is_num(v) for v in value)):
                return (f"argument {key!r} of {ptype!r} must be a "
                        f"[x, y, z] list of numbers, got {value!r}")
        elif kind == _BBOX:
            ok = (isinstance(value, list) and len(value) == 2
                  and all(isinstance(p, list) and len(p) == 3
                          and all(_is_num(v) for v in p) for p in value))
            if not ok:
                return (f"argument {key!r} of {ptype!r} must be a "
                        f"[[xmin,ymin,zmin],[xmax,ymax,zmax]] list, "
                        f"got {value!r}")
            bmin, bmax = value
            if any(not (bmin[i] < bmax[i]) for i in range(3)):
                return (f"argument {key!r} of {ptype!r}: bbox min must be "
                        f"< max on every axis, got {value!r}")
        elif kind == _EXTENT:
            if not (isinstance(value, list) and len(value) == 3
                    and all(_is_num(v) and v > 0 for v in value)):
                return (f"argument {key!r} of {ptype!r} must be a "
                        f"[x, y, z] list of positive numbers, got {value!r}")
        return None

    @staticmethod
    def _check_cross_keys(ptype: str, args: dict) -> Optional[str]:
        if ptype == 'pipe' and 'r_inner' in args and 'r_outer' in args:
            if not (args['r_inner'] < args['r_outer']):
                return "pipe needs r_inner < r_outer"
        if 'beam_r' in args and 'cell_size' in args:
            if not (args['beam_r'] < args['cell_size']):
                return "lattice needs beam_r < cell_size"
        return None

    # ------------------------------------------------------------------
    # Final validation
    # ------------------------------------------------------------------
    def finish(self) -> tuple[bool, list[str]]:
        """Call after the last line. Returns (ok, all_errors)."""
        errors: list[str] = []
        for line_no, target, _known in self._deferred_refs:
            if target not in self._id_set:
                errors.append(f'Line {line_no}: operation references '
                              f'undefined id {target!r}')
        if self._material is None:
            errors.append("Missing required 'material:' line")
        if not self._id_set:
            errors.append('No primitives defined '
                          '-- need at least one geometry line')
        return (not errors), errors


# ----------------------------------------------------------------------
# Document-level convenience
# ----------------------------------------------------------------------
def validate_document(text: str) -> list[str]:
    """Validate a whole .script document. Returns a list of errors ([] = valid)."""
    g = ScastGrammar()
    errors: list[str] = []
    for line in text.splitlines():
        ok, e = g.consume_line(line)
        if not ok and e is not None:
            errors.append(e)
    ok, finish_errors = g.finish()
    errors.extend(finish_errors)
    return errors


# ----------------------------------------------------------------------
# Reference generator (always-grammar-valid documents)
# ----------------------------------------------------------------------
MATERIAL_POOL = [
    # Only SCRIPT strings already proven to parse in the repo's own
    # examples; swap in anything the SCRIPT parser accepts.
    '[[bcc]] Fe',
    '[[fcc]] Fe<~0.7>Ni<~0.3>',
    '[[Rutile]] Ti(O)2',
]


def _fmt(v: Any) -> str:
    return f'{v:g}' if isinstance(v, float) else str(v)


def _vec3(v) -> str:
    return '[' + ','.join(_fmt(x) for x in v) + ']'


def _bbox(bmin, bmax) -> str:
    return '[' + _vec3(bmin) + ',' + _vec3(bmax) + ']'


def generate_part(rng: random.Random, archetype: Optional[str] = None) -> str:
    """Emit a random, grammar-valid .script part document.

    Every choice is drawn from the grammar's valid space, so the output is
    valid by construction. This is the Python reference generator behind the
    generation-validity test; the GBNF file plays the same role for a
    token-level LLM.
    """
    kind = archetype or rng.choice(['vessel', 'scaffold', 'lattice'])
    lines: list[str] = []
    lines.append(f'part: generated_{kind}_{rng.randint(100, 999)}')
    lines.append(f'material: {rng.choice(MATERIAL_POOL)}')
    lines.append('')
    if rng.random() < 0.5:
        lines.append('metadata:')
        lines.append(f'  intent: generated {kind} test part')
        lines.append('  origin: scast.constrained_gen reference generator')
        lines.append('')

    state = {'op_counter': 0, 'current': ''}

    def emit_op(opkind: str, *tools: str) -> None:
        state['op_counter'] += 1
        lines.append(f'{opkind} {state["current"]} ' + ' '.join(tools))
        state['current'] = f'op_{state["op_counter"]}_{opkind}'

    if kind == 'vessel':
        r, h = rng.uniform(20, 60), rng.uniform(80, 240)
        lines.append(f'cylinder vessel r={_fmt(r)} h={_fmt(h)}')
        state['current'] = 'vessel'
        for i in range(rng.randint(1, 3)):
            pid = f'port_{i}'
            cz = rng.uniform(-h / 2 + 10, h / 2 - 10)
            lines.append(f'cylinder {pid} r={_fmt(rng.uniform(4, 10))} '
                         f'h={_fmt(rng.uniform(20, 60))} center='
                         + _vec3([0, rng.uniform(-10, 10), cz]))
            emit_op('subtract', pid)

    elif kind == 'scaffold':
        r, h = rng.uniform(20, 50), rng.uniform(80, 200)
        lines.append(f'cylinder vessel r={_fmt(r)} h={_fmt(h)}')
        state['current'] = 'vessel'
        pattern = rng.choice(['tpms_gyroid', 'tpms_schwarz',
                              'tpms_diamond', 'tpms_lidinoid'])
        a, hz = r * 0.9, h / 2 - 2
        lines.append(f'{pattern} scaffold '
                     f'unit_size={_fmt(rng.uniform(5, 10))} '
                     f'wall_thickness={_fmt(rng.uniform(0.5, 1.5))} bbox='
                     + _bbox([-a, -a, -hz], [a, a, hz]))
        emit_op('intersect', 'scaffold')
        for i in range(rng.randint(1, 2)):
            pid = f'port_{i}'
            cz = rng.uniform(-h / 2 + 10, h / 2 - 10)
            lines.append(f'cylinder {pid} r={_fmt(rng.uniform(4, 10))} '
                         f'h={_fmt(rng.uniform(20, 60))} center='
                         + _vec3([0, rng.uniform(-10, 10), cz]))
            emit_op('subtract', pid)

    else:  # lattice
        rr, tr = rng.uniform(40, 80), rng.uniform(8, 20)
        lines.append(f'ring yoke ring_r={_fmt(rr)} tube_r={_fmt(tr)}')
        state['current'] = 'yoke'
        lines.append(f'cylinder rotor_bore r={_fmt(rr * rng.uniform(0.95, 1.05))} '
                     f'h={_fmt(tr * 3)}')
        emit_op('subtract', 'rotor_bore')
        pattern = rng.choice(['lattice_body_centre', 'lattice_octahedron'])
        ext = 2 * (rr + tr)
        lines.append(f'{pattern} cooling cell_size={_fmt(rng.uniform(4, 10))} '
                     f'beam_r={_fmt(rng.uniform(0.5, 1.5))} extent='
                     + _vec3([ext, 2 * tr, ext]))
        emit_op('intersect', 'cooling')

    lines.append('')
    return '\n'.join(lines) + '\n'
