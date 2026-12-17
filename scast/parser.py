"""Parser for plain-text .script files.

Format (line-based, no grammar file):

    # comment
    part: <name>
    material: <SCRIPT string>

    metadata:
      key: value
      key: value

    <type> <id> <key>=<value> ...
    cylinder shell r=50 h=200

    union|subtract|intersect <target> <tool> ...
    subtract shell port_inlet port_outlet
"""
from __future__ import annotations

import os
import re
from typing import Any

from .spec import EngineeringSpec, PrimitiveSpec, OperationSpec
from .builder import PartBuilder

# Primitive lines: <type> <id> <key>=<value> ...
_PRIMITIVE_LINE_RE = re.compile(r'^\s*([a-z_]+)\s+(\S+)\s+(.*)$')

# Operation keywords
_OP_KEYWORDS = {'union', 'subtract', 'intersect'}


def _parse_list(s: str) -> list:
    """Parse '[a, b, [c, d], e]' into a Python list (nested-bracket aware)."""
    s = s.strip()
    if not (s.startswith('[') and s.endswith(']')):
        raise ValueError(f'not a list: {s!r}')
    inner = s[1:-1]
    items = []
    depth = 0
    buf = []
    for ch in inner:
        if ch == '[':
            depth += 1
            buf.append(ch)
        elif ch == ']':
            depth -= 1
            buf.append(ch)
        elif ch == ',' and depth == 0:
            items.append(''.join(buf).strip())
            buf = []
        else:
            buf.append(ch)
    last = ''.join(buf).strip()
    if last:
        items.append(last)
    return [_parse_value(x) for x in items]


def _parse_value(s: str) -> Any:
    """Parse a value string into Python: number, list, bool, or string."""
    s = s.strip()
    if s.startswith('[') and s.endswith(']'):
        return _parse_list(s)
    if s.startswith('"') and s.endswith('"') and len(s) >= 2:
        return s[1:-1]
    if s.lower() == 'true':
        return True
    if s.lower() == 'false':
        return False
    if s.lower() in ('none', 'null'):
        return None
    try:
        return int(s)
    except ValueError:
        pass
    try:
        return float(s)
    except ValueError:
        pass
    return s


def _parse_kv_pairs(rest: str) -> dict[str, Any]:
    """Extract key=value pairs from a primitive line's tail (bracket-aware)."""
    args: dict[str, Any] = {}
    i = 0
    rest = rest.strip()
    while i < len(rest):
        while i < len(rest) and rest[i] in ' \t':
            i += 1
        if i >= len(rest):
            break
        key_start = i
        while i < len(rest) and (rest[i].isalnum() or rest[i] == '_'):
            i += 1
        key = rest[key_start:i]
        if not key:
            break
        if i >= len(rest) or rest[i] != '=':
            while i < len(rest) and rest[i] not in ' \t':
                i += 1
            continue
        i += 1
        if i >= len(rest):
            args[key] = ''
            break
        if rest[i] == '"':
            end = rest.find('"', i + 1)
            if end < 0:
                end = len(rest)
            args[key] = rest[i+1:end]
            i = end + 1
        elif rest[i] == '[':
            depth = 0
            j = i
            while j < len(rest):
                if rest[j] == '[':
                    depth += 1
                elif rest[j] == ']':
                    depth -= 1
                    if depth == 0:
                        j += 1
                        break
                j += 1
            args[key] = _parse_value(rest[i:j])
            i = j
        else:
            val_start = i
            while i < len(rest) and rest[i] not in ' \t':
                i += 1
            args[key] = _parse_value(rest[val_start:i])
    return args


def _strip_line_comment(raw: str) -> str:
    """Strip a trailing # comment, but preserve # inside brackets/quotes
    (e.g. SCRIPT tokens like [[Pt_111]])."""
    in_quotes = False
    in_brackets = 0
    out = []
    for i, ch in enumerate(raw):
        if ch == '"' and in_brackets == 0:
            in_quotes = not in_quotes
            out.append(ch)
        elif ch == '[':
            in_brackets += 1
            out.append(ch)
        elif ch == ']':
            if in_brackets > 0:
                in_brackets -= 1
            out.append(ch)
        elif ch == '#' and not in_quotes and in_brackets == 0:
            if i == 0 or raw[i-1] in ' \t':
                break
            out.append(ch)
        else:
            out.append(ch)
    return ''.join(out)


def _is_primitive_line(line: str, known_types: set[str]) -> bool:
    tokens = line.split()
    if len(tokens) < 2:
        return False
    return tokens[0] in known_types


def parse_script_text(text: str, default_name: str = 'part') -> EngineeringSpec:
    """Parse plain-text .script file content into an EngineeringSpec."""
    lines = text.splitlines()
    name = default_name
    material = None
    metadata: dict[str, Any] = {}
    in_metadata = False
    primitives: list[PrimitiveSpec] = []
    operations: list[OperationSpec] = []

    known_types = set(PartBuilder.PRIMITIVE_BUILDERS.keys())

    for lineno, raw in enumerate(lines, 1):
        if raw.lstrip().startswith('#'):
            continue
        stripped = _strip_line_comment(raw).strip()
        if not stripped:
            continue

        is_indented = raw[:len(raw) - len(raw.lstrip())] != ''
        if is_indented and in_metadata and ':' in stripped:
            key, _, value = stripped.partition(':')
            metadata[key.strip()] = _parse_value(value.strip())
            continue
        if is_indented and in_metadata:
            continue  # block-scalar continuation

        if not _is_primitive_line(stripped, known_types) \
           and not (stripped.split() and stripped.split()[0] in _OP_KEYWORDS) \
           and ':' in stripped:
            key, _, value = stripped.partition(':')
            key = key.strip().lower()
            value = value.strip()
            if key == 'part':
                name = value
                in_metadata = False
            elif key == 'material':
                material = value
                in_metadata = False
            elif key == 'metadata':
                in_metadata = True
            else:
                # Unknown header keys are collected as metadata (free-form
                # key: value lines are allowed anywhere a header is).
                metadata[key] = _parse_value(value)
            continue

        tokens = stripped.split()
        if tokens and tokens[0] in _OP_KEYWORDS:
            op = tokens[0]
            targets = tokens[1:]
            if not targets:
                raise ValueError(
                    f'Line {lineno}: operation {op!r} needs at least one target')
            operations.append(OperationSpec(op=op, targets=targets))
            continue

        m = _PRIMITIVE_LINE_RE.match(stripped)
        if m:
            ptype, pid, rest = m.groups()
            if ptype not in known_types:
                raise ValueError(
                    f'Line {lineno}: unknown primitive type {ptype!r}. '
                    f'Known: {sorted(known_types)}')
            args = _parse_kv_pairs(rest)
            primitives.append(PrimitiveSpec(id=pid, type=ptype, args=args))
            continue

        raise ValueError(f'Line {lineno}: could not parse: {stripped!r}')

    if material is None:
        raise ValueError('Missing required "material:" line in .script file')
    if not primitives:
        raise ValueError('No primitives defined -- need at least one geometry line')

    return EngineeringSpec(
        name=name, material=material,
        geometry=primitives, operations=operations,
        metadata=metadata,
    )


def parse_script_file(path) -> EngineeringSpec:
    """Parse a .script file from disk."""
    path = os.fspath(path)
    with open(path, 'r', encoding='utf-8') as f:
        text = f.read()
    default_name = os.path.splitext(os.path.basename(path))[0]
    return parse_script_text(text, default_name=default_name)
