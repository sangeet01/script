"""Validate a scast API trace against the installed pycogk runtime.

The scast dry-run builder emits a trace of the pycogk calls it *would*
execute. On a machine that has the pycogk Python package installed
(``pip install pycogk``), every call in that trace can be verified
against the real installed API surface -- classes, methods, both the
snake_case (pythonic) and legacy CamelCase spellings.

This closes the loop between dry-run and live mode: if a pycogk
release renames a method, validation flags the exact trace entry
*before* the part is ever built live, on any platform.

pycogk imports are lazy: this module (and the whole scast package)
stays importable on machines without pycogk; ``pycogk_available()``
tells you whether the check can run there.

Example
-------
    from scast import parse_script_file, PartBuilder
    from scast.validate import validate_trace_against_installed_pycogk

    spec = parse_script_file('scast/examples/heat_exchanger.script')
    part = PartBuilder(dry_run=True).build(spec)
    problems = validate_trace_against_installed_pycogk(part)
    # [] -- every traced call matches the installed pycogk API
"""
from __future__ import annotations

from typing import Any


class PycogkNotInstalled(RuntimeError):
    """Raised when the pycogk Python package cannot be imported."""


def _api_index() -> dict[str, Any]:
    """Import pycogk lazily and index its public API surface.

    Walks the four modules of the pycogk bindings (``picogk``,
    ``shape_kernel``, ``lattice_library``, ``implicit_library``) and
    collects every public class or callable under its name.
    """
    try:
        import picogk
        import shape_kernel
        import lattice_library
        import implicit_library
    except ImportError as exc:
        raise PycogkNotInstalled(
            f'cannot import the pycogk Python package ({exc}); '
            'install it with `pip install pycogk`'
        ) from exc

    index: dict[str, Any] = {}
    for mod in (picogk, shape_kernel, lattice_library, implicit_library):
        for name in dir(mod):
            if name.startswith('_'):
                continue
            obj = getattr(mod, name)
            if isinstance(obj, type) or callable(obj):
                index[name] = obj
    return index


def pycogk_available() -> bool:
    """True when the pycogk Python package is importable on this machine."""
    try:
        _api_index()
        return True
    except PycogkNotInstalled:
        return False


def validate_trace_against_installed_pycogk(part: Any) -> list[str]:
    """Verify every call in ``part.api_trace`` against installed pycogk.

    Returns a list of human-readable errors. Empty list means every
    traced call references a real class and method of the installed
    pycogk API (methods are checked in snake_case and legacy CamelCase,
    so traces validate across both pycogk naming generations).

    When pycogk is not installed, returns a single explanatory message
    instead of raising -- callers can distinguish this case with
    ``pycogk_available()`` first.
    """
    try:
        api_index = _api_index()
    except PycogkNotInstalled as exc:
        return [str(exc)]

    errors: list[str] = []
    for i, entry in enumerate(part.api_trace, 1):
        call = entry['call']

        if '.' in call:
            # Method call, e.g. 'Voxels.bool_add' / 'Mesh.from_voxels'
            cls_name, method_name = call.split('.', 1)
            cls = api_index.get(cls_name)
            if cls is None:
                errors.append(f'call {i}: {call} -- class {cls_name!r} '
                             'not in the installed pycogk API')
                continue
            camel = ''.join(p.title() for p in method_name.split('_'))
            if not any(hasattr(cls, n) for n in (method_name, camel)):
                errors.append(f'call {i}: {call} -- method not found on '
                             f'{cls_name} (tried {method_name!r}, {camel!r})')
        else:
            # Bare constructor call, e.g. 'LocalFrame'
            if call not in api_index and not call.startswith('Frames.from_'):
                errors.append(f'call {i}: {call} -- '
                             'not in the installed pycogk API')
    return errors
