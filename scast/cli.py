"""scast command-line interface.

Usage:
    python -m scast build    <file.script> [--preview [out.png]]
    python -m scast view     <file.script>          (live, needs native runtime)
    python -m scast export   <file.script> --stl out.stl   (live)
    python -m scast validate <file.script>   (parse + material + build + API check)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        prog='scast',
        description='Cast 3D engineering geometry from SCRIPT materials.')
    sub = p.add_subparsers(dest='cmd', required=True)

    # build
    b = sub.add_parser('build', help='Parse + build + validate + optional preview')
    b.add_argument('file', help='Path to .script file')
    b.add_argument('--preview', nargs='?', const=None, default=None,
                   help='Save a matplotlib preview PNG (default: <name>.png)')
    b.add_argument('--no-trace', action='store_true',
                   help='Suppress the API trace print')

    # view
    v = sub.add_parser('view', help='Open in the pycogk vedo viewer (live)')
    v.add_argument('file', help='Path to .script file')
    v.add_argument('--voxel-size', type=float, default=None,
                   help='Override voxel size (mm)')

    # export
    e = sub.add_parser('export', help='Export STL (live, needs native runtime)')
    e.add_argument('file', help='Path to .script file')
    e.add_argument('--stl', required=True, help='Output STL path')
    e.add_argument('--vdb', default=None, help='Optional output VDB path')

    # validate
    val = sub.add_parser('validate', help='Just validate the .script file')
    val.add_argument('file', help='Path to .script file')

    args = p.parse_args(argv)

    # Make the SCRIPT package at the repository root importable.
    repo_root = Path(__file__).resolve().parents[1]
    if repo_root.is_dir() and str(repo_root) not in sys.path:
        sys.path.insert(0, str(repo_root))

    from .parser import parse_script_file
    from .builder import PartBuilder
    from .materials import validate_script_material, material_hints
    from .viewer import preview_offline, preview_solid_offline

    # --- validate ---
    if args.cmd == 'validate':
        try:
            spec = parse_script_file(args.file)
        except Exception as exc:
            sys.stderr.write(f'[error] {exc}\n')
            return 1
        ok, msg = validate_script_material(spec.material)
        print(f'  Part:       {spec.name}')
        print(f'  Material:   {spec.material}')
        print(f'  SCRIPT:     {"OK" if ok else "FAIL"} -- {msg}')
        if not ok:
            return 1

        # Dry-run build: geometry errors + the API trace
        part = PartBuilder(dry_run=True).build(spec)
        print(f'  Primitives: {len(spec.geometry)}')
        for g in spec.geometry:
            print(f'    - {g.type:22s} {g.id}')
        print(f'  Operations: {len(spec.operations)}')
        print(f'  API calls:  {len(part.api_trace)}')
        if part.errors:
            print(f'  ERRORS ({len(part.errors)}):')
            for err in part.errors[:5]:
                print(f'    - {err[:200]}')
            return 1

        # Check the trace against the installed pycogk API (if importable)
        from .validate import (pycogk_available,
                               validate_trace_against_installed_pycogk)
        if not pycogk_available():
            print('  pycogk:     not installed -- skipped the API trace check '
                  '(pip install pycogk to enable)')
            return 0
        errs = validate_trace_against_installed_pycogk(part)
        if errs:
            print(f'  pycogk:     {len(errs)} API mismatches')
            for e in errs[:5]:
                print(f'    - {e[:200]}')
            return 1
        print('  pycogk:     every traced call matches the installed API')
        return 0

    # --- build ---
    if args.cmd == 'build':
        try:
            spec = parse_script_file(args.file)
        except Exception as exc:
            sys.stderr.write(f'[error] {exc}\n')
            return 1

        ok, msg = validate_script_material(spec.material)
        print(f'  Part:       {spec.name}')
        print(f'  Material:   {spec.material}')
        print(f'  SCRIPT:     {"OK" if ok else "FAIL"} -- {msg}')
        if not ok:
            return 1

        builder = PartBuilder(dry_run=True)
        part = builder.build(spec)
        hints = material_hints(spec.material)
        print(f'  Voxel size: {hints.get("voxel_size", 0.5)} mm '
              f'({hints.get("class", "?")})')
        print(f'  Primitives: {len(spec.geometry)}')
        print(f'  Operations: {len(spec.operations)}')
        print(f'  API calls:  {len(part.api_trace)}')
        if part.errors:
            print(f'  ERRORS ({len(part.errors)}):')
            for err in part.errors[:5]:
                print(f'    - {err[:200]}')
            return 1

        if not args.no_trace:
            print()
            print(PartBuilder.trace_to_text(part))

        if args.preview is not None or '--preview' in sys.argv:
            out = args.preview or Path(args.file).with_suffix('.png')
            # Prefer the boolean-solid preview (operations actually
            # applied); fall back to per-primitive slices when the part
            # has lattice primitives or scikit-image is missing.
            fig = preview_solid_offline(part, path=str(out))
            mode = 'final solid, operations applied'
            if fig is None:
                fig = preview_offline(part, path=str(out))
                mode = 'per-primitive slices'
            if fig is not None:
                print(f'\n  Preview:    {out} ({mode})')
            else:
                print('\n  Preview:     nothing to render')
        return 0

    # --- view (live) ---
    if args.cmd == 'view':
        try:
            spec = parse_script_file(args.file)
        except Exception as exc:
            sys.stderr.write(f'[error] {exc}\n')
            return 1
        builder = PartBuilder(dry_run=False)
        part = builder.build(spec)
        if part.errors:
            for err in part.errors:
                sys.stderr.write(f'[error] {err}\n')
            return 1
        from .viewer import view_live
        view_live(part, voxel_size=args.voxel_size)
        return 0

    # --- export (live) ---
    if args.cmd == 'export':
        try:
            spec = parse_script_file(args.file)
        except Exception as exc:
            sys.stderr.write(f'[error] {exc}\n')
            return 1
        builder = PartBuilder(dry_run=False)
        part = builder.build(spec)
        if part.errors:
            for err in part.errors:
                sys.stderr.write(f'[error] {err}\n')
            return 1
        from .exporter import export_stl, export_vdb
        stl_path = export_stl(part, args.stl)
        print(f'  STL: {stl_path}')
        if args.vdb:
            vdb_path = export_vdb(part, args.vdb)
            print(f'  VDB: {vdb_path}')
        return 0

    return 0


if __name__ == '__main__':
    sys.exit(main())
