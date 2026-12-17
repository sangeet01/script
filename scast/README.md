# scast — SCRIPT Cast

**Cast 3D engineering geometry from SCRIPT materials.**

scast connects the [SCRIPT](https://github.com/sangeet01/script) chemical notation with the [PicoGK](https://github.com/leap71/PicoGK) geometry kernel (via the [pycogk](https://pypi.org/project/pycogk/) Python bindings). You write a plain-text `.script` file pairing a SCRIPT material string (e.g. `[[bcc]] Fe`) with engineering primitives (cylinders, TPMS scaffolds, beam lattices); scast builds the 3D part, previews it, and exports STL.

```
   heat_exchanger.script       ← plain text, human + AI editable
            │
            ▼
   scast parser                ← line-based, no grammar file
            │
            ▼
   SCRIPT parser               ← validates the material string
            │
            ▼
   PartBuilder                 ← analytic SDFs + lattice generators
            │
            ├── dry-run (any platform): API trace + matplotlib preview
            │
            └── live (Windows / macOS ARM): pycogk voxels → mesh → STL
```

## Install

SCast and the SCRIPT Python package live together in the SCRIPT repository.
Run SCast commands from the repository root:

```powershell
python -m pip install pycogk matplotlib numpy  # pycogk is needed for live mode
```

The CLI adds the repository root to the import path so it can import the
`script/` package. Outside this repository layout, install `linearscript` or add
the SCRIPT source directory to `PYTHONPATH`.

## The `.script` file format

```
# Comments start with #
part: counterflow_heat_exchanger
material: [[Rutile]] Ti(O)2

metadata:
  intent: counterflow heat exchanger
  operating_temp_C: 50-400

# Primitives: <type> <id> <key>=<value> ...
cylinder shell r=50 h=200
lattice_body_centre tube_bundle cell_size=8 beam_r=1 extent=[40,180,40]
cylinder port_inlet r=8 h=60 center=[0,50,100]
cylinder port_outlet r=8 h=60 center=[0,-50,-100]

# Operations: union | subtract | intersect <target> <tool> ...
subtract shell port_inlet port_outlet
union shell tube_bundle
```

**Required:** one `material:` line (any valid SCRIPT string), at least one primitive line.

### Primitive types

| Type | Key args | What it builds |
|---|---|---|
| `cylinder` | `r`, `h`, `center` | Solid cylinder along Z |
| `sphere` | `r`, `center` | Sphere |
| `box` | `w`, `d`, `h`, `center` | Axis-aligned box |
| `pipe` | `r_inner`, `r_outer`, `h`, `center` | Hollow cylinder |
| `ring` | `ring_r`, `tube_r`, `center` | Torus |
| `cone` | `r_start`, `r_end`, `h`, `center` | Truncated cone (nozzle) |
| `tpms_gyroid` | `unit_size`, `wall_thickness`, `bbox` | Gyroid TPMS scaffold |
| `tpms_schwarz` | `unit_size`, `wall_thickness`, `bbox` | Schwarz-P scaffold |
| `tpms_diamond` | `unit_size`, `wall_thickness`, `bbox` | Schwarz-D scaffold |
| `tpms_lidinoid` | `unit_size`, `wall_thickness`, `bbox` | Lidinoid scaffold |
| `lattice_body_centre` | `cell_size`, `beam_r`, `extent` | BCC beam lattice |
| `lattice_octahedron` | `cell_size`, `beam_r`, `extent` | Octahedron lattice |

### Operations

| Op | Meaning |
|---|---|
| `union a b c` | Boolean-add b and c into a |
| `subtract a b` | Boolean-subtract b (and c...) from a |
| `intersect a b` | Boolean-intersect a with b |

Operations run in file order; the result of operation *N* is addressable as `op_N_<kind>` (e.g. `op_1_union`). Chain through those result ids when a later operation must not discard an earlier one:

```
subtract shell port_inlet port_outlet
union op_1_subtract tube_bundle      # NOT 'union shell tube_bundle' --
                                    # that would re-add the raw shell and
                                    # re-fill the port holes
```

All four examples chain this way, and `tests/test_scast.py::test_rocket_chamber_wall_profile` asserts the resulting wall geometry numerically from the boolean-evaluated voxel field.

## Commands

```powershell
# Validate + build + show the API trace + save a matplotlib preview.
# The preview renders the FINAL solid (operations actually applied) when
# every operand is SDF-backed; parts with beam lattices fall back to
# per-primitive slice previews.
New-Item -ItemType Directory -Force -Path 'scast\run_out' | Out-Null
python -m scast build scast\examples\rocket_chamber.script --preview scast\run_out\rocket_chamber.png --no-trace

# Validate everything the file can be checked for: it parses, the SCRIPT
# material is real chemistry, the dry-run build succeeds, and every traced
# pycogk call matches the installed pycogk API (skipped with a notice when
# pycogk is not installed).
python -m scast validate scast\examples\reactor.script

# Build parts from plain dicts instead of .script files (same geometry)
python scast\examples\programmatic_demo.py

# Open in the pycogk vedo viewer (Windows / macOS ARM only)
python -m scast view scast\examples\heat_exchanger.script

# Export STL (Windows / macOS ARM only)
python -m scast export scast\examples\heat_exchanger.script --stl out.stl
```

## Python API

```python
from scast import parse_script_file, PartBuilder, preview_solid_offline

spec = parse_script_file('scast/examples/rocket_chamber.script')
builder = PartBuilder(dry_run=True)
part = builder.build(spec)
print(part.summary())
# Final solid: marching-cubes mesh + XZ cross-section of the evaluated
# boolean chain (subtractions and intersections are visible).
preview_solid_offline(part, path='scast/run_out/rocket_chamber.png')
```

`preview_offline(part, path)` draws each primitive separately (works for lattice parts too); `evaluate_final_field(part)` returns the boolean-evaluated signed voxel field itself, which the tests use for geometric assertions.

The API trace a dry-run build emits can be checked against the installed pycogk bindings — on any platform where `pip install pycogk` works, so a method rename in a future pycogk release is caught before the part is ever built live (methods are checked in snake_case and legacy CamelCase, so traces validate across both naming generations):

```python
from scast import (parse_script_file, PartBuilder,
                   validate_trace_against_installed_pycogk)

spec = parse_script_file('scast/examples/heat_exchanger.script')
part = PartBuilder(dry_run=True).build(spec)
assert validate_trace_against_installed_pycogk(part) == []
```

`scast/examples/programmatic_demo.py` shows the dict-spec path (`EngineeringSpec.from_dict`) for all four worked parts.

Live mode (Windows / macOS ARM):

```python
from scast import parse_script_file, PartBuilder, view_live, export_stl

spec = parse_script_file('scast/examples/heat_exchanger.script')
part = PartBuilder(dry_run=False).build(spec)
export_stl(part, 'scast/run_out/heat_exchanger.stl')   # or view_live(part)
```

## Why no grammar file (for parsing) — and a grammar file (for generation)?

Parsing stays line-based: SCRIPT's LALR grammar is purpose-built for molecules, and engineering primitives are a different concern — a line-based text format keeps the connection between the two worlds trivially simple for both humans and AI to write and edit. One `.script` file, one command, iterate.

But *constrained generation* is a different question from parsing. `scast/constrained_gen.py` and `scast/grammar_scast.gbnf` give an LLM a hard guardrail so it can emit whole parts, not just molecules:

```python
from scast import validate_document, generate_part

errs = validate_document(open('scast/examples/rocket_chamber.script').read())
assert errs == []            # line-precise errors otherwise

text = generate_part(random.Random(42))   # random, grammar-valid part
docs = [generate_part(random.Random(i)) for i in range(200)]
assert all(validate_document(d) == [] for d in docs)
```

`ScastGrammar` is deliberately **stricter than the parser**: the parser is permissive for hand-writing; the grammar is strict so generated text is load-bearing (Tier-1: unknown primitive/argument, non-positive dimensions, bad bbox/extent shape, duplicate ids, missing material; Tier-2 at `finish()`: operation targets that never resolve to a primitive or an earlier `op_N_<kind>` result).

For token-level constrained decoding, feed `scast/grammar_scast.gbnf` to llama.cpp (`grammar_file`) or any llguidance-style engine: the model can only emit structurally valid part files, and `ScastGrammar` remains the authoritative value-level gate afterwards (radii > 0, `r_inner < r_outer`, `beam_r < cell_size`, reference existence — checks no regular grammar can express). This is the engineering-side twin of the repo's `script/constrained_decoder.py`, completing the LLM loop: molecule *and* part under constrained decoding.

## Platform support

| Mode | Platforms | What you get |
|---|---|---|
| dry-run | Linux, macOS, Windows | Parse + validate + API trace + preview PNG (final-solid render needs `pip install scikit-image`; per-primitive slices otherwise) |
| live | Windows (x64), macOS (ARM) | Real pycogk voxels → mesh → vedo viewer → STL |

The pycogk pip package bundles the native runtime for `win-x64` and `osx-arm64` only. On Linux, live mode raises `PicoGKLoadError` — use dry-run.

## Layout

```
scast/
├── __init__.py       # package exports
├── spec.py           # EngineeringSpec / PrimitiveSpec / OperationSpec
├── parser.py         # .script file parser (line-based)
├── materials.py      # SCRIPT material validation + rendering hints
├── sdf.py            # analytic SDFs: 6 base shapes + 4 TPMS
├── lattice_gen.py    # BCC + octahedron beam generators
├── builder.py        # PartBuilder (dry-run trace + live voxels)
├── viewer.py         # view_live (vedo) + preview_offline + preview_solid_offline
├── constrained_gen.py # ScastGrammar (strict validator) + generate_part
├── grammar_scast.gbnf # llama.cpp constrained-decoding grammar
├── exporter.py       # export_stl / export_vdb
├── validate.py       # trace check against the installed pycogk API
├── cli.py            # python -m scast
├── examples/         # 4 worked .script files + preview PNGs + programmatic_demo.py
└── tests/            # pytest suite (core + generation-validity + trace validation)
```
