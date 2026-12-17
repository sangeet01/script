"""scast package tests (offline -- no native runtime needed)."""
import os
import sys
from pathlib import Path
import subprocess

import pytest

# Make both the repo root and scast's parent importable
HERE = Path(__file__).resolve().parent
PKG_ROOT = HERE.parent
REPO_ROOT = PKG_ROOT.parent
sys.path.insert(0, str(REPO_ROOT))

from scast.parser import parse_script_text, parse_script_file
from scast.spec import EngineeringSpec
from scast.builder import PartBuilder
from scast.sdf import make_sdf, sdf_tpms
from scast.lattice_gen import gen_body_centre_lattice, gen_octahedron_lattice


# ----------------------------------------------------------------------
# Parser tests
# ----------------------------------------------------------------------

SAMPLE = """
# a comment
part: test_part
material: [[bcc]] Fe

metadata:
  intent: unit test

cylinder shell r=10 h=50
tpms_gyroid scaff unit_size=5 wall_thickness=0.5 bbox=[[-10,-10,-10],[10,10,10]]

subtract shell scaff
union shell scaff
"""

def test_parse_basic():
    spec = parse_script_text(SAMPLE)
    assert spec.name == 'test_part'
    assert spec.material == '[[bcc]] Fe'
    assert len(spec.geometry) == 2
    assert len(spec.operations) == 2
    assert spec.geometry[0].type == 'cylinder'
    assert spec.geometry[0].args['r'] == 10
    assert spec.geometry[1].args['unit_size'] == 5.0

def test_parse_nested_bbox():
    spec = parse_script_text(SAMPLE)
    bbox = spec.geometry[1].args['bbox']
    assert bbox == [[-10, -10, -10], [10, 10, 10]]

def test_parse_missing_material_raises():
    with pytest.raises(ValueError, match='material'):
        parse_script_text('cylinder a r=1 h=2')

def test_parse_unknown_type_raises():
    with pytest.raises(ValueError, match='unknown primitive'):
        parse_script_text('material: Fe\nfrobnicate a r=1')

def test_parse_comment_only():
    with pytest.raises(ValueError, match='No primitives'):
        parse_script_text('# just a comment\nmaterial: Fe\n')

def test_parse_metadata_block():
    spec = parse_script_text(SAMPLE)
    assert spec.metadata['intent'] == 'unit test'


# ----------------------------------------------------------------------
# SDF tests
# ----------------------------------------------------------------------

def test_sdf_cylinder_inside_outside():
    fn, _ = make_sdf('cylinder', {'r': 10, 'h': 20})
    assert fn(0, 0, 0) < 0          # inside
    assert fn(0, 0, 15) > 0         # above the cap
    assert fn(0, 0, 9.9) < 0        # just inside the cap
    assert fn(15, 0, 0) > 0         # outside radially

def test_sdf_sphere():
    fn, _ = make_sdf('sphere', {'r': 5})
    assert fn(0, 0, 0) < 0
    assert fn(0, 0, 5) == pytest.approx(0, abs=1e-9)
    assert fn(0, 0, 10) == pytest.approx(5, abs=1e-9)

def test_sdf_tpms_periodic():
    """TPMS SDF should be periodic with the unit cell size."""
    us, wt = 10.0, 1.0
    v1 = sdf_tpms(0, 0, 0, pattern='gyroid', unit_size=us, wall_thickness=wt)
    v2 = sdf_tpms(us, 0, 0, pattern='gyroid', unit_size=us, wall_thickness=wt)
    assert v1 == pytest.approx(v2, abs=1e-9)

def test_sdf_all_types_produce_bounds():
    for ptype in ['cylinder', 'sphere', 'box', 'pipe', 'ring', 'cone',
                  'tpms_gyroid', 'tpms_schwarz', 'tpms_lidinoid',
                  'tpms_diamond']:
        fn, (bmin, bmax) = make_sdf(ptype, {})
        assert all(b < m for b, m in zip(bmin, bmax))


# ----------------------------------------------------------------------
# Lattice tests
# ----------------------------------------------------------------------

def test_body_centre_lattice_beams():
    beams = list(gen_body_centre_lattice(cell_size=10, beam_r=1,
                                          extent=(20, 20, 20)))
    # 2x2x2 cells: edges = 3 * 3*3*4 = 108, diagonals = 8 * 8 = 64 -> 172
    assert len(beams) > 50
    # Every beam has (start, end, r_a, r_b)
    a, b, ra, rb = beams[0]
    assert len(a) == 3 and len(b) == 3

def test_octahedron_lattice_beams():
    # extent=(5,5,5) + cell_size=10 -> exactly 1x1x1 cells = 1 octahedron
    beams = list(gen_octahedron_lattice(cell_size=10, beam_r=1,
                                         extent=(5, 5, 5)))
    # 1 cell: 8 top/bottom diagonals + 4 equator edges = 12 beams
    assert len(beams) == 12


# ----------------------------------------------------------------------
# Builder tests
# ----------------------------------------------------------------------

def test_builder_dry_run():
    spec = parse_script_text(SAMPLE)
    builder = PartBuilder(dry_run=True)
    part = builder.build(spec)
    assert not part.errors
    assert len(part.api_trace) > 0
    assert part.sdf_payloads  # both primitives stored SDFs

def test_builder_unknown_op_target():
    text = 'material: Fe\ncylinder a r=1 h=2\nunion a nonexistent'
    spec = parse_script_text(text)
    builder = PartBuilder(dry_run=True)
    part = builder.build(spec)
    assert any('unknown primitives' in e for e in part.errors)

def test_builder_live_boolean_chain_keeps_voxel_results(monkeypatch):
    class FakeVoxels:
        def __init__(self, name):
            self.name = name
            self.operations = []

        def bool_add(self, other):
            self.operations.append(('union', other.name))
            return FakeVoxels('union_result')

        def bool_subtract(self, other):
            self.operations.append(('subtract', other.name))
            return FakeVoxels('subtract_result')

        def bool_intersect(self, other):
            self.operations.append(('intersect', other.name))
            return FakeVoxels('intersect_result')

    extracted = []

    class FakeMesh:
        @staticmethod
        def from_voxels(voxels):
            extracted.append(voxels)
            return 'mesh'

    def build_fake_primitive(builder, primitive):
        vox_id = f'vox_{primitive.id}'
        builder._part.primitives[vox_id] = FakeVoxels(primitive.id)
        return vox_id

    monkeypatch.setattr(PartBuilder, '_build_sdf', build_fake_primitive)
    fake_picogk = type(sys)('picogk')
    setattr(fake_picogk, 'Mesh', FakeMesh)
    monkeypatch.setitem(sys.modules, 'picogk', fake_picogk)

    spec = parse_script_text(
        'material: Fe\n'
        'cylinder body r=10 h=20\n'
        'cylinder port r=2 h=20\n'
        'cylinder bore r=4 h=20\n'
        'union body port\n'
        'subtract op_1_union bore'
    )
    part = PartBuilder(dry_run=False).build(spec)

    assert not part.errors
    assert part.result == 'mesh'
    assert extracted[0].name == 'subtract_result'
    assert part.primitives['op_1_union'].name == 'union_result'


# ----------------------------------------------------------------------
# File-based tests
# ----------------------------------------------------------------------

EXAMPLES = PKG_ROOT / 'examples'
SCRIPT_PACKAGE = REPO_ROOT / 'script'

def test_cli_imports_script_package_from_repo_root():
    if not (SCRIPT_PACKAGE / '__init__.py').exists():
        pytest.skip('SCRIPT package not found at repository root')
    env = os.environ.copy()
    env.pop('PYTHONPATH', None)
    result = subprocess.run(
        [sys.executable, '-m', 'scast', 'validate',
         str(EXAMPLES / 'reactor.script')],
        cwd=REPO_ROOT, env=env, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stdout + result.stderr
    assert 'SCRIPT:     OK' in result.stdout

@pytest.mark.parametrize('command', ['validate', 'build'])
def test_cli_returns_failure_when_material_validation_fails(
        monkeypatch, command):
    import scast.materials as materials
    from scast.cli import main

    monkeypatch.setattr(
        materials, 'validate_script_material',
        lambda _material: (False, 'invalid material'))
    args = [command, str(EXAMPLES / 'reactor.script')]
    if command == 'build':
        args.append('--no-trace')
    assert main(args) == 1

@pytest.mark.parametrize('fname', [
    'heat_exchanger.script',
    'reactor.script',
    'motor_stator.script',
    'rocket_chamber.script',
])
def test_example_files_parse_and_build(fname):
    path = EXAMPLES / fname
    if not path.exists():
        pytest.skip(f'{fname} not found')
    spec = parse_script_file(path)
    assert spec.material
    assert len(spec.geometry) >= 1
    builder = PartBuilder(dry_run=True)
    part = builder.build(spec)
    assert not part.errors, f'{fname} errors: {part.errors}'
    assert len(part.api_trace) >= 5


def test_rocket_chamber_wall_profile():
    """Check that the profiled bore preserves the throat and chamber wall."""
    import numpy as np
    from scast.viewer import evaluate_final_field

    spec = parse_script_file(EXAMPLES / 'rocket_chamber.script')
    part = PartBuilder(dry_run=True).build(spec)
    assert not part.errors, part.errors
    evaluated = evaluate_final_field(part, grid=140)
    assert evaluated is not None
    field, (xs, ys, zs) = evaluated

    def field_at(px, py, pz):
        i = int(np.argmin(np.abs(xs - px)))
        j = int(np.argmin(np.abs(ys - py)))
        k = int(np.argmin(np.abs(zs - pz)))
        return float(field[i, j, k])

    profile = [(40.0, 40.0), (0.0, 40.0), (-15.0, 25.0),
               (-30.0, 10.0), (-52.5, 17.5), (-70.0, 23.3)]
    for z, outer_radius in profile:
        assert field_at(outer_radius - 1.2, 0, z) < 0
        assert field_at(outer_radius - 2.8, 0, z) < 0
        assert field_at(outer_radius - 5.2, 0, z) > 0
        assert field_at(outer_radius + 1.2, 0, z) > 0

    assert field_at(8, 0, -30) < 0
    assert field_at(4, 0, -30) > 0
    assert field_at(0, 0, -30) > 0
    assert field_at(0, 0, 75) > 0
