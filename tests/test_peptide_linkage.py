"""
Regression tests for peptide linkage: {A.G.S} must produce a real
Ala-Gly-Ser chain (amide bonds between residues), not disconnected
free amino acids.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

import pytest

from script.parser import SCRIPTParser
from script.canonical import SCRIPTCanonicalizer
from script.peptide import ALL_MONOMERS


@pytest.fixture(scope="module")
def parser():
    return SCRIPTParser()


@pytest.fixture(scope="module")
def canon():
    return SCRIPTCanonicalizer()


def _bond_type(bond):
    return getattr(bond.bond_type, 'value', bond.bond_type)


def _parse(parser, s):
    result = parser.parse(s)
    assert result.get("success"), f"parse failed for {s!r}: {result.get('error', '')}"
    return result["molecule"]


def _components(mol):
    seen = set()
    comps = 0
    for start in range(len(mol.atoms)):
        if start in seen:
            continue
        comps += 1
        stack = [start]
        seen.add(start)
        while stack:
            cur = stack.pop()
            for nbr, _ in mol.adj.get(cur, []):
                if nbr not in seen:
                    seen.add(nbr)
                    stack.append(nbr)
    return comps


def _amide_bonds(mol):
    carbonyl_cs = set()
    for bond in mol.bonds:
        if int(_bond_type(bond)) != 2:
            continue
        for u, v in ((bond.begin_atom_idx, bond.end_atom_idx),
                     (bond.end_atom_idx, bond.begin_atom_idx)):
            if mol.atoms[u].atomic_num == 6 and mol.atoms[v].atomic_num == 8:
                carbonyl_cs.add(u)

    amides = []
    for bond in mol.bonds:
        u, v = bond.begin_atom_idx, bond.end_atom_idx
        uC = mol.atoms[u].atomic_num == 6 and u in carbonyl_cs
        vC = mol.atoms[v].atomic_num == 6 and v in carbonyl_cs
        if (uC and mol.atoms[v].atomic_num == 7) or (vC and mol.atoms[u].atomic_num == 7):
            amides.append(bond)
    return amides


def _has_free_carboxyl_oh(mol):
    carbonyl_cs = set()
    for bond in mol.bonds:
        if int(_bond_type(bond)) != 2:
            continue
        for u, v in ((bond.begin_atom_idx, bond.end_atom_idx),
                     (bond.end_atom_idx, bond.begin_atom_idx)):
            if mol.atoms[u].atomic_num == 6 and mol.atoms[v].atomic_num == 8:
                carbonyl_cs.add(u)

    for bond in mol.bonds:
        if int(_bond_type(bond)) != 1:
            continue
        for u, v in ((bond.begin_atom_idx, bond.end_atom_idx),
                     (bond.end_atom_idx, bond.begin_atom_idx)):
            if mol.atoms[v].atomic_num == 8 and u in carbonyl_cs:
                if len(mol.adj.get(v, [])) == 1:
                    return True
    return False


class TestPeptideLinkage:
    def test_dipeptide_is_one_connected_chain(self, parser):
        mol = _parse(parser, "{A.G}")
        assert _components(mol) == 1, "{A.G} must be a single connected dipeptide"
        assert len(_amide_bonds(mol)) == 1

    def test_tripeptide_has_two_amide_bonds(self, parser):
        mol = _parse(parser, "{A.G.S}")
        assert _components(mol) == 1
        assert len(_amide_bonds(mol)) == 2

    def test_free_termini(self, parser):
        mol = _parse(parser, "{A.G}")
        first_n = mol.atoms[0]
        assert first_n.atomic_num == 7
        assert first_n.implicit_hs == 2
        assert _has_free_carboxyl_oh(mol)

    def test_single_residue_untouched(self, parser):
        mol = _parse(parser, "{A}")
        assert len(_amide_bonds(mol)) == 0
        assert _has_free_carboxyl_oh(mol)

    def test_ptm_chain_links(self, parser):
        ptms = [c for c in ("pY", "mK", "pS", "pT") if c in ALL_MONOMERS]
        mol = None
        for ptm in ptms:
            seq = ".".join([ptm, "G", "V"])
            result = parser.parse("{%s}" % seq)
            if result.get("success"):
                mol = result["molecule"]
                break
        if mol is None:
            pytest.skip("no registered PTM template currently expands")
        assert _components(mol) == 1
        assert len(_amide_bonds(mol)) == 2

    def test_proline_chain_links_through_ring_n(self, parser):
        mol = _parse(parser, "{G.P.G}")
        assert _components(mol) == 1
        assert len(_amide_bonds(mol)) == 2

    def test_unknown_monomer_fails_loudly(self, parser):
        result = parser.parse("{A.ZZZ}")
        assert not result.get("success"), (
            "Unknown monomer codes must fail the parse, not silently vanish."
        )

    def test_peptide_canonicalizes_and_reparses(self, parser, canon):
        mol = _parse(parser, "{A.G}")
        out = canon.canonicalize_core(mol)
        assert out is not None
        mol2 = _parse(parser, out)
        out2 = canon.canonicalize_core(mol2)
        assert out == out2, f"canonical unstable: {out!r} -> {out2!r}"

    def test_nucleotide_blocks_still_parse(self, parser):
        for s in ("{dA.dG.dC.dT}", "{rA.rG.rC.rU}"):
            result = parser.parse(s)
            assert result.get("success"), f"failed: {s}"
