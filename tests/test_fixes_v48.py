"""Regression tests for the V4.8 review fixes."""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

pytest.importorskip("rdkit")
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi as rdinchi, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

from script.canonical import SCRIPTCanonicalizer, canonicalize_SCRIPT
from script.parser import SCRIPTParser
from script.rdkit_bridge import MolFromSCRIPT, SCRIPTFromMol
from script.validator import is_valid_SCRIPT


PEPTIDE_TRUTH = {
    "{A}": "C[C@H](N)C(=O)O",
    "{A.G}": "C[C@H](N)C(=O)NCC(=O)O",
    "{A.G.S}": "C[C@H](N)C(=O)NCC(=O)N[C@@H](CO)C(=O)O",
    "{P.G}": "N1CCC[C@H]1C(=O)NCC(=O)O",
    "{A.A}": "C[C@H](NC(=O)[C@@H](N)C)C(=O)O",
    "{V.V.V}": (
        "CC(C)[C@H](NC(=O)[C@@H](NC(=O)[C@@H](N)C(C)C)"
        "C(C)C)C(=O)O"
    ),
}


@pytest.mark.parametrize("sequence,truth", sorted(PEPTIDE_TRUTH.items()))
def test_peptide_inchikey_identity(sequence, truth):
    ours = MolFromSCRIPT(sequence)
    reference = Chem.MolFromSmiles(truth)
    assert ours is not None
    assert reference is not None
    assert rdinchi.MolToInchiKey(ours) == rdinchi.MolToInchiKey(reference)


def test_tripeptide_is_connected_and_has_two_peptide_bonds():
    result = SCRIPTParser().parse("{A.G.S}")
    assert result["success"]
    mol = result["molecule"]

    visited = set()
    stack = [0]
    while stack:
        idx = stack.pop()
        if idx in visited:
            continue
        visited.add(idx)
        stack.extend(n for n, _ in mol.adj.get(idx, []) if n not in visited)
    assert len(visited) == len(mol.atoms)

    amide_bonds = 0
    for bond in mol.bonds:
        begin, end = bond.begin_atom_idx, bond.end_atom_idx
        atoms = {mol.atoms[begin].atomic_num, mol.atoms[end].atomic_num}
        if atoms != {6, 7}:
            continue
        carbon = begin if mol.atoms[begin].atomic_num == 6 else end
        for nbr, bond_idx in mol.adj.get(carbon, []):
            if (mol.atoms[nbr].atomic_num == 8
                    and getattr(mol.bonds[bond_idx].bond_type, 'value',
                                mol.bonds[bond_idx].bond_type) == 2):
                amide_bonds += 1
                break
    assert amide_bonds == 2


def test_tripeptide_formula():
    mol = MolFromSCRIPT("{A.G.S}")
    assert rdMolDescriptors.CalcMolFormula(mol) == "C8H15N3O5"


def test_fragment_canonicalization_is_context_independent():
    alone = canonicalize_SCRIPT("CCO")
    mixture = canonicalize_SCRIPT("CCO.O")
    assert alone in mixture.split(".")


@pytest.mark.parametrize(
    "smiles",
    ["CCO.O", "[Na+].[Cl-]", "[Ca+2].[Cl-].[Cl-]", "CCO.CCN.CCO"],
)
def test_rdkit_encoded_fragments_are_sorted(smiles):
    result = SCRIPTFromMol(Chem.MolFromSmiles(smiles))
    assert result is not None
    components = result.split(".")
    assert components == sorted(components)


def test_fragment_canonicalization_is_idempotent():
    first = canonicalize_SCRIPT("CCO.O")
    assert canonicalize_SCRIPT(first) == first


def test_nucleobase_registry_and_validator_agree():
    assert is_valid_SCRIPT("{U}")
    assert not is_valid_SCRIPT("{Z}")


@pytest.mark.parametrize("value", ["not a molecule", None])
def test_canonicalize_mol_rejects_foreign_objects(value):
    with pytest.raises(TypeError):
        SCRIPTCanonicalizer().canonicalize_mol(value)


def test_grammar_loader_reads_production_grammar(tmp_path):
    from script.grammar import get_grammar, load_grammar_from_file, save_grammar_file

    grammar = get_grammar()
    assert "start" in grammar
    assert len(grammar) > 5000
    with pytest.raises(FileNotFoundError):
        load_grammar_from_file(tmp_path / "missing.lark")
    with pytest.raises(ValueError):
        save_grammar_file(None)


def test_stable_hash_is_deterministic_and_not_builtin_hash():
    from script.ranking import _stable_hash

    value = ((6, 1, 0, 0, 0, 0, -1.0), (((8, 1, 0, 0, 0, 0, -1.0), 1),))
    assert _stable_hash(value) == _stable_hash(value)
    assert _stable_hash((1,)) != _stable_hash((2,))
    names = _stable_hash.__code__.co_names
    assert "blake2b" in names
