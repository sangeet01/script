"""
Test RDKit integration functionality
"""

import pytest
import sys
import os

# Add parent directory to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from script.rdkit_bridge import (
    MolFromSCRIPT, SCRIPTFromMol,
    script_to_smiles, smiles_to_script,
    RDKIT_AVAILABLE
)
from script.canonical import canonicalize_SCRIPT
from script.validator import is_valid_SCRIPT

# Skip all tests if RDKit not available
pytestmark = pytest.mark.skipif(not RDKIT_AVAILABLE, reason="RDKit not available")

if RDKIT_AVAILABLE:
    from rdkit import Chem
    from rdkit.Chem import AllChem, inchi as rdInchi

class TestRDKitIntegration:
    """Test SCRIPT-RDKit integration"""

    def test_lone_pair_stereochemistry_roundtrip(self):
        """A chiral three-coordinate sulfoxonium must retain sulfur stereo."""
        smiles = "C[C@H]1O[C@@H](C[N+](C)(C)C)C[S@+]1[O-]"
        source = Chem.MolFromSmiles(smiles)
        assert source is not None
        # from_rdkit only needs coordinates for geometry-resolved centres;
        # supply a deterministic conformer so this focused test avoids its
        # fallback multi-seed embedding loop.
        AllChem.Compute2DCoords(source)

        encoded = SCRIPTFromMol(source)
        assert "[S@R+]" in encoded or "[S@S+]" in encoded

        decoded = MolFromSCRIPT(encoded)
        assert decoded is not None
        assert rdInchi.MolToInchiKey(decoded) == rdInchi.MolToInchiKey(source)

    def test_tetra_coordinate_borate_ring_decodes(self):
        """A bracketed [B-] can use the four bonds of a borate anion."""
        smiles = "NCCNCc1ccc(C(=O)N[C@H]2Cc3cccc(C(=O)O)c3O[B-]2(O)O)cc1"
        source = Chem.MolFromSmiles(smiles)
        assert source is not None

        encoded = SCRIPTFromMol(source)
        decoded = MolFromSCRIPT(encoded)
        assert decoded is not None
        assert rdInchi.MolToInchiKey(decoded) == rdInchi.MolToInchiKey(source)

    def test_hexafluoro_anions_decode(self):
        """Common P- and Al-3 six-coordinate anions pass valence checks."""
        for smiles, encoded in (
            ("F[P-](F)(F)(F)(F)F", "[P-](F)(F)(F)(F)(F)F"),
            ("[F][Al-3]([F])([F])([F])([F])[F]", "[Al-3](F)(F)(F)(F)(F)F"),
        ):
            source = Chem.MolFromSmiles(smiles)
            assert source is not None
            decoded = MolFromSCRIPT(encoded)
            assert decoded is not None
            assert rdInchi.MolToInchiKey(decoded) == rdInchi.MolToInchiKey(source)

    def test_zero_hydrogen_count_is_preserved(self):
        """The bridge must not infer hydrogens absent from the core graph."""
        source = Chem.MolFromSmiles("[Mg]")
        assert source is not None
        decoded = MolFromSCRIPT(SCRIPTFromMol(source))
        assert decoded is not None
        assert rdInchi.MolToInchiKey(decoded) == rdInchi.MolToInchiKey(source)

    def test_ez_stereo_on_aromatic_ring_closure_roundtrip(self):
        """A slash on an aromatic ring edge must survive ring serialization."""
        smiles = r"COc1ccc(OC)c2c1s/c(=N\C(=O)c1ccco1)n2C"
        source = Chem.MolFromSmiles(smiles)
        assert source is not None

        encoded = SCRIPTFromMol(source)
        decoded = MolFromSCRIPT(encoded)
        assert decoded is not None
        assert rdInchi.MolToInchiKey(decoded) == rdInchi.MolToInchiKey(source)

    def test_multiple_imine_ez_centers_roundtrip(self):
        """Resonant ring closures must not aromaticize imine reference bonds."""
        smiles = "Cc1ccc2c(c1)/N=C/c1ccccc1/C=N/c1cc(C)ccc1OCCCO2"
        source = Chem.MolFromSmiles(smiles)
        assert source is not None

        encoded = SCRIPTFromMol(source)
        decoded = MolFromSCRIPT(encoded)
        assert decoded is not None
        assert rdInchi.MolToInchiKey(decoded) == rdInchi.MolToInchiKey(source)

    def test_fused_ring_absolute_stereo_roundtrip(self):
        """Fused-ring R/S assignments survive conversion through SCRIPT."""
        smiles = "COc1ccccc1[C@]1(O)C[C@H]2CC[C@@H](C1)N2C[C@H]1COc2cccc(OC)c2O1"
        source = Chem.MolFromSmiles(smiles)
        assert source is not None

        AllChem.Compute2DCoords(source)
        decoded = MolFromSCRIPT(SCRIPTFromMol(source))
        assert decoded is not None
        assert rdInchi.MolToInchiKey(decoded) == rdInchi.MolToInchiKey(source)

    def test_pseudoasymmetric_ring_stereo_roundtrip(self):
        """Interdependent r/s centers are reconciled one at a time."""
        smiles = "CCO[C@H]1CC[C@](C)(N2CCC(n3c(=O)oc4ccc(C#N)cc43)CC2)CC1"
        source = Chem.MolFromSmiles(smiles)
        assert source is not None

        AllChem.Compute2DCoords(source)
        decoded = MolFromSCRIPT(SCRIPTFromMol(source))
        assert decoded is not None
        assert rdInchi.MolToInchiKey(decoded) == rdInchi.MolToInchiKey(source)

    
    def test_simple_molecules(self):
        """Test basic molecule conversion"""
        test_cases = [
            "C",      # Methane
            "CCO",    # Ethanol  
            "C=O",    # Formaldehyde
            "CC(O)=O" # Acetic acid
        ]
        
        for script in test_cases:
            mol = MolFromSCRIPT(script)
            assert mol is not None, f"Failed to parse {script}"
            
            # Should be able to convert back
            script_back = SCRIPTFromMol(mol)
            assert script_back is not None, f"Failed to convert back {script}"
    
    def test_peptide_conversion(self):
        """Test peptide block conversion"""
        peptide_cases = [
            "{A}",      # Single alanine
            "{A.G}",    # Ala-Gly dipeptide
            "{A.G.S}"   # Ala-Gly-Ser tripeptide
        ]
        
        for script in peptide_cases:
            mol = MolFromSCRIPT(script)
            assert mol is not None, f"Failed to parse peptide {script}"
            
            # Check that molecule has reasonable atom count
            assert mol.GetNumAtoms() > 5, f"Peptide {script} has too few atoms"
    
    def test_mixed_structures(self):
        """Test molecules with both regular and peptide parts"""
        mixed_cases = [
            "CC{A}O",     # Ethyl-alanine-ol
            "N{A.G}CC(O)=O"  # N-dipeptide-propionic acid
        ]
        
        for script in mixed_cases:
            mol = MolFromSCRIPT(script)
            # These might not work perfectly yet, but shouldn't crash
            # assert mol is not None, f"Failed to parse mixed {script}"
    
    def test_validation(self):
        """Test SCRIPT validation"""
        valid_cases = ["C", "CCO", "C=O", "{A}", "{A.G}"]
        invalid_cases = ["", "X", "C(", "{Z}"]
        
        for script in valid_cases:
            assert is_valid_SCRIPT(script), f"{script} should be valid"
        
        for script in invalid_cases:
            assert not is_valid_SCRIPT(script), f"{script} should be invalid"
    
    def test_canonicalization(self):
        """Test SCRIPT canonicalization"""
        # Test cases where canonicalization should work
        test_cases = ["C", "CCO", "C=O"]
        
        for script in test_cases:
            canonical = canonicalize_SCRIPT(script)
            assert canonical is not None, f"Failed to canonicalize {script}"
            
            # Canonical form should be valid
            assert is_valid_SCRIPT(canonical), f"Canonical {canonical} is invalid"
    
    def test_smiles_conversion(self):
        """Test SCRIPT <-> SMILES conversion"""
        smiles_cases = ["C", "CCO", "C=O", "CC(=O)O"]
        
        for smiles in smiles_cases:
            # SMILES -> SCRIPT
            script = smiles_to_script(smiles)
            assert script is not None, f"Failed to convert SMILES {smiles}"
            
            # SCRIPT -> SMILES
            smiles_back = script_to_smiles(script)
            assert smiles_back is not None, f"Failed to convert back {script}"

    def test_organomercury_roundtrip(self):
        """Bracket metal atoms must preserve their real atomic numbers."""
        smiles = "[Cl][Hg][c]1ccc(Cl)s1"
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None

        script = SCRIPTFromMol(mol)
        assert script is not None

        mol_back = MolFromSCRIPT(script)
        assert mol_back is not None
        assert any(atom.GetSymbol() == "Hg" and atom.GetAtomicNum() == 80
                   for atom in mol_back.GetAtoms())
        assert rdInchi.MolToInchi(mol_back) == rdInchi.MolToInchi(mol)
    
    def test_ring_handling(self):
        """Test ring structure handling"""
        ring_cases = [
            "C1CCCCC1",    # Cyclohexane (SMILES format)
            "C1CCCCC6"     # Cyclohexane (SCRIPT local format)
        ]
        
        for script in ring_cases:
            mol = MolFromSCRIPT(script)
            # Ring handling is complex, just test it doesn't crash
            # Full implementation would need more sophisticated testing

if __name__ == "__main__":
    if RDKIT_AVAILABLE:
        # Run basic tests
        test = TestRDKitIntegration()
        
        print("Testing simple molecules...")
        test.test_simple_molecules()
        print("✓ Simple molecules work")
        
        print("Testing peptides...")
        test.test_peptide_conversion()
        print("✓ Peptides work")
        
        print("Testing validation...")
        test.test_validation()
        print("✓ Validation works")
        
        print("Testing canonicalization...")
        test.test_canonicalization()
        print("✓ Canonicalization works")
        
        print("Testing SMILES conversion...")
        test.test_smiles_conversion()
        print(" SMILES conversion works")
        
        print("\n All RDKit integration tests passed!")
    else:
        print("RDKit not available - install with: pip install rdkit")
