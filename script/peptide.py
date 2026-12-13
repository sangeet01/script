"""SCRIPT Biopolymer Handler — RDKit-free monomer expansion."""

from typing import Dict, List, Optional, Tuple, Any
from lark import Tree, Token

# Amino acid residue SCRIPT notation (native SCRIPT V2 strings).
# Aromatic amino acids (F, W, Y, H and aliases) use V2 `:` aromatic bond
# notation instead of SMILES lowercase atoms (c1...).  Converted from
# canonical SMILES via the RDKit bridge + canonicalize_SCRIPT.
AMINO_ACID_SCRIPT: Dict[str, str] = {
    'A':  'N[C@@H](C)C(=O)O',
    'R':  'N[C@@H](CCCNC(=N)N)C(=O)O',
    'N':  'N[C@@H](CC(=O)N)C(=O)O',
    'D':  'N[C@@H](CC(=O)O)C(=O)O',
    'C':  'N[C@@H](CS)C(=O)O',
    'E':  'N[C@@H](CCC(=O)O)C(=O)O',
    'Q':  'N[C@@H](CCC(=O)N)C(=O)O',
    'G':  'NCC(=O)O',
    'H':  'N:C:[NH]:C:C&5:C[C@RH](N)C(O)=O',
    'I':  'N[C@@H]([C@@H](C)CC)C(=O)O',
    'L':  'N[C@@H](CC(C)C)C(=O)O',
    'K':  'N[C@@H](CCCCN)C(=O)O',
    'M':  'N[C@@H](CCSC)C(=O)O',
    'F':  'C:C(:C:C:C:C&6:)C[C@RH](C(=O)O)N',
    'P':  'N1[C@@H](CCC1)C(=O)O',
    'S':  'N[C@@H](CO)C(=O)O',
    'T':  'N[C@@H]([C@H](C)O)C(=O)O',
    'W':  'C:C:C:C:[C]:C(:C:[NH]:[C]&5:&9:)C[C@RH](C(O)=O)N',
    'Y':  'O=C([C@RH](CC:C:C:C(:C:C&6:)O)N)O',
    'V':  'N[C@@H](C(C)C)C(=O)O',
    # 3-letter codes (alias)
    'Ala': 'N[C@@H](C)C(=O)O',
    'Gly': 'NCC(=O)O',
    'Val': 'N[C@@H](C(C)C)C(=O)O',
    'Leu': 'N[C@@H](CC(C)C)C(=O)O',
    'Ile': 'N[C@@H]([C@@H](C)CC)C(=O)O',
    'Pro': 'N1[C@@H](CCC1)C(=O)O',
    'Phe': 'C:C(:C:C:C:C&6:)C[C@RH](C(=O)O)N',
    'Trp': 'C:C:C:C:[C]:C(:C:[NH]:[C]&5:&9:)C[C@RH](C(O)=O)N',
    'Met': 'N[C@@H](CCSC)C(=O)O',
    'Ser': 'N[C@@H](CO)C(=O)O',
    'Thr': 'N[C@@H]([C@H](C)O)C(=O)O',
    'Cys': 'N[C@@H](CS)C(=O)O',
    'Tyr': 'O=C([C@RH](CC:C:C:C(:C:C&6:)O)N)O',
    'Asn': 'N[C@@H](CC(=O)N)C(=O)O',
    'Gln': 'N[C@@H](CCC(=O)N)C(=O)O',
    'Asp': 'N[C@@H](CC(=O)O)C(=O)O',
    'Glu': 'N[C@@H](CCC(=O)O)C(=O)O',
    'Lys': 'N[C@@H](CCCCN)C(=O)O',
    'Arg': 'N[C@@H](CCCNC(=N)N)C(=O)O',
    'His': 'N:C:[NH]:C:C&5:C[C@RH](N)C(O)=O',
}

# Post-translational modifications (native SCRIPT V2).
# Aromatic PTMs (pY, nitY, Pyl) converted from SMILES via RDKit bridge.
PTM_SCRIPT: Dict[str, str] = {
    'pS':  'N[C@@H](CO[P](=O)(O)O)C(=O)O',
    'pT':  'N[C@@H]([C@H](C)O[P](=O)(O)O)C(=O)O',
    'pY':  'N[C@RH](C(O)=O)CC:C:C:C(:C:C&6:)O[P](=O)(O)O',
    'mK':  'N[C@@H](CCCCNC)C(=O)O',
    'mR':  'N[C@@H](CCCNC(=N)NC)C(=O)O',
    'acK': 'N[C@@H](CCCCNC(=O)C)C(=O)O',
    'ubK': 'N[C@@H](CCCCN)C(=O)O',
    'oxM': 'N[C@@H](CCS(=O)C)C(=O)O',
    'Hyp': 'N[C@@H](CO)C(=O)O',
    'Hyl': 'N[C@@H](CCCO)C(=O)O',
    'Orn': 'N[C@@H](CCCN)C(=O)O',
    'Cit': 'N[C@@H](CCCNC(=O)N)C(=O)O',
    'Sec': 'N[C@@H](C[Se])C(=O)O',
    'Pyl': 'C(CCNC(=O)CCC=NC&5-)C[C@RH](N)C(=O)O',
    'nitY': 'C([C@RH](N)C(=O)O)C:C:C:C(:C:C&6:)[N+](=O)[O-]',
    'suK': 'N[C@@H](CCCCNS(=O)(=O)O)C(=O)O',
    'Dpr': 'N[C@@H](CN)C(=O)O',
    'Dab': 'N[C@@H](CCN)C(=O)O',
    'Sar': 'CNCC(=O)O',
    'Gla': 'N[C@@H](CCC(=O)O)C(=O)O',
}

# Nucleobase templates encode bare bases, not sugar-phosphate nucleotides.
NUCLEOBASE_SCRIPT: Dict[str, str] = {
    'A':  'N:C:N:C(:[C]:[C]&6::[NH]:C:N&5:)N',
    'G':  '[C]:N:C:[NH]:[C]&5::N:C(N):[NH]:[C]=O',
    'C':  'N:[C](=O):[NH]:C:C:C&7:N',
    'T':  'C:[NH]:[C](:[NH]:[C](=O):C&7:C)=O',
    'U':  '[NH]:[C]:[O]:C:C:[NH]:[C]&7:=O',
    'I':  '[NH]:C:N:[C]:[NH]:C:N:[C]&5::[C]&9:=O',
    'dA': 'N:C:N:C(:[C]:[C]&6::[NH]:C:N&5:)N',
    'dG': '[C]:N:C:[NH]:[C]&5::N:C(N):[NH]:[C]=O',
    'dC': 'N:[C](=O):[NH]:C:C:C&7:N',
    'dT': 'C:[NH]:[C](:[NH]:[C](=O):C&7:C)=O',
    'rA': 'N:C:N:C(:[C]:[C]&6::[NH]:C:N&5:)N',
    'rG': '[C]:N:C:[NH]:[C]&5::N:C(N):[NH]:[C]=O',
    'rC': 'N:[C](=O):[NH]:C:C:C&7:N',
    'rU': '[NH]:[C]:[O]:C:C:[NH]:[C]&7:=O',
}
NUCLEOTIDE_SCRIPT = NUCLEOBASE_SCRIPT

# Nucleotide modification SCRIPT V2 notation.
# All epigenetic modification codes converted from SMILES to V2.
NUC_MOD_SCRIPT: Dict[str, str] = {
    'm5C':  'N:[C](:[NH]:C:C(C):C&7:N)=O',
    'm6A':  '[C]:[C](:C(:N:C:N&6:)NC):N:C:[NH]&11:',
    'hm5C': 'N:[C](=O):[NH]:C:C:C&7:N',
    'f5C':  'C:C(:C(N):N:[C](:[NH]&7:)=O)C=O',
    'ca5C': 'C(=O)(O)C:C:[NH]:[C](=O):N:C&7:N',
    'm1A':  'C[N]:[C]:N:C:N:C(:[C]&6::N:C&9:)N',
    'm1G':  'N:C:[N](C):[C]:[C]&6::[C](=O):[NH]:C(N):N&8:',
    'm2G':  'C:N:[C]:[C](:N:C(:[NH]:[C]&6:=O)NC):[NH]&12:',
    'm22G': '[C](:[C]:[C](:N:C(:[NH]&6:)N(C)C):[NH]:C:N&11:)=O',
    'm7G':  '[NH]:[C]:[C](:N:C(:[C]&6:=O)N)=NN(CN=&11-)C',
    'psU':  'C(=O)NC(=O)N=CC&8-',
    's4U':  'C:C:[NH]:[C](:[NH]:[C]&6:=O)=S',
    'diU':  'NCCC(=O)NC&7-=O',
}

# Combined lookup: all monomer codes.
# Vikarana (expansion) lookup — amino acids take precedence over nucleotides
# for ambiguous single-letter codes. In standard biochemistry, bare `A` in a
# peptide context means alanine; `dA`/`rA` (unambiguous) mean adenine.
# Previously, NUCLEOTIDE_SCRIPT overwrote AMINO_ACID_SCRIPT for 'A', 'G', 'C',
# etc., causing {A} to expand as adenine (which also used unparseable SMILES
# aromatic notation). Now AMINO_ACID_SCRIPT is merged last so it wins.
ALL_MONOMERS: Dict[str, str] = {
    **NUCLEOBASE_SCRIPT,
    **NUC_MOD_SCRIPT,
    **PTM_SCRIPT,
    **AMINO_ACID_SCRIPT,  # takes precedence for ambiguous codes (A, G, C, ...)
}

# LALR table construction is expensive; SCRIPTParser is reusable across parses.
_shared_parser = None


def _get_shared_parser():
    global _shared_parser
    if _shared_parser is None:
        from .parser import SCRIPTParser
        _shared_parser = SCRIPTParser()
    return _shared_parser


class PeptideHandler:
    """
    Handle biopolymer macro notation: {A.G.S} peptides and {dA.dG.dC.dT} nucleic acids.
    RDKit-free: expands monomers through SCRIPTParser and forms peptide bonds.
    """

    def __init__(self, state=None):
        self.state = state
        self.monomers = ALL_MONOMERS
        self._parser = _get_shared_parser()
        self.errors: List[str] = []
        self.warnings: List[str] = []

    # Public interface

    def handle(self, tree: Tree) -> None:
        """
        Walk a peptide_chain parse tree and populate self.state with atoms/bonds.
        Peptide residues are joined by C(=O)-N bonds with loss of the
        previous carboxyl hydroxyl and one hydrogen from the next backbone N.
        """
        if self.state is None:
            return

        self.errors = []
        self.warnings = []
        monomers = self._collect_monomers(tree)
        previous_carbonyl = None
        previous_was_peptide = False

        for code in monomers:
            script_str = self.monomers.get(code)
            if not script_str:
                self.errors.append(f"Unknown monomer code: {code!r}")
                previous_carbonyl = None
                previous_was_peptide = False
                continue

            start = len(self.state.mol.atoms)
            if not self._add_monomer_script(script_str):
                self.errors.append(f"Failed to expand monomer {code!r}")
                previous_carbonyl = None
                previous_was_peptide = False
                continue
            end = len(self.state.mol.atoms)
            is_peptide = code in AMINO_ACID_SCRIPT or code in PTM_SCRIPT

            if is_peptide and previous_was_peptide and previous_carbonyl is not None:
                n_idx = self._find_backbone_n(start, end)
                oh_idx = self._find_carboxyl_oh(previous_carbonyl)
                if n_idx is None:
                    self.warnings.append(
                        f"Backbone N not found for residue {code!r}; peptide bond skipped"
                    )
                else:
                    if oh_idx is not None:
                        self._remove_atom(oh_idx)
                        if oh_idx < previous_carbonyl:
                            previous_carbonyl -= 1
                        if oh_idx < start:
                            start -= 1
                            end -= 1
                        if oh_idx < n_idx:
                            n_idx -= 1
                    else:
                        self.warnings.append(
                            "Previous residue has no carboxyl -OH; "
                            "forming peptide bond without water elimination"
                        )

                    n_atom = self.state.mol.atoms[n_idx]
                    if n_atom.implicit_hs and n_atom.implicit_hs > 0:
                        n_atom.implicit_hs -= 1
                    elif n_atom.atomic_num == 7:
                        self.warnings.append(
                            f"Backbone N in residue {code!r} has no implicit H to eliminate"
                        )

                    if 0 <= previous_carbonyl < len(self.state.mol.atoms):
                        from .mol import CoreBond
                        self.state.mol.add_bond_obj(
                            CoreBond(previous_carbonyl, n_idx, 1)
                        )
                        self.state.mol.atoms[previous_carbonyl]._initial_nbrs.append(n_idx)
                        self.state.mol.atoms[n_idx]._initial_nbrs.append(previous_carbonyl)
                        self.state.valence_used[previous_carbonyl] = (
                            self.state.valence_used.get(previous_carbonyl, 0.0) + 1.0
                        )
                        self.state.valence_used[n_idx] = (
                            self.state.valence_used.get(n_idx, 0.0) + 1.0
                        )

            if is_peptide:
                previous_carbonyl = self._find_carbonyl_c(start, end)
                previous_was_peptide = previous_carbonyl is not None
                if previous_carbonyl is None:
                    self.warnings.append(
                        f"Carbonyl C not found for residue {code!r}; "
                        "subsequent peptide linkage may be unavailable"
                    )
            else:
                previous_carbonyl = None
                previous_was_peptide = False

    # Tree walking

    def _collect_monomers(self, tree: Tree) -> List[str]:
        """Extract ordered list of monomer codes from a peptide_chain tree."""
        codes = []
        for subtree in tree.iter_subtrees():
            data = subtree.data.lstrip('!')
            if data == 'monomer':
                for token in subtree.children:
                    if isinstance(token, Token):
                        codes.append(str(token))
                        break
        return codes

    def _add_monomer_script(self, script_str: str) -> bool:
        """Parse a monomer and append its atoms and bonds to the state."""
        try:
            result = self._parser.parse(script_str)
        except Exception as e:
            self.errors.append(f"Parser exception for monomer {script_str!r}: {e}")
            return False
        if not result.get("success") or result.get("molecule") is None:
            self.errors.append(
                f"Parse failed for monomer {script_str!r}: "
                f"{result.get('error', 'unknown parse failure')}"
            )
            return False

        core = result["molecule"]
        if not (hasattr(core, 'atoms') and hasattr(core, 'bonds')):
            self.errors.append(f"Monomer {script_str!r} did not yield a CoreMolecule")
            return False

        from .mol import CoreBond
        offset = len(self.state.mol.atoms)
        for atom in core.atoms:
            self.state.mol.add_atom(atom)
        for atom_idx in range(offset, len(self.state.mol.atoms)):
            self.state.is_bracket[atom_idx] = True
            atom = self.state.mol.atoms[atom_idx]
            atom._initial_nbrs = [
                (nbr + offset) if isinstance(nbr, int) and nbr >= 0 else nbr
                for nbr in getattr(atom, '_initial_nbrs', [])
            ]

        valence_increment = {1: 1.0, 2: 2.0, 3: 3.0, 4: 1.5}
        for bond in core.bonds:
            begin = bond.begin_atom_idx + offset
            end = bond.end_atom_idx + offset
            self.state.mol.add_bond_obj(CoreBond(
                begin, end, bond.bond_type,
                bond_dir=bond.bond_dir,
                hapticity=bond.hapticity,
                bond_class=bond.bond_class,
                translation=getattr(bond, 'translation', (0, 0, 0)),
                control_points=getattr(bond, 'control_points', None),
            ))
            bond_type = getattr(bond.bond_type, 'value', bond.bond_type)
            increment = valence_increment.get(bond_type, 1.0)
            self.state.valence_used[begin] = self.state.valence_used.get(begin, 0.0) + increment
            self.state.valence_used[end] = self.state.valence_used.get(end, 0.0) + increment
        return True

    def _find_backbone_n(self, start: int, end: int) -> Optional[int]:
        """Find the nitrogen attached to the alpha carbon of a residue."""
        mol = self.state.mol
        carbonyl = self._find_carbonyl_c(start, end)
        if carbonyl is None:
            return None
        for alpha_idx, bond_idx in mol.adj.get(carbonyl, []):
            bond_type = getattr(mol.bonds[bond_idx].bond_type, 'value',
                                mol.bonds[bond_idx].bond_type)
            if mol.atoms[alpha_idx].atomic_num != 6 or bond_type != 1:
                continue
            for nbr_idx, _ in mol.adj.get(alpha_idx, []):
                if start <= nbr_idx < end and mol.atoms[nbr_idx].atomic_num == 7:
                    return nbr_idx
        return None

    def _find_carbonyl_c(self, start: int, end: int) -> Optional[int]:
        """Find the backbone carbonyl carbon (C=O attached to N-bearing C-alpha)."""
        mol = self.state.mol
        for idx in range(start, min(end, len(mol.atoms))):
            if mol.atoms[idx].atomic_num != 6:
                continue
            has_double_oxygen = False
            for nbr_idx, bond_idx in mol.adj.get(idx, []):
                if (mol.atoms[nbr_idx].atomic_num == 8
                        and getattr(mol.bonds[bond_idx].bond_type, 'value',
                                    mol.bonds[bond_idx].bond_type) == 2):
                    has_double_oxygen = True
                    break
            if not has_double_oxygen:
                continue
            for nbr_idx, bond_idx in mol.adj.get(idx, []):
                bond_type = getattr(mol.bonds[bond_idx].bond_type, 'value',
                                    mol.bonds[bond_idx].bond_type)
                if mol.atoms[nbr_idx].atomic_num != 6 or bond_type != 1:
                    continue
                if any(mol.atoms[n].atomic_num == 7
                       for n, _ in mol.adj.get(nbr_idx, [])):
                    return idx
        return None

    def _find_carboxyl_oh(self, carbonyl_idx: int) -> Optional[int]:
        """Find a singly bonded oxygen attached to a carbonyl carbon."""
        mol = self.state.mol
        for nbr_idx, bond_idx in mol.adj.get(carbonyl_idx, []):
            bond_type = getattr(mol.bonds[bond_idx].bond_type, 'value',
                                mol.bonds[bond_idx].bond_type)
            if mol.atoms[nbr_idx].atomic_num == 8 and bond_type == 1:
                return nbr_idx
        return None

    def _remove_atom(self, atom_idx: int) -> None:
        """Remove one atom and consistently remap graph and state indices."""
        mol = self.state.mol
        if not 0 <= atom_idx < len(mol.atoms):
            return

        increments = {1: 1.0, 2: 2.0, 3: 3.0, 4: 1.5}
        removed_bonds = {idx for _, idx in mol.adj.get(atom_idx, [])}
        for bond_idx in sorted(removed_bonds, reverse=True):
            bond = mol.bonds[bond_idx]
            bond_type = getattr(bond.bond_type, 'value', bond.bond_type)
            increment = increments.get(bond_type, 1.0)
            for endpoint in (bond.begin_atom_idx, bond.end_atom_idx):
                if endpoint != atom_idx:
                    self.state.valence_used[endpoint] = (
                        self.state.valence_used.get(endpoint, 0.0) - increment
                    )
            mol.bonds.pop(bond_idx)

        for bond in mol.bonds:
            if bond.begin_atom_idx > atom_idx:
                bond.begin_atom_idx -= 1
            if bond.end_atom_idx > atom_idx:
                bond.end_atom_idx -= 1

        mol.atoms.pop(atom_idx)
        self.state.valence_used.pop(atom_idx, None)
        self.state.is_bracket.pop(atom_idx, None)
        for book in (self.state.valence_used, self.state.is_bracket):
            for key in sorted(key for key in book if key > atom_idx):
                book[key - 1] = book.pop(key)

        for atom in mol.atoms:
            nbrs = getattr(atom, '_initial_nbrs', None)
            if nbrs:
                atom._initial_nbrs = [
                    nbr - 1 if isinstance(nbr, int) and nbr > atom_idx
                    else -1 if nbr == atom_idx
                    else nbr
                    for nbr in nbrs
                ]

        mol.adj = {idx: [] for idx in range(len(mol.atoms))}
        for bond_idx, bond in enumerate(mol.bonds):
            mol.adj[bond.begin_atom_idx].append((bond.end_atom_idx, bond_idx))
            mol.adj[bond.end_atom_idx].append((bond.begin_atom_idx, bond_idx))
        mol._graph_version += 1

        if self.state.current_atom_idx is not None:
            if self.state.current_atom_idx == atom_idx:
                self.state.current_atom_idx = None
            elif self.state.current_atom_idx > atom_idx:
                self.state.current_atom_idx -= 1
        self.state.stack = [
            idx - 1 if idx > atom_idx else idx
            for idx in self.state.stack if idx != atom_idx
        ]

    # Convenience methods

    def expand_to_script(self, sequence: List[str]) -> Optional[str]:
        """Return dot-joined SCRIPT for a sequence of monomer codes."""
        parts = []
        for code in sequence:
            s = self.monomers.get(code)
            if s:
                parts.append(s)
        return '.'.join(parts) if parts else None

    def is_known(self, code: str) -> bool:
        return code in self.monomers

    def monomer_type(self, code: str) -> str:
        """Return 'amino_acid', 'ptm', 'nucleotide', 'nuc_mod', or 'unknown'."""
        if code in AMINO_ACID_SCRIPT:
            return 'amino_acid'
        if code in PTM_SCRIPT:
            return 'ptm'
        if code in NUCLEOBASE_SCRIPT:
            return 'nucleobase'
        if code in NUC_MOD_SCRIPT:
            return 'nuc_mod'
        return 'unknown'


# Convenience functions

def expand_peptide_to_script(sequence_str: str) -> Optional[str]:
    """Expand a dot-separated monomer sequence string to SCRIPT."""
    codes = [c.strip() for c in sequence_str.strip('{}').split('.') if c.strip()]
    h = PeptideHandler()
    return h.expand_to_script(codes)


def is_valid_monomer(code: str) -> bool:
    return code in ALL_MONOMERS