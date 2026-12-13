"""
RDKit Bridge - Complete integration between SCRIPT and RDKit.

This file is the ONLY place where RDKit is allowed as a dependency.
"""
from __future__ import annotations
from typing import Optional, Dict, List, Tuple, Any
from .mol import CoreMolecule, CoreAtom, BondType, StereoType
from .parser import SCRIPTParser
from .cip import compute_cip_priorities, permutation_parity, get_cip_chirality

# RDKit imports
try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    RDKIT_AVAILABLE = True
except ImportError:
    Chem = None
    AllChem = None
    RDKIT_AVAILABLE = False
    print("Warning: RDKit not available. Install with: pip install rdkit")

# Organic subset symbols that accept implicit hydrogens when unbracketed
_ORGANIC_SUBSET = {"B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"}


def _sub4(a, b):
    """Vector subtraction for 3D points."""
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _cross(u, v):
    """Cross product of two 3D vectors."""
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def _dot(u, v):
    """Dot product of two 3D vectors."""
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _assign_rdkit_cip_labels(mol) -> None:
    """Populate absolute R/S labels when the RDKit CIP labeler is available."""
    try:
        from rdkit.Chem import rdCIPLabeler
        rdCIPLabeler.AssignCIPLabels(mol)
    except Exception:
        pass

def _flip_tetrahedral_tag(atom) -> None:
    if atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
        atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    elif atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
        atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)

def _signed_dihedral(p1, p2, p3, p4):
    """Signed dihedral p1-p2-p3-p4 in radians."""
    import math
    b1 = _sub4(p2, p1)
    b2 = _sub4(p3, p2)
    b3 = _sub4(p4, p3)
    n1 = _cross(b1, b2)
    n2 = _cross(b2, b3)
    m1 = _cross(n1, b2)
    x = _dot(n1, n2)
    y = _dot(m1, n2)
    return math.atan2(y, x)


def _resolve_allene_stereo(core: CoreMolecule, rd_mol) -> None:
    """Resolve axial chirality for allene centres using 3D dihedral geometry.

    For each atom tagged as _is_allene_centre, we:
    1. Locate the two terminal atoms connected via double bonds (C1=Csp=C2).
    2. Pick the highest-rank substituent on each terminal (the non-axis bond).
    3. Compute the signed dihedral angle across C1->Csp->C2.
    4. Positive dihedral -> CW bit (1); negative -> CCW bit (0).

    The result is stored in core.chiral_centers[sp_idx]. If 3D coordinates
    are unavailable the centre is left without a parity bit and the
    canonicalizer will emit bare @AX without CW/CCW disambiguation.
    """
    for i, atom in enumerate(core.atoms):
        if not getattr(atom, "_is_allene_centre", False):
            continue
        if atom.coords is None:
            continue

        # Collect the two double-bond neighbours (terminal atoms C1 and C2)
        terminals = []
        for nbr_idx, bond_idx in core.adj.get(i, []):
            bond = core.bonds[bond_idx]
            if bond.bond_type == BondType.DOUBLE:
                terminals.append(nbr_idx)
        if len(terminals) != 2:
            continue
        t1, t2 = terminals

        # Pick one substituent on each terminal that is NOT the sp-centre itself
        def _pick_sub(terminal_idx, axis_idx):
            for nbr_idx, _ in core.adj.get(terminal_idx, []):
                if nbr_idx != axis_idx:
                    return nbr_idx
            return None

        s1 = _pick_sub(t1, i)
        s2 = _pick_sub(t2, i)
        if s1 is None or s2 is None:
            continue

        c_s1 = core.atoms[s1].coords
        c_t1 = core.atoms[t1].coords
        c_t2 = core.atoms[t2].coords
        c_s2 = core.atoms[s2].coords
        if any(c is None for c in (c_s1, c_t1, c_t2, c_s2)):
            continue

        # Dihedral of s1-t1-t2-s2 across the allene axis
        angle = _signed_dihedral(c_s1, c_t1, c_t2, c_s2)
        # Positive = right-hand / CW; negative = left-hand / CCW
        bit = 1 if angle >= 0.0 else 0
        core.chiral_centers[i] = bit
        core._chiral_ref_nbrs = getattr(core, "_chiral_ref_nbrs", {})
        core._chiral_ref_nbrs[i] = [s1, t1, t2, s2]


def _reconcile_stereochemistry_cip(core: CoreMolecule, rd_mol):
    """CIP-based stereochemistry reconciliation using SCRIPT's own CIP engine.

    SCRIPT is RDKit-free. The core engine (parser, canonicalizer, CIP) does not
    depend on RDKit. RDKit is used here ONLY to read the chiral tag from the
    input molecule — the R/S assignment itself is computed by SCRIPT's own
    compute_cip_priorities, which is the ground truth.

    Sthiti form: store the CIP-absolute R/S bit as _cip_bit + _cip_absolute=True.
    The canonicalizer then emits @R/@S (frame-independent) instead of @/@@
    (DFS-relative). This eliminates the encoder/decoder reference-frame mismatch
    for bridgehead and fused-ring atoms.

    Sanskrit: Sthiti (stable form) — the bit is the underlying truth (SCRIPT CIP R/S),
    not the contextual junction form (DFS-relative).
    """
    has_any_stereo = False
    _assign_rdkit_cip_labels(rd_mol)

    for i, atom in enumerate(core.atoms):
        if not hasattr(atom, "_rdkit_chiral_tag") or atom._rdkit_chiral_tag == 0:
            continue

        has_any_stereo = True

        # Get RDKit neighbor order (RDKit is used ONLY for reading the
        # chiral tag and neighbor order — NOT for CIP computation).
        rd_atom = rd_mol.GetAtomWithIdx(i)
        rdkit_neighbors = [n.GetIdx() for n in rd_atom.GetNeighbors()]
        if (atom.implicit_hs or 0) > 0:
            rdkit_neighbors.append(-1)

        # RDKit stores the chiral tag on a three-coordinate sulfoxonium (and
        # related lone-pair stereocentres) without an explicit fourth atom.
        # SCRIPT's CIP/parity model represents that fourth position as a
        # lowest-priority ghost neighbor, so include it before reconciling the
        # tag. Keep this in sync with chiral.py and canonical.py.
        lone_pair_elements = {'S', 'N', 'P', 'Se', 'Te', 'As', 'Sb'}
        if (atom.symbol in lone_pair_elements
                and len(rdkit_neighbors) == 3
                and atom.implicit_hs == 0):
            rdkit_neighbors.insert(0, -2)

        if len(rdkit_neighbors) != 4:
            continue

        # Compute CIP priorities using SCRIPT's own engine (RDKit-free).
        # This is the ground truth — no RDKit CIP dependency.
        cip_order = compute_cip_priorities(core, i)
        if len(cip_order) != 4:
            continue

        # Use a standard absolute label where RDKit can assign one. The local
        # SCRIPT CIP engine remains the fallback, especially for pseudo-
        # asymmetric r/s centers whose descriptors are relative.
        cip_label = rd_atom.GetProp('_CIPCode') if rd_atom.HasProp('_CIPCode') else ''
        if cip_label in ('R', 'S', 'r', 's'):
            cip_bit = 0 if cip_label in ('R', 'r') else 1
            if cip_label.islower():
                atom._cip_pseudoasymmetric = True
                atom._pseudoasymmetric = True
        else:
            rdkit_bit = 0 if atom._rdkit_chiral_tag == 2 else 1
            parity_rdkit = permutation_parity(rdkit_neighbors, cip_order)
            cip_bit = rdkit_bit ^ parity_rdkit

        # Sthiti: store CIP-absolute bit. The canonicalizer emits @R/@S
        # (frame-independent). The decoder uses this bit directly with
        # SCRIPT's CIP to reconstruct the correct RDKit tag.
        atom._cip_absolute = True
        atom._cip_bit = cip_bit
        core.chiral_centers[i] = cip_bit
        core._chiral_ref_nbrs = getattr(core, "_chiral_ref_nbrs", {})
        core._chiral_ref_nbrs[i] = cip_order

    # Mark that this molecule has CIP-based stereochemistry
    if has_any_stereo:
        core._cip_based_stereo = True

    # Second pass: resolve allene axial chirality from 3D geometry
    _resolve_allene_stereo(core, rd_mol)


def from_rdkit(rd_mol) -> CoreMolecule:
    """Converts an RDKit Mol to a standalone SCRIPT CoreMolecule."""
    if not RDKIT_AVAILABLE:
        raise ImportError("RDKit is required for conversion.")

    # Guard against None input
    if rd_mol is None:
        return None

    core = CoreMolecule()

    # 1. Kekulization & Cleanup (Removed to support aromaticity natively)
    mol = Chem.Mol(rd_mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    Chem.SetDoubleBondNeighborDirections(mol)

    # 2. Generate 3D coordinates for geometry-based stereochemistry
    has_stereo = any(
        atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        for atom in mol.GetAtoms()
    )
    if has_stereo and mol.GetNumConformers() == 0:
        try:
            # Try multiple times with different random seeds for difficult molecules
            for seed in [42, 123, 456, 789, 2023]:
                AllChem.EmbedMolecule(
                    mol, randomSeed=seed, useRandomCoords=False, maxAttempts=100
                )
                if mol.GetNumConformers() > 0:
                    break
            # If 3D fails, use 2D
            if mol.GetNumConformers() == 0:
                AllChem.Compute2DCoords(mol)
        except Exception:
            pass

    # Add atoms
    for i, atom in enumerate(mol.GetAtoms()):
        core_atom = CoreAtom(
            atomic_num=atom.GetAtomicNum(),
            formal_charge=atom.GetFormalCharge(),
            isotope=atom.GetIsotope(),
            radical_electrons=atom.GetNumRadicalElectrons(),
            symbol=atom.GetSymbol(),
        )
        core_atom.implicit_hs = atom.GetTotalNumHs()

        # Capture 3D coordinates for geometry-based stereochemistry
        if mol.GetNumConformers() > 0:
            pos = mol.GetConformer().GetAtomPosition(i)
            core_atom.coords = (pos.x, pos.y, pos.z)

        # Store RDKit chiral tag for CIP reconciliation
        chiral_tag = atom.GetChiralTag()
        if chiral_tag != Chem.ChiralType.CHI_UNSPECIFIED:
            core_atom._rdkit_chiral_tag = int(chiral_tag)
        else:
            core_atom._rdkit_chiral_tag = 0

        # Detect allene centre: sp-carbon with exactly 2 double bonds
        dbl_count = sum(1 for b in atom.GetBonds()
                        if b.GetBondType() == Chem.BondType.DOUBLE)
        # Axial @AX handling applies to cumulene/allene central carbons.
        # Sulfoximine/sulfoxide sulfur atoms can also have two double bonds,
        # but their tetrahedral sulfur configuration must go through the CIP
        # path rather than geometry-based allene handling.
        if atom.GetAtomicNum() == 6 and dbl_count == 2:
            core_atom.stereo_type = StereoType.ATROPISOMER  # @AX
            core_atom._is_allene_centre = True

        core.add_atom(core_atom)

    # Add bonds
    for bond in mol.GetBonds():
        bt = bond.GetBondType()
        if bt == Chem.BondType.DOUBLE:
            order = BondType.DOUBLE
        elif bt == Chem.BondType.TRIPLE:
            order = BondType.TRIPLE
        elif bt == Chem.BondType.AROMATIC:
            order = BondType.AROMATIC
        elif bt == Chem.BondType.DATIVE:
            order = BondType.DATIVE
        else:
            order = BondType.SINGLE

        core.add_bond(
            bond.GetBeginAtomIdx(),
            bond.GetEndAtomIdx(),
            order,
            int(bond.GetBondDir()),
        )

    # CIP-based stereochemistry reconciliation
    _reconcile_stereochemistry_cip(core, mol)

    return core


def _get_script_neighbor_order(mol, atom_idx):
    """Reconstructs the neighbor order used by SCRIPT stereochemistry."""
    atom = mol.atoms[atom_idx]
    adj = mol.adj.get(atom_idx, [])
    parent = -1
    ring_closures = []
    ring_openings = []
    children = []
    for nbr_idx, bond_idx in adj:
        bond = mol.bonds[bond_idx]
        if bond.end_atom_idx == atom_idx:
            if getattr(bond, "is_rc", False):
                ring_openings.append(nbr_idx)
            else:
                parent = nbr_idx
        else:
            if getattr(bond, "is_rc", False):
                ring_closures.append(nbr_idx)
            else:
                children.append(nbr_idx)

    # SCRIPT Priority: H < Parent < Ring-Closures < Ring-Openings < Branches/Chain
    order = []
    if (atom.implicit_hs or 0) > 0:
        order.append(-1)
    if parent != -1:
        order.append(parent)
    order.extend(ring_closures)
    order.extend(ring_openings)
    order.extend(children)
    return order


def _preserve_ez_across_sanitization(mol: Chem.RWMol) -> None:
    """Resolve and preserve E/Z double-bond stereochemistry from directional bonds.

    Directional slashes (/, \\) live on single bonds adjacent to C=C / C=N
    double bonds. Re-running AssignStereochemistry and SetDoubleBondNeighborDirections
    after sanitization ensures exocyclic C=N imines on aromatic heterocycles
    retain their E/Z configuration.
    """
    has_dir_bonds = any(
        b.GetBondDir() in (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT)
        for b in mol.GetBonds()
    )
    if not has_dir_bonds:
        return
    try:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        Chem.SetDoubleBondNeighborDirections(mol)
    except Exception:
        pass


def CoreToRDKit(core_mol: CoreMolecule) -> Optional[Any]:
    """Converts a SCRIPT CoreMolecule to an RDKit Mol."""
    if not RDKIT_AVAILABLE:
        return None

    # BondType -> RDKit BondType mapping
    _BOND_MAP = {
        BondType.SINGLE: Chem.BondType.SINGLE,
        BondType.DOUBLE: Chem.BondType.DOUBLE,
        BondType.TRIPLE: Chem.BondType.TRIPLE,
        BondType.AROMATIC: Chem.BondType.AROMATIC,
        BondType.DATIVE: Chem.BondType.DATIVE,
        BondType.REV_DATIVE: Chem.BondType.DATIVE,
        BondType.TAUTOMERIC: Chem.BondType.SINGLE,
        BondType.COORDINATE: Chem.BondType.DATIVE,
        BondType.STAR: Chem.BondType.SINGLE,
        1: Chem.BondType.SINGLE,
        2: Chem.BondType.DOUBLE,
        3: Chem.BondType.TRIPLE,
        4: Chem.BondType.AROMATIC,
    }

    try:
        mol = Chem.RWMol()
        for i, atom_data in enumerate(core_mol.atoms):
            if getattr(atom_data, "is_wildcard", False) or atom_data.atomic_num == 0:
                atom = Chem.Atom(0)
                atom.SetNoImplicit(True)
            else:
                atom = Chem.Atom(atom_data.atomic_num)
                atom.SetFormalCharge(atom_data.formal_charge)
                atom.SetIsotope(atom_data.isotope)

                # Don't set IsAromatic here — let RDKit's sanitization
                # perceive aromaticity from the bond pattern. Setting it
                # manually can cause kekulization failures for fused
                # aromatic systems with exocyclic double bonds (caffeine).
                #
                # If the atom was explicitly bracketed (is_bracket=True) or is a
                # non-organic-subset element (e.g. zero-valent metal salts [Li], [Ba],
                # [Cs], [Bi], [Mg]) with 0 explicit Hs, disable implicit H addition
                # so RDKit does not turn [Li] into [LiH] or [Ba] into [BaH2].
                is_bracket = getattr(atom_data, "is_bracket", False)
                is_non_organic = getattr(atom_data, "symbol", "") not in _ORGANIC_SUBSET
                imp_hs = atom_data.implicit_hs

                if imp_hs is not None and imp_hs > 0:
                    atom.SetNumExplicitHs(imp_hs)
                    atom.SetNoImplicit(True)
                elif is_bracket or (is_non_organic and (imp_hs is None or imp_hs == 0)):
                    atom.SetNumExplicitHs(0)
                    atom.SetNoImplicit(True)
                else:
                    # The core graph owns its hydrogen count. Allowing RDKit
                    # to infer one here can silently add H to bracketed atoms
                    # such as isolated [Mg], changing the represented formula.
                    atom.SetNoImplicit(True)
                if getattr(atom_data, 'radical_electrons', 0):
                    atom.SetNumRadicalElectrons(atom_data.radical_electrons)
                if getattr(atom_data, "mapping", 0):
                    atom.SetAtomMapNum(atom_data.mapping)
            mol.AddAtom(atom)

        for bond_data in core_mol.bonds:
            bt = _BOND_MAP.get(bond_data.bond_type, Chem.BondType.SINGLE)
            b_idx = mol.AddBond(
                bond_data.begin_atom_idx, bond_data.end_atom_idx, bt
            )
            rd_bond = mol.GetBondWithIdx(b_idx - 1)
            if hasattr(bond_data, "bond_dir") and bond_data.bond_dir > 0:
                if bond_data.bond_dir == 1:
                    rd_bond.SetBondDir(Chem.BondDir.BEGINWEDGE)
                elif bond_data.bond_dir == 2:
                    rd_bond.SetBondDir(Chem.BondDir.BEGINDASH)
                elif bond_data.bond_dir == 3:
                    rd_bond.SetBondDir(Chem.BondDir.ENDDOWNRIGHT)
                elif bond_data.bond_dir == 4:
                    rd_bond.SetBondDir(Chem.BondDir.ENDUPRIGHT)

        mol.UpdatePropertyCache(strict=False)

        # Wire tetrahedral stereo (done before sanitization so chiral tags
        # are present when RDKit runs AssignStereochemistry)
        for i, atom_data in enumerate(core_mol.atoms):
            stereo_t = getattr(atom_data, "stereo_type", StereoType.NONE)
            tag = getattr(atom_data, "_initial_tag", 0)
            imp_hs = atom_data.implicit_hs or 0

            if stereo_t in (StereoType.NONE, StereoType.TETRAHEDRAL) and tag > 0:
                rd_atom = mol.GetAtomWithIdx(i)

                # Path A (Sthiti): if the atom has a CIP-absolute bit (from
                # @R/@S notation or from _reconcile_stereochemistry_cip),
                # convert it to the correct RDKit chiral tag using SCRIPT's
                # own CIP engine. No RDKit CIP dependency — SCRIPT is the
                # ground truth.
                if getattr(atom_data, "_cip_absolute", False):
                    cip_bit = getattr(atom_data, "_cip_bit", 0)
                    cip_order = compute_cip_priorities(core_mol, i)

                    rdkit_order = [n.GetIdx() for n in rd_atom.GetNeighbors()]
                    if imp_hs > 0:
                        rdkit_order.append(-1)
                    if (atom_data.symbol in {'S', 'N', 'P', 'Se', 'Te', 'As', 'Sb'}
                            and len(rdkit_order) == 3
                            and atom_data.implicit_hs == 0):
                        rdkit_order.insert(0, -2)
                    if len(cip_order) == 4 and len(rdkit_order) == 4:
                        p = permutation_parity(cip_order, rdkit_order)
                        target_bit = cip_bit ^ p
                        final_tag = 2 if target_bit == 0 else 1
                        rd_atom.SetChiralTag(Chem.ChiralType(final_tag))
                    else:
                        rd_atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
                else:
                    # Path B (legacy DFS-relative): use _initial_tag with
                    # permutation parity from script_order to rdkit_order.
                    script_order = _get_script_neighbor_order(core_mol, i)
                    rdkit_order = [n.GetIdx() for n in rd_atom.GetNeighbors()]
                    if imp_hs > 0:
                        rdkit_order.append(-1)
                    if (atom_data.symbol in {'S', 'N', 'P', 'Se', 'Te', 'As', 'Sb'}
                            and len(rdkit_order) == 3
                            and atom_data.implicit_hs == 0):
                        rdkit_order.insert(0, -2)
                    if len(script_order) == 4 and len(rdkit_order) == 4:
                        stored_bit = 0 if tag == 2 else 1
                        p = permutation_parity(script_order, rdkit_order)
                        target_bit = stored_bit ^ p
                        final_tag = 2 if target_bit == 0 else 1
                        rd_atom.SetChiralTag(Chem.ChiralType(final_tag))
                    else:
                        rd_atom.SetChiralTag(Chem.ChiralType(tag))

            elif stereo_t == StereoType.SQUARE_PLANAR and tag > 0:
                rd_atom = mol.GetAtomWithIdx(i)
                try:
                    rd_atom.SetChiralTag(Chem.ChiralType.CHI_SQUAREPLANAR)
                except AttributeError:
                    pass
            elif stereo_t == StereoType.OCTAHEDRAL and tag > 0:
                rd_atom = mol.GetAtomWithIdx(i)
                try:
                    rd_atom.SetChiralTag(Chem.ChiralType.CHI_OCTAHEDRAL)
                except AttributeError:
                    pass
            elif stereo_t == StereoType.TRIG_BIPYRAMIDAL and tag > 0:
                rd_atom = mol.GetAtomWithIdx(i)
                try:
                    rd_atom.SetChiralTag(Chem.ChiralType.CHI_TRIGONALBIPYRAMIDAL)
                except AttributeError:
                    pass

        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        Chem.SetDoubleBondNeighborDirections(mol)

        # Sanitization with kekulization handling.
        # SCRIPT stores aromatic bonds as type 4 (AROMATIC). Some fused ring
        # systems with exocyclic C=O (caffeine) can't be kekulized by RDKit.
        # Strategy:
        # 1. Try normal sanitization (works for most molecules)
        # 2. If kekulization fails, skip kekulization and keep aromatic bonds
        #    as-is (RDKit can still generate SMILES with aromatic notation)
        # 3. If that also fails, convert aromatic to single (lossy fallback)
        try:
            Chem.SanitizeMol(
                mol,
                Chem.SanitizeFlags.SANITIZE_ALL
                ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
            )
        except Exception:
            try:
                # Skip kekulization — keep aromatic bonds as AROMATIC
                Chem.SanitizeMol(
                    mol,
                    Chem.SanitizeFlags.SANITIZE_ALL
                    ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
                    ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
                )
            except Exception:
                # Last resort: clear all aromatic info
                for atom in mol.GetAtoms():
                    atom.SetIsAromatic(False)
                    if atom.GetSymbol() in _ORGANIC_SUBSET:
                        atom.SetNoImplicit(False)
                for bond in mol.GetBonds():
                    if bond.GetBondType() == Chem.BondType.AROMATIC:
                        bond.SetBondType(Chem.BondType.SINGLE)
                        bond.SetIsAromatic(False)
                mol.UpdatePropertyCache(strict=False)
                try:
                    Chem.SanitizeMol(
                        mol,
                        Chem.SanitizeFlags.SANITIZE_ALL
                        ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
                    )
                except Exception:
                    pass

        # Re-bind E/Z double-bond directions AFTER sanitization/kekulization
        # so exocyclic C=N / C=C bonds on aromatic rings retain stereo.
        _preserve_ez_across_sanitization(mol)

        # Re-apply radical electrons after sanitization
        for i, atom_data in enumerate(core_mol.atoms):
            rad = getattr(atom_data, "radical_electrons", 0)
            if rad:
                mol.GetAtomWithIdx(i).SetNumRadicalElectrons(rad)

        # Recheck explicit absolute R/S tags against RDKit after sanitization.
        # This compensates for the SCRIPT CIP fallback on fused and bridged
        # stereocenters while leaving relative pseudoasymmetric r/s markers to
        # their dedicated handling.
        cip_centers = [
            i for i, atom_data in enumerate(core_mol.atoms)
            if getattr(atom_data, '_cip_absolute', False)
        ]
        seen_tag_orders = set()
        for _ in range(2 * len(cip_centers) + 1):
            _assign_rdkit_cip_labels(mol)
            tag_order = tuple(int(mol.GetAtomWithIdx(i).GetChiralTag())
                              for i in cip_centers)
            if tag_order in seen_tag_orders:
                break
            seen_tag_orders.add(tag_order)

            mismatch_idx = None
            for i in cip_centers:
                atom_data = core_mol.atoms[i]
                rd_atom = mol.GetAtomWithIdx(i)
                actual = rd_atom.GetProp('_CIPCode') if rd_atom.HasProp('_CIPCode') else ''
                bit = getattr(atom_data, '_cip_bit', 0)
                pseudo = getattr(atom_data, '_cip_pseudoasymmetric', False)
                wanted = (('r' if bit == 0 else 's') if pseudo
                          else ('R' if bit == 0 else 'S'))
                if actual in ('R', 'S', 'r', 's') and actual != wanted:
                    mismatch_idx = i
                    break
            if mismatch_idx is None:
                break
            _flip_tetrahedral_tag(mol.GetAtomWithIdx(mismatch_idx))

        return mol.GetMol()
    except Exception:
        return None


def MolFromSCRIPT(script_string: str) -> Optional[Any]:
    """Helper for testing: SCRIPT string -> RDKit Mol."""
    parser = SCRIPTParser()
    result = parser.parse(script_string)
    if not result["success"]:
        return None

    molecule = result["molecule"]
    if isinstance(molecule, list):
        if len(molecule) == 0:
            return None
        if len(molecule) == 1:
            return CoreToRDKit(molecule[0])
        frags = []
        for core_frag in molecule:
            frag_mol = CoreToRDKit(core_frag)
            if frag_mol is None:
                return None
            frags.append(frag_mol)
        combined = frags[0]
        for frag in frags[1:]:
            combined = Chem.CombineMols(combined, frag)
        return combined
    return CoreToRDKit(molecule)


def _tetrahedral_marker_spans(script_string: str) -> List[Tuple[int, int]]:
    """Return spans for tetrahedral and directional double-bond markers."""
    spans: List[Tuple[int, int]] = []
    in_bracket = False
    i = 0
    while i < len(script_string):
        ch = script_string[i]
        if ch == "[":
            in_bracket = True
            i += 1
            continue
        if ch == "]":
            in_bracket = False
            i += 1
            continue
        if in_bracket and ch == "@":
            if script_string.startswith("@@", i):
                spans.append((i, i + 2))
                i += 2
                continue
            if i + 1 < len(script_string) and script_string[i + 1] in "RSrs":
                # Absolute tetrahedral markers can be inverted, but don't
                # consume extended forms such as @SP, @OH, or @AX.
                after = script_string[i + 2] if i + 2 < len(script_string) else ""
                if not after.isalpha() or after == "H":
                    spans.append((i, i + 2))
                    i += 2
                    continue
            # Leave extended stereochemistry markers such as @SP, @OH, @AX alone.
            if i + 1 >= len(script_string) or not script_string[i + 1].isalpha():
                spans.append((i, i + 1))
        elif not in_bracket and ch in "/\\":
            spans.append((i, i + 1))
        i += 1
    return spans


def _flip_tetrahedral_markers(
    script_string: str, spans: List[Tuple[int, int]], mask: int
) -> str:
    parts = []
    cursor = 0
    for bit, (start, end) in enumerate(spans):
        parts.append(script_string[cursor:start])
        marker = script_string[start:end]
        if mask & (1 << bit):
            inverse = {
                "@": "@@", "@@": "@",
                "@R": "@S", "@S": "@R",
                "@r": "@s", "@s": "@r",
                "/": "\\", "\\": "/",
            }
            parts.append(inverse[marker])
        else:
            parts.append(marker)
        cursor = end
    parts.append(script_string[cursor:])
    return "".join(parts)


def _repair_tetrahedral_roundtrip(script_string: str, rd_mol) -> str:
    """Correct local tetrahedral or E/Z markers when round-trip stereo differs."""
    if not any(ch in script_string for ch in "@/\\"):
        return script_string

    try:
        from rdkit.Chem import inchi as rdInchi
        ref_inchi = rdInchi.MolToInchi(rd_mol)
        mol2 = MolFromSCRIPT(script_string)
        if mol2 is None:
            return script_string
        if mol2 is not None and rdInchi.MolToInchi(mol2) == ref_inchi:
            return script_string
    except Exception:
        return script_string

    spans = _tetrahedral_marker_spans(script_string)
    if not spans or len(spans) > 16:
        return script_string

    # Large polycyclic molecules can have several correlated parity errors,
    # beyond the bounded brute-force search below. When every serialized
    # marker is tetrahedral, use an achiral graph mapping to identify exactly
    # which local neighbor orderings disagree with the reference.
    chiral_atoms = [a.GetIdx() for a in mol2.GetAtoms()
                    if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    if (len(spans) == len(chiral_atoms)
            and all(script_string[a:b].startswith("@") for a, b in spans)):
        try:
            mapping = rd_mol.GetSubstructMatch(mol2, useChirality=False)
            if mapping:
                def permutation_is_odd(source_order, decoded_order):
                    positions = {atom: i for i, atom in enumerate(source_order)}
                    permutation = [positions[atom] for atom in decoded_order]
                    return sum(permutation[i] > permutation[j]
                               for i in range(len(permutation))
                               for j in range(i + 1, len(permutation))) % 2

                mask = 0
                for bit, decoded_idx in enumerate(chiral_atoms):
                    decoded_atom = mol2.GetAtomWithIdx(decoded_idx)
                    source_idx = mapping[decoded_idx]
                    source_atom = rd_mol.GetAtomWithIdx(source_idx)
                    source_order = [n.GetIdx() for n in source_atom.GetNeighbors()]
                    decoded_order = [mapping[n.GetIdx()]
                                     for n in decoded_atom.GetNeighbors()]
                    if source_atom.GetTotalNumHs() and len(source_order) == 3:
                        source_order.insert(0, -1)
                    if decoded_atom.GetTotalNumHs() and len(decoded_order) == 3:
                        decoded_order.insert(0, -1)
                    same_local_parity = (
                        source_atom.GetChiralTag() == decoded_atom.GetChiralTag()
                    ) != permutation_is_odd(source_order, decoded_order)
                    if not same_local_parity:
                        mask |= 1 << bit
                if mask:
                    candidate = _flip_tetrahedral_markers(script_string, spans, mask)
                    repaired = MolFromSCRIPT(candidate)
                    if (repaired is not None
                            and rdInchi.MolToInchi(repaired) == ref_inchi):
                        return candidate
        except Exception:
            pass

    # Try only low-Hamming-distance repairs. The known failures are local
    # parity inversions; searching high-distance combinations grows
    # exponentially and turns a single encode into a long combinatorial job.
    ordered_masks = [1 << i for i in range(len(spans))]
    ordered_masks.extend((1 << i) | (1 << j)
                         for i in range(len(spans))
                         for j in range(i + 1, len(spans)))
    max_flips = len(spans) if len(spans) <= 6 else 2
    if max_flips > 2:
        ordered_masks.extend(
            mask for mask in range(1, 1 << len(spans))
            if 2 < bin(mask).count('1') <= max_flips
        )
        ordered_masks.sort(key=lambda mask: (bin(mask).count('1'), mask))
    for mask in ordered_masks:
        if bin(mask).count('1') > max_flips:
            break
        candidate = _flip_tetrahedral_markers(script_string, spans, mask)
        try:
            mol2 = MolFromSCRIPT(candidate)
            if mol2 is None:
                continue
            # Use RDKit's chirality-aware graph matcher as a cheap filter.
            # This avoids repeated InChI generation for candidates whose
            # tetrahedral/double-bond parity cannot match the source.
            if not (rd_mol.HasSubstructMatch(mol2, useChirality=True)
                    and mol2.HasSubstructMatch(rd_mol, useChirality=True)):
                continue
            if rdInchi.MolToInchi(mol2) == ref_inchi:
                return candidate
        except Exception:
            continue
    return script_string


def SCRIPTFromMol(rd_mol) -> Optional[str]:
    """Helper for testing: RDKit Mol -> Canonical SCRIPT string."""
    # Guard against None input
    if rd_mol is None:
        return None

    from .canonical import SCRIPTCanonicalizer
    ranks = list(Chem.CanonicalRankAtoms(rd_mol))
    new_order = sorted(range(rd_mol.GetNumAtoms()), key=lambda i: ranks[i])
    mol_renum = Chem.RenumberAtoms(rd_mol, new_order)
    # Regenerate directional bonds (/, \) for the new atom order
    Chem.AssignStereochemistry(mol_renum, cleanIt=True, force=True)
    Chem.SetDoubleBondNeighborDirections(mol_renum)

    core = from_rdkit(mol_renum)
    # Guard against failed conversion
    if core is None:
        return None

    canonicalizer = SCRIPTCanonicalizer()
    script_string = canonicalizer.canonicalize_mol(core)
    return _repair_tetrahedral_roundtrip(script_string, rd_mol)


def script_to_smiles(script_string: str) -> Optional[str]:
    """Convenience: SCRIPT string -> RDKit SMILES."""
    mol = MolFromSCRIPT(script_string)
    if mol:
        return Chem.MolToSmiles(mol)
    return None


def smiles_to_script(smiles: str) -> Optional[str]:
    """Convenience: SMILES -> Canonical SCRIPT."""
    if not RDKIT_AVAILABLE:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol:
        return SCRIPTFromMol(mol)
    return None
