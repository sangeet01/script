from typing import List, Dict, Optional, Tuple
from .mol import CoreMolecule, BondType, StereoType
from .ranking import calculate_ranks
from .stereo import get_chiral_symbol, perceive_chirality
import math
import re as _re
import warnings
from collections import deque


def _lattice_vectors_to_params(
    lv: Tuple[Tuple[float,float,float], ...]
) -> Optional[Tuple[float,float,float,float,float,float]]:
    """
    Convert a 3x3 row-vector lattice matrix back to
    conventional cell parameters (a, b, c, alpha, beta, gamma).
    Returns None if the matrix is degenerate.
    """
    try:
        a_vec = lv[0]; b_vec = lv[1]; c_vec = lv[2]
        a = math.sqrt(sum(x**2 for x in a_vec))
        b = math.sqrt(sum(x**2 for x in b_vec))
        c = math.sqrt(sum(x**2 for x in c_vec))
        if a < 1e-9 or b < 1e-9 or c < 1e-9:
            return None
        cos_alpha = sum(b_vec[i]*c_vec[i] for i in range(3)) / (b*c)
        cos_beta  = sum(a_vec[i]*c_vec[i] for i in range(3)) / (a*c)
        cos_gamma = sum(a_vec[i]*b_vec[i] for i in range(3)) / (a*b)
        alpha = round(math.degrees(math.acos(max(-1.0, min(1.0, cos_alpha)))), 4)
        beta  = round(math.degrees(math.acos(max(-1.0, min(1.0, cos_beta)))),  4)
        gamma = round(math.degrees(math.acos(max(-1.0, min(1.0, cos_gamma)))), 4)
        return round(a, 4), round(b, 4), round(c, 4), alpha, beta, gamma
    except Exception:
        return None

# Organic subset for bare symbols (no brackets)
ORGANIC_SUBSET = {'B', 'C', 'N', 'O', 'P', 'S', 'F', 'Cl', 'Br', 'I'}

# Default valences for bare symbols
DEFAULT_VALENCE = {
    'B': 3, 'C': 4, 'N': 3, 'O': 2, 'P': 3, 'S': 2,
    'F': 1, 'Cl': 1, 'Br': 1, 'I': 1
}

class SCRIPTCanonicalizer:
    """
    Produces canonical SCRIPT strings using RDKit-independent logic.
    """

    def canonicalize_mol(self, mol):
        """Deprecated: Use canonicalize_core or rdkit_bridge.SCRIPTFromMol.

        Accepts either a CoreMolecule (preferred) or an RDKit Mol (legacy).
        RDKit Mol inputs are converted via rdkit_bridge.from_rdkit first.

        Unsupported inputs raise TypeError with a clear message.
        """
        # CoreMolecule path — fast path, no conversion needed.
        if hasattr(mol, 'atoms') and hasattr(mol, 'bonds') and hasattr(mol, 'adj'):
            return self.canonicalize_core(mol)
        # RDKit Mol path — convert to CoreMolecule first, without making
        # RDKit a hard dependency.
        if hasattr(mol, 'GetNumAtoms') and hasattr(mol, 'GetAtoms'):
            try:
                from .rdkit_bridge import from_rdkit
                core = from_rdkit(mol)
                if core is None:
                    return None
                return self.canonicalize_core(core)
            except ImportError as e:
                raise TypeError(
                    "canonicalize_mol() received an RDKit Mol but RDKit is "
                    "not installed. Install with: pip install rdkit"
                ) from e
        raise TypeError(
            f"canonicalize_mol() expected a CoreMolecule or an RDKit Mol, "
            f"got {type(mol).__name__}. Use canonicalize_core() for "
            "CoreMolecule inputs."
        )

    def canonicalize_mols(self, mol_or_list) -> Optional[str]:
        """Canonicalize a CoreMolecule *or* a list of CoreMolecule fragments.

        The parser returns a list when the input SCRIPT contains `.` (solvate)
        or `~` (ionic pair) fragment separators. Each fragment carries its own
        ``fragment_separator`` attribute (set by the parser) indicating which
        token precedes it; the first fragment's separator is ignored.

        This helper exists because :meth:`canonicalize_core` only accepts a
        single CoreMolecule and would crash on a list. Callers that already
        hold a parsed ``result["molecule"]`` value should use this method
        instead of :meth:`canonicalize_core` to be robust against both shapes.
        """
        # Single CoreMolecule — delegate to existing path.
        if not isinstance(mol_or_list, list):
            return self.canonicalize_core(mol_or_list)

        # Empty list — nothing to canonicalize.
        if not mol_or_list:
            return None

        # Single-element list — unwrap and delegate.
        if len(mol_or_list) == 1:
            return self.canonicalize_core(mol_or_list[0])

        # Multi-fragment: canonicalize each, join with per-fragment separator.
        # Skip the first fragment's stored separator (nothing precedes it).
        parts = []
        for i, frag in enumerate(mol_or_list):
            s = self.canonicalize_core(frag)
            if not s:
                # Empty fragment — preserve as empty placeholder so separators
                # stay aligned, but skip the separator join for it.
                continue
            if i == 0:
                parts.append(s)
            else:
                sep = getattr(frag, "fragment_separator", ".") or "."
                parts.append(sep)
                parts.append(s)

        if not parts:
            return None
        return "".join(parts)

    def canonicalize_core(self, mol: CoreMolecule) -> Optional[str]:
        """Convert a CoreMolecule to its canonical SCRIPT string."""
        if not mol.atoms:
            return None

        # Find all connected components (handles salts, multi-fragment molecules)
        components = self._find_components(mol)

        if len(components) == 1:
            body = self._canonicalize_component(mol, list(range(len(mol.atoms))))
        else:
            fragment_strings = []
            for component in components:
                sub = self._extract_component(mol, component)
                s = self._canonicalize_component(sub, list(range(len(sub.atoms))))
                if s:
                    fragment_strings.append(s)
            fragment_strings = [s.rstrip('.') for s in fragment_strings]
            fragment_strings.sort(key=lambda s: (-len(s), s))
            body = '.'.join(fragment_strings)

        # V3.6: prepend crystallographic context + lattice parameters if present
        prefix = ''
        ctx = getattr(mol, 'macroscopic_context', None)
        lv  = getattr(mol, 'lattice_vectors',     None)
        ns  = getattr(mol, 'context_namespace', None)   # [V4 L6] geom/xtal/chem
        if ctx:
            ns_prefix = f'{ns}:' if ns else ''
            if lv is not None:
                # Convert 3x3 lattice vectors back to a,b,c,alpha,beta,gamma
                params = _lattice_vectors_to_params(lv)
                if params:
                    a, b, c, alpha, beta, gamma = params
                    prefix = (f"[[{ns_prefix}{ctx};{a:.4f},{b:.4f},{c:.4f},"
                              f"{alpha:.2f},{beta:.2f},{gamma:.2f}]]")
                else:
                    prefix = f"[[{ns_prefix}{ctx}]]"
            else:
                prefix = f"[[{ns_prefix}{ctx}]]"

        # [V4 L3/L4] Lattice + Thickness tags
        lat_type = getattr(mol, 'lattice_type', None)
        thick_cls = getattr(mol, 'thickness_class', None)
        thick_args = getattr(mol, 'thickness_args', None) or ()
        # Tags go AFTER the macroscopic_context but BEFORE the body,
        # space-separated. Order: thickness first, then lattice — by convention
        # from the proposal (Thickness modulates the lattice, so it reads first).
        tag_parts = []
        if thick_cls:
            if thick_args:
                arg_str = ','.join(str(a) for a in thick_args)
                tag_parts.append(f'[Thickness:{thick_cls}({arg_str})]')
            else:
                tag_parts.append(f'[Thickness:{thick_cls}]')
        if lat_type:
            tag_parts.append(f'[Lattice:{lat_type}]')

        # [V4.6] Generalized typed_tags: emit [Namespace:Value(args)] for each
        # tag in mol.typed_tags.  Tags are sorted by (namespace, value, args)
        # for canonical determinism.  Args are rendered as:
        #   - int / float: bare number (1, 2.5)
        #   - str (identifier-like): bare (Steel, Icosphere)
        #   - str (with spaces/special): double-quoted ("gamma x")
        #   - (k, v) tuple: k=v
        typed_tags = getattr(mol, 'typed_tags', None) or []
        if typed_tags:
            def _render_arg(a):
                if isinstance(a, tuple) and len(a) == 2:
                    k, v = a
                    return f'{k}={_render_arg(v)}'
                if isinstance(a, bool):
                    return 'true' if a else 'false'
                if isinstance(a, (int, float)):
                    # Render int without trailing .0
                    if isinstance(a, float) and a.is_integer():
                        return str(int(a))
                    return str(a)
                if isinstance(a, str):
                    # Quote if it contains spaces, special chars, or is empty.
                    # Characters that would break the grammar: whitespace,
                    # comma (arg separator), parens (args block), brackets
                    # (tag delimiters), quote (escape), colon (ns separator),
                    # semicolon (tag separator), hyphen (clashes with SINGLE_BOND).
                    if not a or any(ch in a for ch in ' \t,()[]":;-'):
                        return f'"{a}"'
                    return a
                return str(a)

            def _tag_sort_key(tag):
                ns, val, args = tag
                # Build a string key for stable sort
                args_str = ','.join(_render_arg(a) for a in args)
                return (ns.lower(), val.lower(), args_str)

            for ns, val, args in sorted(typed_tags, key=_tag_sort_key):
                # Render value with same quoting rules as args — values like
                # "Gamma(0,0,0)-X(0.5,0,0)" must be quoted to round-trip.
                val_rendered = _render_arg(val) if isinstance(val, str) else str(val)
                if args:
                    arg_str = ','.join(_render_arg(a) for a in args)
                    tag_parts.append(f'[{ns}:{val_rendered}({arg_str})]')
                else:
                    tag_parts.append(f'[{ns}:{val_rendered}]')

        if tag_parts:
            tag_block = ' '.join(tag_parts)
            prefix = (prefix + ' ' + tag_block).strip() if prefix else tag_block

        # Phase boundary
        pb = getattr(mol, 'phase_boundary', None)
        if pb:
            prefix = prefix + ' | ' if prefix else '| '

        # [V4 L5] Post-process ops appended after the body, |> op(args) style.
        suffix = ''
        pp_ops = getattr(mol, 'post_process_ops', None) or []
        if pp_ops:
            for op_name, op_args in pp_ops:
                if op_args:
                    # Render positional args + kv args
                    parts = []
                    for a in op_args:
                        if isinstance(a, tuple) and len(a) == 2:
                            parts.append(f'{a[0]}={a[1]}')
                        else:
                            parts.append(str(a))
                    suffix += f' |> {op_name}({",".join(parts)})'
                else:
                    suffix += f' |> {op_name}'

        body_with_suffix = body + suffix if suffix else body
        return prefix + body_with_suffix if prefix else body_with_suffix

    def _extract_component(self, mol: CoreMolecule, atom_indices: List[int]) -> CoreMolecule:
        """Create a component-local molecule with remapped atom and bond indices."""
        import copy
        from .mol import CoreMolecule as _CoreMolecule, CoreBond

        ordered_indices = sorted(atom_indices)
        idx_map = {old: new for new, old in enumerate(ordered_indices)}
        sub = _CoreMolecule()
        for old in ordered_indices:
            atom = copy.copy(mol.atoms[old])
            atom._initial_nbrs = [
                idx_map.get(nbr, nbr) if isinstance(nbr, int) and nbr >= 0 else nbr
                for nbr in getattr(atom, '_initial_nbrs', [])
            ]
            sub.add_atom(atom)
        for bond in mol.bonds:
            if bond.begin_atom_idx in idx_map and bond.end_atom_idx in idx_map:
                new_bond = CoreBond(
                    idx_map[bond.begin_atom_idx],
                    idx_map[bond.end_atom_idx],
                    bond.bond_type,
                    bond_dir=bond.bond_dir,
                    hapticity=bond.hapticity,
                    bond_class=bond.bond_class,
                    translation=getattr(bond, 'translation', (0, 0, 0)),
                    control_points=getattr(bond, 'control_points', None),
                )
                new_bond.is_rc = getattr(bond, 'is_rc', False)
                sub.add_bond_obj(new_bond)
                if getattr(bond, 'translation', (0, 0, 0)) != (0, 0, 0):
                    sub.is_periodic = True
        sub.chiral_centers = {
            idx_map[idx]: value for idx, value in getattr(mol, 'chiral_centers', {}).items()
            if idx in idx_map
        }
        for attr in ('_chiral_ref_nbrs',):
            refs = getattr(mol, attr, {})
            setattr(sub, attr, {
                idx_map[idx]: [
                    idx_map.get(nbr, nbr) if isinstance(nbr, int) and nbr >= 0 else nbr
                    for nbr in order
                ]
                for idx, order in refs.items() if idx in idx_map
            })
        return sub

    def _find_components(self, mol: CoreMolecule) -> List[List[int]]:
        """Find all connected components via BFS.

        For periodic molecules, bonds with non-zero translation vectors are
        treated as connecting (so the whole lattice is one component) but BFS
        does not follow them a second time to avoid infinite traversal.
        """
        num_atoms = len(mol.atoms)
        visited = set()
        components = []
        for start in range(num_atoms):
            if start in visited:
                continue
            component = []
            queue = deque([start])
            visited.add(start)
            while queue:
                node = queue.popleft()
                component.append(node)
                for nbr, bond_idx in mol.adj.get(node, []):
                    # For periodic bonds, only cross the boundary once.
                    # The bond is still used for connectivity, but we do
                    # not enqueue the neighbour if it was already visited.
                    bond = mol.bonds[bond_idx]
                    is_periodic_bond = (getattr(bond, 'translation', (0,0,0)) != (0,0,0))
                    if nbr not in visited:
                        if not is_periodic_bond:
                            visited.add(nbr)
                            queue.append(nbr)
                        else:
                            # Periodic bond to an unvisited image — include as
                            # same component but do not recurse into the image.
                            visited.add(nbr)
                            component.append(nbr)
            components.append(component)
        return components

    def _canonicalize_component(self, mol: CoreMolecule, atom_indices: List[int]) -> Optional[str]:
        """Canonicalize a single connected component.

        For periodic molecules (mol.is_periodic = True), the Morgan-WL ranking
        in ranking.py includes lattice translation vectors so topologically
        distinct sites receive distinct ranks, and _bond_symbol emits @tx,ty,tz
        on every cross-cell bond.  The result is a canonical LQG string that
        uniquely identifies the periodic net up to the choice of unit cell.
        """
        # 1. Ranking — periodic-aware via calculate_ranks
        rank_map = calculate_ranks(mol)
        num_atoms = len(mol.atoms)
        ranks = [rank_map.get(i, 0) for i in range(num_atoms)]

        # 2. DFS from lowest rank atom(s) within this component
        component_set = set(atom_indices)
        min_rank = min(ranks[i] for i in atom_indices)
        start_candidates = [i for i in atom_indices if ranks[i] == min_rank]

        if len(start_candidates) == 1:
            return self._canonicalize_component_from_root(mol, atom_indices, start_candidates[0], ranks)

        # When multiple start candidates exist (graph symmetry), we MUST pick
        # the same root for both enantiomers — otherwise the lexicographic
        # comparison of @/@@ markers causes enantiomers to collapse to the
        # same canonical string (@@ < @ lexicographically, so both
        # enantiomers end up picking the root that puts @@ first).
        #
        # Strategy: compute the canonical string from each candidate, but
        # compare them with chirality markers stripped (so the root choice
        # depends only on graph structure, not stereo). If the stripped
        # strings are identical (symmetric molecule), pick the lowest-index
        # root as a deterministic tie-breaker.
        canonical_forms = []
        for start_atom in start_candidates:
            canon = self._canonicalize_component_from_root(mol, atom_indices, start_atom, ranks)
            if canon is not None:
                # Strip ALL chiral markers (@, @@, @R, @S, @r, @s, @SP1, etc.)
                # AND ring closure numbers (&N → &) so root selection depends
                # only on graph structure (atom/bond sequence + ring closure
                # positions), not on stereo markers or lookback distances.
                # This ensures isomorphic graphs (like aspirin's two forms)
                # pick the same root and produce the same canonical string.
                stripped = _re.sub(r'@[A-Za-z]*[0-9]*', '', canon)
                stripped = _re.sub(r'&[0-9]+', '&', stripped)
                canonical_forms.append((stripped, start_atom, canon))

        if not canonical_forms:
            return None

        # Sort by (stripped_string, start_atom_index) — chirality-independent
        canonical_forms.sort(key=lambda x: (x[0], x[1]))
        return canonical_forms[0][2]

    def _canonicalize_component_from_root(self, mol: CoreMolecule, atom_indices: List[int], start_atom: int, ranks: List[int]) -> Optional[str]:
        visited = set()
        ring_bonds_set = set()
        self._find_ring_bonds(mol, start_atom, visited, ranks, -1, ring_bonds_set)

        atom_to_id_collect = {}
        dfs_neighbor_orders = {}
        self._collect_dfs_neighbor_orders(mol, start_atom, atom_to_id_collect, ranks, -1, ring_bonds_set, dfs_neighbor_orders)

        has_chiral_data = hasattr(mol, 'chiral_centers') and mol.chiral_centers
        if not has_chiral_data:
            perceive_chirality(mol, ranks, dfs_neighbor_orders)

        atom_to_id = {}
        depths = {start_atom: 1}
        ring_counter = [0]
        return self._dfs(mol, start_atom, atom_to_id, ranks, -1, ring_counter, ring_bonds_set, depths)
    
    def _find_ring_bonds(self, mol: CoreMolecule, atom_idx, visited, ranks, from_bond_idx, ring_bonds):
        """First pass: identify which bonds are ring closures.

        Periodic bonds (translation != (0,0,0)) are lattice edges, not ring
        closures in the quotient graph.  They are excluded from ring_bonds so
        that the DFS string builder does not emit Anubandha ring notation for
        lattice-spanning bonds.
        """
        visited.add(atom_idx)

        neighbors = []
        for nbr_idx, bond_idx in mol.adj.get(atom_idx, []):
            if bond_idx == from_bond_idx:
                continue
            bond = mol.bonds[bond_idx]
            if getattr(bond, 'translation', (0,0,0)) != (0,0,0):
                continue  # skip periodic boundary bonds in ring detection
            neighbors.append((ranks[nbr_idx], nbr_idx, bond_idx))

        neighbors.sort(key=lambda x: (x[0], x[1]))

        for _, nbr_idx, bond_idx in neighbors:
            if nbr_idx in visited:
                ring_bonds.add(bond_idx)
            else:
                self._find_ring_bonds(mol, nbr_idx, visited, ranks, bond_idx, ring_bonds)
    
    def _collect_dfs_neighbor_orders(self, mol: CoreMolecule, atom_idx, atom_to_id, ranks, from_bond_idx, ring_bonds_set, dfs_orders):
        """Collect DFS neighbor orders for stereochemistry reference."""
        atom_string_id = len(atom_to_id)
        atom_to_id[atom_idx] = atom_string_id
        atom = mol.atoms[atom_idx]
        
        parent_idx = -1
        if from_bond_idx >= 0:
            parent_idx = mol.bonds[from_bond_idx].begin_atom_idx
            if parent_idx == atom_idx:
                parent_idx = mol.bonds[from_bond_idx].end_atom_idx
        
        tree_edges = []
        ring_closures = []
        ring_openings = []
        
        for nbr_idx, bond_idx in mol.adj.get(atom_idx, []):
            if bond_idx == from_bond_idx:
                continue
            
            if bond_idx in ring_bonds_set:
                if nbr_idx in atom_to_id:
                    if atom_to_id[nbr_idx] < atom_string_id:
                        ring_closures.append((ranks[nbr_idx], nbr_idx, bond_idx))
                else:
                    ring_openings.append((ranks[nbr_idx], nbr_idx, bond_idx))
            else:
                if nbr_idx not in atom_to_id:
                    tree_edges.append((ranks[nbr_idx], nbr_idx, bond_idx))
        
        ring_closures.sort()
        tree_edges.sort()
        ring_openings.sort()
        
        # Build DFS neighbor order (SCRIPT Priority): [H] < Parent < Rings < Branches
        ordered_neighbors = []
        if atom.implicit_hs > 0: ordered_neighbors.append(-1)
        if parent_idx != -1: ordered_neighbors.append(parent_idx)
        for _, nbr_idx, _ in ring_closures: ordered_neighbors.append(nbr_idx)
        for _, nbr_idx, _ in ring_openings: ordered_neighbors.append(nbr_idx)
        for _, nbr_idx, _ in tree_edges: ordered_neighbors.append(nbr_idx)
        
        if len(ordered_neighbors) == 4:
            dfs_orders[atom_idx] = ordered_neighbors
        
        # Recurse
        all_edges = tree_edges + ring_openings
        for _, nbr_idx, bond_idx in all_edges:
            if nbr_idx not in atom_to_id:
                self._collect_dfs_neighbor_orders(mol, nbr_idx, atom_to_id, ranks, bond_idx, ring_bonds_set, dfs_orders)

    def _dfs(self, mol: CoreMolecule, atom_idx, atom_to_id, ranks, from_bond_idx, ring_counter, ring_bonds_set, depths):
        """DFS traversal that builds the SCRIPT string."""
        atom_string_id = len(atom_to_id)
        atom_to_id[atom_idx] = atom_string_id
        atom = mol.atoms[atom_idx]
        curr_depth = depths.get(atom_idx, 1)

        parent_idx = -1
        if from_bond_idx >= 0:
            parent_idx = mol.bonds[from_bond_idx].begin_atom_idx
            if parent_idx == atom_idx:
                parent_idx = mol.bonds[from_bond_idx].end_atom_idx

        tree_edges = []
        ring_closures = []  # Rings closing at this atom (back-count notation)
        
        ring_openings = []
        for nbr_idx, bond_idx in mol.adj.get(atom_idx, []):
            if bond_idx == from_bond_idx:
                continue
            
            if bond_idx in ring_bonds_set:
                if nbr_idx in atom_to_id:
                    if atom_to_id[nbr_idx] < atom_string_id:
                        # Compute ring SIZE (number of atoms in the ring path
                        # through the DFS tree), NOT flat position difference.
                        # This ensures &N means "N-membered ring" on both sides:
                        # - Canonicalizer: N = depth difference + 1 (tree path)
                        # - Parser: N = parent chain walk N-1 steps
                        # Previous flat position arithmetic included branch atoms,
                        # making &6 become &9 for a 6-ring with 3 branches.
                        target_depth = depths.get(nbr_idx, 1)
                        current_depth = depths.get(atom_idx, 1)
                        topo_size = current_depth - target_depth + 1
                        if topo_size < 2:
                            # Fallback to flat position if depth computation fails
                            # (shouldn't happen in normal DFS, but guards edge cases)
                            topo_size = atom_string_id - atom_to_id[nbr_idx] + 1
                        is_arom = mol.bonds[bond_idx].bond_type == BondType.AROMATIC
                        is_bridge = mol.bonds[bond_idx].bond_type == BondType.BRIDGE
                        if is_bridge:
                            anubandha = "<>"
                        else:
                            anubandha = ":" if is_arom else "-"
                        bond_sym = self._bond_symbol(mol.bonds[bond_idx], nbr_idx, mol, ranks)
                        # Preserve an aromatic closure bond's E/Z direction.
                        # For ordinary aromatic closures, the : suffix is
                        # redundant and is omitted.
                        if (is_arom and not getattr(mol.bonds[bond_idx], 'bond_dir', 0)) or is_bridge:
                            bond_sym = "" # redundant for &6: and &6<>
                        ring_closures.append((topo_size, f"{bond_sym}&{topo_size}{anubandha}", nbr_idx))
                    else:
                        # This shouldn't happen with sorted DFS
                        pass
                else:
                    # Ring opening (target not visited yet)
                    ring_openings.append((ranks[nbr_idx], nbr_idx, bond_idx))
            else:
                if nbr_idx not in atom_to_id:
                    tree_edges.append((ranks[nbr_idx], nbr_idx, bond_idx))

        ring_closures.sort()
        tree_edges.sort()
        ring_openings.sort()
        # Build ordered neighbors for stereo perception
        # SCRIPT Priority: [H] < Parent < Ring-Closures < Ring-Openings < Branches < Main-Chain
        ordered_neighbors = []
        ihs = getattr(atom, 'implicit_hs', 0) or 0
        if ihs > 0: ordered_neighbors.append(-1)
        if parent_idx != -1: ordered_neighbors.append(parent_idx)
        for _, _, nbr_idx in ring_closures: ordered_neighbors.append(nbr_idx)
        for _, nbr_idx, _ in ring_openings: ordered_neighbors.append(nbr_idx)
        for _, nbr_idx, _ in tree_edges: ordered_neighbors.append(nbr_idx)

        # Build string parts
        parts = []
        if from_bond_idx >= 0:
            parts.append(self._bond_symbol(mol.bonds[from_bond_idx], atom_idx, mol, ranks))

        parts.append(self._atom_string(atom, atom_idx, mol, ranks, ordered_neighbors))
        
        for back_count, bond_sym, _ in ring_closures:
            parts.append(bond_sym)

        # Recursively process tree edges
        if tree_edges:
            # First process all but the last edge as branches
            for i in range(len(tree_edges) - 1):
                _, nbr_idx, bond_idx = tree_edges[i]
                if nbr_idx not in atom_to_id:
                    depths[nbr_idx] = curr_depth + 1
                    branch_result = self._dfs(mol, nbr_idx, atom_to_id, ranks, bond_idx, ring_counter, ring_bonds_set, depths)
                    if branch_result:
                        parts.append('(' + branch_result + ')')
            
            # Process last edge as main chain
            _, nbr_idx, bond_idx = tree_edges[-1]
            if nbr_idx not in atom_to_id:
                depths[nbr_idx] = curr_depth + 1
                parts.append(self._dfs(mol, nbr_idx, atom_to_id, ranks, bond_idx, ring_counter, ring_bonds_set, depths))
            else:
                # Invariant: once sorted DFS tree edges are processed in
                # rank order, the last edge's neighbour should never have been
                # visited already (that would imply a cycle, which belongs in
                # ring_bonds_set). If this branch is hit, ring detection missed
                # a back edge -- log a warning rather than silently dropping it.
                warnings.warn(
                    "Canonicalizer: last tree edge to already-visited atom "
                    f"(atom {nbr_idx}); ring detection may have missed a cycle.",
                    RuntimeWarning,
                    stacklevel=4,
                )
        
        return "".join(parts)

    def _atom_string(self, atom, atom_idx, mol, ranks, ordered_neighbors):
        symbol = atom.symbol

        # Wildcard atom — emit bare '*', no brackets needed
        if getattr(atom, 'is_wildcard', False) or atom.atomic_num == 0:
            return '*'

        # Lopa rule (Paninian elision): for 3-coordinate tetrahedral centres
        # on elements that carry a stereochemically-active lone pair (S, N, P,
        # Se, Te, As, Sb), the lone pair is the 4th "ghost" neighbour —
        # elided from the string but occupying a coordination position.
        # Without this, sulfoxides (C[S@](=O)C) and similar 3-coordinate
        # chiral centres lose their @/@@ marker because get_chiral_symbol
        # requires exactly 4 ordered_neighbors.
        stereo_t = getattr(atom, 'stereo_type', StereoType.NONE)
        LONE_PAIR_ELEMENTS = {'S', 'N', 'P', 'Se', 'Te', 'As', 'Sb'}
        if (stereo_t in (StereoType.NONE, StereoType.TETRAHEDRAL)
                and symbol in LONE_PAIR_ELEMENTS
                and len(ordered_neighbors) == 3
                and atom.implicit_hs == 0):
            # Insert a lone-pair ghost at position 0 (lowest priority,
            # matching how implicit H is handled in chiral.py:resolve).
            ordered_neighbors = [-2] + list(ordered_neighbors)  # -2 = lone pair sentinel

        # Determine chiral symbol based on stereo_type
        chiral_sym = ""
        # [V4.6] Anomeric α/β label takes precedence — it's a semantic
        # sugar-stereo marker that the user explicitly wrote.  We emit it
        # verbatim so the canonical form preserves the anomeric designation
        # regardless of the underlying @/@@ Vak configuration.
        anomeric = getattr(atom, '_anomeric', None)
        if anomeric in ('a', 'b'):
            chiral_sym = "@a" if anomeric == 'a' else "@b"
        elif stereo_t in (StereoType.NONE, StereoType.TETRAHEDRAL):
            # Sthiti form: if the atom has been resolved to CIP-absolute
            # (either via @R/@S input or via the resolver's Vak→CIP
            # transform), emit the frame-independent @R/@S marker.
            # This makes canonical forms idempotent for ALL molecules
            # including ring-containing ones where DFS order changes.
            if getattr(atom, '_cip_absolute', False):
                bit = getattr(atom, '_cip_bit', 0)
                if getattr(atom, '_pseudoasymmetric', False):
                    # Yatha-samkhya: lowercase for pseudoasymmetric (r/s)
                    chiral_sym = "@r" if bit == 0 else "@s"
                else:
                    chiral_sym = "@R" if bit == 0 else "@S"
            elif len(ordered_neighbors) == 4:
                chiral_sym = get_chiral_symbol(atom_idx, ordered_neighbors, mol, ranks)
        elif stereo_t == StereoType.SQUARE_PLANAR:
            variant = getattr(atom, '_polyhedral_variant', 0)
            chiral_sym = f"@SP{variant}" if variant else "@SP"
        elif stereo_t == StereoType.OCTAHEDRAL:
            variant = getattr(atom, '_polyhedral_variant', 0)
            chiral_sym = f"@OH{variant}" if variant else "@OH"
        elif stereo_t == StereoType.ATROPISOMER:
            resolved = get_chiral_symbol(atom_idx, ordered_neighbors, mol, ranks)
            chiral_sym = resolved if resolved else "@AX"
        elif stereo_t == StereoType.TRIG_BIPYRAMIDAL:
            variant = getattr(atom, '_polyhedral_variant', 0)
            chiral_sym = f"@TB{variant}" if variant else "@TB"
        elif stereo_t == StereoType.PYRAMIDAL:
            variant = getattr(atom, '_polyhedral_variant', 0)
            chiral_sym = f"@PY{variant}" if variant else "@PY"
        elif stereo_t == StereoType.PLANAR:
            variant = getattr(atom, '_polyhedral_variant', 0)
            chiral_sym = f"@PL{variant}" if variant else "@PL"

        if (symbol in ORGANIC_SUBSET
                and atom.formal_charge == 0
                and atom.isotope == 0
                and atom.radical_electrons == 0
                and chiral_sym == ""
                and (not hasattr(atom, 'mapping') or atom.mapping == 0)
                and getattr(atom, 'spin', 0) == 0
                and not getattr(atom, 'is_excited', False)
                and getattr(atom, 'occupancy', 1.0) >= 1.0
                and getattr(atom, 'beam_radius', None) is None  # [V4.2] beam_radius needs brackets
                and self._has_default_valence(atom, mol, atom_idx)):
            return symbol

        parts = ['[']
        if atom.isotope > 0:
            parts.append(str(atom.isotope))
        parts.append(symbol)

        if chiral_sym:
            parts.append(chiral_sym)

        ihs = getattr(atom, 'implicit_hs', 0) or 0
        if ihs > 0:
            parts.append('H')
            if ihs > 1:
                parts.append(str(ihs))

        if atom.formal_charge > 0:
            parts.append('+' + (str(atom.formal_charge) if atom.formal_charge > 1 else ''))
        elif atom.formal_charge < 0:
            parts.append('-' + (str(abs(atom.formal_charge)) if atom.formal_charge < -1 else ''))

        if getattr(atom, 'mapping', 0) > 0:
            parts.append(f':{atom.mapping}')

        # [V4.2] state_block: emit spin, excited, occupancy, beam_radius
        # These are dhatu-style attributes that go inside <> after the atom.
        state_parts = []
        if getattr(atom, 'spin', 0) > 0:
            state_parts.append(f's:{atom.spin}')
        if getattr(atom, 'is_excited', False):
            state_parts.append('*')
        occupancy = getattr(atom, 'occupancy', 1.0)
        if occupancy < 1.0:
            state_parts.append(f'~{occupancy}')
        beam_radius = getattr(atom, 'beam_radius', None)
        if beam_radius is not None:
            # Format: 0.5 -> "0.5", 2.0 -> "2.0" (keep .0 for floats)
            state_parts.append(f'r:{beam_radius}')
        if state_parts:
            parts.append('<' + ','.join(state_parts) + '>')

        parts.append(']')
        return "".join(parts)

    def _bond_symbol(self, bond, to_atom_idx, mol, ranks=None):
        bt = bond.bond_type
        # Aromatic bonds can carry an E/Z direction.  Emit slash-first
        # /: or \: forms so the ring-closure anubandha remains unambiguous.
        bond_dir = getattr(bond, 'bond_dir', 0)
        if bt == BondType.AROMATIC and bond_dir:
            is_reverse = (bond.begin_atom_idx == to_atom_idx)
            if bond_dir in (1, 3):
                return '\\:' if is_reverse else '/:'
            return '/:' if is_reverse else '\\:'
        # Typed bonds
        if bt == BondType.DOUBLE:     base = '='
        elif bt == BondType.TRIPLE:   base = '#'
        elif bt == BondType.AROMATIC:
            # Aromatic bonds can carry a directional flag when they are one
            # of the reference bonds for an adjacent E/Z double bond. Preserve
            # that direction; the ring's &N: closure carries aromaticity.
            if bond.bond_dir in (3, 4):
                is_reverse = (bond.begin_atom_idx == to_atom_idx)
                if bond.bond_dir == 3:
                    base = '\\:' if is_reverse else '/:'
                else:
                    base = '/:' if is_reverse else '\\:'
            else:
                base = ':'
        elif bt == BondType.DATIVE:   base = '->'
        elif bt == BondType.REV_DATIVE: base = '<-'
        elif bt == BondType.TAUTOMERIC: base = '=:'
        elif bt == BondType.COORDINATE: base = '>'
        elif bt == BondType.STAR:     base = '*'
        elif bt == BondType.SPLINE:   base = '~>'   # [V4 L1]
        elif bt == BondType.BRIDGE:   base = '<>'   # [V4.3] 3c2e bridge
        # Legacy int fallback
        elif bt == 2: base = '='
        elif bt == 3: base = '#'
        elif bt == 4: base = ':'
        elif bond.bond_dir != 0:
            # E/Z bond direction (/ or \). These are RELATIVE directions:
            # / means "up" when reading left-to-right, \ means "down".
            #
            # bond_dir is stored from begin_atom_idx's perspective:
            #   1, 3 = UP (bond goes up from begin to end)
            #   2, 4 = DOWN (bond goes down from begin to end)
            #
            # When the DFS traverses the bond, we need to know if we're
            # going forward (begin→end) or reverse (end→begin). If reverse,
            # the direction flips: UP becomes DOWN and vice versa.
            #
            # The previous code had is_reverse inverted (True when forward),
            # causing the direction to flip on every canonicalization pass.
            is_reverse = (bond.begin_atom_idx == to_atom_idx)
            if bond.bond_dir in (1, 3):  # UP from begin→end
                base = '\\' if is_reverse else '/'
            elif bond.bond_dir in (2, 4):  # DOWN from begin→end
                base = '/' if is_reverse else '\\'
            else:
                base = ''
        else:
            base = ''

        # V3.6: append translation vector for periodic/cross-cell bonds
        # [V4.2 Q2] translations are now floats; normalize -0.0 to 0.0
        # and format ints without trailing .0 for backward compat
        t = getattr(bond, 'translation', (0, 0, 0))
        if t != (0, 0, 0):
            # Normalise direction: store as seen from begin_atom_idx → end_atom_idx
            if bond.end_atom_idx == to_atom_idx:
                tx, ty, tz = t
            else:
                tx, ty, tz = -t[0], -t[1], -t[2]
            # Normalize -0.0 to 0.0 (negative zero causes canonicalization mismatches)
            tx = 0.0 if tx == 0 else tx
            ty = 0.0 if ty == 0 else ty
            tz = 0.0 if tz == 0 else tz
            # Format: int values without .0, floats with minimal precision
            def fmt(v):
                if v == int(v):
                    return str(int(v))
                return repr(v)
            # Single bonds must be explicit when carrying a translation vector
            # so the output is reparseable (bare '@' after atom is ambiguous)
            if base == '':
                base = '-'
            base = f"{base}@{fmt(tx)},{fmt(ty)},{fmt(tz)}"

        return base

    def _has_default_valence(self, atom, mol, atom_idx):
        if atom.symbol not in DEFAULT_VALENCE: return False

        valence = getattr(atom, 'implicit_hs', 0) or 0
        for nbr_idx, bond_idx in mol.adj.get(atom_idx, []):
            bond = mol.bonds[bond_idx]
            bt = bond.bond_type
            if bt in (BondType.DOUBLE, 2):     valence += 2
            elif bt in (BondType.TRIPLE, 3):   valence += 3
            elif bt in (BondType.AROMATIC, 4): valence += 1.5
            elif bt == BondType.BRIDGE:
                # [V4.6] 3-center-2-electron bridge bond: state_machine.py
                # counts each bridge as 0.5 valence (2e/3 centers).  Mirror
                # that here so canonicalization correctly decides whether
                # the atom needs explicit brackets + H count.
                valence += 0.5
            elif bt in (BondType.DATIVE, BondType.REV_DATIVE,
                        BondType.COORDINATE, BondType.TAUTOMERIC,
                        BondType.STAR, 5, 6, 7, 8, 9):
                valence += 1
            else:
                valence += 1

        return abs(valence - DEFAULT_VALENCE[atom.symbol]) < 0.1

def canonicalize_mol(mol):
    """Note: This takes a CoreMolecule, not RDKit mol."""
    return SCRIPTCanonicalizer().canonicalize_core(mol)

def canonicalize_SCRIPT(script_string):
    from .parser import SCRIPTParser
    p = SCRIPTParser()
    result = p.parse(script_string)
    if not result["success"]: return None
    # result["molecule"] may be a CoreMolecule or a list[CoreMolecule]
    # (parser returns a list for `.` / `~` multi-fragment inputs).
    return SCRIPTCanonicalizer().canonicalize_mols(result["molecule"])
