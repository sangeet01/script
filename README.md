# SCRIPT (Structural Chemical Representation In Plain Text)

SCRIPT: Structural Chemical Representation In Plain Text

<p align="center">
  <img src="docs/assets/script_banner.png" alt="SCRIPT V3 Banner" width="100%">
</p>

**SCRIPT** is a deterministic, RDKit-independent molecular notation system and cheminformatics engine. Built on a Paninian linguistic model — where grammar rules are chemistry rules — SCRIPT gives every molecule, reaction, material, and quantum state exactly one canonical string.

Not approximately one. One.

### Design Philosophy

SCRIPT is **grammar-based**, not graph-based. Where SMILES describes a molecular graph that an external toolkit must validate and canonicalize, SCRIPT's grammar *is* the chemistry: valence rules are encoded as Sandhi (junction) constraints in the LALR parser itself, so invalid structures are rejected at parse time, not after construction. This is not "SMILES with strict typesetting" — the typed `BondType` enum (11 values: SINGLE, DOUBLE, TRIPLE, AROMATIC, DATIVE, REV_DATIVE, TAUTOMERIC, COORDINATE, STAR, SPLINE, BRIDGE), the CIP-absolute `@R`/`@S` stereo resolution, and the LQG periodic-graph encoding are formalism extensions that SMILES structurally cannot express. The syntax is intentionally SMILES-derived for the organic subset (interoperability), but the underlying formalism is a generative grammar with Sandhi-time validation, extended to domains SMILES cannot reach: periodic crystals, polymers, surfaces, and quantum states.

### Quick Start

```bash
pip install linearscript
```

```python
import script

# Encode SMILES to canonical SCRIPT
script_str = script.smiles_to_script("CC(=O)Oc1ccccc1C(=O)O")
print(script_str) 
# Output: O=C(C)OC:C:C:C:C:C&6:C(=O)O

# Decode SCRIPT to SMILES
smiles = script.script_to_smiles("O=C(C)OC:C:C:C:C:C&6:C(=O)O")
```

---

## Why SCRIPT?

SMILES has served chemistry for 35 years. It also has 35-year-old problems:

- **Non-canonical**: The same molecule produces different strings depending on which tool, version, or mood you used
- **Ambiguous rings**: Global labels (`C1...C1`) require tracking open state across the whole string
- **Stereochemistry fragility**: Chirality depends on neighbor ordering, which depends on parse order, which is not guaranteed
- **No validation**: Invalid strings parse silently and blow up later
- **No materials support**: SMILES cannot express alloys, surfaces, spin states, or anything beyond organic chemistry

SCRIPT addresses all of these — not with patches, but at the grammar level:

| Problem | SMILES | SCRIPT V3 |
|---------|--------|-----------|
| Canonicalization | Multiple valid strings | Path-invariant DFS traversal |
| Ring notation | Global labels `C1...C1` | Topological `&N` (local lookback) |
| Ring bond type | Implicit / fragile | Explicit anubandha `&6-` / `&6:` |
| Aromaticity | `c1ccccc1` (lowercase convention) | Anubandha `:` (grammar state) |
| Tautomers | Multiple forms | Mobile bond `=:` |
| Validation | Post-hoc sanitization | Generative Sandhi (real-time) |
| Organometallics | Partial | Dative `->`, coordinate `>`, haptic `*n` |
| Alloys | Not supported | Fractional occupancy `<~0.9>` |
| Crystallography | Not supported | Macroscopic context `[[Rutile]]` |
| Surfaces | Not supported | Phase boundary `\|` |
| Quantum states | Not supported | Spin/excitation `<s:3>`, `<*>` |
| Polymers | Not supported | Stochastic chains `{[CC]}n` |
| Nucleic acids | Not supported | `{dA.m5C.dG.dT}` with 14 modification codes |
| Query atoms | Not supported | `[#6]`, `[R]`, `[!N]`, `[v3]` |
| Typed bonds | Integer order only | `BondType` enum (SINGLE->BRIDGE, 11 values) |
| Stereochemistry types | Tetrahedral only | `@SP`, `@OH`, `@AX`, `@TB`, `@PY`, `@PL` |

---

## Core Innovations

### 1. Deterministic Canonicalization

Morgan-invariant ranking with DFS traversal. One molecule, one string, every time.

```
SMILES: CC(=O)Oc1ccccc1C(=O)O  (one of many valid forms)
SCRIPT: O=C(C)OC:C:C:C:C:C&6:C(=O)O  (one and only one)
```

### 2. Topological Ring Closures (`&N`)

Ring closure `&6-` is an instruction: *connect 6 atoms back along the DFS path, via a single bond*. No global state, no unclosed ring errors, no ambiguity.

```
SMILES:  C1CCCCC1         # Global label — tracks open ring 1
SCRIPT:  CCCCCC&6-        # Topological: close aliphatic ring, lookback 6

SMILES:  c1ccccc1         # Aromatic by convention
SCRIPT:  C:C:C:C:C:C&6:  # Explicit aromatic anubandha
```

The anubandha (bond-type marker on the ring closure) is `-` for aliphatic and `:` for aromatic — the same bond symbols used everywhere else in SCRIPT. No new syntax to learn.

### 3. Sandhi Validation (Panini-Inspired)

The generative state machine tracks valence during parsing. Invalid structures are rejected at the bond level, not after construction.

```python
parser.parse("C(C)(C)(C)(C)(C)")  # Rejected: 6-valent carbon
parser.parse("[N+](=O)[O-]")      # Accepted: formal charge adjusts max valence
```

The name comes from Panini's *Ashtadhyayi* — junction rules that govern how morphemes combine. Here they govern how atoms bond.

### 4. CIP-Based Stereochemistry

Chirality is resolved using Cahn-Ingold-Prelog priorities as a universal reference frame. The DFS neighbor order is transformed to CIP space via permutation parity, giving a canonical chiral symbol that doesn't depend on parse order.

```python
# Glucose: four stereocenters, ring, and no ambiguity
SCRIPT: OC[C@SH]OC([C@SH]([C@SH](O)[C@RH]&6-O)O)O
# All four centers survive round-trip through CoreMolecule and back
```

Extended stereo types are first-class: `@SP` (square planar), `@OH` (octahedral), `@AX` (axial/allenic), `@TB` (trigonal bipyramidal), `@PY` (pyramidal), `@PL` (planar chirality, e.g. metallocenes and ferrocenes).

### 5. Typed IR — `BondType` and `StereoType` Enums

The `CoreMolecule` intermediate representation uses enums, not bare integers. A dative bond is `BondType.DATIVE`, not `5`. The IR is self-documenting and safe to serialise independently of RDKit.

```python
from script.mol import BondType, StereoType

BondType.SINGLE     # —  covalent
BondType.DATIVE     # -> donor→acceptor
BondType.TAUTOMERIC # =: mobile bond
BondType.COORDINATE # >  haptic

StereoType.SQUARE_PLANAR    # @SP
StereoType.OCTAHEDRAL       # @OH
StereoType.ATROPISOMER      # @AX  (allenes, biaryls)
```

### 6. RDKit-Independent Core

The parser, canonicalizer, state machine, and IR import only Lark. The installed package also requires `click` and `rich`, used solely by the CLI and visualizer -- no chemistry logic depends on them. RDKit is an optional bridge for interop, not a foundation.

---

## V3: Materials & State Expansion

### Alloys & Non-Stoichiometry

```
Ti<~0.9>N<~0.1>    # Doped titanium nitride
Fe<~0.5>Ni<~0.5>   # Iron-nickel alloy
```

### Crystallography & Polymorphs

```
[[Rutile]] Ti(O)2   # TiO2 rutile phase
[[bcc]] Fe          # Ferrite
[[fcc]] Fe          # Austenite
```

### Surface & Interface Chemistry

```
[[Pt_111]] | >C=O   # CO on platinum 111
[[LiCoO2]] | Li<+>  # Li-ion in battery lattice
```

### Electronic & Excited States

```
O=O<s:3>       # Triplet oxygen
O=O<s:1,*>     # Singlet oxygen (excited)
[C<*>]         # Excited carbon
```

### Polymers

```
{[CC]}n              # Polyethylene (unspecified length)
{[CC]}<n:50-100>     # Stochastic PE, 50–100 repeat units
{[CC]}<n:10>         # Exact 10-mer
```

### Biopolymers — Peptides and Nucleic Acids

```python
# Peptides (20 amino acids + 20 PTM codes)
parser.parse("{A.G.S.K}")           # Ala-Gly-Ser-Lys
parser.parse("{pS.G.acK.V}")        # phosphoSer, acetylLys

# Nucleic acids (DNA, RNA, and 14 epigenetic modification codes)
parser.parse("{dA.dG.dC.dT}")       # DNA strand
parser.parse("{rA.rG.rC.rU}")       # RNA strand
parser.parse("{m5C.dG.dA.dT}")      # DNA methylation (5-methylcytosine)
parser.parse("{m6A.rG.rC.rU}")      # m6A RNA modification
parser.parse("{psU.rG.rC.rA}")      # pseudouridine
```

Supported modification codes: `m5C`, `m6A`, `hm5C`, `f5C`, `ca5C`, `m1A`, `m1G`, `m2G`, `m22G`, `m7G`, `psU`, `s4U`, `I`, `diU`.

---

## Reactions & Salts

```python
# Standard reaction
parser.parse("CC>>CCO")

# Reaction with agents (catalyst/solvent in middle)
parser.parse("CC>[Pd]>CCO")         # returns Reaction(reactants, agents, products)

# Salts and solvates — separator type is preserved
parser.parse("CC.O")                # solvate (fragment_separator='.')
parser.parse("[Na+]~[Cl-]")         # ionic pair (fragment_separator='~')

# Atom mapping
parser.parse("[C:1]=O>>[C:1]O")     # maps C atom across the reaction
```

---

## Query Atoms (Substructure Patterns)

```python
# SMARTS-style query atoms — for substructure search, not canonical output
parser.parse("[#6]CC")     # atomic number 6 (carbon)
parser.parse("[R]CC")      # any ring atom
parser.parse("[r5]CC")     # atom in 5-membered ring
parser.parse("[v3]CC")     # valence = 3
parser.parse("[!N]CC")     # not nitrogen
parser.parse("[a]CC")      # aromatic atom
parser.parse("[#6,#7]C")   # carbon or nitrogen (OR query)

mol = result["molecule"]
atom = mol.atoms[0]
print(atom.is_query)           # True
print(atom.query_atomic_nums)  # [6]
print(atom.query_not)          # False
```

---

## Benchmark Results

SCRIPT has been benchmarked at scale on the full **10,000-molecule stratified ChEMBL 37 sample, head-to-head against RDKit 2026.09.3** on the same set. The run was executed on Kaggle; the raw per-record JSONL for both arms and the summary JSON are checked into [`tests/experiment/results/`](tests/experiment/results/).

| Metric | Original V4.7 run | V4.8 Kaggle run | RDKit 2026.09.3 baseline |
|---|---|---|---|
| Exact round-trip (canonical isomeric SMILES identical) | 9,889 / 10,000 (98.89%) | **9,996 / 10,000 (99.96%)** | 10,000 / 10,000 (100.00%) |
| Chemical-identity round-trip (InChIKey match) | 9,902 / 10,000 (99.02%) | **9,997 / 10,000 (99.97%)** | 10,000 / 10,000 (100.00%) |
| Canonical idempotent (re-encode ≡ encode) | 9,410 / 10,000 (94.10%) | **9,998 / 10,000 (99.98%)** | 10,000 / 10,000 (100.00%) |
| InChI layer diffs | 98 | **0** | 0 |

The V4.8 column is the actual full-population round-trip — not a sampled replay. Canonical idempotency moved from 94.10% to 99.98%, the notation is now a near-fixed point (`encode(decode(encode(x))) ≡ encode(x)` on 9,998 of 10,000 molecules), and the residual gap to RDKit on chemical identity is **3 molecules out of 10,000** (0.03%).

The benchmark uses a stratified sample across 24 strata (molecular weight × stereochemistry × charge × metal content) drawn from ChEMBL 37 (2.9M molecules). Full methodology, the Kaggle notebook source, and the per-record result files are in [`tests/experiment/`](tests/experiment/) — the experiment is reproducible end-to-end via `tests/experiment/chembl-script.ipynb` and `tests/experiment/kaggle_notebook_cells.py`.

### How we got here

The 111 failures the original V4.7 run surfaced broke down as:

- 33 E/Z double-bond stereo losses, predominantly C=N in heterocycles (0.33%)
- 26 decode failures on complex polycyclic systems with bridge bonds and charged heteroatoms (0.26%)
- 24 tetrahedral stereo inversions in ring-containing systems (0.24%)
- 12 bare-metal hydride expansions (0.12%)
- 10 other fidelity mismatches (0.10%)
- 6 skeleton changes, including one triple-to-double bond corruption (0.06%)

**All 111 are resolved in V4.8.** 110 were engine bugs, fixed across the RDKit bridge, grammar, canonicalizer, state machine, and parser. The 111th (CHEMBL3408302) is a data defect: its analysis-CSV row holds a truncated input SMILES that RDKit itself rejects, while the authoritative record from the original experiment round-trips perfectly. Failure-class replay under V4.8: decode 25/26 · hydride 12/12 · triple-bond 1/1 · skeleton 5/5 · E/Z 33/33 · tetrahedral 24/24 · other 10/10.

### The 4 residual cases (V4.8 Kaggle run)

Re-running the full 10,000-molecule population under V4.8 surfaced 4 new edge cases that the 1,500-molecule randomized replay had not drawn. They cluster in a single scaffold family — **endoperoxide cages** (1,2,4-trioxane / 1,2,4,5-tetraoxane, the artemisinin family):

| Record | Atom count | Failure | InChIKey match? |
|---|---|---|---|
| CHEMBL1097439 | 21 | isomeric SMILES spelling | **Yes — identical** (RDKit writes a different but equally canonical spelling of the same molecule; not a chemical change) |
| CHEMBL5935720 | 28 | tetrahedral stereo drop on `[C@H]` alkyl chain | No — stereo layer diff |
| CHEMBL590353 | 28 | tetrahedral stereo drop on `[C@@]` cage junction | No — stereo layer diff |
| CHEMBL5417822 | 31 | tetrahedral stereo drop on `[C@@H]` cage junction | No — stereo layer diff |

So of the 4 strict-SMILES mismatches: **1 is purely a spelling variant** (chemical identity preserved), and **3 are real stereo drops** on quaternary or near-quaternary stereocenters embedded in fused endoperoxide cages. These are tracked as the open V4.9 work item — see *Known Limitations* below.

Unit-test coverage: **262 passing tests** (0 skipped, 0 failed), with mutation coverage measured at 100% on the canonicalizer and 60% on the graft copolymer expander.

```bash
python -m pytest tests/                        # 262 passed, 0 failed
python benchmark.py                            # 10/10 drug round-trip
python tests/experiment/randomized_replay.py   # randomized 10K-population replay
```

---

## Installation

```bash
# Core engine (RDKit-free)
pip install linearscript

# With RDKit bridge for interop
pip install linearscript[rdkit]
```

---

## Quick Start

### Parsing & Canonicalization

```python
from script.parser import SCRIPTParser
from script.canonical import SCRIPTCanonicalizer

parser = SCRIPTParser()
result = parser.parse("O=C(C)OC:C:C:C:C:C&6:C(=O)O")  # Aspirin
mol = result["molecule"]

print(f"Atoms: {len(mol.atoms)}")
print(f"Bonds: {len(mol.bonds)}")

canon = SCRIPTCanonicalizer()
print(canon.canonicalize_core(mol))   # O=C(C)OC:C:C:C:C:C&6:C(=O)O
```

### RDKit Interop

```python
from rdkit import Chem
from script.rdkit_bridge import SCRIPTFromMol, MolFromSCRIPT

mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
script_str = SCRIPTFromMol(mol)
print(script_str)

mol_back = MolFromSCRIPT(script_str)
print(Chem.MolToInchi(mol_back))
```

### Working with the Typed IR

```python
from script.mol import BondType, StereoType, Reaction

# Inspect bond types
result = parser.parse("N->B(F)(F)F")
core = result["molecule"]
print(core.bonds[0].bond_type)          # BondType.DATIVE

# Check stereo type
result = parser.parse("[Pt@SP](Cl)(Cl)([NH3])[NH3]")
atom = result["molecule"].atoms[0]
print(atom.stereo_type)                 # StereoType.SQUARE_PLANAR

# Reaction object
result = parser.parse("CC>[Pd]>CCO")
rxn = result["reaction"]               # Reaction object
print(rxn.reactants, rxn.agents, rxn.products)

# Polymer metadata
result = parser.parse("{[CC]}<n:50-100>")
mol = result["molecule"]
print(mol.repeat_count)                 # (50, 100)

# Fragment separator type
result = parser.parse("[Na+]~[Cl-]")
frags = result["molecule"]
print(frags[1].fragment_separator)     # '~'
```

---

## Project Structure

```
script/
├── script/                    # Core engine (RDKit-free)
│   ├── mol.py                 # CoreAtom / CoreBond / CoreMolecule / BondType / StereoType / Reaction
│   ├── parser.py              # Lark-based SCRIPT parser + interpreter
│   ├── canonical.py           # DFS canonicalization engine
│   ├── chiral.py              # Stereochemistry perception
│   ├── cip.py                 # CIP priority calculator
│   ├── state_machine.py       # Sandhi validation (generative)
│   ├── grammar.lark           # SCRIPT V3 LALR grammar
│   ├── grammar.py             # Grammar loader
│   ├── ranking.py             # Morgan invariant ranking
│   ├── local_rings.py         # Topological ring resolution
│   ├── peptide.py             # Biopolymer handler (AA + PTM + nucleotides + mods)
│   ├── stereo.py              # Stereo perception helpers
│   ├── graft_expander.py      # Graft copolymer expansion
│   ├── validator.py           # SCRIPT validity checker
│   ├── constrained_decoder.py # Grammar-state-aware decoder for ML generation
│   ├── cli.py                 # `scr` command-line interface
│   ├── visualizer.py          # Depiction (requires RDKit)
│   ├── writer.py              # String writer utilities
│   └── rdkit_bridge.py        # Optional RDKit interop
├── docs/
│   ├── SPEC.md                # Complete SCRIPT specification
│   ├── CIP_STEREO_THEORY.md   # Stereochemistry reconciliation
│   ├── STANDALONE_ARCHITECTURE.md
│   ├── organic_aromatic_stereo.md
│   ├── metals_organometallics.md
│   ├── materials_polymers_states.md
│   └── reactions_salts_radicals.md
├── tests/
│   ├── test_parser.py / test_grammargaps.py / test_lattice_v4.py  # 262 unit tests
│   ├── test_stereo_correctness.py / test_periodic.py / test_bridge_bonds.py
│   ├── test_peptide_linkage.py / test_fixes_v48.py               # V4.8 regression suite
│   ├── mutation_test_canon.py / mutation_test_graft.py           # Mutation testing (100% / 60% coverage)
│   ├── test_advanced_features.py / test_auto_detection.py
│   └── experiment/                       # Large-scale ChEMBL benchmark (Kaggle)
│       ├── chembl-script.ipynb           # Kaggle notebook with real run outputs
│       ├── kaggle_notebook_cells.py      # Source cells (reproducible end-to-end)
│       ├── script_failures.csv           # Original 111 categorized failures (all resolved in V4.8)
│       ├── randomized_replay.py          # Randomized 10K-population round-trip replay
│       └── results/                      # V4.8 Kaggle run: 10K JSONL (SCRIPT + RDKit baseline) + summary.json
├── GRAMMAR.md                  # Human-readable grammar reference
├── examples/
│   ├── basic_usage.py
│   ├── constrained_generation_demo.py
│   └── rdkit_demo.py
├── benchmark.py                # 10-drug round-trip benchmark
└── LICENSE
```

---

## Grammar (Abridged)

```
start:              macroscopic_structure
macroscopic_structure: [[context]]? (reaction | script) (| (reaction | script))*
reaction:           script (>> | =>) script
script:             component (. | ~ component)*
component:          molecular_chain | peptide_chain | polymer
molecular_chain:    bond? atom_expr (bond? (atom_expr | local_ring | branch))*
atom_expr:          (ORGANIC_ATOM | [bracket_atom] | [query_atom] | [*] | dhatu) multiplier?
bracket_atom:       [ isotope? element chiral? hcount? charge? radical? ]
query_atom:         query_primitive (, | ; query_primitive)*
query_primitive:    !prim | #INT | R INT? | r INT? | v INT | a | A | ELEMENT
bond:               -> | <- | - | = | # | : | =: | / | \ | > | *INT?
ring_closure:       & INT (- | :)?      # - aliphatic, : aromatic, omitted = single
polymer:            {[ unit ]} (<n:INT> | <n:INT-INT> | n)?
peptide_chain:      { monomer (. monomer)* }
monomer:            AMINO_ACID | PTM_CODE | NUCLEOTIDE | NUC_MOD_CODE
```

The key grammar properties:

- **LALR(1)** — no backtracking, linear parse time
- **No ambiguity** — `&6-` ring closures and `.` fragment separators never collide (dot and dash are distinct tokens in their respective contexts)
- **Lark-based** — grammar is auditable, diffable, and forkable

---

## Comparison

| Feature | SMILES | SELFIES | InChI | SCRIPT V3 |
|---------|--------|---------|-------|-----------|
| Canonical | No* | No | Yes | Yes |
| Human-readable | Yes | No | No | Yes |
| Hand-writable | Yes | No | No | Yes |
| Invalid-proof | No | Yes | N/A | Yes (Sandhi) |
| Stereochemistry | Fragile | Limited | Robust | Robust (CIP) |
| Non-tetrahedral stereo | No | No | Partial | Yes (@SP, @OH, @AX, @TB, @PY, @PL) |
| Organometallics | Partial | No | No | Yes |
| Alloys / non-stoichiometric | No | No | No | Yes |
| Crystallography | No | No | Partial | Yes |
| Surfaces / interfaces | No | No | No | Yes |
| Quantum states | No | No | No | Yes |
| Polymers | No | No | No | Yes |
| Nucleotide modifications | No | No | No | Yes (14 codes) |
| Typed bond IR | No | N/A | N/A | Yes (BondType enum) |
| Query atoms | SMARTS only | No | No | Yes |
| RDKit-free core | No | No | N/A | Yes |

*RDKit canonical SMILES is canonical within RDKit. Other toolkits produce different canonical forms.

---

## The "Boss Fights"

To prove that topological back-counting scales to real complexity:

**Taxol (Paclitaxel)** — 11 stereocenters, fused bridged ring system, ester chains, taxane scaffold. Parses and canonicalizes without global ring label tracking.

**Strychnine** — 7 fused rings, 6 stereocenters, the molecule that famously broke several early automated structure elucidation systems. SCRIPT handles it with local ring closures and CIP stereo.

**Glucose** — 4 stereocenters, pyranose ring, both anomers distinguishable. The stereo round-trip test that caught the R↔S inversion bug during development.

---

## Known Limitations

V4.8 closed out the entire 111-failure set surfaced by the original 10,000-molecule ChEMBL benchmark. Re-running the full population under V4.8 on Kaggle against RDKit 2026.09.3 confirmed 9,996/10,000 exact round-trip and 9,997/10,000 InChIKey-identical. The four classes documented in earlier releases as open bugs are fixed:

- **E/Z stereo on C=N bonds** (33 cases / 0.33%) — FIXED. Aromatic bond direction markers now survive encoding via dedicated `/:` and `\:` tokens (slash-first, so the ring-closure anubandha `:` can never lose the lexer's longest-match race); ring-closure emission keeps the direction; decoding perceives E/Z from the directions instead of wiping them.
- **Tetrahedral stereo inversion in rings** (24 cases / 0.24%) — FIXED. R/S is read directly from RDKit's CIP labels (including lone-pair centres such as sulfoxide S); allene detection is carbon-only and gated on true stereogenicity; coupled pseudoasymmetric centres are resolved by an exact per-component flip search; centres too symmetric for RDKit's CIP engine (e.g. CHEMBL5418409's 106-atom cage) are seeded from SCRIPT parity instead of a blind CCW tag.
- **Charged main-group aromaticity** (BODIPY dyes, charged sulfoxides, tellurophenes) — FIXED for round-trip. Decode output is grounded in RDKit's canonical atom order so tie-broken notation (r/r ring pairs) matches the SMILES-parse path, and the ring-size aromaticity guard stops bond-type corruption. Where both Kekulé and non-Kekulé readings are chemically valid, SCRIPT still encodes its own model — the InChIKey matches either way.
- **Polycyclic decode failures** (25 of 26 cases / 0.26%) — FIXED. The parser↔validator infinite recursion that masked rejections as slow "validator failures" is gone (O(n) fast checks plus `_skip_prevalidation` re-entry); anionic hexacoordinate group-15 (`[PF6]`-type), group-13 borates, and ring-size-guarded aromatic closures now decode correctly.
- **Bare-metal hydrides and skeleton changes** (18 cases / 0.18%) — FIXED in the state machine and encoder.
- The remaining record (CHEMBL3408302, 0.01%) is a data defect, not an engine bug: the analysis CSV's input SMILES is truncated mid-molecule and is rejected by RDKit itself; the authoritative experiment record round-trips perfectly.

### Open V4.9 work — endoperoxide-cage stereo (3 of 10,000 molecules)

The V4.8 Kaggle full-population run surfaced 4 strict-SMILES mismatches that the 1,500-molecule randomized replay had not drawn. They cluster in a single scaffold family — **fused endoperoxide cages** (1,2,4-trioxane / 1,2,4,5-tetraoxane, the artemisinin / antimalarial scaffold):

- **CHEMBL1097439** — *not a bug*. InChIKey is identical; RDKit emits a different but equally canonical spelling of the same molecule. Chemical identity is preserved.
- **CHEMBL5935720, CHEMBL590353, CHEMBL5417822** — three real tetrahedral-stereo drops on `[C@H]` / `[C@@]` / `[C@@H]` centres embedded in fused endoperoxide cages. The InChIKey stereo layer differs in each case. The common pattern is a quaternary or near-quaternary carbon at the junction of two rings where one of the rings is a peroxide bridge — the CIP priority calculation currently mishandles the symmetric O–O branch and drops the parity tag.

This is the only open chemistry-correctness item. It is tracked for V4.9 with a targeted fix to the peroxide-bridge CIP tiebreak.

Grammar-level limitations (by design or scope):

- **SMARTS-SCRIPT** — the query atom grammar covers `[#6]`, `[R]`, `[!N]`, `[v3]`, `[a]`, `[A]`. The full SMARTS feature set (`[$(...)],` recursive SMARTS, etc.) is out of scope for a representation standard; use RDKit SMARTS for that.
- **Periodic structure reconstruction** — SCRIPT V3.6/V3.7 canonically encodes crystal and MOF connectivity via cross-cell bonds with lattice translation vectors (`Fe-@1,0,0Fe`) and unit cell parameters (`[[Rutile;4.593,4.593,2.959,90,90,90]]`), with Morgan-Weisfeiler-Lehman ranking extended to periodic graphs. Full symmetry-operation and space-group reconstruction (i.e. generating a complete CIF file from a SCRIPT string) is not implemented — SCRIPT is a notation language, not a crystallographic file format.
- **Space group coverage** — 15 of 230 space groups are hand-coded; full coverage requires integration with `spglib` (planned).

Resolved since the last major release: graft copolymer atomic expansion (now grammar-driven), polyatomic ion shorthand (now grammar-driven via `POLYATOMIC_FORMULA` terminal), allenic stereo, block copolymer connectivity, periodic topology (LQG-compliant canonical encoding of crystal nets, addressing an open problem identified in the SELFIES 2022 roadmap paper) — and in V4.8, the complete ChEMBL round-trip fix set: E/Z bond-direction tokens, CIP-direct tetrahedral encoding with parity-seeded Path-A tags, the parser/validator recursion fix, hexacoordinate/borate decode rules, and the peptide-bond linkage fix (commit `093a85b`).


---

## Versioning

The notation specification is SCRIPT V3. Codebase features tagged V4/V4.1-V4.8
(Lattice beams and thickness classes, explicit spline control points, 3-centre-2-electron bridge bonds, graft copolymer expansion, E/Z bond-direction
tokens, CIP-direct tetrahedral encoding with parity-seeded Path-A tags, the parser/validator recursion fix, and the peptide-bond linkage fix) ship from release 4.0.0 onward; the `3.0.0` tag predates them. Feature tags in source comments (V3.x, V4.x) record when a construct entered the grammar, not separate installable products.

V4.9 (open): peroxide-bridge CIP tiebreak for fused endoperoxide cages — see *Known Limitations*.

---

## Citation

```
SCRIPT: Structural Chemical Representation In Plain Text. 
Sharma, S. (2026). 
https://github.com/sangeet01/script
```

---

## License

**MIT License with Commons Clause**

Free for academic research, personal projects, and non-commercial open-source development. Commercial use requires a separate licensing agreement.

---

## Contributing

1. Fork the repo
2. Create a feature branch
3. Add tests — the benchmark suite is the ground truth
4. Submit a pull request

See `docs/SPEC.md` for the full grammar specification and `docs/CIP_STEREO_THEORY.md` for the stereochemistry reconciliation theory.

---

*"A linear script to unfold molecular complexity — from the singlet to the surface."*

---

PS: Sangeet's the name, a daft undergrad splashing through chemistry and code like a toddler; my titrations are a mess, and I've used my mouth to pipette.
