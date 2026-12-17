!pip install -q rdkit lark selfies matplotlib

import os, sys, subprocess
from pathlib import Path

# Workspace root: /kaggle/working on Kaggle, or current dir when running locally
WORK_ROOT = Path('/kaggle/working') if Path('/kaggle/working').exists() else Path.cwd()
REPO = WORK_ROOT / 'script'

if not REPO.exists():
    print('Cloning SCRIPT repo...')
    subprocess.run(['git', 'clone', '--depth', '1',
                    'https://github.com/sangeet01/script.git',
                    str(REPO)], check=True)
else:
    print(f'SCRIPT repo already present at {REPO}')

# Make the `script` package importable. We only import the package under
# test -- no harness imports from tests/experiment/.
sys.path.insert(0, str(REPO))

import script
print('SCRIPT version:', script.__version__)
print('Repo at:', REPO)
print('CPUs available:', os.cpu_count())


# cell 2
import csv
import gzip
import io
import json
import os
import random
import shutil
import subprocess
import sys
import time
import traceback
from dataclasses import dataclass
from multiprocessing import Pool, cpu_count
from pathlib import Path
from typing import Any, Iterator, Optional


def available_cpu_count() -> int:
    """Return the CPU capacity available to this process, including container limits."""
    counts = []
    try:
        affinity_count = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        affinity_count = 0
    if affinity_count:
        counts.append(affinity_count)

    cpu_max = Path('/sys/fs/cgroup/cpu.max')
    if cpu_max.is_file():
        quota, period = cpu_max.read_text().split()
        if quota != 'max':
            counts.append(max(1, (int(quota) + int(period) - 1) // int(period)))
    else:
        quota_path = Path('/sys/fs/cgroup/cpu/cpu.cfs_quota_us')
        period_path = Path('/sys/fs/cgroup/cpu/cpu.cfs_period_us')
        if quota_path.is_file() and period_path.is_file():
            quota = int(quota_path.read_text())
            period = int(period_path.read_text())
            if quota > 0 and period > 0:
                counts.append(max(1, (quota + period - 1) // period))

    return min(counts) if counts else (cpu_count() or 1)


RAW_DIR = WORK_ROOT / 'raw_data'
OUT_DIR = WORK_ROOT / 'results'
RAW_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

@dataclass
class Source:
    """Describes one chemical data source."""
    name: str               # short id used in output filenames
    label: str              # human-readable label
    url: str
    format: str             # 'chembl_tsv' | 'csv' | 'smi'
    id_col: str             # column name for record id
    smiles_col: str         # column name for smiles
    delimiter: str = '\\t'
    gzipped: bool = False
    notes: str = ''

SOURCES: list[Source] = [
    Source(
        name='chembl37',
        label='ChEMBL 37 chemreps',
        url='https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/chembl_37_chemreps.txt.gz',
        format='chembl_tsv',
        id_col='chembl_id',
        smiles_col='canonical_smiles',
        delimiter='\\t',
        gzipped=True,
        notes='Drug-like molecules, curated. Standard cheminformatics benchmark.',
    ),
    Source(
        name='qm9',
        label='QM9 (DFT small organic)',
        url='https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/qm9.csv',
        format='csv',
        id_col='mol_id',
        smiles_col='smiles',
        delimiter=',',
        gzipped=False,
        notes='134K DFT-validated molecules, up to 9 heavy atoms (C/N/O/F).',
    ),
    Source(
        name='moses',
        label='MOSES (ZINC-derived ML benchmark)',
        url='https://huggingface.co/datasets/katielink/moses/resolve/main/dataset_v1.csv',
        format='csv',
        id_col='SMILES',
        smiles_col='SMILES',
        delimiter=',',
        gzipped=False,
        notes='1.9M molecules from ZINC, standard generative-model benchmark.',
    ),
    Source(
        name='tox21',
        label='Tox21 (toxicology)',
        url='https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/tox21.csv.gz',
        format='csv',
        id_col='mol_id',
        smiles_col='smiles',
        delimiter=',',
        gzipped=True,
        notes='7K molecules, 12 NR-channel toxicity assays.',
    ),
    Source(
        name='clintox',
        label='ClinTox (clinical toxicology)',
        url='https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/clintox.csv.gz',
        format='csv',
        id_col='smiles',
        smiles_col='smiles',
        delimiter=',',
        gzipped=True,
        notes='1.5K molecules, FDA approval + clinical-trial toxicity.',
    ),
    Source(
        name='muv',
        label='MUV (maximum unbiased validation)',
        url='https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/muv.csv.gz',
        format='csv',
        id_col='mol_id',
        smiles_col='smiles',
        delimiter=',',
        gzipped=True,
        notes='93K molecules, 17 bioassays. Designed to avoid scaffold bias.',
    ),
    Source(
        name='freesolv',
        label='FreeSolv (hydration free energy)',
        url='https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/freesolv.csv.gz',
        format='csv',
        id_col='iupac',
        smiles_col='smiles',
        delimiter=',',
        gzipped=True,
        notes='643 small molecules with experimental hydration free energy.',
    ),
    # PubChem (110M compounds, 1.5GB compressed). Uncomment to enable.
    # Will dominate runtime — only attempt at SCALE='full' across many sessions.
     Source(
         name='pubchem',
         label='PubChem CID-SMILES',
         url='https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/CID-SMILES.gz',
         format='smi',
         id_col='cid',
         smiles_col='smiles',
         delimiter='\\t',
         gzipped=True,
         notes='Full PubChem, ~110M compounds.',
     ),
]

# PubChem is a 1.5 GB compressed download and is not needed for capped runs.
# Enable it explicitly only when the runtime and storage budget allow it.
INCLUDE_PUBCHEM = False
if not INCLUDE_PUBCHEM:
    SOURCES = [source for source in SOURCES if source.name != 'pubchem']

print(f'Configured {len(SOURCES)} sources:')
for s in SOURCES:
    print(f'  - {s.name:12s} {s.label}')





# Edit this: 'smoke' | '10k' | '50k' | 'full'
SCALE = '50k'

SCALE_PRESETS = {
    'smoke': 500,
    '10k':   10_000,
    '50k':   50_000,
    'full':  None,
}
PER_SOURCE_LIMIT = SCALE_PRESETS[SCALE]
VALIDITY_SEEDS = {'smoke': 50, '10k': 500, '50k': 1000, 'full': 2000}[SCALE]
WORKERS = None  # None = use all CPU capacity available to this process
SKIP_RDKIT_BASELINE = False
SKIP_VALIDITY = False

print(f'Scale: {SCALE}')
print(f'Per-source cap: {PER_SOURCE_LIMIT or "none"}')
print(f'Validity seeds per source: {VALIDITY_SEEDS}')
print(f'Workers: {WORKERS or available_cpu_count()}')

# cell 4

def download(url: str, target: Path, max_retries: int = 3) -> Path:
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists() and target.stat().st_size > 100:
        print(f'  [skip] {target.name} present ({target.stat().st_size/1e6:.1f} MB)')
        return target
    print(f'  [download] {url}')
    last_err = None
    for attempt in range(1, max_retries + 1):
        try:
            t0 = time.time()
            if shutil.which('wget'):
                subprocess.run(['wget', '-q', '--tries=3', '-O', str(target), url],
                               check=True, timeout=1800)
            elif shutil.which('curl'):
                subprocess.run(['curl', '-fsSL', '-o', str(target), url],
                               check=True, timeout=1800)
            else:
                import urllib.request
                urllib.request.urlretrieve(url, str(target))
            print(f'  [ok] {target.name}: {target.stat().st_size/1e6:.1f} MB in {time.time()-t0:.1f}s')
            return target
        except Exception as e:
            last_err = e
            print(f'  [retry {attempt}/{max_retries}] {e}')
            time.sleep(2 * attempt)
    raise RuntimeError(f'Download failed: {last_err}')

def download_source(source: Source) -> Path:
    target = RAW_DIR / (f'{source.name}.gz' if source.gzipped else source.name)
    return download(source.url, target)

print('Download helper ready.')


# cell 5

def stream_source(source: Source, skip: int = 0,
                   limit: Optional[int] = None) -> Iterator[tuple[str, str]]:
    """Yield (record_id, smiles) from a source file, streaming."""
    path = RAW_DIR / (f'{source.name}.gz' if source.gzipped else source.name)
    if not path.exists():
        raise FileNotFoundError(f'{path} not downloaded. Run Cell 7 first.')

    if source.gzipped:
        opener = lambda: gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    else:
        opener = lambda: open(path, 'r', encoding='utf-8', errors='replace')

    with opener() as f:
        if source.format == 'chembl_tsv':
            reader = csv.reader(f, delimiter='\t')
            header = next(reader, None)
            if not header:
                return
            try:
                id_idx = header.index(source.id_col)
                smi_idx = header.index(source.smiles_col)
            except ValueError:
                id_idx, smi_idx = 0, 2
            seen = 0; emitted = 0
            for row in reader:
                seen += 1
                if seen <= skip:
                    continue
                if len(row) <= max(id_idx, smi_idx):
                    continue
                rid = row[id_idx].strip(); smi = row[smi_idx].strip()
                if rid and smi:
                    yield (rid, smi)
                    emitted += 1
                    if limit is not None and emitted >= limit:
                        return
        elif source.format == 'csv':
            reader = csv.DictReader(f, delimiter=source.delimiter)
            seen = 0; emitted = 0
            for row in reader:
                seen += 1
                if seen <= skip:
                    continue
                rid = row.get(source.id_col) or row.get('smiles', '')[:30] or f'row{seen}'
                smi = row.get(source.smiles_col, '')
                if rid and smi:
                    yield (rid.strip(), smi.strip())
                    emitted += 1
                    if limit is not None and emitted >= limit:
                        return
        elif source.format == 'smi':
            seen = 0; emitted = 0
            for line in f:
                seen += 1
                if seen <= skip:
                    continue
                parts = line.strip().split('\t', 1)
                if len(parts) == 2:
                    yield (parts[0], parts[1])
                    emitted += 1
                    if limit is not None and emitted >= limit:
                        return
        else:
            raise ValueError(f'Unknown format: {source.format}')

print('Unified parser ready.')


# cell 6

_WORKER_INITIALIZED = False
_REPO_PATH = None

def _init_worker(repo_path: str = None):
    """One-time per-worker init. Imports rdkit + script, silences logs."""
    global _WORKER_INITIALIZED, _REPO_PATH
    if _WORKER_INITIALIZED:
        return
    _REPO_PATH = repo_path
    if repo_path and repo_path not in sys.path:
        sys.path.insert(0, repo_path)
    from rdkit import RDLogger
    RDLogger.DisableLog('rdApp.*')
    # Force-import script so failures surface here, not in the task
    import script  # noqa: F401
    from script.rdkit_bridge import SCRIPTFromMol, MolFromSCRIPT  # noqa: F401
    _WORKER_INITIALIZED = True

def _inchi_layer_diff(src_inchi: str, dec_inchi: str) -> str:
    if src_inchi == dec_inchi:
        return ''
    src_parts = src_inchi.split('/')
    dec_parts = dec_inchi.split('/')
    diffs = []
    for i in range(max(len(src_parts), len(dec_parts))):
        s = src_parts[i] if i < len(src_parts) else '<missing>'
        d = dec_parts[i] if i < len(dec_parts) else '<missing>'
        if s != d:
            layer = s[:1] if s != '<missing>' else d[:1]
            diffs.append(layer)
    return ','.join(diffs)

def _process_script(record_id: str, smiles: str) -> dict:
    """SCRIPT arm: encode-decode round-trip on one molecule."""
    from rdkit import Chem
    from rdkit.Chem import inchi as rd_inchi
    from script.rdkit_bridge import SCRIPTFromMol, MolFromSCRIPT

    result = {
        'arm': 'script', 'record_id': record_id, 'input_smiles': smiles,
        'script': '', 'script_length': 0,
        'atom_count': 0, 'bond_count': 0,
        'encode_ms': 0.0, 'decode_ms': 0.0, 'total_ms': 0.0,
        'strict_smiles_match': False,
        'canonical_idempotent': False,
        'inchikey_match': None,
        'failure_stage': '', 'failure_reason': '',
        'inchi_layer_diff': '',
        'decoded_canonical_smiles': '',
        'source_inchikey': '', 'decoded_inchikey': '',
    }
    t_start = time.perf_counter()

    # ENCODE
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            result['failure_stage'] = 'encode'
            result['failure_reason'] = 'rdkit_parse_failed'
            result['total_ms'] = (time.perf_counter() - t_start) * 1000
            return result
        result['atom_count'] = mol.GetNumAtoms()
        result['bond_count'] = mol.GetNumBonds()
        t0 = time.perf_counter()
        script_str = SCRIPTFromMol(mol)
        result['encode_ms'] = (time.perf_counter() - t0) * 1000
        result['script'] = script_str
        result['script_length'] = len(script_str)
    except Exception as e:
        result['failure_stage'] = 'encode'
        result['failure_reason'] = f'{type(e).__name__}: {e}'[:240]
        result['total_ms'] = (time.perf_counter() - t_start) * 1000
        return result

    # DECODE
    try:
        t0 = time.perf_counter()
        mol_back = MolFromSCRIPT(script_str)
        result['decode_ms'] = (time.perf_counter() - t0) * 1000
        if mol_back is None:
            result['failure_stage'] = 'decode'
            result['failure_reason'] = 'decode_returned_none'
            result['total_ms'] = (time.perf_counter() - t_start) * 1000
            return result
        decoded = Chem.MolToSmiles(mol_back, isomericSmiles=True)
        result['decoded_canonical_smiles'] = decoded
    except Exception as e:
        result['failure_stage'] = 'decode'
        result['failure_reason'] = f'{type(e).__name__}: {e}'[:240]
        result['total_ms'] = (time.perf_counter() - t_start) * 1000
        return result

    # FIDELITY CHECK (fast path: SMILES string compare)
    src_canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
    result['strict_smiles_match'] = (decoded == src_canonical)

    # IDEMPOTENCY (only on SMILES match)
    if result['strict_smiles_match']:
        try:
            mol_back2 = MolFromSCRIPT(script_str)
            script2 = SCRIPTFromMol(mol_back2) if mol_back2 is not None else ''
            result['canonical_idempotent'] = (script2 == script_str)
        except Exception:
            result['canonical_idempotent'] = False

    # SLOW PATH: InChI only on SMILES mismatch
    if not result['strict_smiles_match']:
        try:
            src_ik = rd_inchi.MolToInchiKey(mol)
            dec_ik = rd_inchi.MolToInchiKey(mol_back)
            result['source_inchikey'] = src_ik or ''
            result['decoded_inchikey'] = dec_ik or ''
            result['inchikey_match'] = (src_ik == dec_ik and bool(src_ik))
            if not result['inchikey_match']:
                result['failure_stage'] = 'fidelity'
                result['failure_reason'] = 'inchikey_mismatch'
                result['inchi_layer_diff'] = _inchi_layer_diff(
                    rd_inchi.MolToInchi(mol) or '',
                    rd_inchi.MolToInchi(mol_back) or '')
            else:
                result['failure_stage'] = 'fidelity'
                result['failure_reason'] = 'isomeric_smiles_mismatch'
        except Exception as e:
            result['failure_stage'] = 'fidelity'
            result['failure_reason'] = f'inchi_error: {e}'[:240]

    result['total_ms'] = (time.perf_counter() - t_start) * 1000
    return result

def _process_rdkit_baseline(record_id: str, smiles: str) -> dict:
    """RDKit baseline: canonical SMILES round-trip."""
    from rdkit import Chem
    result = {
        'arm': 'rdkit_baseline', 'record_id': record_id, 'input_smiles': smiles,
        'script': smiles, 'script_length': len(smiles),
        'atom_count': 0, 'bond_count': 0,
        'encode_ms': 0.0, 'decode_ms': 0.0, 'total_ms': 0.0,
        'strict_smiles_match': False,
        'canonical_idempotent': True,
        'inchikey_match': None,
        'failure_stage': '', 'failure_reason': '',
        'inchi_layer_diff': '',
        'decoded_canonical_smiles': '',
        'source_inchikey': '', 'decoded_inchikey': '',
    }
    t_start = time.perf_counter()
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            result['failure_stage'] = 'encode'
            result['failure_reason'] = 'rdkit_parse_failed'
            result['total_ms'] = (time.perf_counter() - t_start) * 1000
            return result
        result['atom_count'] = mol.GetNumAtoms()
        result['bond_count'] = mol.GetNumBonds()
        canon = Chem.MolToSmiles(mol, isomericSmiles=True)
        mol_back = Chem.MolFromSmiles(canon)
        canon2 = Chem.MolToSmiles(mol_back, isomericSmiles=True) if mol_back else ''
        result['decoded_canonical_smiles'] = canon2
        result['strict_smiles_match'] = (canon == canon2)
        result['canonical_idempotent'] = (canon == canon2)
        if not result['strict_smiles_match']:
            result['failure_stage'] = 'fidelity'
            result['failure_reason'] = 'rdkit_non_idempotent'
    except Exception as e:
        result['failure_stage'] = 'encode'
        result['failure_reason'] = f'{type(e).__name__}: {e}'[:240]
    result['total_ms'] = (time.perf_counter() - t_start) * 1000
    return result

_ROUNDTRIP_TABLE = {'script': _process_script, 'rdkit_baseline': _process_rdkit_baseline}

def _worker_main_roundtrip(args: tuple) -> dict:
    """Pool entry point: dispatches to the per-arm processor."""
    record_id, smiles, arm, repo_path = args
    _init_worker(repo_path)
    fn = _ROUNDTRIP_TABLE.get(arm)
    if fn is None:
        return {'arm': arm, 'record_id': record_id, 'input_smiles': smiles,
                'failure_stage': 'config',
                'failure_reason': f'unknown_arm: {arm}'}
    try:
        return fn(record_id, smiles)
    except Exception as e:
        return {'arm': arm, 'record_id': record_id, 'input_smiles': smiles,
                'failure_stage': 'worker_exception',
                'failure_reason': f'{type(e).__name__}: {e}'[:240],
                'traceback': traceback.format_exc()[:800]}

print('Round-trip worker ready (self-contained, no external imports).')


# cell 7
# Encode/decode adapters for each notation
def _encode_script(smiles, repo_path):
    from rdkit import Chem
    from script.rdkit_bridge import SCRIPTFromMol
    mol = Chem.MolFromSmiles(smiles)
    if mol is None: return None
    try: return SCRIPTFromMol(mol)
    except Exception: return None

def _decode_script(s):
    from rdkit import Chem
    from script.rdkit_bridge import MolFromSCRIPT
    try:
        mol = MolFromSCRIPT(s)
    except Exception:
        return (False, False, '', 0)
    if mol is None:
        return (False, False, '', 0)
    try:
        smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        return (True, bool(smi), smi, mol.GetNumAtoms())
    except Exception:
        return (True, False, '', 0)

def _encode_selfies(smiles, repo_path):
    import selfies as sf
    try: return sf.encoder(smiles)
    except Exception: return None

def _decode_selfies(s):
    import selfies as sf
    from rdkit import Chem
    try:
        smi = sf.decoder(s)
    except Exception:
        return (False, False, '', 0)
    if not smi:
        return (False, False, '', 0)
    try:
        mol = Chem.MolFromSmiles(smi)
        if mol is None: return (True, False, smi, 0)
        canon = Chem.MolToSmiles(mol, isomericSmiles=True)
        return (True, bool(canon), canon, mol.GetNumAtoms())
    except Exception:
        return (True, False, smi, 0)

def _encode_smiles(smiles, repo_path):
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None: return None
    return Chem.MolToSmiles(mol, isomericSmiles=True)

def _decode_smiles(s):
    from rdkit import Chem
    try:
        mol = Chem.MolFromSmiles(s)
    except Exception:
        return (False, False, '', 0)
    if mol is None:
        return (False, False, '', 0)
    try:
        smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        return (True, bool(smi), smi, mol.GetNumAtoms())
    except Exception:
        return (True, False, '', 0)

NOTATIONS = {
    'script':  (_encode_script,  _decode_script),
    'selfies': (_encode_selfies, _decode_selfies),
    'smiles':  (_encode_smiles,  _decode_smiles),
}

SCRIPT_CHARS  = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789[]().:&-=#<>/\\|*+@_'
SELFIES_CHARS = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789[]().-=#'
SMILES_CHARS  = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyzclnops0123456789[]()=#-/\\@+.'

PERTURBATION_MODES = ['char_swap', 'char_del', 'char_ins', 'char_sub',
                      'truncate_head', 'truncate_tail', 'random_bytes']

def _perturb(s, mode, charset, rng, k=1):
    if not s: return s
    n = len(s)
    if mode == 'char_swap':
        i = rng.randrange(n - 1)
        return s[:i] + s[i+1] + s[i] + s[i+2:]
    if mode == 'char_del':
        i = rng.randrange(n)
        return s[:i] + s[i+1:]
    if mode == 'char_ins':
        i = rng.randrange(n + 1)
        return s[:i] + rng.choice(charset) + s[i:]
    if mode == 'char_sub':
        i = rng.randrange(n)
        return s[:i] + rng.choice(charset) + s[i+1:]
    if mode == 'truncate_head':
        k = max(1, min(k, n - 1))
        return s[k:]
    if mode == 'truncate_tail':
        k = max(1, min(k, n - 1))
        return s[:n - k]
    if mode == 'random_bytes':
        i = rng.randrange(max(1, n - k))
        span = ''.join(rng.choice(charset) for _ in range(k))
        return s[:i] + span + s[i+k:]
    raise ValueError(f'unknown mode: {mode}')

def _process_seed_validity(args: tuple) -> list:
    """Process one seed molecule with all notations and perturbations."""
    record_id, smiles, n_perturbations, _n_trials, seed, repo_path = args
    _init_worker(repo_path)
    rng = random.Random(seed)
    results = []

    for notation, (encoder, decoder) in NOTATIONS.items():
        if notation == 'script':   charset = SCRIPT_CHARS
        elif notation == 'selfies': charset = SELFIES_CHARS
        else:                       charset = SMILES_CHARS

        t0 = time.perf_counter()
        original = encoder(smiles, repo_path)
        encode_ms = (time.perf_counter() - t0) * 1000
        if original is None:
            results.append({
                'record_id': record_id, 'notation': notation,
                'perturbation': '', 'trial_idx': -1,
                'original': '', 'perturbed': '',
                'decode_ok': False, 'mol_valid': False,
                'canonical_smiles': '', 'atom_count': 0,
                'encode_ms': encode_ms, 'decode_ms': 0.0,
                'error': 'encode_failed',
            })
            continue

        for trial_idx in range(n_perturbations):
            mode = rng.choice(PERTURBATION_MODES)
            k = rng.randint(1, 4)
            perturbed = _perturb(original, mode, charset, rng, k=k)
            t0 = time.perf_counter()
            decode_ok, mol_valid, canon, atoms = decoder(perturbed)
            decode_ms = (time.perf_counter() - t0) * 1000
            results.append({
                'record_id': record_id, 'notation': notation,
                'perturbation': mode, 'trial_idx': trial_idx,
                'original': original, 'perturbed': perturbed,
                'decode_ok': decode_ok, 'mol_valid': mol_valid,
                'canonical_smiles': canon, 'atom_count': atoms,
                'encode_ms': encode_ms, 'decode_ms': decode_ms,
                'error': '',
            })
    return results

print('Validity-test worker ready (self-contained).')


# cell 8
def run_source_roundtrip(source: Source, arm: str = 'script',
                          n_workers: Optional[int] = None,
                          limit: Optional[int] = None,
                          repo_path: str = None) -> dict:
    """Run SCRIPT (or rdkit_baseline) round-trip on one source."""
    n_workers = n_workers or available_cpu_count()
    out_path = OUT_DIR / f'{source.name}_{arm}_{SCALE}.jsonl'
    out_path.parent.mkdir(parents=True, exist_ok=True)

    already_done = 0
    if out_path.exists():
        with open(out_path, 'rb') as f:
            for _ in f:
                already_done += 1
        print(f'  [resume] {source.name}/{arm}: {already_done} already done')

    effective_limit = limit
    if limit is not None:
        effective_limit = max(0, limit - already_done)
        if effective_limit == 0:
            print(f'  [done] {source.name}/{arm}: limit reached')
            return {'source': source.name, 'arm': arm, 'skipped': True}

    out_f = open(out_path, 'a', encoding='utf-8')
    t0 = time.time()
    done = 0; fails = 0
    chunksize = 32

    def tagged_gen():
        for rid, smi in stream_source(source, skip=already_done, limit=effective_limit):
            yield (rid, smi, arm, repo_path)

    try:
        with Pool(processes=n_workers, initializer=_init_worker,
                   initargs=(repo_path,)) as pool:
            for result in pool.imap_unordered(_worker_main_roundtrip, tagged_gen(),
                                              chunksize=chunksize):
                out_f.write(json.dumps(result) + '\n')
                done += 1
                if result.get('failure_stage'):
                    fails += 1
                if done % 500 == 0:
                    elapsed = time.time() - t0
                    rate = done / elapsed if elapsed > 0 else 0
                    total_done = done + already_done
                    target = limit if limit else '?'
                    print(f'  [{source.name}/{arm}] {total_done}/{target} '
                          f'{rate:.1f}/s fails={fails}', flush=True)
                if done % 2000 == 0:
                    out_f.flush()
    finally:
        out_f.flush(); out_f.close()

    elapsed = time.time() - t0
    rate = done / elapsed if elapsed > 0 else 0
    print(f'  [done] {source.name}/{arm}: +{done} in {elapsed/60:.1f} min '
          f'({rate:.1f}/s, {fails} fails)')
    return {'source': source.name, 'arm': arm,
            'this_session': done, 'total': done + already_done,
            'fails_this_session': fails,
            'elapsed_min': elapsed / 60, 'rate': rate,
            'out_path': str(out_path)}

def run_source_validity(source: Source, n_seeds: int = 500,
                         n_workers: Optional[int] = None,
                         repo_path: str = None) -> dict:
    """Run SCRIPT vs SELFIES vs SMILES validity test on one source."""
    n_workers = n_workers or available_cpu_count()
    out_path = OUT_DIR / f'{source.name}_validity_{SCALE}.jsonl'
    out_path.parent.mkdir(parents=True, exist_ok=True)

    completed = set()
    if out_path.exists():
        with open(out_path) as f:
            for line in f:
                try:
                    rec = json.loads(line)
                    completed.add(rec['record_id'])
                except Exception:
                    pass
        print(f'  [resume] {source.name}/validity: {len(completed)} seeds done')

    out_f = open(out_path, 'a', encoding='utf-8')
    t0 = time.time()
    done = 0; total_results = 0
    base_seed = 20260705

    def gen_args():
        for line_idx, (rid, smi) in enumerate(stream_source(source, limit=n_seeds)):
            if rid in completed:
                continue
            yield (rid, smi, 20, 1, base_seed ^ line_idx, repo_path)

    try:
        with Pool(processes=n_workers, initializer=_init_worker,
                   initargs=(repo_path,)) as pool:
            for batch in pool.imap_unordered(_process_seed_validity, gen_args(),
                                              chunksize=4):
                for r in batch:
                    out_f.write(json.dumps(r) + '\n')
                    total_results += 1
                done += 1
                if done % 50 == 0:
                    elapsed = time.time() - t0
                    rate = done / elapsed if elapsed > 0 else 0
                    print(f'  [{source.name}/validity] {done}/{n_seeds} '
                          f'seeds, {rate:.1f}/s', flush=True)
    finally:
        out_f.flush(); out_f.close()

    elapsed = time.time() - t0
    rate = done / elapsed if elapsed > 0 else 0
    print(f'  [done] {source.name}/validity: +{done} seeds in {elapsed/60:.1f} min')
    return {'source': source.name, 'this_session_seeds': done,
            'total_results': total_results, 'elapsed_min': elapsed / 60,
            'out_path': str(out_path)}

print('Per-source drivers ready (self-contained).')


# cell 9
from collections import Counter, defaultdict

def aggregate_roundtrip(path: Path) -> dict:
    """Aggregate a round-trip JSONL file into summary stats."""
    n = 0; exact = 0; inchi_match = 0; inchi_computed = 0; canon_idem = 0
    fails_by_stage = Counter(); fails_by_reason = Counter()
    total_encode_ms = 0.0; total_decode_ms = 0.0; total_ms = 0.0
    atom_counts = []; script_lens = []; failures = []
    with open(path, 'r') as f:
        for line in f:
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            n += 1
            if r.get('strict_smiles_match'): exact += 1
            if r.get('inchikey_match') is not None:
                inchi_computed += 1
                if r['inchikey_match']: inchi_match += 1
            if r.get('canonical_idempotent'): canon_idem += 1
            stage = r.get('failure_stage', '')
            if stage:
                fails_by_stage[stage] += 1
                fails_by_reason[r.get('failure_reason', 'unknown')] += 1
                if len(failures) < 200:
                    failures.append({
                        'record_id': r.get('record_id'),
                        'atom_count': r.get('atom_count'),
                        'failure_stage': stage,
                        'failure_reason': r.get('failure_reason', ''),
                        'inchikey_match': r.get('inchikey_match'),
                        'inchi_layer_diff': r.get('inchi_layer_diff', ''),
                        'input_smiles': r.get('input_smiles', ''),
                        'decoded_canonical_smiles': r.get('decoded_canonical_smiles', ''),
                    })
            total_encode_ms += r.get('encode_ms', 0)
            total_decode_ms += r.get('decode_ms', 0)
            total_ms += r.get('total_ms', 0)
            if r.get('atom_count'): atom_counts.append(r['atom_count'])
            if r.get('script_length'): script_lens.append(r['script_length'])
    return {
        'n': n,
        'exact_roundtrip': exact,
        'exact_roundtrip_pct': 100.0 * exact / n if n else 0,
        'inchi_match': inchi_match,
        'inchi_match_pct': 100.0 * inchi_match / inchi_computed if inchi_computed else None,
        'inchi_computed': inchi_computed,
        'canonical_idempotent': canon_idem,
        'canonical_idempotent_pct': 100.0 * canon_idem / n if n else 0,
        'failures_by_stage': dict(fails_by_stage),
        'failures_by_reason': dict(fails_by_reason.most_common(20)),
        'mean_encode_ms': total_encode_ms / n if n else 0,
        'mean_decode_ms': total_decode_ms / n if n else 0,
        'mean_total_ms': total_ms / n if n else 0,
        'throughput_mol_per_s': 1000.0 * n / total_ms if total_ms > 0 else 0,
        'mean_atom_count': sum(atom_counts) / len(atom_counts) if atom_counts else 0,
        'mean_script_length': sum(script_lens) / len(script_lens) if script_lens else 0,
        'max_atom_count': max(atom_counts) if atom_counts else 0,
        'failures_detail': failures,
    }

def aggregate_validity(path: Path) -> dict:
    """Aggregate random_validity JSONL into per-notation validity rates."""
    by_notation = defaultdict(
        lambda: {'n': 0, 'decode_ok': 0, 'mol_valid': 0,
                 'by_perturbation': defaultdict(lambda: {'n': 0, 'valid': 0})})
    with open(path, 'r') as f:
        for line in f:
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            notation = r.get('notation')
            if not notation: continue
            entry = by_notation[notation]
            entry['n'] += 1
            if r.get('decode_ok'): entry['decode_ok'] += 1
            if r.get('mol_valid'): entry['mol_valid'] += 1
            pert = r.get('perturbation', '')
            if pert:
                entry['by_perturbation'][pert]['n'] += 1
                if r.get('mol_valid'):
                    entry['by_perturbation'][pert]['valid'] += 1
    out = {}
    for notation, entry in by_notation.items():
        n = entry['n']
        out[notation] = {
            'n': n,
            'decode_ok_pct': 100.0 * entry['decode_ok'] / n if n else 0,
            'mol_valid_pct': 100.0 * entry['mol_valid'] / n if n else 0,
            'by_perturbation': {
                p: {'n': v['n'],
                    'valid_pct': 100.0 * v['valid'] / v['n'] if v['n'] else 0}
                for p, v in entry['by_perturbation'].items()
            },
        }
    return out

print('Aggregators ready (self-contained).')


# cell 10

print(f'Downloading {len(SOURCES)} sources to {RAW_DIR}...')
for src in SOURCES:
    print(f'\n=== {src.label} ===')
    try:
        path = download_source(src)
        print(f'  saved: {path} ({path.stat().st_size/1e6:.1f} MB)')
    except Exception as e:
        print(f'  FAILED: {e}')
        print(f'  (will skip this source)')

print('\n\nDownload summary:')
for p in sorted(RAW_DIR.iterdir()):
    print(f'  {p.name:30s} {p.stat().st_size/1e6:8.1f} MB')


# cell 11

for src in SOURCES:
    print(f'\n=== {src.label} ===')
    try:
        n_seen = 0
        for rid, smi in stream_source(src, limit=5):
            print(f'  {rid:30s}  {smi[:80]}')
            n_seen += 1
        if n_seen == 0:
            print(f'  WARNING: no records yielded')
    except Exception as e:
        print(f'  PARSER ERROR: {e}')



# cell 12

nw = WORKERS or available_cpu_count()
REPO_STR = str(REPO)
script_results = {}

print(f'Running SCRIPT round-trip on {len(SOURCES)} sources')
print(f'Scale: {SCALE} (per-source cap: {PER_SOURCE_LIMIT or "none"})')
print(f'Workers: {nw} (all available CPU capacity; GPU is not used by RDKit/SCRIPT)')
print('=' * 70)

overall_t0 = time.time()
for src in SOURCES:
    print(f'\n>>> {src.label} <<<')
    print(f'    {src.notes}')
    try:
        result = run_source_roundtrip(src, arm='script',
                                       n_workers=nw,
                                       limit=PER_SOURCE_LIMIT,
                                       repo_path=REPO_STR)
        script_results[src.name] = result
    except Exception as e:
        traceback.print_exc()
        script_results[src.name] = {'source': src.name, 'error': str(e)}

elapsed = time.time() - overall_t0
print('\n' + '=' * 70)
print(f'Total SCRIPT arm time: {elapsed/60:.1f} min')
for name, r in script_results.items():
    if 'error' in r:
        print(f'  {name:12s} ERROR: {r["error"]}')
    elif r.get('skipped'):
        print(f'  {name:12s} (skipped)')
    else:
        print(f'  {name:12s} +{r["this_session"]} records, {r["rate"]:.1f}/s, '
              f'{r["elapsed_min"]:.1f} min')


# cell 13

rdkit_results = {}

if SKIP_RDKIT_BASELINE:
    print('Skipping RDKit baseline (SKIP_RDKIT_BASELINE = True)')
else:
    print(f'Running RDKit baseline on {len(SOURCES)} sources')
    print('=' * 70)
    overall_t0 = time.time()
    for src in SOURCES:
        print(f'\n>>> {src.label} <<<')
        try:
            result = run_source_roundtrip(src, arm='rdkit_baseline',
                                           n_workers=nw,
                                           limit=PER_SOURCE_LIMIT,
                                           repo_path=REPO_STR)
            rdkit_results[src.name] = result
        except Exception as e:
            traceback.print_exc()
            rdkit_results[src.name] = {'source': src.name, 'error': str(e)}
    print(f'\nTotal RDKit arm time: {(time.time()-overall_t0)/60:.1f} min')

#cell 14

validity_results = {}

if SKIP_VALIDITY:
    print('Skipping random validity test')
else:
    print(f'Running random validity test on {len(SOURCES)} sources')
    print(f'Seeds per source: {VALIDITY_SEEDS}')
    print('=' * 70)
    overall_t0 = time.time()
    for src in SOURCES:
        print(f'\n>>> {src.label} <<<')
        try:
            result = run_source_validity(src, n_seeds=VALIDITY_SEEDS,
                                          n_workers=nw,
                                          repo_path=REPO_STR)
            validity_results[src.name] = result
        except Exception as e:
            traceback.print_exc()
            validity_results[src.name] = {'source': src.name, 'error': str(e)}
    print(f'\nTotal validity test time: {(time.time()-overall_t0)/60:.1f} min')


# cell 15
all_summaries = {}
for src in SOURCES:
    src_summary = {'source': src.name, 'label': src.label, 'notes': src.notes}
    script_path = OUT_DIR / f'{src.name}_script_{SCALE}.jsonl'
    src_summary['script'] = aggregate_roundtrip(script_path) if script_path.exists() else None
    if not SKIP_RDKIT_BASELINE:
        rdkit_path = OUT_DIR / f'{src.name}_rdkit_baseline_{SCALE}.jsonl'
        src_summary['rdkit'] = aggregate_roundtrip(rdkit_path) if rdkit_path.exists() else None
    if not SKIP_VALIDITY:
        validity_path = OUT_DIR / f'{src.name}_validity_{SCALE}.jsonl'
        src_summary['validity'] = aggregate_validity(validity_path) if validity_path.exists() else None
    all_summaries[src.name] = src_summary

combined_path = OUT_DIR / 'multisource_summary.json'
with open(combined_path, 'w') as f:
    json.dump(all_summaries, f, indent=2, default=str)
print(f'Wrote {combined_path}')

total_script_n = sum(s.get('script', {}).get('n', 0) for s in all_summaries.values() if s.get('script'))
total_script_exact = sum(s.get('script', {}).get('exact_roundtrip', 0) for s in all_summaries.values() if s.get('script'))
total_script_idem = sum(s.get('script', {}).get('canonical_idempotent', 0) for s in all_summaries.values() if s.get('script'))
total_script_fails = sum(sum(s.get('script', {}).get('failures_by_stage', {}).values()) for s in all_summaries.values() if s.get('script'))

print(f'\nCombined totals across {len(SOURCES)} sources:')
print(f'  Total molecules tested (SCRIPT arm):  {total_script_n:,}')
if total_script_n > 0:
    print(f'  Exact round-trip:                     {total_script_exact:,} ({100*total_script_exact/total_script_n:.3f}%)')
    print(f'  Canonical idempotent:                 {total_script_idem:,} ({100*total_script_idem/total_script_n:.3f}%)')
print(f'  Total failures:                       {total_script_fails:,}')



# cell 16

from IPython.display import Markdown, display

rows = ['| Source | Records | Exact RT | Idempotent | InChIKey match | Failures |',
        '|---|---|---|---|---|---|']
for src in SOURCES:
    s = all_summaries.get(src.name, {})
    sc = s.get('script') or {}
    n = sc.get('n', 0)
    if n == 0:
        rows.append(f'| {src.label} | 0 | -- | -- | -- | -- |')
        continue
    exact_pct = sc.get('exact_roundtrip_pct', 0)
    idem_pct = sc.get('canonical_idempotent_pct', 0)
    inchi = sc.get('inchi_match', 0)
    inchi_n = sc.get('inchi_computed', 0)
    n_fails = sum(sc.get('failures_by_stage', {}).values())
    inchi_str = f'{inchi}/{inchi_n}' if inchi_n > 0 else '--'
    rows.append(f'| {src.label} | {n:,} | {exact_pct:.3f}% | {idem_pct:.3f}% | {inchi_str} | {n_fails} |')

if total_script_n > 0:
    rows.append(f'| **TOTAL** | **{total_script_n:,}** | **{100*total_script_exact/total_script_n:.3f}%** | **{100*total_script_idem/total_script_n:.3f}%** | -- | **{total_script_fails}** |')

display(Markdown('\\n'.join(rows)))



# cell 17

rows = ['| Source | SCRIPT valid | SELFIES valid | SMILES valid | SCRIPT silent-corr | SELFIES silent-corr | SMILES silent-corr |',
        '|---|---|---|---|---|---|---|']
for src in SOURCES:
    s = all_summaries.get(src.name, {})
    v = s.get('validity') or {}
    if not v:
        rows.append(f'| {src.label} | -- | -- | -- | -- | -- | -- |')
        continue
    sc_v = v.get('script', {})
    sf_v = v.get('selfies', {})
    sm_v = v.get('smiles', {})
    sc_corr = max(0, sc_v.get('decode_ok_pct', 0) - sc_v.get('mol_valid_pct', 0))
    sf_corr = max(0, sf_v.get('decode_ok_pct', 0) - sf_v.get('mol_valid_pct', 0))
    sm_corr = max(0, sm_v.get('decode_ok_pct', 0) - sm_v.get('mol_valid_pct', 0))
    rows.append(f'| {src.label} | {sc_v.get("mol_valid_pct", 0):.1f}% | {sf_v.get("mol_valid_pct", 0):.1f}% | {sm_v.get("mol_valid_pct", 0):.1f}% | {sc_corr:.1f}% | {sf_corr:.1f}% | {sm_corr:.1f}% |')

display(Markdown('\\n'.join(rows)))



# cell 18
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

fig, ax = plt.subplots(figsize=(12, 6), constrained_layout=True)
labels = [src.label.split(' ')[0] for src in SOURCES]
exact_pcts = []
idem_pcts = []
for src in SOURCES:
    sc = (all_summaries.get(src.name, {}).get('script') or {})
    exact_pcts.append(sc.get('exact_roundtrip_pct', 0))
    idem_pcts.append(sc.get('canonical_idempotent_pct', 0))
x = np.arange(len(labels))
w = 0.35
ax.bar(x - w/2, exact_pcts, w, label='Exact SMILES RT', color='#2563eb')
ax.bar(x + w/2, idem_pcts, w, label='Canonical idempotent', color='#10b981')
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=20, ha='right')
ax.set_ylim(95, 100.5)
ax.set_ylabel('Round-trip success (%)')
ax.set_title(f'SCRIPT round-trip fidelity across {len(SOURCES)} sources (n={total_script_n:,})')
ax.legend(loc='lower right')
ax.grid(True, axis='y', alpha=0.3)
for i, (e, d) in enumerate(zip(exact_pcts, idem_pcts)):
    ax.text(i - w/2, e, f'{e:.2f}', ha='center', va='bottom', fontsize=8)
    ax.text(i + w/2, d, f'{d:.2f}', ha='center', va='bottom', fontsize=8)
plt.savefig(OUT_DIR / 'multisource_roundtrip.png', dpi=120)
plt.show()
print(f'Saved: {OUT_DIR / "multisource_roundtrip.png"}')

if not SKIP_VALIDITY:
    fig, ax = plt.subplots(figsize=(12, 6), constrained_layout=True)
    sc_rates = []; sf_rates = []; sm_rates = []
    for src in SOURCES:
        v = (all_summaries.get(src.name, {}).get('validity') or {})
        sc_rates.append(v.get('script', {}).get('mol_valid_pct', 0))
        sf_rates.append(v.get('selfies', {}).get('mol_valid_pct', 0))
        sm_rates.append(v.get('smiles', {}).get('mol_valid_pct', 0))
    ax.bar(x - w, sc_rates, w, label='SCRIPT', color='#2563eb')
    ax.bar(x,     sf_rates, w, label='SELFIES', color='#10b981')
    ax.bar(x + w, sm_rates, w, label='SMILES', color='#dc2626')
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=20, ha='right')
    ax.set_ylabel('Valid molecule after perturbation (%)')
    ax.set_title('Random-perturbation robustness across sources')
    ax.legend()
    ax.grid(True, axis='y', alpha=0.3)
    plt.savefig(OUT_DIR / 'multisource_validity.png', dpi=120)
    plt.show()
    print(f'Saved: {OUT_DIR / "multisource_validity.png"}')


# cell 19

for src in SOURCES:
    script_path = OUT_DIR / f'{src.name}_script_{SCALE}.jsonl'
    if not script_path.exists():
        continue
    failures = []
    with open(script_path) as f:
        for line in f:
            r = json.loads(line)
            if r.get('failure_stage'):
                failures.append(r)
    if not failures:
        print(f'\n=== {src.label} === 0 failures')
        continue
    print(f'\n=== {src.label} === {len(failures)} failures (first 30) ===')
    for r in failures[:30]:
        print(f"  {r['record_id']:30s} [{r['failure_stage']:10s}] {r['failure_reason'][:80]}")
        if r.get('inchikey_match') is not None:
            print(f'    inchikey_match={r["inchikey_match"]}  '
                  f'layer_diff={r.get("inchi_layer_diff", "")!r}')
        print(f'    src: {r.get("input_smiles", "")[:100]}')
        print(f'    dec: {r.get("decoded_canonical_smiles", "")[:100]}')
        print()


# cell 20

out_zip = WORK_ROOT / 'script_multisource_results.zip'
if out_zip.exists():
    out_zip.unlink()
shutil.make_archive(str(out_zip.with_suffix('')), 'zip', OUT_DIR)
print(f'Created: {out_zip} ({out_zip.stat().st_size / 1e6:.1f} MB)')
print()
print('Results directory:')
for p in sorted(OUT_DIR.iterdir()):
    print(f'  {p.name:50s} {p.stat().st_size/1e6:8.1f} MB')
