#!/usr/bin/env python3
"""
build_libraries.py - Download curated drug-like subsets from ZINC and other sources,
pre-calculate molecular properties, and store in SQLite.
"""

import argparse
import json
import logging
import os
import sqlite3
import sys
import tempfile
import time
import urllib.request
from datetime import datetime
from pathlib import Path

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, FilterCatalog, rdMolDescriptors
    from rdkit.Chem.QED import qed as calc_qed
except ImportError:
    print("ERROR: RDKit not available. Run inside the openfe conda environment.", file=sys.stderr)
    sys.exit(1)

# Suppress RDKit warnings for cleaner output
RDLogger.logger().setLevel(RDLogger.ERROR)

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)

MAX_COMPOUNDS_PER_LIBRARY = 100_000

# --- Library download URLs ---
LIBRARY_URLS = {
    "enamine": [
        "https://zinc22.docking.org/substances/subsets/enamine-stock.smi",
        "https://files.docking.org/bb/current/enamine.smi",
    ],
    "wuxi": [
        "https://zinc22.docking.org/substances/subsets/wuxi.smi",
    ],
    "molport": [
        "https://zinc22.docking.org/substances/subsets/molport.smi",
    ],
    "fda": [
        "https://www.ebi.ac.uk/chembl/api/data/molecule?max_phase=4&format=json&limit=500",
    ],
    "fragments": [
        "https://zinc22.docking.org/substances/subsets/fragments.smi",
    ],
}

# --- Reactive group SMARTS ---
REACTIVE_SMARTS = {
    "epoxide": "[OX2r3]",
    "michael_acceptor": "[CX3]=[CX3][CX3]=[OX1]",
    "aldehyde": "[CH1](=O)",
    "acyl_halide": "[CX3](=[OX1])[F,Cl,Br,I]",
    "isocyanate": "[NX2]=[C]=[OX1]",
    "sulfonyl_halide": "[SX4](=[OX1])(=[OX1])[F,Cl]",
}

# Pre-compile reactive SMARTS patterns
REACTIVE_PATTERNS = {}
for name, smarts in REACTIVE_SMARTS.items():
    pat = Chem.MolFromSmarts(smarts)
    if pat is not None:
        REACTIVE_PATTERNS[name] = pat
    else:
        logger.warning(f"Could not compile SMARTS for {name}: {smarts}")

# --- PAINS filter catalog ---
_pains_params = FilterCatalog.FilterCatalogParams()
_pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
PAINS_CATALOG = FilterCatalog.FilterCatalog(_pains_params)


# ======================================================================
# Database helpers
# ======================================================================

CREATE_TABLE_SQL = """
CREATE TABLE IF NOT EXISTS compounds (
    id INTEGER PRIMARY KEY,
    smiles TEXT NOT NULL,
    name TEXT,
    library TEXT NOT NULL,
    mw REAL, logp REAL, tpsa REAL, hbd INTEGER, hba INTEGER,
    rotatable_bonds INTEGER, qed REAL,
    ro5_pass INTEGER,
    pains_flag INTEGER,
    reactive_flag INTEGER,
    inchi_key TEXT,
    created_at TEXT DEFAULT (datetime('now'))
);
"""

CREATE_INDEXES_SQL = [
    "CREATE INDEX IF NOT EXISTS idx_library ON compounds(library);",
    "CREATE INDEX IF NOT EXISTS idx_mw ON compounds(mw);",
    "CREATE INDEX IF NOT EXISTS idx_logp ON compounds(logp);",
    "CREATE INDEX IF NOT EXISTS idx_ro5 ON compounds(ro5_pass);",
    "CREATE INDEX IF NOT EXISTS idx_inchi ON compounds(inchi_key);",
]

INSERT_SQL = """
INSERT INTO compounds (smiles, name, library, mw, logp, tpsa, hbd, hba,
                       rotatable_bonds, qed, ro5_pass, pains_flag, reactive_flag, inchi_key)
VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);
"""


def init_db(db_path: str) -> sqlite3.Connection:
    """Create or open the SQLite database and ensure schema exists."""
    os.makedirs(os.path.dirname(db_path) or ".", exist_ok=True)
    conn = sqlite3.connect(db_path)
    conn.execute("PRAGMA journal_mode=WAL;")
    conn.execute(CREATE_TABLE_SQL)
    for idx_sql in CREATE_INDEXES_SQL:
        conn.execute(idx_sql)
    conn.commit()
    return conn


# ======================================================================
# Property calculation
# ======================================================================

def calculate_properties(mol, smiles: str, name: str, library: str) -> tuple | None:
    """Calculate all properties for a molecule. Returns tuple for INSERT or None on failure."""
    if mol is None:
        return None
    try:
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        tpsa = Descriptors.TPSA(mol)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        rotatable = rdMolDescriptors.CalcNumRotatableBonds(mol)
        qed_val = calc_qed(mol)

        # Lipinski Rule of 5
        ro5 = 1 if (mw <= 500 and logp <= 5 and hbd <= 5 and hba <= 10) else 0

        # PAINS
        pains = 1 if PAINS_CATALOG.HasMatch(mol) else 0

        # Reactive groups
        reactive = 0
        for pat in REACTIVE_PATTERNS.values():
            if mol.HasSubstructMatch(pat):
                reactive = 1
                break

        # InChI key
        try:
            inchi_key = Chem.MolToInchiKey(mol)
        except Exception:
            inchi_key = None

        return (smiles, name, library, mw, logp, tpsa, hbd, hba,
                rotatable, qed_val, ro5, pains, reactive, inchi_key)
    except Exception as e:
        logger.debug(f"Property calc failed for {smiles}: {e}")
        return None


# ======================================================================
# Download helpers
# ======================================================================

def download_url(url: str, timeout: int = 120) -> bytes | None:
    """Download a URL, returning bytes or None on failure."""
    logger.info(f"Downloading: {url}")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 compound-library-builder"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = resp.read()
            logger.info(f"  Downloaded {len(data)} bytes")
            return data
    except Exception as e:
        logger.warning(f"  Download failed: {e}")
        return None


def parse_smi_lines(data: bytes, max_lines: int = MAX_COMPOUNDS_PER_LIBRARY):
    """Parse SMILES file lines into (smiles, name) tuples."""
    results = []
    for i, line in enumerate(data.decode("utf-8", errors="replace").splitlines()):
        if i >= max_lines:
            break
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        smi = parts[0]
        name = parts[1].strip() if len(parts) > 1 else None
        results.append((smi, name))
    return results


def parse_chembl_fda(data: bytes):
    """Parse ChEMBL JSON for FDA-approved molecules."""
    results = []
    try:
        obj = json.loads(data)
        molecules = obj.get("molecules", [])
        for mol_entry in molecules:
            structs = mol_entry.get("molecule_structures")
            if structs and structs.get("canonical_smiles"):
                smi = structs["canonical_smiles"]
                name = mol_entry.get("pref_name")
                results.append((smi, name))
    except Exception as e:
        logger.warning(f"ChEMBL JSON parsing failed: {e}")
    logger.info(f"  Parsed {len(results)} FDA-approved compounds from ChEMBL")
    return results


# ======================================================================
# Library processing
# ======================================================================

def process_library(library_name: str, compounds: list, conn: sqlite3.Connection, batch_size: int = 500):
    """Calculate properties and insert compounds in batches."""
    total = len(compounds)
    logger.info(f"Processing {total} compounds for library '{library_name}'...")
    inserted = 0
    batch = []

    for i, (smi, name) in enumerate(compounds):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        row = calculate_properties(mol, smi, name, library_name)
        if row is not None:
            batch.append(row)

        if len(batch) >= batch_size:
            conn.executemany(INSERT_SQL, batch)
            conn.commit()
            inserted += len(batch)
            batch = []
            logger.info(f"  [{library_name}] {inserted}/{total} inserted ({100*inserted/total:.0f}%)")

    if batch:
        conn.executemany(INSERT_SQL, batch)
        conn.commit()
        inserted += len(batch)

    logger.info(f"  [{library_name}] Done: {inserted} compounds inserted.")
    return inserted


def download_and_load_library(library_name: str, conn: sqlite3.Connection):
    """Download a library from its URLs and load into DB."""
    urls = LIBRARY_URLS.get(library_name, [])
    if not urls:
        logger.error(f"Unknown library: {library_name}")
        return 0

    data = None
    for url in urls:
        data = download_url(url)
        if data and len(data) > 100:
            break
        data = None

    if data is None:
        logger.warning(f"Could not download library '{library_name}' - skipping.")
        return 0

    # Parse compounds
    if library_name == "fda":
        compounds = parse_chembl_fda(data)
    else:
        compounds = parse_smi_lines(data, MAX_COMPOUNDS_PER_LIBRARY)

    if not compounds:
        logger.warning(f"No compounds parsed for library '{library_name}' - skipping.")
        return 0

    return process_library(library_name, compounds, conn)


def load_custom_smi(smi_path: str, library_name: str, conn: sqlite3.Connection):
    """Load a custom SMILES file."""
    logger.info(f"Loading custom SMILES from: {smi_path}")
    with open(smi_path, "r") as f:
        data = f.read().encode("utf-8")
    compounds = parse_smi_lines(data, MAX_COMPOUNDS_PER_LIBRARY)
    if not compounds:
        logger.warning(f"No compounds parsed from {smi_path}")
        return 0
    return process_library(library_name, compounds, conn)


# ======================================================================
# CLI
# ======================================================================

def main():
    parser = argparse.ArgumentParser(description="Build compound library database")
    parser.add_argument(
        "--libraries", nargs="+", choices=["enamine", "wuxi", "molport", "fda", "fragments"],
        help="Libraries to download from ZINC/ChEMBL"
    )
    parser.add_argument("--smiles", type=str, help="Path to custom SMILES file")
    parser.add_argument("--library", type=str, default="custom", help="Library name for custom SMILES")
    parser.add_argument(
        "--output", type=str,
        default=os.path.expanduser("~/.fly/compound_libraries.db"),
        help="Output SQLite database path"
    )
    args = parser.parse_args()

    if not args.libraries and not args.smiles:
        parser.error("Provide --libraries and/or --smiles")

    conn = init_db(args.output)
    total_inserted = 0

    if args.libraries:
        for lib in args.libraries:
            n = download_and_load_library(lib, conn)
            total_inserted += n

    if args.smiles:
        n = load_custom_smi(args.smiles, args.library, conn)
        total_inserted += n

    conn.close()
    logger.info(f"All done. Total compounds inserted: {total_inserted}")
    logger.info(f"Database: {args.output}")


if __name__ == "__main__":
    main()
