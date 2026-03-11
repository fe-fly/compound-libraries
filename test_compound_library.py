#!/usr/bin/env python3
"""
test_compound_library.py - Tests for the compound library system.
Uses 100 mock compounds with known SMILES to verify property calculation,
database operations, and query filtering.
"""

import os
import sqlite3
import tempfile

import pytest

from build_libraries import (
    PAINS_CATALOG,
    REACTIVE_PATTERNS,
    calculate_properties,
    init_db,
    parse_chembl_fda,
    parse_smi_lines,
    process_library,
    INSERT_SQL,
)

from rdkit import Chem

# ======================================================================
# 100 known drug-like SMILES for testing
# ======================================================================

# A mix of real drugs, fragments, and reactive compounds for diverse testing.
MOCK_COMPOUNDS = [
    # Common drugs (Ro5 pass, non-reactive, mostly non-PAINS)
    ("c1ccccc1", "benzene"),
    ("CC(=O)Oc1ccccc1C(=O)O", "aspirin"),
    ("CC(=O)Nc1ccc(O)cc1", "acetaminophen"),
    ("CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O", "testosterone"),
    ("OC(=O)c1ccccc1O", "salicylic_acid"),
    ("c1ccc2[nH]c(-c3ccccc3)nc2c1", "benzimidazole_deriv"),
    ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "ibuprofen"),
    ("O=C(O)c1cc(O)c(O)c(O)c1", "gallic_acid"),
    ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "caffeine"),
    ("CC(=O)OC1=CC=CC=C1C(O)=O", "aspirin_v2"),
    # More drugs
    ("Clc1ccc(C(c2ccccc2)n2ccnc2)cc1", "clotrimazole"),
    ("CC(C)NCC(O)c1ccc(O)c(O)c1", "isoproterenol"),
    ("OC(=O)C(F)(F)F", "trifluoroacetic_acid"),
    ("c1ccncc1", "pyridine"),
    ("C1CCNCC1", "piperidine"),
    ("c1ccc(NC(=O)c2ccccc2)cc1", "benzanilide"),
    ("CC(=O)c1ccccc1", "acetophenone"),
    ("OC(=O)c1ccccc1", "benzoic_acid"),
    ("Nc1ccc(N)cc1", "pphenylenediamine"),
    ("O=C1CCCCC1", "cyclohexanone"),
    # Fragment-like (MW < 300)
    ("c1ccoc1", "furan"),
    ("c1ccsc1", "thiophene"),
    ("c1cc[nH]c1", "pyrrole"),
    ("C1=CN=CN=C1", "pyrimidine"),
    ("c1cnc2ccccc2n1", "quinazoline"),
    ("O=Cc1ccccc1", "benzaldehyde"),
    ("CC(O)=O", "acetic_acid"),
    ("CCO", "ethanol"),
    ("CCCC", "butane"),
    ("c1ccc(O)cc1", "phenol"),
    # More medium-size
    ("O=C(O)c1ccc(N)cc1", "paba"),
    ("CC(=O)Oc1ccccc1", "phenyl_acetate"),
    ("Nc1ncnc2[nH]cnc12", "adenine"),
    ("O=c1[nH]c(=O)c2[nH]cnc2[nH]1", "uric_acid"),
    ("Nc1nc(=O)[nH]c(=O)n1", "cytosine_like"),
    ("COc1ccc(CC(=O)O)cc1", "methoxyphenylacetic"),
    ("CCOC(=O)c1ccccc1", "ethyl_benzoate"),
    ("CC(=O)NCC(=O)O", "aceturic_acid"),
    ("c1ccc(-c2ccccn2)cc1", "phenylpyridine"),
    ("O=C(O)/C=C/c1ccccc1", "cinnamic_acid"),
    # Larger drug-like
    ("CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21", "chlordiazepoxide_like"),
    ("O=C1CN=C(c2ccccc2F)c2ccccc2N1", "flurazepam_core"),
    ("COc1cc2c(cc1OC)C(=O)CC2", "dimethoxyindanone"),
    ("CC(C)(C)c1ccc(O)cc1", "bht_core"),
    ("CCCCCCCCCC", "decane"),
    ("c1ccc2c(c1)ccc1ccccc12", "phenanthrene"),
    ("O=C(O)CCCCC(=O)O", "adipic_acid"),
    ("NC(=O)c1ccc(N)cc1", "aminobenzamide"),
    ("Oc1ccc2ccccc2c1", "betanaphthol"),
    ("c1ccc(-c2ccc(-c3ccccc3)cc2)cc1", "terphenyl"),
    # Reactive compounds (should be flagged)
    ("O=CC1=CC=CC=C1", "benzaldehyde_reactive"),  # aldehyde
    ("ClC(=O)c1ccccc1", "benzoyl_chloride"),       # acyl halide
    ("O=C=Nc1ccccc1", "phenyl_isocyanate"),        # isocyanate
    ("C1CO1", "ethylene_oxide"),                     # epoxide
    ("O=C(/C=C/C(=O)c1ccccc1)c1ccccc1", "dibenzylideneacetone"),  # michael-like
    ("O=S(=O)(Cl)c1ccccc1", "benzenesulfonyl_chloride"),  # sulfonyl halide
    ("FC(=O)c1ccccc1", "benzoyl_fluoride"),         # acyl halide
    ("O=C=NCC", "ethyl_isocyanate"),                # isocyanate
    ("C1OC1C", "propylene_oxide"),                   # epoxide
    ("ClS(=O)(=O)CC", "ethanesulfonyl_chloride"),   # sulfonyl halide
    # Higher MW (likely Ro5 fail)
    ("CC(C)CC1=CC=C(C=C1)C(C)C(=O)OCCCCCCCCCCCCCCCC", "long_chain_ester"),
    ("CCCCCCCCCCCCCCCCCCCCCCCCCC(=O)O", "hexacosanoic_acid"),
    ("c1ccc(-c2ccc(-c3ccc(-c4ccc(-c5ccccc5)cc4)cc3)cc2)cc1", "pentaphenyl"),
    ("CCCCCCCCCCCCCCCC(=O)OCC", "ethyl_palmitate"),
    ("CCCCCCCCCCCCCCCCC(=O)O", "stearic_acid_like"),
    # Some with high TPSA / many H-bond donors/acceptors
    ("OC(=O)C(O)C(O)C(O)C(O)CO", "gluconic_acid"),
    ("OCC(O)C(O)C(O)C(O)CO", "sorbitol"),
    ("NC(=O)NC(=O)NC(=O)NC(=O)N", "polyurea_frag"),
    ("O=C(O)CC(O)(CC(=O)O)C(=O)O", "citric_acid"),
    ("OC1C(O)C(O)C(O)C(O)C1O", "inositol"),
    # Miscellaneous valid SMILES
    ("Brc1ccccc1", "bromobenzene"),
    ("Fc1ccccc1", "fluorobenzene"),
    ("Ic1ccccc1", "iodobenzene"),
    ("c1ccc(Cl)cc1", "chlorobenzene"),
    ("N#Cc1ccccc1", "benzonitrile"),
    ("c1ccc([N+](=O)[O-])cc1", "nitrobenzene"),
    ("COC(=O)c1ccccc1", "methyl_benzoate"),
    ("CCN(CC)CC", "triethylamine"),
    ("c1ccc(S)cc1", "thiophenol"),
    ("OCCO", "ethylene_glycol"),
    # Final batch
    ("CC(=O)C", "acetone"),
    ("CCC(=O)CC", "diethyl_ketone"),
    ("OC(c1ccccc1)c1ccccc1", "benzhydrol"),
    ("CC(=O)CC(=O)C", "acetylacetone"),
    ("Oc1ccccc1O", "catechol"),
    ("COc1ccccc1", "anisole"),
    ("c1ccc(NC(=O)N)cc1", "phenylurea"),
    ("c1ccc(C=O)cc1", "benzaldehyde_3"),
    ("CC=CC=O", "crotonaldehyde"),
    ("CCOC(=O)CC(=O)OCC", "diethyl_malonate"),
    # Padding to reach exactly 100
    ("c1ccccc1C", "toluene"),
    ("c1ccccc1CC", "ethylbenzene"),
    ("c1ccccc1CCC", "propylbenzene"),
    ("c1ccccc1N", "aniline"),
    ("c1ccccc1F", "fluorobenzene_2"),
    ("O=S(=O)(O)c1ccccc1", "benzenesulfonic_acid"),
    ("CC#N", "acetonitrile"),
    ("ClCCCl", "dichloroethane"),
    ("CCOc1ccccc1", "phenetole"),
    ("CCC(CC)O", "pentan3ol"),
]

assert len(MOCK_COMPOUNDS) == 100, f"Expected 100, got {len(MOCK_COMPOUNDS)}"


# ======================================================================
# Fixtures
# ======================================================================

@pytest.fixture
def db_path(tmp_path):
    """Create a temporary database path."""
    return str(tmp_path / "test_compounds.db")


@pytest.fixture
def populated_db(db_path):
    """Create and populate a test database with all 100 mock compounds."""
    conn = init_db(db_path)
    n = process_library("test_lib", MOCK_COMPOUNDS, conn, batch_size=50)
    conn.close()
    return db_path, n


# ======================================================================
# Tests
# ======================================================================

class TestDatabaseInit:
    def test_init_creates_db(self, db_path):
        """Test that init_db creates a database file with correct schema."""
        conn = init_db(db_path)
        assert os.path.exists(db_path)
        # Check table exists
        cursor = conn.execute("SELECT name FROM sqlite_master WHERE type='table' AND name='compounds'")
        assert cursor.fetchone() is not None
        conn.close()

    def test_init_creates_indexes(self, db_path):
        """Test that all expected indexes are created."""
        conn = init_db(db_path)
        cursor = conn.execute("SELECT name FROM sqlite_master WHERE type='index'")
        index_names = {row[0] for row in cursor.fetchall()}
        for expected in ["idx_library", "idx_mw", "idx_logp", "idx_ro5", "idx_inchi"]:
            assert expected in index_names, f"Missing index: {expected}"
        conn.close()


class TestPropertyCalculation:
    def test_basic_properties_aspirin(self):
        """Test property calculation for aspirin."""
        mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
        row = calculate_properties(mol, "CC(=O)Oc1ccccc1C(=O)O", "aspirin", "test")
        assert row is not None
        smi, name, lib, mw, logp, tpsa, hbd, hba, rotbonds, qed_val, ro5, pains, reactive, inchi = row
        assert name == "aspirin"
        assert lib == "test"
        assert 170 < mw < 190  # aspirin MW ~180.16
        assert isinstance(logp, float)
        assert isinstance(tpsa, float)
        assert isinstance(hbd, int)
        assert isinstance(hba, int)
        assert ro5 == 1  # aspirin passes Ro5
        assert inchi is not None

    def test_invalid_mol_returns_none(self):
        """Test that invalid molecule returns None."""
        result = calculate_properties(None, "invalid", "test", "test")
        assert result is None

    def test_reactive_aldehyde_flagged(self):
        """Test that aldehyde compounds are flagged reactive."""
        mol = Chem.MolFromSmiles("O=Cc1ccccc1")
        row = calculate_properties(mol, "O=Cc1ccccc1", "benzaldehyde", "test")
        assert row is not None
        reactive = row[12]
        assert reactive == 1, "Aldehyde should be flagged as reactive"

    def test_reactive_acyl_halide_flagged(self):
        """Test that acyl halide is flagged reactive."""
        mol = Chem.MolFromSmiles("ClC(=O)c1ccccc1")
        row = calculate_properties(mol, "ClC(=O)c1ccccc1", "benzoyl_chloride", "test")
        assert row is not None
        reactive = row[12]
        assert reactive == 1, "Acyl halide should be flagged as reactive"

    def test_reactive_epoxide_flagged(self):
        """Test that epoxide is flagged reactive."""
        mol = Chem.MolFromSmiles("C1CO1")
        row = calculate_properties(mol, "C1CO1", "ethylene_oxide", "test")
        assert row is not None
        reactive = row[12]
        assert reactive == 1, "Epoxide should be flagged as reactive"

    def test_nonreactive_not_flagged(self):
        """Test that a simple non-reactive molecule is not flagged."""
        mol = Chem.MolFromSmiles("c1ccccc1")
        row = calculate_properties(mol, "c1ccccc1", "benzene", "test")
        assert row is not None
        reactive = row[12]
        assert reactive == 0, "Benzene should not be flagged as reactive"

    def test_ro5_fail_for_large_molecule(self):
        """Test Ro5 failure for a very large/lipophilic compound."""
        smi = "CCCCCCCCCCCCCCCCCCCCCCCCCC(=O)O"  # hexacosanoic acid
        mol = Chem.MolFromSmiles(smi)
        row = calculate_properties(mol, smi, "hexacosanoic", "test")
        assert row is not None
        ro5 = row[10]
        assert ro5 == 0, "Very long fatty acid should fail Ro5"


class TestDataLoading:
    def test_all_100_compounds_processed(self, populated_db):
        """Test that all 100 compounds are processed (most should succeed)."""
        db_path, n_inserted = populated_db
        # At least 90 of 100 should parse and insert successfully
        assert n_inserted >= 90, f"Expected >=90 inserted, got {n_inserted}"

    def test_all_properties_present(self, populated_db):
        """Test that all property columns are populated for inserted compounds."""
        db_path, _ = populated_db
        conn = sqlite3.connect(db_path)
        cursor = conn.execute(
            "SELECT mw, logp, tpsa, hbd, hba, rotatable_bonds, qed, ro5_pass, pains_flag, reactive_flag "
            "FROM compounds LIMIT 50"
        )
        for row in cursor.fetchall():
            for i, val in enumerate(row):
                assert val is not None, f"Column index {i} is None"
        conn.close()

    def test_batch_insert_integrity(self, populated_db):
        """Test that batch inserts maintain data integrity."""
        db_path, _ = populated_db
        conn = sqlite3.connect(db_path)
        cursor = conn.execute("SELECT COUNT(*), COUNT(DISTINCT smiles) FROM compounds")
        total, unique = cursor.fetchone()
        # All records should have smiles
        assert total > 0
        conn.close()


class TestSMIParsing:
    def test_parse_smi_lines(self):
        """Test SMILES file parsing."""
        data = b"CCO ethanol\nc1ccccc1 benzene\n# comment\n\nCC acetone\n"
        result = parse_smi_lines(data)
        assert len(result) == 3
        assert result[0] == ("CCO", "ethanol")
        assert result[1] == ("c1ccccc1", "benzene")
        assert result[2] == ("CC", "acetone")

    def test_parse_smi_lines_max(self):
        """Test that max_lines cap works."""
        lines = "\n".join(f"C{'C'*i} mol_{i}" for i in range(200))
        data = lines.encode("utf-8")
        result = parse_smi_lines(data, max_lines=50)
        assert len(result) == 50

    def test_parse_chembl_fda(self):
        """Test ChEMBL JSON parsing."""
        mock_json = {
            "molecules": [
                {
                    "pref_name": "ASPIRIN",
                    "molecule_structures": {"canonical_smiles": "CC(=O)Oc1ccccc1C(=O)O"},
                },
                {
                    "pref_name": "IBUPROFEN",
                    "molecule_structures": {"canonical_smiles": "CC(C)Cc1ccc(C(C)C(=O)O)cc1"},
                },
                {
                    "pref_name": None,
                    "molecule_structures": None,  # missing structure
                },
            ]
        }
        data = json.dumps(mock_json).encode("utf-8")
        result = parse_chembl_fda(data)
        assert len(result) == 2
        assert result[0] == ("CC(=O)Oc1ccccc1C(=O)O", "ASPIRIN")


class TestQueryFilters:
    def test_filter_by_library(self, populated_db):
        """Test filtering by library name."""
        db_path, _ = populated_db
        conn = sqlite3.connect(db_path)
        cursor = conn.execute("SELECT COUNT(*) FROM compounds WHERE library = 'test_lib'")
        count = cursor.fetchone()[0]
        assert count > 0
        cursor = conn.execute("SELECT COUNT(*) FROM compounds WHERE library = 'nonexistent'")
        count = cursor.fetchone()[0]
        assert count == 0
        conn.close()

    def test_filter_by_mw(self, populated_db):
        """Test MW filtering returns subset."""
        db_path, _ = populated_db
        conn = sqlite3.connect(db_path)
        total = conn.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
        filtered = conn.execute("SELECT COUNT(*) FROM compounds WHERE mw <= 200").fetchone()[0]
        assert 0 < filtered < total, "MW filter should return a proper subset"
        conn.close()

    def test_filter_ro5_only(self, populated_db):
        """Test Ro5 filter excludes non-passing compounds."""
        db_path, _ = populated_db
        conn = sqlite3.connect(db_path)
        total = conn.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
        ro5_pass = conn.execute("SELECT COUNT(*) FROM compounds WHERE ro5_pass = 1").fetchone()[0]
        ro5_fail = conn.execute("SELECT COUNT(*) FROM compounds WHERE ro5_pass = 0").fetchone()[0]
        assert ro5_pass > 0, "Some compounds should pass Ro5"
        assert ro5_fail > 0, "Some compounds should fail Ro5"
        assert ro5_pass + ro5_fail == total
        conn.close()

    def test_filter_no_reactive(self, populated_db):
        """Test reactive filter excludes reactive compounds."""
        db_path, _ = populated_db
        conn = sqlite3.connect(db_path)
        reactive_count = conn.execute("SELECT COUNT(*) FROM compounds WHERE reactive_flag = 1").fetchone()[0]
        non_reactive = conn.execute("SELECT COUNT(*) FROM compounds WHERE reactive_flag = 0").fetchone()[0]
        assert reactive_count > 0, "Some compounds should be flagged reactive"
        assert non_reactive > 0, "Some compounds should not be reactive"
        conn.close()

    def test_combined_filters(self, populated_db):
        """Test combining multiple filters narrows results."""
        db_path, _ = populated_db
        conn = sqlite3.connect(db_path)
        total = conn.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
        filtered = conn.execute(
            "SELECT COUNT(*) FROM compounds WHERE mw <= 300 AND ro5_pass = 1 AND reactive_flag = 0"
        ).fetchone()[0]
        assert 0 < filtered <= total
        conn.close()


import json  # needed for test_parse_chembl_fda
