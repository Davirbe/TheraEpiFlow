"""
API and tool availability tests for TheraEPIflow.

Tests each external dependency and prints the output format
so we can validate the pipeline logic before building modules.

Run with:
    python tests/test_apis.py
"""

import sys
import json
from pathlib import Path

import requests

# Tests 7 and 8 import from modules/, so the repo root must be importable
# regardless of the directory this script is invoked from.
_REPO_ROOT = Path(__file__).resolve().parent.parent
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

# ── Test sequences ────────────────────────────────────────────────────────────
TEST_PEPTIDES  = ["SLYNTVATLY", "GILGFVFTL", "NLVPMVATV"]
TEST_ALLELE    = "HLA-A*02:01"
TEST_ACCESSION = "NP_085468.1"   # ZIKV envelope protein


# ── Helpers ───────────────────────────────────────────────────────────────────

def section(title):
    print(f"\n{'='*60}")
    print(f"  {title}")
    print(f"{'='*60}")

def ok(msg):    print(f"  ✅ {msg}")
def fail(msg):  print(f"  ✗  {msg}")
def info(msg):  print(f"  ℹ  {msg}")


# ── 1. Biopython Entrez ───────────────────────────────────────────────────────
def test_entrez():
    section("1. Biopython Entrez — GenBank fetch")
    try:
        from Bio import Entrez, SeqIO
        Entrez.email = "test@theraEPIflow.dev"

        handle = Entrez.efetch(
            db="protein", id=TEST_ACCESSION,
            rettype="fasta", retmode="text"
        )
        record = SeqIO.read(handle, "fasta")

        ok(f"Fetched: {record.id}")
        ok(f"Description: {record.description[:60]}...")
        ok(f"Length: {len(record.seq)} aa")
        info(f"First 30 aa: {str(record.seq[:30])}")
        return True

    except ImportError:
        fail("Biopython not installed — run: conda install biopython")
        return False
    except Exception as e:
        fail(f"Entrez error: {e}")
        return False


# ── 2. IEDB MHC-I Prediction API ─────────────────────────────────────────────

def test_iedb_mhci():
    """Calls the exact endpoint predict_binding uses.

    The URL is imported rather than retyped so this test can never drift from
    the pipeline: if the endpoint or its scheme changes, the test follows. A
    hardcoded copy here once hid a real failure, because the test used HTTPS
    while the pipeline still used plain HTTP on port 80 — so a firewall that
    blocked port 80 let the test pass and the pipeline hang.
    """
    section("2. IEDB MHC-I Prediction API")
    try:
        from modules.predict_binding.core import IEDB_MHCI_URL as url
    except Exception as e:
        fail(f"Could not import the endpoint from predict_binding: {e}")
        return False

    info(f"Endpoint: {url}")
    payload = {
        "method":        "recommended",
        "sequence_text": TEST_PEPTIDES[0],
        "allele":        TEST_ALLELE,
        "length":        "9",
    }
    try:
        response = requests.post(url, data=payload, timeout=30)
        ok(f"Status: {response.status_code}")

        if response.status_code == 200:
            lines = response.text.strip().split("\n")
            ok(f"Lines returned: {len(lines)}")
            info(f"Header: {lines[0]}")
            if len(lines) > 1:
                info(f"First result: {lines[1]}")
        else:
            fail(f"Unexpected status: {response.status_code}")
            info(f"Response: {response.text[:200]}")
        return response.status_code == 200

    except Exception as e:
        fail(f"IEDB MHC-I API error: {e}")
        return False


# ── 5. MHCFlurry ─────────────────────────────────────────────────────────────

def test_mhcflurry():
    section("5. MHCFlurry 2.0")
    try:
        from mhcflurry import Class1PresentationPredictor
        predictor = Class1PresentationPredictor.load()
        ok("Predictor loaded")

        result = predictor.predict(
            peptides=TEST_PEPTIDES,
            alleles=[TEST_ALLELE] * len(TEST_PEPTIDES),
        )
        ok(f"Predictions returned: {len(result)} rows")
        info(f"Columns: {list(result.columns)}")
        info(f"Sample:\n{result.head(2).to_string()}")
        return True

    except ImportError:
        fail("MHCFlurry not installed — run: pip install mhcflurry && mhcflurry-downloads fetch")
        return False
    except Exception as e:
        fail(f"MHCFlurry error: {e}")
        return False


# ── 7. ToxinPred3 ─────────────────────────────────────────────────────────────

def test_toxinpred3():
    """Checks what screen_toxicity actually uses: the bundled model.pkl.

    The step never shells out to a CLI — it loads
    toxinpred3/model/toxinpred3.0_model.pkl with joblib and scores in memory
    (Model 1: Extra Trees over AAC+DPC). So the only thing worth testing is
    that the pickle is present and deserializes under the pinned sklearn.
    """
    section("7. ToxinPred3")

    try:
        from modules.screen_toxicity import _get_model_path
    except Exception as e:
        fail(f"Could not import screen_toxicity: {e}")
        return False

    try:
        model_path = _get_model_path()
    except Exception as e:
        fail(f"ToxinPred3 package not found: {e}")
        info("  pip install 'toxinpred3>=1.4'")
        return False

    if not model_path.is_file():
        fail(f"ToxinPred3 model file missing: {model_path}")
        info("  Reinstall the package: pip install --force-reinstall 'toxinpred3>=1.4'")
        return False

    ok(f"Model file found: {model_path.name}")

    # Deserialization is the real failure mode: the pickle was trained under
    # scikit-learn 1.2.2 and a different version raises or warns here.
    try:
        import joblib
        classifier = joblib.load(str(model_path))
        ok(f"Model deserialized: {type(classifier).__name__}")
    except Exception as e:
        fail(f"Model failed to load: {e}")
        info("  scikit-learn must be exactly 1.2.2 for this pickle.")
        return False

    # Score one peptide end-to-end, so a broken feature encoder is caught here
    # rather than mid-pipeline.
    try:
        from modules.screen_toxicity import _predict
        scores, ppv = _predict([TEST_PEPTIDES[0]], model_path)
        ok(f"Scored {TEST_PEPTIDES[0]}: score={scores[0]:.4f}, PPV={ppv[0]:.4f}")
        return True
    except Exception as e:
        fail(f"Scoring failed: {e}")
        return False


# ── 8. Population Coverage (pickle) ──────────────────────────────────────────

def test_population_coverage():
    """Loads the vendored allele-frequency pickle the way the step does.

    The file is versioned inside the repo at
    modules/population_coverage/data/population_genotype_map.p — there is no
    'existing_scripts' directory and no separate package to import.
    """
    section("8. Population Coverage Pickle")

    try:
        from modules.population_coverage.core import (
            _DB_PATH,
            _list_available_populations,
            _load_population_database,
        )
    except Exception as e:
        fail(f"Could not import population_coverage.core: {e}")
        return False

    if not _DB_PATH.is_file():
        fail(f"Allele-frequency database missing: {_DB_PATH}")
        info("  It is versioned in the repo — check that the clone is complete.")
        return False

    size_mb = _DB_PATH.stat().st_size / (1024 * 1024)
    ok(f"Database found: {_DB_PATH.name} ({size_mb:.1f} MB)")

    try:
        population_db = _load_population_database()
    except Exception as e:
        fail(f"Pickle failed to load: {e}")
        return False

    populations = _list_available_populations(population_db)
    if not populations:
        fail("Pickle loaded but holds no MHC class I populations")
        return False

    ok(f"Loaded: {len(populations)} class I populations")
    info(f"Sample populations: {populations[:3]}")
    if "World" not in populations:
        fail("'World' population missing — it is the pipeline default")
        return False
    ok("'World' present (the default population)")
    return True


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    print("\n" + "="*60)
    print("  TheraEPIflow — API & Tool Availability Tests")
    print("="*60)

    results = {
        "Biopython Entrez":         test_entrez(),
        "IEDB MHC-I API":           test_iedb_mhci(),
        "MHCFlurry":                test_mhcflurry(),
        "ToxinPred3":               test_toxinpred3(),
        "Population Coverage":      test_population_coverage(),
    }

    section("SUMMARY")
    all_pass = True
    for name, passed in results.items():
        status = "✅ OK" if passed else "✗  FAIL"
        print(f"  {status}  {name}")
        if not passed:
            all_pass = False

    print()
    if all_pass:
        print("  All tests passed — every external dependency is reachable.")
        print()
        return 0

    failed = [n for n, p in results.items() if not p]
    print(f"  {len(failed)} of {len(results)} checks failed: {', '.join(failed)}")
    print()
    print("  See TROUBLESHOOTING.md. Both IEDB and UniProt are reached over")
    print("  HTTPS, so a network that blocks outbound 443 breaks every remote")
    print("  check at once, while the local ones keep passing.")
    print()
    return 1


if __name__ == "__main__":
    # Exit code must reflect the result: this script is the first diagnostic a
    # new user runs, and returning 0 on failure makes a broken install look fine.
    sys.exit(main())
