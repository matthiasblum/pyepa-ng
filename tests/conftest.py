import json
import re
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parent.parent
EPA_DATA = ROOT / "vendor" / "epa-ng" / "test" / "data"


@pytest.fixture(scope="session")
def epa_data() -> Path:
    if not EPA_DATA.is_dir():
        raise RuntimeError(f"EPA-ng test data not found at {EPA_DATA}. "
                           f"Run `git submodule update --init --recursive`.")
    return EPA_DATA


@pytest.fixture(scope="session")
def aa(epa_data: Path, tmp_path_factory) -> dict:
    jplace = json.loads((epa_data / "raxml_output.jplace").read_text())
    tree_data = re.sub(r"\{\d+\}", "", jplace["tree"])
    tree = tmp_path_factory.mktemp("aa") / "AA_ref.tre"
    tree.write_text(tree_data + "\n")
    return {
        "tree": tree,
        "alignment": epa_data / "AA_aln.fasta",
        "queries": epa_data / "AA_query.fasta",
        "model": "WAG"
    }


@pytest.fixture(scope="session")
def dna(epa_data: Path) -> dict:
    return {
        "tree": epa_data / "ref.tre",
        "alignment": epa_data / "aln.fasta",
        "queries": epa_data / "query.fasta",
        "model": "GTR+G"
    }
