import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parent.parent
EPA_DATA = ROOT / "vendor" / "epa-ng" / "test" / "data"


@pytest.fixture(scope="session")
def epa_data() -> Path:
    if not EPA_DATA.is_dir():
        raise RuntimeError(
            f"EPA-ng test data not found at {EPA_DATA}. "
            f"Run `git submodule update --init --recursive`."
        )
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
        "model": "WAG",
    }


@pytest.fixture(scope="session")
def dna(epa_data: Path) -> dict:
    return {
        "tree": epa_data / "ref.tre",
        "alignment": epa_data / "aln.fasta",
        "queries": epa_data / "query.fasta",
        "model": "GTR+G",
    }


@pytest.fixture(scope="session")
def epa_ng_cli():
    epa_ng = os.environ.get("EPA_NG") or shutil.which("epa-ng")
    if not epa_ng:
        pytest.skip("EPA-ng executable not found. Install EPA-ng or set the EPA_NG environment variable.")
    elif not (os.path.isfile(epa_ng) and os.access(epa_ng, os.X_OK)):
        pytest.fail(f"{epa_ng!r} is not an executable file.")
    return epa_ng


@pytest.fixture
def run_cli(epa_ng_cli, tmp_path):
    counter = iter(range(10**6))

    def run(tree, alignment, queries, model, *args):
        outdir = tmp_path / f"run_{next(counter)}"
        outdir.mkdir()
        cmd = [
            epa_ng_cli,
            "--redo",
            "--tree", str(tree),
            "--ref-msa", str(alignment),
            "--query", str(queries),
            "--model", model,
            "--outdir", str(outdir),
            *args
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return json.loads((outdir / "epa_result.jplace").read_text())

    return run
