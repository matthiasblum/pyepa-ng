# pyepa-ng

Python bindings for [EPA-ng](https://github.com/pierrebarbera/epa-ng), a highly scalable tool for phylogenetic placement.
EPA-ng runs inside the Python process, with no subprocesses or temporary files. 
A reference (tree + alignment + model) is built once and can then place any number of query batches.

## Installation

### From PyPI

```bash
pip install pyepa-ng
```

### From sources

Create an environment with Python and the build dependencies (C/C++ compilers,
CMake, bison, flex, pybind11, scikit-build-core), then build the package from a recursive clone:

```bash
mamba create -n pyepang -c conda-forge python=3.14 cmake ninja bison flex c-compiler cxx-compiler pybind11 scikit-build-core pytest
mamba activate pyepang

git clone --recursive https://github.com/matthiasblum/pyepa-ng.git
cd pyepa-ng
pip install --no-build-isolation .
```

## Usage

### Quick start

```python
import pyepang

ref = pyepang.Reference.from_files(
    tree="reference.newick",      # bifurcating tree, rooted or unrooted
    alignment="reference.fasta",  # aligned reference sequences, named as the tree tips
    model="GTR+G",                # EPA-ng / RAxML-NG model string, e.g. "WAG", "LG+G"
)

result = ref.place("queries.fasta")  # queries aligned to the reference (same width)

for pquery in result:
    best = pquery.best
    print(pquery.name, best.edge_num, best.like_weight_ratio)

result.write_jplace("placements.jplace")
```

Building the `Reference` reads the tree and the alignment and computes
the partial likelihoods. Keep it and call `place()` as often as needed.

### Results

`place()` returns one `PQuery` per query, in input order. A `PQuery` has a `name` and its
`placements`, sorted by decreasing likelihood weight ratio (LWR). 
`best` is the first one. Each placement is a named tuple with the jplace fields:

```python
for pquery in result:
    for p in pquery:
        print(pquery.name, p.edge_num, p.likelihood, p.like_weight_ratio,
              p.distal_length, p.pendant_length)
```

Edge numbers refer to the `{n}` labels of `result.tree`, the reference tree in jplace format.
`result.to_jplace()` returns the jplace document as a `dict`, and `result.write_jplace(path)` writes
it to a file, ready for tools such as [gappa](https://github.com/lczech/gappa).

### Query sequences

Sequences can be given as FASTA paths, `{name: sequence}` mappings or `(name, sequence)` pairs, and
the tree as a path or a newick string:

```python
ref = pyepang.Reference(
    tree="((A:0.1,B:0.2):0.05,(C:0.3,D:0.25):0.1);",
    alignment={
        "A": "ATGGCGTACGTTAGCCTA",
        "B": "ATGGCGTACGTAAGCCTG",
        "C": "ATGACGTTCGCTAGACTG",
        "D": "ATGACATTCGCTAGACTA",
    },
    model="GTR+G",
)
result = ref.place([("q1", "ATGGCGTACGTAAGCCTA"), ("q2", "---ACGTTCGCTAG----")])
```

`pyepang.read_fasta(path)` reads a FASTA file into `(name, sequence)` pairs.

### Model parameters

As with the `epa-ng` command, model parameters are not optimised: a bare `"GTR+G"` uses default
values. For real data, pass the parameters estimated on the reference tree, for example by
RAxML-NG:

```python
from pathlib import Path

# e.g. "GTR{5.56435/19.04/4.65971/2.04432/69.6551/1}+FC+G4m{0.193259}"
model = Path("reference.raxml.bestModel").read_text().split(",")[0]
ref = pyepang.Reference.from_files("reference.newick", "reference.fasta", model)
```

### Options

The options of `place()` follow those of `epa-ng`:

```python
result = ref.place(
    "queries.fasta",
    heuristic="fixed", heuristic_threshold=0.05,  # -G 0.05
    filter_max=3,                                 # --filter-max 3
    threads=4,                                    # -T 4
)
```

| `place()` argument                           | `epa-ng` option                | Default              |
|----------------------------------------------|--------------------------------|----------------------|
| `heuristic="dynamic"`, `heuristic_threshold` | `-g`                           | `"dynamic"`, 0.99999 |
| `heuristic="fixed"`, `heuristic_threshold`   | `-G`                           |                      |
| `heuristic="baseball"`                       | `--baseball-heur`              |                      |
| `heuristic="none"`                           | `--no-heur`                    |                      |
| `filter_min_lwr`                             | `--filter-min-lwr`             | 0.01                 |
| `filter_acc_lwr`                             | `--filter-acc-lwr`             | off                  |
| `filter_min`, `filter_max`                   | `--filter-min`, `--filter-max` | 1, 7                 |
| `raxml_blo`                                  | `--raxml-blo`                  | `False`              |
| `threads`                                    | `--threads`                    | 0 (OpenMP default)   |
| `chunk_size`                                 | `--chunk-size`                 | 5000                 |


<!-- `Reference` takes `premasking` (`--no-pre-mask`), `rate_scalers` (`--rate-scalers`) and
`preserve_rooting` (`--preserve-rooting`).

### Masking

`masking` sets which alignment columns are removed before placement. The modes can give different
placements, so choose the one that matches the results you compare with:

* `"reference"` (default): columns that are gaps in every reference sequence. The fastest: the
  prepared reference is reused, and a query's placement does not depend on the other queries.
* `"batch"`: also the columns that are gaps in every query of the call. Same output as `epa-ng`
  run on a file with these queries.
* `"query"`: each query is placed with its own gap columns masked too. Same output as running
  `epa-ng` once per query, as PANTHER TreeGrafter and InterProScan do. The slowest: the reference
  is rebuilt for every query.

```python
result = ref.place("queries.fasta", masking="query")
```

### Threads, errors and logging

* `threads` sets the number of OpenMP threads of a call (`pyepang.openmp_enabled` tells whether
  the package was built with OpenMP). The GIL is released while EPA-ng runs, so different
  `Reference` objects can also be used from several Python threads at once, and calls on the same
  `Reference` run one at a time.
* `pyepang.set_verbose(True)` shows EPA-ng's log messages on stderr. -->

## Citation

When using pyepa-ng, please cite the original EPA-ng paper:

> EPA-ng: Massively Parallel Evolutionary Placement of Genetic Sequences<br>
> Pierre Barbera, Alexey M Kozlov, Lucas Czech, Benoit Morel, Diego Darriba, Tomáš Flouri, Alexandros Stamatakis<br>
> *Systematic Biology*, Volume 68, Issue 2, March 2019, Pages 365–369, https://doi.org/10.1093/sysbio/syy054