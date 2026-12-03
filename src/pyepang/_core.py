import json
import os
import tempfile
from collections.abc import Generator, Iterable, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple, Self

from . import _epang

__all__ = [
    "Placement",
    "PQuery",
    "PlacementResult",
    "Reference",
    "read_fasta",
]

type PathLike = str | os.PathLike[str]
type SequencesLike = Mapping[str, str] | Iterable[tuple[str, str]] | PathLike

_HEURISTICS = ("dynamic", "fixed", "baseball", "none")
_MASKING = ("reference", "batch", "query")
_JPLACE_FIELDS = [
    "edge_num",
    "likelihood",
    "like_weight_ratio",
    "distal_length",
    "pendant_length",
]


def read_fasta(path: PathLike) -> list[tuple[str, str]]:
    """Read a (multiple-sequence) FASTA file into ``(name, sequence)`` pairs.

    As in EPA-ng (genesis' FASTA reader), the name is the whole header line after ``>``.
    """
    records: list[tuple[str, str]] = []
    name: str | None = None
    chunks: list[str] = []
    with open(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].strip()
                chunks = []
            elif name is None:
                raise ValueError(f"{path}: sequence data before the first '>' header")
            else:
                chunks.append("".join(line.split()))
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def _as_sequences(obj: SequencesLike, what: str) -> list[tuple[str, str]]:
    if isinstance(obj, (str, os.PathLike)):
        return read_fasta(obj)
    if isinstance(obj, Mapping):
        items = obj.items()
    else:
        items = obj
    out = []
    for item in items:
        try:
            name, seq = item
        except (TypeError, ValueError):
            raise TypeError(
                f"{what} must be a FASTA path, a mapping or (name, sequence) pairs"
            ) from None
        out.append((str(name), str(seq)))
    return out


def _is_newick(text: str) -> bool:
    return text.lstrip().startswith("(")


class Placement(NamedTuple):
    """One candidate placement of a query (one row of a jplace ``p`` array)."""

    edge_num: int
    likelihood: float
    like_weight_ratio: float
    distal_length: float
    pendant_length: float


@dataclass(frozen=True)
class PQuery:
    """All retained placements of one query, sorted by decreasing LWR."""

    name: str
    placements: tuple[Placement, ...]

    @property
    def best(self) -> Placement:
        """The placement with the highest likelihood weight ratio."""
        return max(self.placements, key=lambda p: p.like_weight_ratio)

    def __iter__(self) -> Iterator[Placement]:
        return iter(self.placements)

    def __len__(self) -> int:
        return len(self.placements)


@dataclass(frozen=True)
class PlacementResult:
    """Result of :meth:`Reference.place`: an edge-numbered tree and one PQuery per query."""

    tree: str
    pqueries: tuple[PQuery, ...]
    invocation: str = "pyepang"

    def __iter__(self) -> Iterator[PQuery]:
        return iter(self.pqueries)

    def __len__(self) -> int:
        return len(self.pqueries)

    def __getitem__(self, index: int) -> PQuery:
        return self.pqueries[index]

    def to_jplace(self) -> dict:
        """Return the result as a jplace (version 3) document."""
        return {
            "tree": self.tree,
            "placements": [
                {"p": [list(p) for p in pq.placements], "n": [pq.name]}
                for pq in self.pqueries
            ],
            "metadata": {"invocation": self.invocation},
            "version": 3,
            "fields": list(_JPLACE_FIELDS),
        }

    def write_jplace(self, path: PathLike, indent: int | None = 1) -> None:
        """Write the result to a jplace file."""
        with open(path, "wt") as fh:
            json.dump(self.to_jplace(), fh, indent=indent)
            fh.write("\n")


class Reference:
    """A reference tree, alignment and model, ready for phylogenetic placement.

    Building a reference parses the tree, links the alignment and pre-computes all conditional
    likelihood vectors; do it once and call :meth:`place` as often as needed.

    Args:
        tree: path to a newick file, or a newick string. The tree must be fully bifurcating.
        alignment: reference alignment as a FASTA path, a ``{name: sequence}`` mapping or
            ``(name, sequence)`` pairs. Every tree tip must be present; extra sequences are ignored.
        model: substitution model, e.g. ``"WAG"``, ``"LG+G"``, ``"GTR+G"`` (as ``epa-ng -m``).
            Model parameters are not optimised; pass a full specification to use estimated ones.
        premasking: mask alignment columns that are gaps in every reference sequence
            (``epa-ng`` default). ``False`` is ``--no-pre-mask``.
        rate_scalers: per-rate scalers to avoid numerical underflow: ``"auto"`` (on for trees
            with more than 2000 tips), ``"on"`` or ``"off"`` (``--rate-scalers``).
        preserve_rooting: keep the root of a rooted input tree in the output tree
            (``--preserve-rooting``).
        mask_with: additional aligned sequences whose shared all-gap columns are masked too,
            for every call to :meth:`place` (see its ``masking`` argument).
    """

    def __init__(
        self,
        tree: PathLike,
        alignment: SequencesLike,
        model: str,
        *,
        premasking: bool = True,
        rate_scalers: str = "auto",
        preserve_rooting: bool = True,
        mask_with: SequencesLike | None = None,
    ) -> None:
        if isinstance(tree, str) and _is_newick(tree):
            self._newick: str | None = tree.strip()
            self._tree_path: str | None = None
        else:
            path = Path(tree)
            if not path.is_file():
                raise FileNotFoundError(f"tree file not found: {path}")
            self._newick = None
            self._tree_path = os.fspath(path)

        self._alignment = _as_sequences(alignment, "alignment")
        self._model = model
        self._settings = dict(
            premasking=bool(premasking),
            rate_scalers=rate_scalers,
            preserve_rooting=bool(preserve_rooting),
        )
        mask = _as_sequences(mask_with, "mask_with") if mask_with is not None else []
        self._ref = self._build(mask)

    @classmethod
    def from_files(
        cls, tree: PathLike, alignment: PathLike, model: str, **kwargs
    ) -> Self:
        """Build a reference from a newick file and a FASTA alignment file."""
        return cls(Path(tree), Path(alignment), model, **kwargs)

    # -- internals ---------------------------------------------------------------------------

    @contextmanager
    def _tree_file(self) -> Generator[str]:
        if self._tree_path is not None:
            yield self._tree_path
            return
        fd, path = tempfile.mkstemp(suffix=".newick", prefix="pyepang-")
        try:
            with os.fdopen(fd, "wt") as fh:
                fh.write(self._newick)
                fh.write("\n")
            yield path
        finally:
            os.unlink(path)

    def _build(self, mask_with: list[tuple[str, str]]) -> _epang.Reference:
        with self._tree_file() as path:
            return _epang.Reference(
                path, self._alignment, self._model, mask_with, **self._settings
            )

    # -- properties --------------------------------------------------------------------------

    @property
    def width(self) -> int:
        """Number of columns of the reference alignment (queries must have this length)."""
        return self._ref.width

    @property
    def masked_width(self) -> int:
        """Number of alignment columns left after pre-masking."""
        return self._ref.masked_width

    @property
    def num_tips(self) -> int:
        return self._ref.num_tips

    @property
    def num_branches(self) -> int:
        return self._ref.num_branches

    @property
    def num_states(self) -> int:
        """4 for nucleotide models, 20 for protein models."""
        return self._ref.num_states

    @property
    def model(self) -> str:
        """The model string given at construction, e.g. ``"WAG"``."""
        return self._model

    @property
    def model_parameters(self) -> str:
        """Fully specified model as used by EPA-ng, e.g. ``"GTR{...}+FU{...}+G4m{1}"``."""
        return self._ref.model

    def log_likelihood(self) -> float:
        """Log-likelihood of the reference tree."""
        return self._ref.log_likelihood()

    def newick(self, precision: int = 10) -> str:
        """Edge-numbered newick string of the reference tree, as in jplace files."""
        return self._ref.newick(precision)

    def __repr__(self) -> str:
        return (
            f"<pyepang.Reference tips={self.num_tips} width={self.width} "
            f"model={self._model!r}>"
        )

    # -- placement ---------------------------------------------------------------------------

    def place(
        self,
        queries: SequencesLike,
        *,
        heuristic: str = "dynamic",
        heuristic_threshold: float | None = None,
        filter_min_lwr: float = 0.01,
        filter_acc_lwr: float | None = None,
        filter_min: int = 1,
        filter_max: int = 7,
        threads: int = 0,
        chunk_size: int = 5000,
        raxml_blo: bool = False,
        masking: str = "reference",
        precision: int = 10,
    ) -> PlacementResult:
        """Place aligned query sequences on the reference tree.

        Args:
            queries: aligned queries (same width as the reference) as a FASTA path, a mapping or
                ``(name, sequence)`` pairs.
            heuristic: candidate-branch heuristic: ``"dynamic"`` (``-g``, default),
                ``"fixed"`` (``-G``), ``"baseball"`` (``--baseball-heur``) or ``"none"``
                (``--no-heur``).
            heuristic_threshold: threshold for ``"dynamic"`` (accumulated LWR, default 0.99999)
                or ``"fixed"`` (fraction of branches, required).
            filter_min_lwr: discard placements with a lower LWR (``--filter-min-lwr``).
            filter_acc_lwr: keep placements until this accumulated LWR is reached
                (``--filter-acc-lwr``); overrides ``filter_min_lwr``.
            filter_min, filter_max: number of placements to keep per query.
            threads: number of OpenMP threads (0: OpenMP default).
            chunk_size: number of queries processed at a time (``--chunk-size``).
            raxml_blo: optimise branch lengths like RAxML-EPA (``--raxml-blo``).
            masking: which alignment columns are masked (removed) before placement:

                * ``"reference"`` (default): columns that are gaps in every reference sequence.
                  The prepared reference is reused, and each query's result does not depend on
                  the other queries in the call.
                * ``"batch"``: also the columns that are gaps in every query of this call. Same
                  output as ``epa-ng -q <file with these queries>``. The reference is rebuilt for
                  the call.
                * ``"query"``: each query is placed on its own reference, masked with the
                  columns where that query has a gap. Same output as running ``epa-ng`` once per
                  query. This is how PANTHER TreeGrafter and InterProScan run it. The reference
                  is rebuilt for every query.

                These are *not* equivalent. Masked columns no longer constrain the distal and
                proximal branch lengths during insertion, so LWRs and placements can differ.
                Also, EPA-ng's masking treats ``N``, ``O``, ``X``, ``?`` and ``.`` as gaps even
                for proteins, so query asparagines are masked in the ``"query"`` mode.
            precision: number of decimals of branch lengths in the result tree.
        """
        if masking not in _MASKING:
            raise ValueError(f"masking must be one of {_MASKING}, got {masking!r}")
        if heuristic not in _HEURISTICS:
            raise ValueError(
                f"heuristic must be one of {_HEURISTICS}, got {heuristic!r}"
            )
        if heuristic_threshold is None:
            if heuristic == "fixed":
                raise ValueError(
                    "heuristic_threshold is required with heuristic='fixed'"
                )
            heuristic_threshold = 0.99999
        seqs = _as_sequences(queries, "queries")
        kwargs = dict(
            heuristic=heuristic,
            heuristic_threshold=float(heuristic_threshold),
            filter_min_lwr=float(filter_min_lwr),
            filter_acc_lwr=-1.0 if filter_acc_lwr is None else float(filter_acc_lwr),
            filter_min=int(filter_min),
            filter_max=int(filter_max),
            threads=int(threads),
            chunk_size=int(chunk_size),
            sliding_blo=not raxml_blo,
            precision=int(precision),
        )
        invocation = "pyepang " + " ".join(
            f"{k}={v!r}" for k, v in dict(kwargs, masking=masking).items()
        )

        def convert(raw):
            return [
                PQuery(name, tuple(Placement(*p) for p in pls)) for name, pls in raw
            ]

        if masking == "reference":
            tree, raw = self._ref.place(seqs, **kwargs)
            pqueries = convert(raw)
        elif masking == "batch":
            tree = self._ref.newick(precision)
            pqueries = (
                convert(self._build(seqs).place(seqs, **kwargs)[1]) if seqs else []
            )
        else:
            tree = self._ref.newick(precision)
            pqueries = []
            for record in seqs:
                pqueries.extend(
                    convert(self._build([record]).place([record], **kwargs)[1])
                )
        return PlacementResult(tree, tuple(pqueries), invocation)
