from collections.abc import Sequence

EPA_VERSION: str
OPENMP: bool

def set_verbose(verbose: bool) -> None: ...

_RawPlacement = tuple[int, float, float, float, float]

class Reference:
    def __init__(
        self,
        tree_path: str,
        alignment: Sequence[tuple[str, str]],
        model: str,
        mask_with: Sequence[tuple[str, str]] = ...,
        premasking: bool = ...,
        rate_scalers: str = ...,
        preserve_rooting: bool = ...,
    ) -> None: ...
    def place(
        self,
        queries: Sequence[tuple[str, str]],
        heuristic: str = ...,
        heuristic_threshold: float = ...,
        filter_min_lwr: float = ...,
        filter_acc_lwr: float = ...,
        filter_min: int = ...,
        filter_max: int = ...,
        threads: int = ...,
        chunk_size: int = ...,
        sliding_blo: bool = ...,
        precision: int = ...,
    ) -> tuple[str, list[tuple[str, list[_RawPlacement]]]]: ...
    def newick(self, precision: int = ...) -> str: ...
    def log_likelihood(self) -> float: ...
    @property
    def width(self) -> int: ...
    @property
    def masked_width(self) -> int: ...
    @property
    def num_sequences(self) -> int: ...
    @property
    def num_tips(self) -> int: ...
    @property
    def num_branches(self) -> int: ...
    @property
    def num_states(self) -> int: ...
    @property
    def model(self) -> str: ...
