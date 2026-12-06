"""
Fallback-aligned reconstruction helpers with metals
"""

from __future__ import annotations

import typing

import molgr._core.utils
import molgr.config
from molgr._native_types import NativeBatchResult as _NativeBatchResult
from molgr._native_types import NativeRankedBatchResult as _NativeRankedBatchResult

__all__: list[str] = [
    "ReconstructionBatchIterator",
    "batch_xyz2omol",
    "batch_xyz2omol_candidates",
    "xyz2omol",
    "xyz2omol_candidates",
]

_Result = typing.TypeVar("_Result", _NativeBatchResult, _NativeRankedBatchResult)

class ReconstructionBatchIterator(typing.Iterator[_Result]):
    """Stream indexed reconstruction results from the native workers. Close the iterator to stop outstanding work."""
    def __iter__(self) -> ReconstructionBatchIterator[_Result]:
        """Return this native result iterator."""
    def __next__(self) -> _Result:
        """Yield the input index, molecule data and diagnostics for one request."""
    def close(self) -> None:
        """Stop scheduling requests and wait for active tasks to finish."""

def xyz2omol(
    xyz_block: str,
    total_charge: typing.SupportsInt | typing.SupportsIndex = 0,
    total_radical_electrons: typing.SupportsInt | typing.SupportsIndex = 0,
    *,
    config: molgr.config.MolGRConfig | None = None,
) -> molgr._core.utils.MoleculeData | None:
    """
    Reconstruct molecule data from XYZ with metal-aware pipeline.
    """

def batch_xyz2omol(
    requests: typing.Iterable[tuple[str, int, int]],
    *,
    config: molgr.config.MolGRConfig | None = None,
    max_workers: int = 0,
    queue_size: int = 16,
    ordered: bool = False,
) -> ReconstructionBatchIterator[_NativeBatchResult]:
    """
    Reconstruct a finite XYZ batch with a bounded native result queue.
    """

def batch_xyz2omol_candidates(
    requests: typing.Iterable[tuple[str, int, int]],
    *,
    config: molgr.config.MolGRConfig | None = None,
    max_workers: int = 0,
    queue_size: int = 16,
    ordered: bool = False,
    score_details: bool = False,
) -> ReconstructionBatchIterator[_NativeRankedBatchResult]:
    """Search frames on native workers and yield cursors into their ranked pools."""

@typing.overload
def xyz2omol_candidates(
    xyz_block: str,
    total_charge: int = 0,
    total_radical_electrons: int = 0,
    *,
    config: molgr.config.MolGRConfig | None = None,
    score_details: list[dict] | None = None,
    visit: typing.Callable[[molgr._core.utils.MoleculeData], bool] | None = None,
    stream: typing.Literal[True],
) -> typing.Iterator[molgr._core.utils.MoleculeData]:
    """Search now and advance one raw rank per next(), appending diagnostics on demand."""
    ...

@typing.overload
def xyz2omol_candidates(
    xyz_block: str,
    total_charge: int = 0,
    total_radical_electrons: int = 0,
    *,
    config: molgr.config.MolGRConfig | None = None,
    score_details: list[dict] | None = None,
    visit: typing.Callable[[molgr._core.utils.MoleculeData], bool] | None = None,
    stream: typing.Literal[False] = False,
) -> list[molgr._core.utils.MoleculeData]:
    """Return raw ranks, or pass each to visit until it returns False and return an empty list."""
