"""
NOAA / MSA Observer Confidentiality Screening ("Rule of 3") for Python
======================================================================
Suppresses strata with fewer than `min_vessels` distinct vessels/permits or
fewer than `min_processors` distinct processors before displaying or exporting.
"""

from __future__ import annotations

from collections import defaultdict
from typing import Iterable, Mapping, Sequence


def screen_summary(
    records: Iterable[Mapping[str, object]],
    group_cols: Sequence[str],
    value_cols: Sequence[str],
    vessel_col: str = "VESSEL_ID",
    processor_col: str | None = None,
    min_vessels: int = 3,
    min_processors: int = 3,
    drop_confidential: bool = False,
) -> list[dict[str, object]]:
    """
    Aggregate `records` by `group_cols` and mask confidential strata where
    unique vessels < `min_vessels` (or unique processors < `min_processors`).
    Works on plain dicts (zero dependencies) or `df.to_dict('records')`.
    """
    buckets: dict[tuple[object, ...], list[Mapping[str, object]]] = defaultdict(list)
    for row in records:
        key = tuple(row[col] for col in group_cols)
        buckets[key].append(row)

    results: list[dict[str, object]] = []
    for key, rows in buckets.items():
        vessels = {r[vessel_col] for r in rows if r.get(vessel_col) not in (None, "")}
        pass_vess = len(vessels) >= min_vessels

        pass_proc = True
        if processor_col:
            procs = {r[processor_col] for r in rows if r.get(processor_col) not in (None, "")}
            pass_proc = len(procs) >= min_processors

        is_non_conf = pass_vess and pass_proc
        if drop_confidential and not is_non_conf:
            continue

        out: dict[str, object] = {col: val for col, val in zip(group_cols, key)}
        out["IS_CONFIDENTIAL"] = not is_non_conf
        out["VESSEL_COUNT_PUBLIC"] = len(vessels) if is_non_conf else None
        for col in value_cols:
            if is_non_conf:
                out[col] = round(
                    sum(float(r[col]) for r in rows if r.get(col) not in (None, "")), 4
                )
            else:
                out[col] = None
        results.append(out)

    return results
