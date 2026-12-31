"""Competitive landscape: who already has a degrader against this target.

Why this module exists
----------------------
The pipeline used to answer that question with a ClinicalTrials.gov free-text
count::

    query.intr = '<symbol> AND (PROTAC OR degrader OR "molecular glue" OR LYTAC)'

That is a text hit, not a target hit. It matches any trial whose record happens
to contain both strings, so ``TYR`` collected 13 "degrader" trials from the word
*tyrosine*, and six of the thirteen targets the pipeline called
"Benchmark (Clinical Degrader)" -- AKT1, ERBB2, MET, NRAS, PIK3CA, TYR -- have
no degrader programme at all; a direct search for ``"<name> degrader"`` returns
zero trials for each. The count fed the whitespace term of ``S_Clin``, so those
six were scored as crowded when they are not.

The replacement is a curated table, ``data/clinical_degraders.csv``, one row per
asset with an NCT id, checked by hand. It is deliberately a file and not a query:
a landscape claim should be auditable and should change only when someone
changes it on purpose. The cost is that it goes stale, so it carries an
``as-of`` date and ``compare_landscape.py`` re-checks it against the raw counts.

Crowding is graded by the most advanced phase, not by how many trials exist. Two
Phase 1 assets do not close a field; one Phase 3 asset largely does.
"""

from __future__ import annotations

import csv
import functools
import pathlib
from collections.abc import Mapping

LANDSCAPE_CSV = pathlib.Path(__file__).resolve().parent.parent / "data" / "clinical_degraders.csv"
LANDSCAPE_AS_OF = "2026-12-31"

#: Whitespace credit by the most advanced clinical phase against the target.
#: No programme is a clear field; a Phase 3 asset means the question is being
#: answered by someone else before you could start.
WHITESPACE_BY_PHASE: Mapping[int, float] = {
    0: 1.00,  # no clinical degrader
    1: 0.55,
    2: 0.35,
    3: 0.20,
}

TIER_BENCHMARK = "Benchmark (Clinical Degrader)"
TIER_EMERGING = "Emerging (Preclinical Degrader)"
TIER_WHITESPACE = "Blue-Ocean Whitespace"


class LandscapeError(RuntimeError):
    """The curated landscape file is missing or malformed."""


@functools.lru_cache(maxsize=1)
def _load() -> dict[str, int]:
    """Map symbol -> most advanced clinical phase, from the curated table."""
    if not LANDSCAPE_CSV.exists():
        raise LandscapeError(
            f"{LANDSCAPE_CSV} is missing. The competitive tier is read from this file, "
            "not from a text search; refusing to guess."
        )
    phases: dict[str, int] = {}
    with LANDSCAPE_CSV.open(newline="", encoding="utf-8-sig") as fh:
        for lineno, row in enumerate(csv.DictReader(fh), start=2):
            symbol = (row.get("target") or "").strip()
            if not symbol:
                continue
            try:
                phase = int(row["max_phase"])
            except (KeyError, TypeError, ValueError) as exc:
                raise LandscapeError(
                    f"{LANDSCAPE_CSV}:{lineno} has no usable max_phase for {symbol!r}"
                ) from exc
            if not 1 <= phase <= 4:
                raise LandscapeError(
                    f"{LANDSCAPE_CSV}:{lineno} max_phase {phase} for {symbol!r} is out of range"
                )
            phases[symbol] = max(phases.get(symbol, 0), phase)
    if not phases:
        raise LandscapeError(f"{LANDSCAPE_CSV} parsed to zero targets")
    return phases


def clinical_phase(symbol: str) -> int:
    """Most advanced clinical phase of a degrader against ``symbol``; 0 if none."""
    return _load().get(symbol, 0)


def has_clinical_degrader(symbol: str) -> bool:
    return clinical_phase(symbol) > 0


def targets_with_clinical_degrader() -> frozenset[str]:
    return frozenset(_load())


def whitespace_score(symbol: str) -> float:
    """Whitespace credit in [0.20, 1.0], graded by the most advanced phase."""
    return WHITESPACE_BY_PHASE[min(clinical_phase(symbol), 3)]


def competitive_tier(symbol: str, *, preclinical_degrader_reported: bool = False) -> str:
    if has_clinical_degrader(symbol):
        return TIER_BENCHMARK
    if preclinical_degrader_reported:
        return TIER_EMERGING
    return TIER_WHITESPACE


def calc_s_clin(
    symbol: str,
    *,
    ot_genetics_score: float,
    ot_overall_score: float,
    ct_inhibitor_failed: int,
    ct_inhibitor_total: int,
    sm_approved: bool,
) -> float:
    """Clinical-opportunity score: genetics, rescuability, and whitespace.

    Single definition, used by both the mining step and the re-scoring step, so
    the two cannot drift. Only the whitespace term changed when the text-match
    count was replaced; the genetics and rescuability terms are as before.
    """
    gen = max(float(ot_genetics_score), float(ot_overall_score) * 0.9)
    if int(ct_inhibitor_failed) >= 2 and not sm_approved:
        rescuable = 1.00
    elif int(ct_inhibitor_failed) >= 1:
        rescuable = 0.70
    elif int(ct_inhibitor_total) >= 2:
        rescuable = 0.50
    else:
        rescuable = 0.30
    return round(
        min(1.0, 0.45 * gen + 0.30 * rescuable + 0.25 * whitespace_score(symbol)), 4
    )
