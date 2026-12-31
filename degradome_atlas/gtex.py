"""GTEx Portal API v2 client: gene symbol -> 54-tissue median TPM.

This is the only supported source of tissue expression in the pipeline.

Open Targets' ``baselineExpression`` was used previously and does **not** work
for this purpose: it returns a single GTEx row per gene (in practice
``Pituitary``), so every one of the 148 ranked targets came out with the same
one-tissue profile and with liver/brain/heart/blood TPM of exactly 0.0. The
failure was silent because an empty keyword match returned 0.0 rather than an
error. Verified against the live API on 2026-12-31:
``target(ensemblId:"ENSG00000115904"){baselineExpression{rows{datasourceId}}}``
returns 25 rows, of which exactly 1 has ``datasourceId == "gtex"``.
"""

from __future__ import annotations

from typing import Mapping

from .http_client import UpstreamError, request_json
from .tissues import GTEX_V8_TISSUE_SET

GTEX_GENE_URL = "https://gtexportal.org/api/v2/reference/gene"
GTEX_EXPRESSION_URL = "https://gtexportal.org/api/v2/expression/medianGeneExpression"
GTEX_DATASET_ID = "gtex_v8"

# Minimum tissues a profile must contain to be usable. GTEx v8 reports 54; a
# much shorter profile means a partial response, which must not be scored as
# "not expressed" in the missing tissues.
MIN_TISSUES = 40


class GeneResolutionError(UpstreamError):
    """GTEx has no gene whose approved symbol matches the request."""


def resolve_gencode_id(symbol: str) -> str:
    """Resolve an HGNC symbol to a GENCODE id, with no fuzzy fallback.

    The previous implementation fell back to ``hits[0]`` of an unfiltered search
    when no exact symbol match was found, so a typo or a retired symbol silently
    attached another gene's 54-tissue profile to the target.
    """
    data = request_json(
        "GET",
        GTEX_GENE_URL,
        params={"geneId": symbol},
        timeout=20,
        source="GTEx Portal v2 (reference/gene)",
    )
    hits = [row for row in data.get("data", []) if row.get("geneSymbol") == symbol]
    if not hits:
        available = sorted({row.get("geneSymbol") for row in data.get("data", [])})
        raise GeneResolutionError(
            f"GTEx returned no exact symbol match for {symbol!r} (saw: {available})"
        )
    return hits[0]["gencodeId"]


def fetch_median_tpm(symbol: str, *, strict: bool = True) -> dict[str, float]:
    """Return ``{tissueSiteDetailId: median TPM}`` across GTEx v8 tissues."""
    gencode_id = resolve_gencode_id(symbol)
    data = request_json(
        "GET",
        GTEX_EXPRESSION_URL,
        params={"gencodeId": gencode_id, "datasetId": GTEX_DATASET_ID},
        timeout=30,
        source="GTEx Portal v2 (medianGeneExpression)",
        dataset=GTEX_DATASET_ID,
    )
    profile = {
        row["tissueSiteDetailId"]: float(row["median"])
        for row in data.get("data", [])
        if row.get("median") is not None and row.get("tissueSiteDetailId")
    }
    unknown = set(profile) - GTEX_V8_TISSUE_SET
    if unknown:
        raise UpstreamError(
            f"GTEx returned tissues absent from the v8 vocabulary for {symbol}: {sorted(unknown)}"
        )
    if strict and len(profile) < MIN_TISSUES:
        raise UpstreamError(
            f"GTEx returned only {len(profile)} tissues for {symbol} "
            f"({gencode_id}); expected >= {MIN_TISSUES}. Refusing to score a partial profile."
        )
    return profile


def fetch_many(symbols: list[str], *, strict: bool = True) -> dict[str, dict[str, float]]:
    """Fetch profiles for several symbols, reporting failures rather than hiding them.

    Returns ``{symbol: profile}`` for the genes that resolved. Genes that failed
    are collected in ``result['__failures__']`` as ``{symbol: message}`` so the
    caller can decide whether a gap is tolerable; nothing is replaced with zeros.
    """
    out: dict[str, dict[str, float]] = {}
    failures: dict[str, str] = {}
    for symbol in symbols:
        try:
            out[symbol] = fetch_median_tpm(symbol, strict=strict)
        except UpstreamError as exc:
            failures[symbol] = str(exc)
    if failures:
        out["__failures__"] = failures  # type: ignore[assignment]
    return out


def profile_is_complete(profile: Mapping[str, float]) -> bool:
    return len(profile) >= MIN_TISSUES
