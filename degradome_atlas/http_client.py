"""Retrying, caching HTTP layer with run provenance.

Three things the pipeline needs and did not have:

1. **Retries with backoff.** A transient 502 used to be swallowed by a bare
   ``except Exception`` and returned as empty data, which the scorer then read as
   "this gene is not expressed" rather than "we did not get an answer".
2. **An on-disk cache.** Re-running the pipeline or the tests should not re-hit
   five public APIs. ``DEGRADOME_OFFLINE=1`` makes a cache miss an error instead
   of a request, so tests and CI cannot silently depend on the network.
3. **Provenance.** Every run records which endpoints it called, the dataset
   versions it asked for and the UTC timestamp, so a number in a table can be
   traced to a fetch.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

BASE_DIR = Path(__file__).resolve().parent.parent
CACHE_DIR = Path(os.environ.get("DEGRADOME_CACHE_DIR", BASE_DIR / ".cache"))
OFFLINE = os.environ.get("DEGRADOME_OFFLINE", "") not in ("", "0", "false", "False")

DEFAULT_RETRIES = 4
DEFAULT_BACKOFF = 1.5


class OfflineCacheMiss(RuntimeError):
    """Offline mode is on and the response is not cached."""


class UpstreamError(RuntimeError):
    """An upstream API did not return usable data after retries."""


@dataclass
class Provenance:
    """What this run fetched, for the output header."""

    started_utc: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds"))
    sources: dict[str, dict[str, Any]] = field(default_factory=dict)

    def record(self, name: str, **detail: Any) -> None:
        entry = self.sources.setdefault(name, {"calls": 0})
        entry["calls"] += 1
        entry.update(detail)

    def as_dict(self) -> dict[str, Any]:
        return {
            "started_utc": self.started_utc,
            "finished_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "offline": OFFLINE,
            "sources": self.sources,
        }

    def write(self, path: str | Path) -> None:
        Path(path).write_text(
            json.dumps(self.as_dict(), ensure_ascii=False, indent=2), encoding="utf-8"
        )


PROVENANCE = Provenance()


def _cache_key(method: str, url: str, payload: Any) -> Path:
    blob = json.dumps({"m": method, "u": url, "p": payload}, sort_keys=True, default=str)
    digest = hashlib.sha256(blob.encode("utf-8")).hexdigest()[:40]
    host = url.split("//", 1)[-1].split("/", 1)[0].replace(":", "_")
    return CACHE_DIR / host / f"{digest}.json"


def request_json(
    method: str,
    url: str,
    *,
    params: dict[str, Any] | None = None,
    json_body: dict[str, Any] | None = None,
    timeout: int = 30,
    retries: int = DEFAULT_RETRIES,
    source: str | None = None,
    use_cache: bool = True,
    **provenance_detail: Any,
) -> Any:
    """Fetch JSON with retries and an on-disk cache. Raises rather than guessing."""
    payload = json_body if json_body is not None else params
    cache_path = _cache_key(method, url, payload)

    if use_cache and cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    if OFFLINE:
        raise OfflineCacheMiss(
            f"DEGRADOME_OFFLINE is set and {method} {url} is not cached at {cache_path}"
        )

    last_error: Exception | None = None
    for attempt in range(retries):
        try:
            response = requests.request(
                method, url, params=params, json=json_body, timeout=timeout
            )
            if response.status_code in (429, 500, 502, 503, 504):
                last_error = UpstreamError(f"HTTP {response.status_code} from {url}")
                time.sleep(DEFAULT_BACKOFF * (attempt + 1))
                continue
            response.raise_for_status()
            data = response.json()
        except (requests.RequestException, ValueError) as exc:
            last_error = exc
            time.sleep(DEFAULT_BACKOFF * (attempt + 1))
            continue

        if use_cache:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
        PROVENANCE.record(source or url, endpoint=url, **provenance_detail)
        return data

    raise UpstreamError(f"{method} {url} failed after {retries} attempts: {last_error}")


def graphql(url: str, query: str, variables: dict[str, Any], *, source: str, **kw: Any) -> Any:
    """POST a GraphQL query and raise on a GraphQL-level error list."""
    data = request_json(
        "POST", url, json_body={"query": query, "variables": variables}, source=source, **kw
    )
    if isinstance(data, dict) and data.get("errors"):
        raise UpstreamError(f"GraphQL errors from {url}: {data['errors']}")
    return data
