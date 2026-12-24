"""HTTP client with caching, rate limiting, and retries.

All source plugins share one ``HttpClient``. Raw responses are cached under
``cache/http/<sha1(url+params)>.json`` with a 7-day TTL (per architecture §11).
"""

from __future__ import annotations

import base64
import hashlib
import json
import re
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import requests

from pifbif.config import Config

CACHE_TTL_SECONDS = 7 * 24 * 3600  # 7 days


class HttpError(RuntimeError):
    """Raised when a request ultimately fails after all retries."""

    def __init__(self, url: str, status: int | None, detail: str = ""):
        self.url = url
        self.status = status
        self.detail = detail
        super().__init__(f"HTTP {status or 'ERR'} for {url}: {detail}")


class HttpClient:
    """requests wrapper: caching + per-client rate limiting + retries."""

    def __init__(self, config: Config, session: requests.Session | None = None):
        self.config = config
        self.http_cfg = config.http
        self.cache_dir = config.cache_dir / "http"
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.session = session or requests.Session()
        self.session.headers["User-Agent"] = self.http_cfg.user_agent
        self._last_request = 0.0

    # -- cache ---------------------------------------------------------------

    def _cache_path(self, url: str, params: dict[str, Any] | None) -> Path:
        key = hashlib.sha1(
            (url + json.dumps(params or {}, sort_keys=True)).encode()
        ).hexdigest()
        return self.cache_dir / f"{key}.json"

    def _read_cache(self, url: str, params: dict[str, Any] | None) -> bytes | None:
        if not self.http_cfg.use_cache:
            return None
        path = self._cache_path(url, params)
        if not path.exists():
            return None
        try:
            meta = json.loads(path.read_text())
        except (json.JSONDecodeError, OSError):
            return None
        if time.time() - meta.get("fetched_at", 0) > CACHE_TTL_SECONDS:
            return None
        return base64.b64decode(meta["body_b64"])

    def _write_cache(
        self, url: str, params: dict[str, Any] | None, body: bytes,
        link_next: str | None = None,
    ) -> None:
        if not self.http_cfg.use_cache:
            return
        meta = {
            "url": url,
            "params": params or {},
            "fetched_at": time.time(),
            "body_b64": base64.b64encode(body).decode(),
        }
        if link_next is not None:
            meta["link_next"] = link_next
        self._cache_path(url, params).write_text(json.dumps(meta))

    # -- throttling / retries --------------------------------------------------

    def _throttle(self) -> None:
        wait = self.http_cfg.min_interval - (time.monotonic() - self._last_request)
        if wait > 0:
            time.sleep(wait)

    def _request(
        self,
        url: str,
        params: dict[str, Any] | None,
        json_body: Any | None = None,
    ) -> requests.Response:
        last_error: Exception | None = None
        for attempt in range(self.http_cfg.retries + 1):
            self._throttle()
            try:
                if json_body is None:
                    resp = self.session.get(url, params=params, timeout=self.http_cfg.timeout)
                else:
                    resp = self.session.post(
                        url, json=json_body, params=params, timeout=self.http_cfg.timeout
                    )
                self._last_request = time.monotonic()
                status = resp.status_code
                if status == 429 or status >= 500:
                    # Transient (rate limit / server error): retry with backoff,
                    # keeping the status so the caller can see what failed.
                    last_error = HttpError(url, status, resp.text[:200])
                    time.sleep(self.http_cfg.retry_backoff * (attempt + 1))
                    continue
                if 400 <= status < 500:
                    # Deterministic client error (404 not-found, 403, 400, ...):
                    # retrying cannot help, so surface it immediately with the
                    # status intact (callers map 404 -> "skipped", not "error").
                    raise HttpError(url, status, resp.text[:200])
                resp.raise_for_status()
                return resp
            except requests.RequestException as exc:
                last_error = exc
                time.sleep(self.http_cfg.retry_backoff * (attempt + 1))
        # Preserve the last known status (429/5xx branch) for the caller; a
        # bare network error leaves it None.
        status = last_error.status if isinstance(last_error, HttpError) else None
        raise HttpError(url, status, str(last_error))

    # -- public API -------------------------------------------------------------

    def get(self, url: str, params: dict[str, Any] | None = None, force: bool = False) -> bytes:
        """GET with cache; returns raw body bytes."""
        if not force:
            cached = self._read_cache(url, params)
            if cached is not None:
                return cached
        body = self._request(url, params).content
        self._write_cache(url, params, body)
        return body

    def post_json(
        self,
        url: str,
        body: Any,
        params: dict[str, Any] | None = None,
        force: bool = False,
    ) -> bytes:
        """POST a JSON body with cache; returns raw body bytes."""
        key = {"body": body, "params": params or {}}
        if not force:
            cached = self._read_cache(url, key)
            if cached is not None:
                return cached
        raw = self._request(url, None, json_body=body).content
        self._write_cache(url, key, raw)
        return raw

    def get_json(self, url: str, params: dict[str, Any] | None = None, force: bool = False) -> Any:
        return json.loads(self.get(url, params=params, force=force))

    def get_json_linked(
        self, url: str, params: dict[str, Any] | None = None, force: bool = False
    ) -> tuple[Any, str | None]:
        """GET a JSON endpoint that paginates via the ``Link`` header.

        Returns ``(payload, next_url)`` where ``next_url`` is the absolute
        URL of the next page (``Link: <...>; rel="next"``) or ``None``.
        The body uses the standard cache; the next link is cached in the
        same envelope so repeated runs can still page through cached
        results. Existing cache entries (without a link) read back with
        ``next_url = None``.
        """
        if not force:
            cached = self._read_cache(url, params)
            if cached is not None:
                path = self._cache_path(url, params)
                link: str | None = None
                try:
                    meta = json.loads(path.read_text())
                    link = meta.get("link_next")
                except (json.JSONDecodeError, OSError):
                    link = None
                return json.loads(cached), link
        resp = self._request(url, params)
        body = resp.content
        # NB: the header's URL can contain literal commas (e.g. UniProt's
        # fields=accession,id,... echo), so it must not be split on ",";
        # match the <...> URL instead (URLs never contain raw <>).
        link = None
        m = re.search(r'<([^<>]+)>\s*;\s*rel="?next"?', resp.headers.get("Link", ""))
        if m:
            link = m.group(1) or None
        self._write_cache(url, params, body, link_next=link)
        return json.loads(body), link

    def get_text(self, url: str, params: dict[str, Any] | None = None, force: bool = False) -> str:
        return self.get(url, params=params, force=force).decode("utf-8", errors="replace")

    @staticmethod
    def now() -> datetime:
        return datetime.now(UTC)

