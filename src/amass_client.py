#!/usr/bin/env python3
"""Minimal client for the Amass REST API (https://api.amass.tech/api/v1), usable from any script.

    import amass_client as A                     # with src/ on sys.path
    A.search("genecore", "IL23R", limit=5)
    A.search("trialcore", "anti-TL1A Crohn", phase=["PHASE2", "PHASE3"], limit=50)
    A.get("drugcore", "<amassId>", include=["targets"])
    A.lookup("genecore", [{"symbol": "IL23R"}, {"ensemblGeneId": "ENSG00000162594"}])
    A.credits()

    python src/amass_client.py search genecore IL23R --limit 5 -p isDruggable=true
    python src/amass_client.py search trialcore "anti-TL1A Crohn" -p phase=PHASE2 -p phase=PHASE3
    python src/amass_client.py get trialcore <amassId>
    python src/amass_client.py lookup genecore symbol=IL23R symbol=NOD2
    python src/amass_client.py credits

Cores: biomedcore, trialcore, drugcore, genecore, regulatorycore, patentcore. Each returns the
API's JSON unchanged ({"data": ...}); parameter names are the API's (see
https://api.amass.tech/api/doc/openapi.json). List values are sent as repeated parameters.

Key: AMASS_API_KEY from the environment, else from the repo's .env, else ~/.env. Create one at
platform.amass.tech -> API Keys (starts with `amass_`). On Modal, pass it as a secret, e.g.
`modal.Secret.from_dotenv()` on the function, and it is read from the environment.

Caching: every successful response is written to outputs/amass_cache/ (override with
AMASS_CACHE_DIR; AMASS_CACHE_DIR="" disables) keyed on the exact request, so reruns and teammates
spend no quota and every number stays traceable to a saved response. `refresh=True` refetches.
`credits()` is never cached.

Rate limit: 60 requests / 60 s per user. Requests are spaced to stay under it; a 429 waits for
Retry-After and retries with backoff, as do 5xx responses. Other errors raise AmassError.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
import pathlib
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

R = pathlib.Path(__file__).resolve().parent.parent
BASE = "https://api.amass.tech/api/v1"
CORES = ("biomedcore", "trialcore", "drugcore", "genecore", "regulatorycore", "patentcore")
MIN_INTERVAL = 1.05  # seconds between requests: 60 / 60 s with a little headroom
MAX_RETRIES = 5
TIMEOUT = 60

_last_request = 0.0


class AmassError(RuntimeError):
    def __init__(self, status: int, body: str):
        super().__init__(f"Amass API {status}: {body[:500]}")
        self.status, self.body = status, body


def _api_key() -> str:
    if key := os.environ.get("AMASS_API_KEY"):
        return key
    for env in (R / ".env", pathlib.Path.home() / ".env"):
        if env.exists():
            for line in env.read_text().splitlines():
                k, sep, v = line.strip().removeprefix("export ").partition("=")
                if sep and k.strip() == "AMASS_API_KEY" and v.strip():
                    return v.strip().strip("'\"")
    raise AmassError(401, "AMASS_API_KEY not set (environment, ./.env or ~/.env); "
                          "create a key at platform.amass.tech -> API Keys")


def _cache_dir() -> pathlib.Path | None:
    d = os.environ.get("AMASS_CACHE_DIR", str(R / "outputs/amass_cache"))
    return pathlib.Path(d) if d else None


def _query_string(params: dict) -> str:
    pairs = []
    for k, v in sorted(params.items()):
        for x in (v if isinstance(v, (list, tuple, set)) else [v]):
            if x is not None:
                pairs.append((k, str(x).lower() if isinstance(x, bool) else str(x)))
    return urllib.parse.urlencode(pairs)


def request(method: str, path: str, params: dict | None = None, body: dict | None = None,
            refresh: bool = False, cache: bool = True) -> dict:
    """One API call with caching, spacing and retries. `path` is relative to /api/v1."""
    global _last_request
    url = f"{BASE}/{path.lstrip('/')}"
    if qs := _query_string(params or {}):
        url += f"?{qs}"
    data = json.dumps(body).encode() if body is not None else None

    cdir = _cache_dir() if cache else None
    if cdir:
        h = hashlib.sha1(f"{method} {url} {data.decode() if data else ''}".encode()).hexdigest()[:16]
        f = cdir / path.strip("/").split("/")[1 if path.strip("/").startswith("cores/") else 0] / f"{h}.json"
        if f.exists() and not refresh:
            return json.loads(f.read_text())["response"]

    headers = {"Authorization": f"Bearer {_api_key()}", "Accept": "application/json"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    for attempt in range(MAX_RETRIES + 1):
        time.sleep(max(0.0, _last_request + MIN_INTERVAL - time.monotonic()))
        _last_request = time.monotonic()
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=headers, method=method),
                                        timeout=TIMEOUT) as r:
                resp = json.loads(r.read())
            break
        except urllib.error.HTTPError as e:
            text = e.read().decode(errors="replace")
            if (e.code == 429 or e.code >= 500) and attempt < MAX_RETRIES:
                try:
                    wait = float(e.headers.get("Retry-After") or json.loads(text)["error"]["retryAfter"])
                except (ValueError, KeyError, TypeError, json.JSONDecodeError):
                    wait = 2.0 ** attempt
                wait = max(wait, 2.0 ** attempt)
                print(f"amass: HTTP {e.code}, retrying in {wait:.0f}s ({attempt + 1}/{MAX_RETRIES})", file=sys.stderr)
                time.sleep(wait)
                continue
            raise AmassError(e.code, text) from None

    if cdir:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps({"method": method, "url": url.replace(BASE, ""), "body": body,
                                 "fetched": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                                 "response": resp}, indent=1))
    return resp


def _core(core: str) -> str:
    core = core.lower()
    if core not in CORES:
        raise ValueError(f"unknown core {core!r}; one of {', '.join(CORES)}")
    return core


def search(core: str, query: str, limit: int = 20, refresh: bool = False, **filters) -> dict:
    """GET /cores/{core}/records. Filters are the API's parameter names; lists repeat."""
    return request("GET", f"cores/{_core(core)}/records", {"query": query, "limit": limit, **filters}, refresh=refresh)


def get(core: str, amass_id: str, include: list[str] | None = None, refresh: bool = False) -> dict:
    """GET /cores/{core}/records/{amassId}."""
    return request("GET", f"cores/{_core(core)}/records/{urllib.parse.quote(amass_id, safe='')}",
                   {"include": include} if include else None, refresh=refresh)


def lookup(core: str, items: list[dict], refresh: bool = False) -> dict:
    """POST /cores/{core}/records/lookup: external IDs -> Amass IDs, e.g. [{"symbol": "NOD2"}]."""
    return request("POST", f"cores/{_core(core)}/records/lookup", body={"items": items}, refresh=refresh)


def credits() -> float:
    """Remaining API credits (never cached)."""
    return request("GET", "credits/api-credits", cache=False)["data"]["remaining"]


def main() -> None:
    ap = argparse.ArgumentParser(description="Query the Amass REST API; prints JSON.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("search")
    s.add_argument("core")
    s.add_argument("query")
    s.add_argument("--limit", type=int, default=20)
    s.add_argument("-p", "--param", action="append", default=[], help="filter KEY=VALUE (repeat; same key = any of)")
    g = sub.add_parser("get")
    g.add_argument("core")
    g.add_argument("amass_id")
    g.add_argument("--include", action="append")
    lk = sub.add_parser("lookup")
    lk.add_argument("core")
    lk.add_argument("ids", nargs="+", help="IDTYPE=VALUE, e.g. symbol=NOD2 ensemblGeneId=ENSG...")
    sub.add_parser("credits")
    for p in (s, g, lk):
        p.add_argument("--refresh", action="store_true", help="ignore the cache")
    a = ap.parse_args()

    if a.cmd == "search":
        f: dict[str, list[str]] = {}
        for kv in a.param:
            k, _, v = kv.partition("=")
            f.setdefault(k, []).append(v)
        out = search(a.core, a.query, a.limit, a.refresh, **f)
    elif a.cmd == "get":
        out = get(a.core, a.amass_id, a.include, a.refresh)
    elif a.cmd == "lookup":
        out = lookup(a.core, [dict([kv.split("=", 1)]) for kv in a.ids], a.refresh)
    else:
        out = {"remaining": credits()}
    json.dump(out, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    try:
        main()
    except AmassError as e:
        sys.exit(str(e))
