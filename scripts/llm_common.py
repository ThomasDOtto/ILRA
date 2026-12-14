"""
llm_common.py -- shared LLM plumbing for ILRA v2.0 AI features
(multiqc_ai.py, llm_insight.py, and build_qc_pdf.py).

Hard invariants:
  1. TEXT-ONLY: Every message sent to chat_completion() must be a plain string
     (TSV tables / text logs only; never FASTA sequences, images, or binary blobs).
  2. SEQUENTIAL: Every request acquires both an in-process threading.Lock and a
     cross-process POSIX fcntl.flock so local vLLM / Ollama / llama.cpp servers
     never receive overlapping concurrent queries.
  3. FULL REDACTION: Endpoint URLs (including bare host:port and hostname) and API
     keys are scrubbed from all logs, JSONs, Markdown files, provenance YAMLs, and HTML reports.
"""

import hashlib
import json
import os
import re
import socket
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.parse
import urllib.request

try:
    import fcntl
except ImportError:  # pragma: no cover
    fcntl = None

REDACT = "[redacted]"


class LLMBadResponse(Exception):
    """Raised when the endpoint returns HTTP 200 with a non-JSON payload."""


class LLMTimeout(Exception):
    """Raised when the endpoint does not respond within the per-request timeout."""


class LLMClientError(Exception):
    """Raised on permanent HTTP 4xx errors (e.g. 401/403/404 model or path not found) with a redacted diagnostic."""
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def log(msg, file=sys.stderr):
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] {msg}", file=file, flush=True)


_THINK_RE = re.compile(r"<think>.*?</think>\s*", re.DOTALL | re.IGNORECASE)


def strip_think(text):
    """Strip <think>...</think> reasoning traces emitted by local reasoning models."""
    if not text:
        return ""
    cleaned = _THINK_RE.sub("", text).strip()
    return cleaned if cleaned else text.strip()


def max_answer_chars():
    try:
        return int(os.environ.get("LLM_MAX_ANSWER_CHARS") or 4000)
    except ValueError:
        return 4000


def is_degraded(text):
    lim = max_answer_chars()
    return bool(lim) and len(text or "") > lim


def answer_tokens(usage):
    for k in ("completion_tokens", "total_tokens"):
        v = (usage or {}).get(k)
        if isinstance(v, (int, float)) and v > 0:
            return int(v)
    return 0


_INPROC_LOCK = threading.Lock()


def _lock_path(endpoint):
    if os.environ.get("LLM_LOCK_FILE"):
        return os.environ["LLM_LOCK_FILE"]
    key = hashlib.sha256((endpoint or "default").encode("utf-8")).hexdigest()[:12]
    base = "/tmp" if os.path.isdir("/tmp") and os.access("/tmp", os.W_OK) else tempfile.gettempdir()
    return os.path.join(base, f"ilra_llm_{key}.lock")


class _Serial:
    def __init__(self, endpoint):
        self.endpoint = endpoint
        self.fd = None

    def __enter__(self):
        _INPROC_LOCK.acquire()
        if fcntl is not None and not os.environ.get("LLM_NO_LOCK"):
            try:
                self.fd = os.open(_lock_path(self.endpoint), os.O_CREAT | os.O_RDWR, 0o600)
                fcntl.flock(self.fd, fcntl.LOCK_EX)
            except OSError:
                if self.fd is not None:
                    os.close(self.fd)
                self.fd = None
        return self

    def __exit__(self, *exc):
        if self.fd is not None:
            try:
                fcntl.flock(self.fd, fcntl.LOCK_UN)
            except OSError:
                pass
            os.close(self.fd)
            self.fd = None
        _INPROC_LOCK.release()
        return False


def _ensure_text_only(messages):
    for msg in messages:
        if not isinstance(msg.get("content"), str):
            raise ValueError("llm_common: non-text message content is prohibited; pass tabular text only.")


def cap_text(text, context_window, floor=0):
    limit = max(floor, (context_window or 0) * 3)
    if limit and len(text) > limit:
        return text[:limit] + "\n[... truncated ...]"
    return text


_RETRY_BACKOFFS = [10, 30]
_RETRYABLE_HTTP_CODES = {429, 500, 502, 503, 504}
_SAMPLING = {"temperature": 0, "seed": 123}
_sampling_accepted = True


def _rejects_sampling(exc):
    if exc.code not in (400, 422):
        return False
    try:
        body = exc.read().decode("utf-8", "replace")
    except Exception:
        return False
    return re.search(r"temperature|seed", body, re.IGNORECASE) is not None


_MODEL_CACHE = {}


def normalize_chat_endpoint(endpoint):
    """Normalize bare host:port or .../v1 base URLs to .../v1/chat/completions."""
    if not endpoint:
        return endpoint
    raw = endpoint.strip()
    parsed = urllib.parse.urlparse(raw)
    if parsed.scheme not in ("http", "https") or not parsed.netloc:
        return raw
    path = (parsed.path or "").rstrip("/")
    if not path:
        path = "/v1/chat/completions"
    elif path in ("/v1", "/api/v1"):
        path = path + "/chat/completions"
    return urllib.parse.urlunparse((parsed.scheme, parsed.netloc, path, parsed.params, parsed.query, parsed.fragment))


def _build_opener(endpoint):
    parsed = urllib.parse.urlparse(endpoint or "")
    if (parsed.hostname or "").lower() in ("localhost", "127.0.0.1", "::1"):
        return urllib.request.build_opener(urllib.request.ProxyHandler({}))
    return urllib.request.build_opener()


def discover_models(endpoint, api_key="", timeout=10):
    """Query OpenAI-compatible /v1/models (or Ollama /api/tags) and return served model IDs."""
    if not endpoint:
        return []
    parsed = urllib.parse.urlparse(endpoint)
    if parsed.scheme not in ("http", "https") or not parsed.netloc:
        return []
    origin = f"{parsed.scheme}://{parsed.netloc}"
    candidates = []
    if "/chat/completions" in parsed.path:
        candidates.append(f"{origin}{parsed.path.rsplit('/chat/completions', 1)[0]}/models")
    for p in ("/v1/models", "/api/models", "/models", "/api/tags"):
        u = f"{origin}{p}"
        if u not in candidates:
            candidates.append(u)
    headers = {"Accept": "application/json"}
    if api_key and api_key != "dummy":
        headers["Authorization"] = f"Bearer {api_key}"
    opener = _build_opener(endpoint)
    for url in candidates:
        try:
            req = urllib.request.Request(url, headers=headers, method="GET")
            with opener.open(req, timeout=timeout) as resp:
                body = json.loads(resp.read().decode("utf-8", "replace"))
            if isinstance(body, dict):
                if isinstance(body.get("data"), list):
                    ids = [str(m.get("id")).strip() for m in body["data"] if isinstance(m, dict) and m.get("id")]
                    if ids:
                        return ids
                if isinstance(body.get("models"), list):
                    ids = [str(m.get("name") or m.get("id")).strip() for m in body["models"] if isinstance(m, dict) and (m.get("name") or m.get("id"))]
                    if ids:
                        return ids
        except Exception:
            continue
    return []


def resolve_model(endpoint, requested_model, api_key=""):
    """Validate or auto-resolve requested_model against the endpoint's /v1/models list when available."""
    req_m = (requested_model or "").strip()
    cache_key = (endpoint or "", req_m)
    if cache_key in _MODEL_CACHE:
        return _MODEL_CACHE[cache_key]
    served = discover_models(endpoint, api_key=api_key)
    if not served:
        resolved = req_m
    elif not req_m or req_m.lower() == "auto":
        resolved = served[0]
        log(f"[LLM] Auto-selected served model '{resolved}' from endpoint /models list ({served}).")
    elif req_m in served:
        resolved = req_m
    else:
        ci_exact = [m for m in served if m.lower() == req_m.lower()]
        ci_sub = [m for m in served if req_m.lower() in m.lower() or m.lower() in req_m.lower()]
        if len(ci_exact) == 1:
            resolved = ci_exact[0]
            log(f"[LLM] Matched model '{req_m}' -> '{resolved}' (case-insensitive) from endpoint /models.")
        elif len(ci_sub) == 1:
            resolved = ci_sub[0]
            log(f"[LLM] Matched model '{req_m}' -> '{resolved}' from endpoint /models ({served}).")
        elif len(served) == 1:
            resolved = served[0]
            log(f"[LLM] Requested model '{req_m}' not found in endpoint /models; using sole served model '{resolved}'.")
        else:
            log(f"[LLM] WARNING: requested model '{req_m}' not in endpoint /models list: {served}")
            resolved = req_m
    _MODEL_CACHE[cache_key] = resolved
    return resolved


def chat_completion(endpoint, model, api_key, messages, timeout=300):
    global _sampling_accepted
    endpoint = normalize_chat_endpoint(endpoint)
    model = resolve_model(endpoint, model, api_key=api_key)
    if _sampling_accepted:
        try:
            return _chat_completion(endpoint, model, api_key, messages, timeout, _SAMPLING)
        except urllib.error.HTTPError as exc:
            if not _rejects_sampling(exc):
                secrets = secret_values(endpoint=endpoint, api_key=api_key)
                try:
                    detail = exc.read().decode("utf-8", "replace").strip()[:240].replace("\n", " ")
                except Exception:
                    detail = ""
                msg = f"HTTP Error {exc.code}: {exc.reason}" + (f" — {detail}" if detail else "")
                raise LLMClientError(exc.code, mask(msg, secrets)[0]) from None
            _sampling_accepted = False
            log("[LLM] Endpoint rejected temperature/seed; retrying without sampling parameters.")
    try:
        return _chat_completion(endpoint, model, api_key, messages, timeout, {})
    except urllib.error.HTTPError as exc:
        secrets = secret_values(endpoint=endpoint, api_key=api_key)
        try:
            detail = exc.read().decode("utf-8", "replace").strip()[:240].replace("\n", " ")
        except Exception:
            detail = ""
        msg = f"HTTP Error {exc.code}: {exc.reason}" + (f" — {detail}" if detail else "")
        raise LLMClientError(exc.code, mask(msg, secrets)[0]) from None


def _chat_completion(endpoint, model, api_key, messages, timeout, sampling):
    _ensure_text_only(messages)
    parsed = urllib.parse.urlparse(endpoint or "")
    if parsed.scheme not in ("http", "https"):
        raise ValueError("llm_common: endpoint must use http:// or https:// scheme.")
    max_attempts = 1 + len(_RETRY_BACKOFFS)
    last_exc = None
    headers = {"Content-Type": "application/json"}
    if api_key:
        headers["Authorization"] = f"Bearer {api_key}"
    if (parsed.hostname or "").lower() in ("localhost", "127.0.0.1", "::1"):
        opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    else:
        opener = urllib.request.build_opener()

    for attempt in range(max_attempts):
        payload = json.dumps({"model": model, "messages": messages, **sampling}).encode("utf-8")
        req = urllib.request.Request(endpoint, data=payload, headers=headers, method="POST")
        with _Serial(endpoint):
            t0 = time.time()
            try:
                with opener.open(req, timeout=timeout) as resp:
                    raw = resp.read()
                try:
                    body = json.loads(raw)
                except ValueError as exc:
                    snippet = raw[:200].decode("utf-8", "replace").replace("\n", " ")
                    raise LLMBadResponse(
                        mask(f"non-JSON response ({exc}): {snippet}", secret_values(endpoint=endpoint, api_key=api_key))[0]
                    ) from None
                dur = time.time() - t0
                usage = dict(body.get("usage") or {})
                usage["duration_s"] = dur
                raw_text = (body.get("choices") or [{}])[0].get("message", {}).get("content") or ""
                text = strip_think(raw_text)
                return text, usage
            except (socket.timeout, TimeoutError) as exc:
                last_exc = LLMTimeout(f"no response within {timeout}s (attempt {attempt + 1}/{max_attempts})")
                last_exc.__cause__ = exc
            except urllib.error.HTTPError as exc:
                if exc.code in _RETRYABLE_HTTP_CODES:
                    last_exc = exc
                else:
                    raise
            except urllib.error.URLError as exc:
                reason = getattr(exc, "reason", None)
                if isinstance(reason, (socket.timeout, TimeoutError)):
                    last_exc = LLMTimeout(f"no response within {timeout}s (attempt {attempt + 1}/{max_attempts})")
                    last_exc.__cause__ = exc
                elif isinstance(reason, ConnectionRefusedError):
                    last_exc = exc
                else:
                    raise
        if attempt < max_attempts - 1:
            wait = _RETRY_BACKOFFS[attempt]
            secrets = secret_values(endpoint=endpoint, api_key=api_key)
            log(f"[LLM] Retryable error (attempt {attempt + 1}/{max_attempts}): {mask(str(last_exc), secrets)[0]}. Retrying in {wait}s...")
            time.sleep(wait)
    if last_exc is not None:
        raise last_exc
    raise RuntimeError("chat_completion: retry loop exited unexpectedly")


def secret_values(endpoint=None, api_key=None):
    vals = set()
    norm_ep = normalize_chat_endpoint(endpoint) if endpoint else endpoint
    for v in (endpoint, norm_ep, api_key):
        if v and v != "dummy" and len(v) >= 4:
            vals.add(v)
    if endpoint:
        m = re.match(r"^(\w+://([^/]+))", endpoint.strip())
        if m:
            vals.add(m.group(1))
            vals.add(m.group(2))
            host = m.group(2).rsplit("@", 1)[-1]
            host = host[1:].split("]", 1)[0] if host.startswith("[") else host.rsplit(":", 1)[0]
            if len(host) >= 4 and host.lower() not in ("localhost", "http", "https"):
                vals.add(host)
    for v in list(vals):
        for enc in (urllib.parse.quote(v, safe=""), urllib.parse.quote_plus(v)):
            if enc != v and len(enc) >= 4:
                vals.add(enc)
    return sorted(vals, key=len, reverse=True)


def mask(text, secrets):
    n = 0
    for s in secrets:
        if s and s in text:
            n += text.count(s)
            text = text.replace(s, REDACT)
    return text, n


def redact(text, secrets):
    return mask(text, secrets)[0]


_AI_DISCLAIMER = re.compile(
    r"Provider:\s*<span[^>]*ai-summary-disclaimer-provider[^>]*>\s*"
    + re.escape(REDACT) + r"\s*</span>,\s*model:\s*",
    re.IGNORECASE,
)


def drop_masked_provider(text):
    return _AI_DISCLAIMER.subn("Model: ", text)


def scrub_file(path, secrets):
    try:
        with open(path, encoding="utf-8", errors="surrogateescape", newline="") as fh:
            s = fh.read()
    except OSError:
        return 0
    new, n = mask(s, secrets)
    new, n_prov = drop_masked_provider(new)
    if n or n_prov:
        try:
            with open(path, "w", encoding="utf-8", errors="surrogateescape", newline="") as fh:
                fh.write(new)
        except OSError:
            return 0
    return n


def redact_outputs(out_dir, endpoint=None, api_key=None):
    secrets = secret_values(endpoint=endpoint, api_key=api_key)
    if not secrets or not os.path.isdir(out_dir):
        return
    sys.stdout.flush()
    sys.stderr.flush()
    exts = (".html", ".htm", ".json", ".txt", ".tsv", ".csv", ".log", ".yaml", ".yml", ".md", ".rst")
    deferred_logs = []
    files_hit = total = 0
    for root, _dirs, files in os.walk(out_dir):
        for fn in files:
            low = fn.lower()
            if not low.endswith(exts):
                continue
            fp = os.path.join(root, fn)
            if low.endswith(".log") or "log_out" in low:
                deferred_logs.append(fp)
                continue
            n = scrub_file(fp, secrets)
            if n:
                files_hit += 1
                total += n
    if total:
        log(f"[redact] Scrubbed {total} sensitive endpoint/key occurrence(s) across {files_hit} file(s).", file=sys.stdout)
    sys.stdout.flush()
    sys.stderr.flush()
    for fp in deferred_logs:
        scrub_file(fp, secrets)
