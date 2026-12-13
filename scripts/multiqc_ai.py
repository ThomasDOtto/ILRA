#!/usr/bin/env python3
"""
multiqc_ai.py -- run MultiQC and inject AI section summaries for ILRA v2.0
against any OpenAI-compatible /v1/chat/completions endpoint.
"""

import argparse
import html as html_mod
import os
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import llm_common

DEF_ENDPOINT = os.environ.get("LLM_ENDPOINT")
DEF_MODEL = os.environ.get("LLM_MODEL")
DEF_API_KEY = os.environ.get("LLM_API_KEY") or ""
DEF_CONTEXT_WINDOW = int(os.environ.get("LLM_CONTEXT_WINDOW") or "128000")
DEF_PROVIDER = os.environ.get("LLM_PROVIDER", "custom")
DEF_TIMEOUT = int(os.environ.get("LLM_TIMEOUT") or "300")

DEF_SYS_PROMPT = "\n".join([
    "You are an expert in genome assembly finishing, sequencing QC, and bioinformatics.",
    "You are given tabular MultiQC data for one report section (FastQC, fastp, Bowtie2, Kraken2, QUAST, or BUSCO).",
    "Produce 1-2 concise bullet points summarising the key metrics and any quality concerns for assembly polishing or completeness.",
    "If metrics look healthy, state so concisely in one bullet.",
    "Use markdown without headings. Highlight severity with directives like :span[39.2%]{.text-red}, .text-orange, .text-yellow, .text-green.",
    "Highlight sample names with :sample[name]{.text-red} etc. Use 4 spaces to indent nested lists.",
    "Always respond in English.",
])

AI_TIMEOUT_MSG = "ai_insights timeout. Please try again"

MULTIQC_AI_DEADLINE = """
import sys, time, requests
budget = float(sys.argv.pop(1))
_post = requests.post
_deadline = []
def post(*args, **kwargs):
    if not _deadline:
        _deadline.append(time.monotonic() + budget)
    left = _deadline[0] - time.monotonic()
    if left <= 0:
        raise requests.exceptions.Timeout("AI summary time limit of %d s reached" % budget)
    kwargs["timeout"] = min(left, kwargs.get("timeout") or left)
    return _post(*args, **kwargs)
requests.post = post
sys.argv[0] = "multiqc"
from multiqc.__main__ import run_multiqc
sys.exit(run_multiqc())
"""


def run_multiqc(cfg, analysis_dir, out_dir, builtin):
    os.makedirs(out_dir, exist_ok=True)
    tmp = os.path.join(out_dir, ".multiqc_tmp")
    os.makedirs(tmp, exist_ok=True)
    env = dict(os.environ, TMPDIR=tmp)
    cmd = [
        "multiqc", "--outdir", out_dir, "-f", analysis_dir,
        "--ignore", "sphinx_report*", "--ignore", "all_logs*", "--ignore", "tmp_dir*",
    ]
    if builtin:
        cmd = [sys.executable, "-c", MULTIQC_AI_DEADLINE, str(cfg.timeout)] + cmd[1:]
        # MultiQC's OpenAI client requires OPENAI_API_KEY env var to be non-empty even for local keyless endpoints.
        env["OPENAI_API_KEY"] = cfg.api_key if cfg.api_key else "local-endpoint"
        summary_flag = "--ai-summary-full" if cfg.ai_summary == "full" else "--ai-summary"
        cmd += [summary_flag, "--ai-provider", cfg.provider, "--ai-model", cfg.model]
        if cfg.provider == "custom":
            cmd += ["--ai-custom-endpoint", cfg.endpoint, "--ai-custom-context-window", str(cfg.context_window)]
    secrets = llm_common.secret_values(endpoint=cfg.endpoint, api_key=cfg.api_key)
    print("[MultiQC]", llm_common.mask(" ".join(cmd), secrets)[0], flush=True)
    proc = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    child_out = proc.stdout.decode("utf-8", "replace") if proc.stdout else ""
    if child_out:
        print(llm_common.mask(child_out, secrets)[0], end="" if child_out.endswith("\n") else "\n", flush=True)
    if proc.returncode != 0:
        raise subprocess.CalledProcessError(proc.returncode, ["multiqc"])


def ask_llm(cfg, section_id, data):
    data = llm_common.cap_text(data, cfg.context_window)
    messages = [
        {"role": "system", "content": cfg.sys_prompt},
        {"role": "user", "content": f"Section: {section_id}\n\nData:\n{data}"},
    ]
    try:
        text, usage = llm_common.chat_completion(
            cfg.endpoint, cfg.model, cfg.api_key, messages, timeout=cfg.timeout
        )
    except (llm_common.LLMTimeout, llm_common.LLMClientError):
        raise
    except Exception as exc:
        secrets = llm_common.secret_values(endpoint=cfg.endpoint, api_key=cfg.api_key)
        print(f"[AI] error on {section_id}: {llm_common.mask(str(exc), secrets)[0]}", flush=True)
        return "", {}
    return (text or "").strip(), usage


def ai_footer(cfg, usage, data_filename=None):
    secs = float(usage.get("duration_s", 0.0) or 0.0)
    toks = llm_common.answer_tokens(usage)
    tps = (toks / secs) if secs > 0 else 0.0
    stamp = time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime())
    table_str = f" — Table parsed: {html_mod.escape(os.path.basename(data_filename))}" if data_filename else ""
    return (
        f'<div class="text-muted" style="font-size:.85em;margin-top:8px;border-top:1px solid #eee;padding-top:4px;">'
        f"\U0001f916 AI summary — Automatic interpretation by an LLM; MUST always verify against the data — "
        f"Generated by {html_mod.escape(cfg.model)} on {stamp}, {tps:.0f} TPS, {secs:.0f} seconds{table_str}</div>"
    )


def timeout_box():
    return f'<div class="text-muted" style="font-size:.9em;padding:6px 0;">\U0001f916 {AI_TIMEOUT_MSG}</div>'


def style_directives(txt):
    txt = re.sub(r"\*\*(.*?)\*\*", r"<strong>\1</strong>", txt)
    txt = re.sub(r"__(.*?)__", r"<strong>\1</strong>", txt)
    txt = re.sub(r"(?<!\*)\*(?!\*)(.*?)(?<!\*)\*(?!\*)", r"<em>\1</em>", txt)
    txt = re.sub(r"`([^`]+)`", r"<code>\1</code>", txt)
    for sev in ("red", "orange", "yellow", "green"):
        txt = re.sub(rf":span\[([^\]]*)\]\{{\.text-{sev}\}}", rf'<span class="text-{sev}">\1</span>', txt)
        txt = re.sub(
            rf":sample\[([^\]]*)\]\{{\.text-{sev}\}}",
            rf'<span class="text-{sev}" style="font-weight:600;font-style:italic;">\1</span>',
            txt,
        )
    txt = re.sub(r":span\[([^\]]*)\]\{[^}]*\}", r"\1", txt)
    txt = re.sub(r":sample\[([^\]]*)\]\{[^}]*\}", r'<span style="font-weight:600;font-style:italic;">\1</span>', txt)
    return txt


def md_to_html(txt):
    esc = style_directives(html_mod.escape(txt, quote=False))
    out, depth = [], 0
    for line in esc.split("\n"):
        indent = len(line) - len(line.lstrip())
        t = line.strip()
        m = re.match(r"[-*] (.*)", t)
        if m:
            target = indent // 4 + 1
            while depth < target:
                out.append("<ul>")
                depth += 1
            while depth > target:
                out.append("</ul>")
                depth -= 1
            out.append(f"<li>{m.group(1)}</li>")
        elif t:
            while depth > 0:
                out.append("</ul>")
                depth -= 1
            out.append(f"<p>{t}</p>")
    while depth > 0:
        out.append("</ul>")
        depth -= 1
    return "\n".join(out)


def discover_sections(html):
    ids = set(re.findall(r'id="mqc-section-wrapper-([^"]+)"', html))
    ids |= set(re.findall(r'id="([^"]+)_ai_summary_response"', html))
    return ids


def data_file_for_section(data_dir, sec_id):
    if sec_id == "general_stats_table":
        p = os.path.join(data_dir, "multiqc_general_stats.txt")
        return p if os.path.isfile(p) else None
    if sec_id == "quast-stats":
        for qf in ("quast_table.txt", "multiqc_quast.txt"):
            p = os.path.join(data_dir, qf)
            if os.path.isfile(p):
                return p
    try:
        files = [f for f in os.listdir(data_dir) if f.lower().endswith(".txt")]
    except OSError:
        return None

    def first_match(patterns):
        for pat in patterns:
            rx = re.compile(pat + r"$", re.IGNORECASE)
            hits = sorted(f for f in files if rx.match(f))
            if hits:
                return os.path.join(data_dir, hits[0])
        return None

    variants = set()
    for base in (sec_id, sec_id.replace("-", "_"), sec_id.replace("_", "-")):
        variants.add(base)
        variants.add(base[:-1] if base.endswith("s") else base + "s")
    precise = []
    for v in sorted(variants):
        e = re.escape(v)
        precise += [rf"{e}[-_]plot.*\.txt", rf"{e}[-_]table\.txt", rf"{e}.*-heatmap\.txt", rf"{e}\.txt"]
    hit = first_match(precise)
    if hit:
        return hit

    key_descriptors = ("length", "duplication", "adapter", "overrepresented", "gc", "quality", "counts", "status")
    sec_low = sec_id.lower()
    sec_has_n = ("n_content" in sec_low or "per_base_n" in sec_low)

    skip = (
        "multiqc_citations",
        "multiqc_sources",
        "multiqc_software_versions",
        "multiqc_data_sources",
        "section_mappings",
        "section_prompts",
        "llms-full",
        "multiqc_general_stats",
    )
    toks = [t for t in re.split(r"[-_]", sec_low) if t and t != "section" and not t.isdigit()]
    module = toks[0] if toks else ""
    if not toks or module == "multiqc":
        return None

    need = 2 if len(toks) >= 2 else 1
    best = None
    for f in files:
        low = f.lower()
        if module not in low or low.rsplit(".", 1)[0] in skip:
            continue
        if ("n_content" in low) != sec_has_n:
            continue
        if any((kd in sec_low) != (kd in low) for kd in key_descriptors):
            continue
        n = sum(1 for t in toks if t in low)
        if n < need:
            continue
        if re.search(r"(plot|heatmap)", low):
            kind = 3
        elif "table" in low:
            kind = 2
        elif low.startswith("multiqc_" + module):
            kind = 1
        else:
            kind = 0
        key = (n, kind, -len(low))
        if best is None or key > best[0]:
            best = (key, f)
    return os.path.join(data_dir, best[1]) if best else None


def inject(html, sec_id, summary_html):
    empty = rf'<div class="ai-summary-response" id="{re.escape(sec_id)}_ai_summary_response"[^>]*></div>'
    if re.search(empty, html):
        html = re.sub(
            empty,
            f'<div class="ai-summary-response" id="{html_mod.escape(sec_id, quote=True)}_ai_summary_response">{summary_html}</div>',
            html,
            count=1,
        )
        html = re.sub(
            rf'(id="{re.escape(sec_id)}_ai_summary_wrapper"[^>]*style=")display:\s*none;',
            r"\1display: block;",
            html,
            count=1,
        )
        return html, True
    wrap = rf'(<div [^>]*id="mqc-section-wrapper-{re.escape(sec_id)}"[^>]*>)'
    if re.search(wrap, html):
        block = (
            f'\\1\n<div class="ai-summary-response" style="margin:10px 0;padding:8px 12px;'
            f'border-left:3px solid #4a90d9;background:#f5f9fd;">{summary_html}</div>'
        )
        return re.sub(wrap, block, html, count=1), True
    return html, False


def per_section(cfg, out_dir):
    html_path = os.path.join(out_dir, "multiqc_report.html")
    data_dir = os.path.join(out_dir, "multiqc_data")
    if not os.path.isfile(html_path):
        return
    with open(html_path, encoding="utf-8", errors="surrogateescape", newline="") as fh:
        html = fh.read()
    sev_css = (
        '<style id="ilra-ai-sev">.text-red{color:#b91c1c;font-weight:600}'
        '.text-orange{color:#c2410c;font-weight:600}'
        '.text-yellow{color:#854d0e;font-weight:600}'
        '.text-green{color:#15803d;font-weight:600}</style>'
    )
    if 'id="ilra-ai-sev"' not in html and "</head>" in html:
        html = html.replace("</head>", sev_css + "\n</head>", 1)
    sec_ids = discover_sections(html)
    if os.path.isdir(data_dir):
        mappings_log = ["Section ID -> Matched Data File Mappings:", "=" * 60]
        for sec_id in sorted(sec_ids):
            f = data_file_for_section(data_dir, sec_id)
            status = os.path.basename(f) if f else "SKIPPED (no matching data file)"
            mappings_log.append(f"  - {sec_id:<45} -> {status}")
        try:
            with open(os.path.join(data_dir, "section_mappings.txt"), "w", encoding="utf-8") as mfh:
                mfh.write("\n".join(mappings_log) + "\n")
        except OSError:
            pass
    timed_out = False
    for sec_id in sorted(sec_ids):
        f = data_file_for_section(data_dir, sec_id)
        if not f:
            continue
        if timed_out:
            html, _ = inject(html, sec_id, timeout_box())
            continue
        data = open(f, encoding="utf-8", errors="replace").read()
        try:
            text, usage = ask_llm(cfg, sec_id, data)
        except llm_common.LLMTimeout:
            timed_out = True
            html, _ = inject(html, sec_id, timeout_box())
            continue
        except llm_common.LLMClientError as exc:
            secrets = llm_common.secret_values(endpoint=cfg.endpoint, api_key=cfg.api_key)
            print(f"[AI] permanent client error on {sec_id} ({llm_common.mask(str(exc), secrets)[0]}); aborting remaining MultiQC sections.", flush=True)
            break
        if not text or llm_common.is_degraded(text):
            continue
        html, _ = inject(html, sec_id, md_to_html(text) + "\n" + ai_footer(cfg, usage, data_filename=f))
    with open(html_path, "w", encoding="utf-8", errors="surrogateescape", newline="") as fh:
        fh.write(html)


class Config:
    def __init__(self, a):
        self.endpoint = a.llm_endpoint
        self.model = a.llm_model
        self.api_key = a.llm_api_key
        self.context_window = a.llm_context_window
        self.provider = a.ai_provider
        self.timeout = a.llm_timeout
        self.ai_summary = a.ai_summary
        self.sys_prompt = a.sys_prompt


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pos_analysis_dir", nargs="?", default=None)
    ap.add_argument("--analysis-dir", default=None)
    ap.add_argument("-o", "--out-dir", default="multiqc")
    ap.add_argument("-f", "--force", action="store_true")
    ap.add_argument("--builtin", action="store_true")
    ap.add_argument("--per-section", action="store_true")
    ap.add_argument("--skip-multiqc", action="store_true")
    ap.add_argument("--llm-endpoint", default=DEF_ENDPOINT)
    ap.add_argument("--llm-model", default=DEF_MODEL)
    ap.add_argument("--llm-api-key", default=DEF_API_KEY)
    ap.add_argument("--llm-context-window", type=int, default=DEF_CONTEXT_WINDOW)
    ap.add_argument("--llm-timeout", type=int, default=DEF_TIMEOUT)
    ap.add_argument("--ai-provider", default=DEF_PROVIDER)
    ap.add_argument("--ai-summary", choices=("full", "short"), default="full")
    ap.add_argument("--sys-prompt", default=DEF_SYS_PROMPT)
    a = ap.parse_args()

    analysis_dir = a.analysis_dir or a.pos_analysis_dir or "."
    ai_mode = a.builtin or a.per_section
    if ai_mode and a.ai_provider == "custom" and not a.llm_endpoint:
        ap.error("AI mode with custom provider requires LLM_ENDPOINT.")
    if ai_mode and a.llm_endpoint:
        a.llm_model = llm_common.resolve_model(a.llm_endpoint, a.llm_model, api_key=a.llm_api_key)
    if ai_mode and not a.llm_model:
        ap.error("AI mode requires LLM_MODEL (or an endpoint exposing /v1/models).")

    cfg = Config(a)
    if not a.skip_multiqc:
        try:
            run_multiqc(cfg, analysis_dir, a.out_dir, a.builtin)
        except BaseException:
            if ai_mode:
                llm_common.redact_outputs(a.out_dir, endpoint=cfg.endpoint, api_key=cfg.api_key)
            raise
    if ai_mode:
        llm_common.redact_outputs(a.out_dir, endpoint=cfg.endpoint, api_key=cfg.api_key)
    if a.per_section:
        per_section(cfg, a.out_dir)
        llm_common.redact_outputs(a.out_dir, endpoint=cfg.endpoint, api_key=cfg.api_key)


if __name__ == "__main__":
    main()
