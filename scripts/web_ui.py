"""
Web UI for circRNA pipeline — tool and DE method selection.

Usage:
    cd ~/circRNA_agent
    conda activate ciriquant
    python scripts/web_ui.py          # opens on http://localhost:5000
    python scripts/web_ui.py --port 8080 --host 0.0.0.0
"""

from __future__ import annotations

import argparse
import copy
import html
import json
import math
import os
import random
import re
import secrets
import smtplib
import sqlite3
import string
import subprocess
import threading
import time
import urllib.request
from datetime import datetime, timedelta
from email.mime.multipart import MIMEMultipart
from email.mime.text import MIMEText
from functools import wraps
from pathlib import Path
from typing import Optional

import yaml
import csv
import io
import sys as _sys
_sys.path.insert(0, str(Path(__file__).parent))

from utils import disk_gb_resource, is_legacy_biomarker_generation
import validate_config
import report_cache

from flask import (Flask, abort, jsonify, redirect, render_template,
                   request, session, url_for)
from flask_wtf.csrf import CSRFProtect
from werkzeug.middleware.proxy_fix import ProxyFix
from werkzeug.security import check_password_hash

BASE_DIR = Path(__file__).parent.parent
CONFIG_PATH = BASE_DIR / "config.yaml"
LOG_PATH = BASE_DIR / "logs" / "pipeline_run.log"
REGISTRY_PATH = BASE_DIR / "jobs" / "registry.json"
QUEUE_DB = BASE_DIR / "jobs" / "queue.db"
SECRET_KEY_FILE = BASE_DIR / "jobs" / "secret_key.txt"
SESSION_DAYS = 7          # session lifetime
TOKEN_MINUTES = 30        # magic link expiry

# Email whitelist gate: CLAUDE.md has long documented this as reading
# PIPELINE_ALLOWED_EMAILS, but no code anywhere in this file ever checked it --
# the login flow accepted and emailed a magic link to ANY address. Until this
# platform has the scale gate / rate limiting from item 13, this whitelist is
# the only thing standing between a public accession-triggered Snakemake run
# and anyone who finds the subdomain in a CT log. Empty means "deny everyone"
# (fail closed), not "allow everyone" -- the previous unwritten behavior was
# effectively "allow everyone," which is the bug this fixes.
ALLOWED_EMAILS = {
    e.strip().lower() for e in os.environ.get("PIPELINE_ALLOWED_EMAILS", "").split(",") if e.strip()
}

# Reviewer accounts for manuscript review: username:werkzeug_hash pairs (hashes,
# never plaintext). A reviewer logs in with username+password, no email link.
REVIEWER_ACCOUNTS = {}
for _pair in os.environ.get("PIPELINE_REVIEWER_ACCOUNTS", "").split(","):
    _pair = _pair.strip()
    if ":" in _pair:
        _u, _h = _pair.split(":", 1)
        if _u.strip() and _h.strip():
            REVIEWER_ACCOUNTS[_u.strip().lower()] = _h.strip()


def _get_secret_key() -> str:
    SECRET_KEY_FILE.parent.mkdir(parents=True, exist_ok=True)
    if SECRET_KEY_FILE.exists():
        return SECRET_KEY_FILE.read_text().strip()
    key = secrets.token_hex(32)
    SECRET_KEY_FILE.write_text(key)
    SECRET_KEY_FILE.chmod(0o600)  # owner read/write only
    return key


app = Flask(__name__, template_folder="templates")
app.secret_key = _get_secret_key()
app.config["TEMPLATES_AUTO_RELOAD"] = True
app.config["SESSION_COOKIE_HTTPONLY"] = True   # JS cannot read session cookie
app.config["SESSION_COOKIE_SAMESITE"] = "Lax"   # Allow cross-site GET (email magic link clicks)
app.config["SESSION_COOKIE_SECURE"] = True      # Cookie only sent over HTTPS -- the real
    # deployment is always behind nginx+TLS (circdex.cgm.ntu.edu.tw); ProxyFix (x_proto=1,
    # configured below) makes Flask see the client-facing https:// scheme correctly through
    # that proxy. KNOWN SIDE EFFECT, verified 2026-10-19: breaks session persistence for
    # anyone accessing the app directly over plain HTTP (e.g. via the server's internal address,
    # which CLAUDE.md documents as a normal access path) -- the browser will not store or
    # send a Secure-flagged cookie over an insecure connection, so login still "succeeds"
    # (redirects normally) but the session never sticks, bouncing back to /login on the next
    # request. This was requested with that trade-off explicitly flagged for review, not
    # silently decided here -- if the direct-IP:5000 path still needs to work, this needs
    # a different approach (e.g. serve it over HTTPS too, or accept cookie-less direct access).
app.config["MAX_CONTENT_LENGTH"] = 25 * 1024 * 1024  # reject larger uploads (HTTP 413)
app.config["WTF_CSRF_TIME_LIMIT"] = 86400       # 24h; long sessions shouldn't expire mid-work
# Trust X-Forwarded-Proto from reverse proxies (ngrok / Cloudflare Tunnel)
# so request.url_root uses https:// and cookies are scheme-correct
app.wsgi_app = ProxyFix(app.wsgi_app, x_proto=1, x_host=1)

csrf = CSRFProtect(app)


@app.after_request
def _set_security_headers(resp):
    """Defense-in-depth response headers for every route.

    CSP is deliberately report-compatible: the interactive report loads
    Plotly from https://cdn.plot.ly and uses inline <script>/<style> blocks,
    so 'unsafe-inline' is required for script-src/style-src here (removing it
    would need the report's inline JS/CSS refactored out first). The
    stored-XSS vector -- user-supplied sample condition labels interpolated
    into report HTML -- is closed at the source by _validate_condition() plus
    output-escaping in generate_report.py, so CSP's remaining role is the
    hardening it still provides with 'unsafe-inline' present: no external
    script origin other than cdn.plot.ly, object-src none, and locked-down
    base-uri / form-action / frame-ancestors.  setdefault() so a route that
    sets its own value is never clobbered.  HSTS is intentionally NOT set
    here -- it belongs at the TLS-terminating proxy (nginx, circdex...),
    and setting it from the app would also tag plain-HTTP direct-IP access.
    """
    resp.headers.setdefault("X-Content-Type-Options", "nosniff")
    resp.headers.setdefault("X-Frame-Options", "SAMEORIGIN")
    resp.headers.setdefault("Referrer-Policy", "same-origin")
    resp.headers.setdefault(
        "Content-Security-Policy",
        "default-src 'self'; "
        "script-src 'self' 'unsafe-inline' https://cdn.plot.ly; "
        "style-src 'self' 'unsafe-inline'; "
        "img-src 'self' data: blob:; "
        "font-src 'self' data:; "
        # the report fetches binding-site sequences from the UCSC REST API
        "connect-src 'self' https://api.genome.ucsc.edu; "
        # the report embeds MultiQC as a data: URL iframe
        "frame-src 'self' data:; "
        "object-src 'none'; "
        "base-uri 'self'; "
        "form-action 'self'; "
        "frame-ancestors 'self'",
    )
    return resp


def _mask_email(email: str) -> str:
    """Partially obscure an email for display (e.g. queue table) — keep the
    first 2 chars of the local part + the domain, mask the rest."""
    if not email or "@" not in email:
        return email or ""
    local, domain = email.split("@", 1)
    visible = local[:2]
    return f"{visible}{'*' * max(3, len(local) - len(visible))}@{domain}"


app.jinja_env.filters["mask_email"] = _mask_email


# ── Job registry ──────────────────────────────────────────────────────────────

# job_id has its own shape (project id + "-" + 4-char suffix), so it needs its
# own regex rather than reusing PROJECT_ID_RE (which would false-reject a
# 40-char project id once "-XXXX" is appended).
JOB_ID_RE = re.compile(r'^[A-Za-z0-9][A-Za-z0-9_-]{0,39}-[A-Za-z0-9]{4}$')


def generate_job_id(gse_id: str) -> str:
    suffix = "".join(random.choices(string.ascii_uppercase + string.digits, k=4))
    job_id = f"{gse_id}-{suffix}"
    # gse_id is expected to already be _validate_project_id()-clean at every
    # call site; this asserts that invariant rather than re-validating
    # external input (there is none here -- job_id is produced by this
    # process, not supplied by a caller).
    assert JOB_ID_RE.match(job_id), f"generate_job_id produced an invalid id: {job_id!r}"
    return job_id


def load_registry() -> dict:
    if not REGISTRY_PATH.exists():
        return {}
    try:
        return json.loads(REGISTRY_PATH.read_text())
    except (json.JSONDecodeError, OSError):
        return {}


def save_registry(registry: dict) -> None:
    REGISTRY_PATH.parent.mkdir(parents=True, exist_ok=True)
    REGISTRY_PATH.write_text(json.dumps(registry, ensure_ascii=False, indent=2))


def register_job(job_id: str, gse_id: str, log_path: Path, cores: int) -> None:
    registry = load_registry()
    registry[job_id] = {
        "job_id":     job_id,
        "gse_id":     gse_id,
        "start_time": datetime.now().strftime("%Y-%m-%d %H:%M"),
        "log":        str(log_path.relative_to(BASE_DIR)),
        "cores":      cores,
    }
    save_registry(registry)


def job_log_path(job_id: str) -> Path:
    # Structural choke point, not just a current-call-sites check: today every
    # caller passes a job_id fresh out of generate_job_id(), but this function
    # is where the path gets built, so it is validated here too -- the same
    # reasoning as _project_config_path()/_project_meta_dir().
    if not JOB_ID_RE.match(job_id or ""):
        abort(400, description=f"invalid job id: {job_id!r}")
    return BASE_DIR / "logs" / f"pipeline_{job_id}.log"


# ── Job Queue (SQLite FIFO) ───────────────────────────────────────────────────

def _qdb() -> sqlite3.Connection:
    conn = sqlite3.connect(str(QUEUE_DB), check_same_thread=False)
    conn.row_factory = sqlite3.Row
    return conn


def init_queue_db() -> None:
    QUEUE_DB.parent.mkdir(parents=True, exist_ok=True)
    with _qdb() as conn:
        conn.execute("""
            CREATE TABLE IF NOT EXISTS jobs (
                id           TEXT PRIMARY KEY,
                gse_id       TEXT NOT NULL,
                user_email   TEXT DEFAULT '',
                submitted_at TEXT NOT NULL,
                status       TEXT DEFAULT 'pending',
                started_at   TEXT,
                completed_at TEXT,
                cores        INTEGER DEFAULT 8,
                command      TEXT,
                log_path     TEXT,
                error_msg    TEXT DEFAULT ''
            )
        """)
        conn.execute("""
            CREATE TABLE IF NOT EXISTS auth_tokens (
                token      TEXT PRIMARY KEY,
                email      TEXT NOT NULL,
                created_at TEXT NOT NULL,
                expires_at TEXT NOT NULL,
                used       INTEGER DEFAULT 0
            )
        """)
        conn.execute("""
            CREATE TABLE IF NOT EXISTS login_log (
                id         INTEGER PRIMARY KEY AUTOINCREMENT,
                email      TEXT NOT NULL,
                action     TEXT NOT NULL,
                ts         TEXT NOT NULL,
                ip         TEXT DEFAULT ''
            )
        """)


def queue_add(job_id: str, gse_id: str, command: list,
              log_path: str, cores: int, user_email: str = "") -> None:
    with _qdb() as conn:
        conn.execute(
            "INSERT INTO jobs (id, gse_id, user_email, submitted_at, command, log_path, cores) "
            "VALUES (?, ?, ?, ?, ?, ?, ?)",
            (job_id, gse_id, user_email,
             datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
             json.dumps(command), log_path, cores)
        )


def queue_list() -> list:
    with _qdb() as conn:
        rows = conn.execute(
            "SELECT * FROM jobs ORDER BY submitted_at ASC"
        ).fetchall()
    return [dict(r) for r in rows]


def queue_next_pending() -> Optional[dict]:
    with _qdb() as conn:
        row = conn.execute(
            "SELECT * FROM jobs WHERE status='pending' ORDER BY submitted_at ASC LIMIT 1"
        ).fetchone()
    return dict(row) if row else None


def queue_set_status(job_id: str, status: str, **extra) -> None:
    now_str = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    cols: dict = {"status": status}
    if status == "running":
        cols["started_at"] = now_str
    elif status in ("completed", "failed"):
        cols["completed_at"] = now_str
    cols.update(extra)
    set_clause = ", ".join(f"{k}=?" for k in cols)
    with _qdb() as conn:
        conn.execute(
            f"UPDATE jobs SET {set_clause} WHERE id=?",
            list(cols.values()) + [job_id]
        )


def queue_get(job_id: str) -> Optional[dict]:
    with _qdb() as conn:
        row = conn.execute("SELECT * FROM jobs WHERE id=?", (job_id,)).fetchone()
    return dict(row) if row else None


def queue_position(job_id: str) -> int:
    """1-based position among pending jobs; 0 if not pending."""
    with _qdb() as conn:
        row = conn.execute("SELECT status, submitted_at FROM jobs WHERE id=?", (job_id,)).fetchone()
        if not row or row["status"] != "pending":
            return 0
        pos = conn.execute(
            "SELECT COUNT(*) FROM jobs "
            "WHERE status='pending' AND submitted_at <= ?",
            (row["submitted_at"],)
        ).fetchone()[0]
    return pos


# ── Auth (magic link) ────────────────────────────────────────────────────────

def auth_create_token(email: str) -> str:
    token = secrets.token_urlsafe(32)
    now = datetime.now()
    expires = (now + timedelta(minutes=TOKEN_MINUTES)).strftime("%Y-%m-%d %H:%M:%S")
    with _qdb() as conn:
        conn.execute(
            "INSERT INTO auth_tokens (token, email, created_at, expires_at) VALUES (?,?,?,?)",
            (token, email, now.strftime("%Y-%m-%d %H:%M:%S"), expires)
        )
    return token


def auth_validate_token(token: str) -> Optional[str]:
    """Return email if token valid; mark used. Return None on failure."""
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    with _qdb() as conn:
        row = conn.execute(
            "SELECT email, expires_at, used FROM auth_tokens WHERE token=?", (token,)
        ).fetchone()
        if not row or row["used"] or row["expires_at"] < now:
            return None
        conn.execute("UPDATE auth_tokens SET used=1 WHERE token=?", (token,))
        return row["email"]


def auth_log(email: str, action: str, ip: str = "") -> None:
    with _qdb() as conn:
        conn.execute(
            "INSERT INTO login_log (email, action, ts, ip) VALUES (?,?,?,?)",
            (email, action, datetime.now().strftime("%Y-%m-%d %H:%M:%S"), ip)
        )


def _send_html_email(to_email: str, subject: str, html_body: str,
                     log_tag: str = "Email") -> bool:
    """Shared email sender: Resend API → SMTP → Gmail → console fallback."""
    # 1. Resend API
    api_key = os.environ.get("RESEND_API_KEY", "")
    if api_key:
        try:
            import urllib.request
            payload = json.dumps({
                "from": os.environ.get("RESEND_FROM", "onboarding@resend.dev"),
                "to": [to_email],
                "subject": subject,
                "html": html_body,
            }).encode()
            req = urllib.request.Request(
                "https://api.resend.com/emails",
                data=payload,
                headers={"Authorization": f"Bearer {api_key}",
                         "Content-Type": "application/json"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=10) as r:
                if r.status < 300:
                    print(f"[{log_tag}] Resend sent to {to_email}", flush=True)
                    return True
        except Exception as e:
            print(f"[{log_tag}] Resend failed: {e}", flush=True)

    # 2. SMTP（自訂 SMTP_HOST）
    smtp_host = os.environ.get("SMTP_HOST", "")
    if smtp_host:
        try:
            smtp_port = int(os.environ.get("SMTP_PORT", 587))
            smtp_user = os.environ.get("SMTP_USER", "")
            smtp_pass = os.environ.get("SMTP_PASS", "")
            from_addr = os.environ.get("SMTP_FROM", smtp_user or "noreply@localhost")
            msg = MIMEMultipart("alternative")
            msg["Subject"] = subject
            msg["From"]    = from_addr
            msg["To"]      = to_email
            msg.attach(MIMEText(html_body, "html"))
            with smtplib.SMTP(smtp_host, smtp_port, timeout=10) as s:
                s.ehlo()
                if smtp_port == 587:
                    s.starttls()
                if smtp_user:
                    s.login(smtp_user, smtp_pass)
                s.sendmail(from_addr, to_email, msg.as_string())
            print(f"[{log_tag}] SMTP sent to {to_email}", flush=True)
            return True
        except Exception as e:
            print(f"[{log_tag}] SMTP failed: {e}", flush=True)

    # 3. Gmail fallback（複用 notify.py 的 NOTIFY_EMAIL_FROM / NOTIFY_EMAIL_PASS）
    gmail_user = os.environ.get("NOTIFY_EMAIL_FROM", "")
    gmail_pass = os.environ.get("NOTIFY_EMAIL_PASS", "")
    if gmail_user and gmail_pass:
        try:
            msg = MIMEMultipart("alternative")
            msg["Subject"] = subject
            msg["From"]    = gmail_user
            msg["To"]      = to_email
            msg.attach(MIMEText(html_body, "html"))
            with smtplib.SMTP("smtp.gmail.com", 587, timeout=15) as s:
                s.ehlo()
                s.starttls()
                s.login(gmail_user, gmail_pass)
                s.sendmail(gmail_user, to_email, msg.as_string())
            print(f"[{log_tag}] Gmail sent to {to_email}", flush=True)
            return True
        except Exception as e:
            print(f"[{log_tag}] Gmail failed: {e}", flush=True)

    # 4. Console fallback (dev / no mail configured)
    print(f"\n{'='*60}", flush=True)
    print(f"[{log_tag}] To: {to_email} | Subject: {subject}", flush=True)
    print(f"{'='*60}\n", flush=True)
    return True  # always "succeeds" in dev mode


_CD_EMAIL_HEADER = """
<div style="background:#0F2137;padding:20px 28px 16px;border-radius:8px 8px 0 0;font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif">
  <div style="display:inline-block">
    <span style="font-size:30px;font-weight:300;color:rgba(255,255,255,.85);letter-spacing:-.5px">Circ</span><span
          style="font-size:30px;font-weight:800;letter-spacing:.07em;color:#00B4C6">DEX</span>
  </div>
  <div style="font-size:14px;color:rgba(255,255,255,.55);margin-top:4px">
    From reads to circRNA biomarkers
  </div>
  <div style="margin-top:8px">
    <span style="display:inline-block;font-size:10px;font-weight:700;letter-spacing:.05em;text-transform:uppercase;color:#00B4C6;background:rgba(0,180,198,.15);border:1px solid rgba(0,180,198,.35);border-radius:4px;padding:3px 8px;margin-right:5px">Dual-tool consensus</span><span
          style="display:inline-block;font-size:10px;font-weight:700;letter-spacing:.05em;text-transform:uppercase;color:#00B4C6;background:rgba(0,180,198,.15);border:1px solid rgba(0,180,198,.35);border-radius:4px;padding:3px 8px;margin-right:5px">Differential expression</span><span
          style="display:inline-block;font-size:10px;font-weight:700;letter-spacing:.05em;text-transform:uppercase;color:#00B4C6;background:rgba(0,180,198,.15);border:1px solid rgba(0,180,198,.35);border-radius:4px;padding:3px 8px">6D biomarker ranking</span>
  </div>
</div>
<div style="height:1px;background:linear-gradient(90deg,transparent,#00B4C6,transparent);opacity:.5;margin-bottom:20px"></div>
"""


def send_magic_link(to_email: str, link: str, lang: str = "en") -> bool:
    """Send magic link email."""
    if lang == "en":
        subject = "CircDEX – Login Link"
        html_body = f"""
{_CD_EMAIL_HEADER}
<div style="font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;padding:0 4px 24px">
<p>Hello,</p>
<p>Click the link below to sign in to CircDEX (valid for {TOKEN_MINUTES} minutes):</p>
<p><a href="{link}" style="font-size:15px;font-weight:bold;color:#2563eb;">{link}</a></p>
<p style="color:#94a3b8;font-size:12px;margin-top:20px">If you did not request this, please ignore this email.</p>
</div>
"""
    else:
        subject = "CircDEX – Login Link"
        html_body = f"""
{_CD_EMAIL_HEADER}
<div style="font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;padding:0 4px 24px">
<p>Hello,</p>
<p>Click the link below to sign in to CircDEX (valid for {TOKEN_MINUTES} minutes):</p>
<p><a href="{link}" style="font-size:15px;font-weight:bold;color:#2563eb;">{link}</a></p>
<p style="color:#94a3b8;font-size:12px;margin-top:20px">If you did not request this, please ignore this email.</p>
</div>
"""
    return _send_html_email(to_email, subject, html_body, log_tag="Auth")


def send_job_queued_email(to_email: str, gse_id: str, job_id: str,
                          queue_pos: int, status_url: str) -> bool:
    """Send pipeline queued notification with a direct link to the status page."""
    pos_text = (f"Queue position: #{queue_pos}" if queue_pos > 1
                else "Starting soon (no queue)")
    subject = f"[CircDEX] {gse_id} added to job queue"
    html_body = f"""
<div style="font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;
            max-width:560px;margin:0 auto;border-radius:8px;overflow:hidden;
            border:1px solid #e2e8f0;">
{_CD_EMAIL_HEADER}
<div style="padding:4px 24px 24px">
  <p style="color:#374151;margin-bottom:16px">Your analysis job has been added to the queue.</p>
  <table style="border-collapse:collapse;width:100%;background:#fff;
                border-radius:6px;overflow:hidden;border:1px solid #e5e7eb;">
    <tr style="background:#eff6ff;">
      <td style="padding:10px 14px;font-weight:bold;color:#1e40af;width:110px;font-size:13px">Dataset</td>
      <td style="padding:10px 14px;font-size:15px;font-weight:bold">{gse_id}</td>
    </tr>
    <tr>
      <td style="padding:10px 14px;font-weight:bold;color:#374151;font-size:13px">Job ID</td>
      <td style="padding:10px 14px;font-family:monospace;font-size:13px;color:#6b7280">{job_id}</td>
    </tr>
    <tr style="background:#f9fafb;">
      <td style="padding:10px 14px;font-weight:bold;color:#374151;font-size:13px">Queue Status</td>
      <td style="padding:10px 14px;color:#059669;font-size:13px">{pos_text}</td>
    </tr>
  </table>
  <p style="margin:20px 0 4px">
    <a href="{status_url}"
       style="display:inline-block;background:#0F2137;color:#fff;
              padding:11px 26px;border-radius:6px;text-decoration:none;
              font-weight:bold;font-size:14px;border:1px solid #00B4C6;">
      &#128202; View Progress
    </a>
  </p>
  <p style="color:#94a3b8;font-size:11px;margin-top:20px;border-top:1px solid #e5e7eb;padding-top:12px">
    Sent automatically by CircDEX · Click the button above to track pipeline progress.
  </p>
</div>
</div>
"""
    return _send_html_email(to_email, subject, html_body, log_tag="Queue")


def _notify_queued(user_email: str, gse_id: str, job_id: str) -> None:
    """Fire-and-forget: send queued notification; never raises."""
    if not user_email:
        return
    try:
        pos = queue_position(job_id)
        status_url = request.url_root.rstrip("/") + url_for("status_job", job_id=job_id)
        send_job_queued_email(user_email, gse_id, job_id, pos, status_url)
    except Exception as e:
        print(f"[Queue] notify_queued failed: {e}", flush=True)


# Published results that exist on disk but are not part of the cross-dataset
# table (_DATASET_META): GSE55872_results holds the benchmark ground truth.
_PROTECTED_EXTRA = {"GSE55872"}


def _is_reviewer() -> bool:
    return session.get("email", "") in REVIEWER_ACCOUNTS


def _guard_reviewer_published(project_id: str) -> None:
    """Reviewers may run NEW analyses but must not overwrite a published
    dataset's config/results."""
    pid = (project_id or "").strip().upper()
    if _is_reviewer() and (pid in _DATASET_META or pid in _PROTECTED_EXTRA):
        abort(403, description=(
            f"Reviewer accounts cannot submit an analysis for the published dataset {pid}, "
            "to protect the results reported in the manuscript. To try the submission "
            "workflow, use a different accession, or a Manual/Local run with a new project ID."))


# ── before_request: enforce login ─────────────────────────────────────────────

_NO_AUTH_ENDPOINTS = {"login", "auth_magic_link", "logout", "static"}


@app.before_request
def require_login():
    if request.endpoint in _NO_AUTH_ENDPOINTS:
        return None
    email = session.get("email")
    expires = session.get("session_expires", "")
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    if not email or (expires and now > expires):
        session.clear()
        return redirect(url_for("login", next=request.path))
    return None


# ── Auth routes ────────────────────────────────────────────────────────────────

@app.route("/login", methods=["GET", "POST"])
@csrf.exempt
def login():
    sent = request.args.get("sent")
    error = ""
    sent_email = ""
    lang = "zh"
    error_en = ""
    if request.method == "POST" and request.form.get("password") is not None:
        username = request.form.get("username", "").strip().lower()
        password = request.form.get("password", "")
        h = REVIEWER_ACCOUNTS.get(username)
        if h and check_password_hash(h, password):
            session["email"] = username
            session["session_expires"] = (
                datetime.now() + timedelta(days=SESSION_DAYS)
            ).strftime("%Y-%m-%d %H:%M:%S")
            auth_log(username, "login_success_reviewer", request.remote_addr)
            from urllib.parse import urlparse as _up
            next_url = request.args.get("next") or url_for("index")
            if _up(next_url).scheme or _up(next_url).netloc:
                next_url = url_for("index")
            return redirect(next_url)
        auth_log(username, "login_rejected_reviewer", request.remote_addr)
        return render_template("login.html", sent=None, sent_email="",
                               error="Invalid username or password.",
                               error_en="Invalid username or password.",
                               TOKEN_MINUTES=TOKEN_MINUTES, lang="en")
    if request.method == "POST":
        lang = request.form.get("lang", "zh")
        email = request.form.get("email", "").strip().lower()
        if not email or "@" not in email:
            error    = "Please enter a valid email address."
            error_en = "Please enter a valid email address."
        elif email not in ALLOWED_EMAILS:
            # Deliberately the same error as "invalid address": telling an
            # unauthorized caller "that address isn't on the list" confirms
            # the list exists and invites enumeration by trying addresses.
            error    = "Please enter a valid email address."
            error_en = "Please enter a valid email address."
            auth_log(email, "login_rejected_not_whitelisted", request.remote_addr)
        else:
            token = auth_create_token(email)
            base = request.url_root.rstrip("/")
            link = f"{base}/auth/{token}" + ("?lang=en" if lang == "en" else "")
            send_magic_link(email, link, lang=lang)
            auth_log(email, "request_magic_link", request.remote_addr)
            sent_email = email
            sent = "1"
    return render_template("login.html", sent=sent, sent_email=sent_email,
                           error=error, error_en=error_en,
                           TOKEN_MINUTES=TOKEN_MINUTES, lang=lang)


@app.route("/auth/<token>")
def auth_magic_link(token: str):
    lang = request.args.get("lang", "zh")
    email = auth_validate_token(token)
    if not email:
        return render_template("login.html", sent=None, sent_email="",
                               error="Link has expired or already been used. Please request a new one.",
                               error_en="Link has expired or already been used. Please request a new one.",
                               TOKEN_MINUTES=TOKEN_MINUTES, lang=lang)
    session["email"] = email
    session["session_expires"] = (
        datetime.now() + timedelta(days=SESSION_DAYS)
    ).strftime("%Y-%m-%d %H:%M:%S")
    auth_log(email, "login_success", request.remote_addr)
    next_url = request.args.get("next") or url_for("index")
    # Prevent open redirect: only allow relative paths (no scheme or netloc)
    from urllib.parse import urlparse as _urlparse
    _parsed = _urlparse(next_url)
    if _parsed.scheme or _parsed.netloc:
        next_url = url_for("index")
    if lang == "en":
        sep = "&" if "?" in next_url else "?"
        next_url = f"{next_url}{sep}lang=en"
    return redirect(next_url)


@app.route("/logout")
def logout():
    email = session.get("email", "")
    if email:
        auth_log(email, "logout", request.remote_addr)
    session.clear()
    return redirect(url_for("login"))


# ── Background Queue Worker ───────────────────────────────────────────────────

_worker_lock = threading.Lock()


def _reset_orphaned_running() -> None:
    """On startup: if no Snakemake process exists, reset 'running' jobs to 'pending'."""
    if not pipeline_is_running():
        with _qdb() as conn:
            conn.execute(
                "UPDATE jobs SET status='pending', started_at=NULL WHERE status='running'"
            )


def _self_heal_failed_jobs() -> None:
    """
    Correct 'failed' queue jobs whose pipeline actually completed via a
    manual/external rerun that bypassed _run_queued_job() (e.g. a direct
    `snakemake ...` launched over SSH to work around a stuck job) -- so
    nothing ever told the queue DB the real outcome, and it stays frozen
    on the earlier failure even though report.html now exists.

    A job is only healed if report.html's mtime is AFTER the job's own
    started_at, so a stale report left over from a prior, unrelated
    successful run of the same GSE is never mistaken for this job's result.
    """
    for j in queue_list():
        if j["status"] != "failed" or not j.get("started_at"):
            continue
        # Historic queue rows may predate PROJECT_ID_RE; skip (don't crash the
        # whole self-heal pass / the /queue page) rather than calling the
        # strict _project_config_path(), whose abort() is meant for request
        # handlers, not a best-effort background scan over many unrelated jobs.
        # Logged, not silent: this project has been bitten three times before
        # by failures that passed quietly (--keep-going hiding a failed dcc
        # job, DCC's zero-output case stalling the workflow unnoticed, and
        # the accuracy_benchmark wiring bug that produced byte-identical
        # results) -- a skip here must be visible too.
        if not PROJECT_ID_RE.match((j.get("gse_id") or "").strip().upper()):
            app.logger.warning(
                "self-heal: skipping job %s, invalid project id %r",
                j.get("id"), j.get("gse_id"))
            continue
        cfg_path = _project_config_path(j["gse_id"])
        if not cfg_path.exists():
            continue
        try:
            with open(cfg_path) as f:
                results_dir = (yaml.safe_load(f) or {}).get("results_dir")
        except Exception:
            continue
        if not results_dir:
            continue
        report_path = Path(results_dir) / "report.html"
        if not report_path.exists():
            continue
        try:
            report_mtime = datetime.fromtimestamp(report_path.stat().st_mtime)
            started_dt   = datetime.strptime(j["started_at"], "%Y-%m-%d %H:%M:%S")
        except (OSError, ValueError):
            continue
        if report_mtime > started_dt:
            queue_set_status(j["id"], "completed",
                              completed_at=report_mtime.strftime("%Y-%m-%d %H:%M:%S"))
            print(f"[self-heal] {j['id']} ({j['gse_id']}): report.html found "
                  f"after started_at ({report_mtime} > {started_dt}), "
                  f"correcting failed -> completed", file=_sys.stderr)


# ── Whole-analysis report cache ───────────────────────────────────────────────
# Advisory only: every failure here falls through to the normal run.

def _cache_check(cfg: dict, project_id: str, samples: Optional[list], extra_fields: tuple = ()):
    """Page offering an existing report, or None to go on and enqueue."""
    if request.form.get("force") in ("1", "true", "on") or not samples:
        return None
    try:
        root = cfg.get("data_root") or str(BASE_DIR)
        fp = report_cache.fingerprint(cfg, project_id, BASE_DIR, samples)
        hit = report_cache.lookup(root, project_id, fp)
        entries = [hit] if hit else report_cache.list_for_accession(root, project_id)
    except Exception as exc:
        app.logger.warning("report cache lookup failed for %s: %s", project_id, exc)
        return None
    if not entries:
        return None
    fields = [(k, v) for k, values in request.form.lists()
              if k not in ("csrf_token", "force") for v in values]
    return render_template("already_analysed.html", identical=bool(hit), entries=entries,
                           project_id=project_id, action=request.path,
                           fields=fields + list(extra_fields))


def _submitted_samples(rows: list) -> list:
    """Submitted rows in the form report_cache.samples_from_project() reads them back."""
    out = []
    for r in rows:
        d = {k: str(r[k]).strip() for k in ("srr_id", "condition", "patient_id", "fastq_1", "fastq_2") if r.get(k)}
        d["paired"] = str(r.get("paired") or "true").strip().lower()
        out.append(d)
    return out


def _cache_before_run(cmd: list, project_id: str) -> Optional[dict]:
    """Remember what a job starts with. None = do not record this run."""
    try:
        flag = next(f for f in ("--configfile", "--config") if f in cmd)
        cfg_path = BASE_DIR / cmd[cmd.index(flag) + 1]
        cfg = yaml.safe_load(cfg_path.read_text())
        # Only a run that starts from an empty results directory is certainly
        # computed from these settings; a re-run may reuse older outputs.
        if (Path(cfg["results_dir"]) / "circRNA").exists():
            return None
        return {"project_id": project_id, "cfg_path": cfg_path, "started": time.time(),
                "config_fp": report_cache.fingerprint(cfg, project_id, BASE_DIR, [])}
    except Exception as exc:
        app.logger.warning("report cache: cannot prepare %s: %s", project_id, exc)
        return None


def _cache_after_run(ctx: Optional[dict], job_id: str) -> None:
    if not ctx:
        return
    try:
        pid = ctx["project_id"]
        cfg = yaml.safe_load(ctx["cfg_path"].read_text())
        report = Path(cfg["results_dir"]) / "report.html"
        # Settings or code changed while the job ran -> unknown what produced the report.
        if report_cache.fingerprint(cfg, pid, BASE_DIR, []) != ctx["config_fp"]:
            return
        if not report.is_file() or report.stat().st_mtime < ctx["started"] - 5:
            return
        samples = report_cache.samples_from_project(BASE_DIR, cfg)
        if not samples:
            return
        report_cache.record(cfg.get("data_root") or str(BASE_DIR), pid,
                            report_cache.fingerprint(cfg, pid, BASE_DIR, samples), report,
                            pipeline_version=report_cache.code_version(BASE_DIR),
                            summary=report_cache.params_summary(cfg), job_id=job_id)
    except Exception as exc:
        app.logger.warning("report cache: cannot record %s: %s", job_id, exc)


def _run_queued_job(job: dict) -> None:
    job_id   = job["id"]
    gse_id   = job["gse_id"]
    cores    = job["cores"]
    log_path = Path(job["log_path"])
    try:
        cmd = json.loads(job["command"])
    except (json.JSONDecodeError, TypeError):
        queue_set_status(job_id, "failed", error_msg="Invalid command JSON")
        return

    queue_set_status(job_id, "running")
    try:
        register_job(job_id, gse_id, log_path, cores)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        # 預清殘留 lock（kill -9 後可能遺留）
        unlock_cmd = cmd[:1] + ["--snakefile", "workflow/Snakefile",
                                 "--configfile", next((cmd[i+1] for i, x in enumerate(cmd)
                                                       if x == "--configfile"), "config.yaml"),
                                 "--unlock"]
        subprocess.run(unlock_cmd, cwd=str(BASE_DIR), env=_snake_env(),
                       capture_output=True)
        cache_ctx = _cache_before_run(cmd, gse_id)
        with open(log_path, "w") as lf:
            proc = subprocess.Popen(
                cmd,
                cwd=str(BASE_DIR),
                stdout=lf,
                stderr=subprocess.STDOUT,
                env=_snake_env(),
            )
        proc.wait()
        status = "completed" if proc.returncode == 0 else "failed"
        queue_set_status(job_id, status)
        if status == "completed":
            _cache_after_run(cache_ctx, job_id)
    except Exception as exc:
        queue_set_status(job_id, "failed", error_msg=str(exc))


def _queue_worker() -> None:
    _reset_orphaned_running()
    _self_heal_failed_jobs()
    while True:
        try:
            with _worker_lock:
                if not pipeline_is_running():
                    job = queue_next_pending()
                    if job:
                        _run_queued_job(job)
        except Exception as exc:
            print(f"[Queue Worker] {exc}", flush=True)
        time.sleep(10)


# ── Helpers ───────────────────────────────────────────────────────────────────

def load_config() -> dict:
    with open(CONFIG_PATH) as f:
        return yaml.safe_load(f)


def save_config(cfg: dict) -> None:
    with open(CONFIG_PATH, "w") as f:
        yaml.dump(cfg, f, default_flow_style=False, allow_unicode=True, sort_keys=False)


# Project/accession ids become path components (config/projects/{id}.yaml,
# metadata/{id}/) and, via build_project_config()'s f-string construction,
# end up inside raw_dir/trimmed_dir/results_dir -- which Snakemake splices
# unquoted into shell: templates (e.g. circrna.smk's dcc rule: "cd {params.outdir}
# && DCC ..."). An id with shell metacharacters or ".." is therefore both a
# path-traversal and a command-injection vector. Anchored at the first char so
# a leading "-" can't be read as a CLI flag by whatever the id is later passed to.
PROJECT_ID_RE = re.compile(r'^[A-Za-z0-9][A-Za-z0-9_-]{0,39}$')


def _validate_project_id(pid: str) -> str:
    """Normalize and validate a project/accession id before it is used as a
    path component. This is the single choke point: every function that turns
    a project id into a filesystem path goes through here, so a new caller
    (route or background job) is protected automatically without having to
    remember to validate upstream."""
    pid = (pid or "").strip().upper()
    if not PROJECT_ID_RE.match(pid):
        abort(400, description=f"invalid project identifier: {pid!r}")
    return pid


# Accession-format whitelist for the /run_gse entry point specifically (stricter
# than PROJECT_ID_RE, which also has to admit CUSTOM/LOCAL for the manual-upload
# and local-FASTQ routes). Prefixes match exactly what download_geo.py's
# fetch_metadata() actually dispatches on (_SRA_PREFIXES plus GSE) -- not a
# guessed list, read from that file directly so the two can't silently drift.
ACCESSION_RE = re.compile(r'^(GSE|PRJNA|SRP|SRX|SRS|SRR|ERP|DRP)\d+$')

# Per-run-accession whitelist for manual/CSV SRR entry (run_manual). SRR/ERR/DRR
# are the three run-accession prefixes NCBI/EBI/DDBJ issue; this is deliberately
# narrower than ACCESSION_RE (which also admits study/project/experiment-level
# accessions that are not valid individual run ids).
SRR_RE = re.compile(r'^(SRR|ERR|DRR)\d+$')

# Allowed charset for a sample condition/group label. These labels are
# interpolated into the generated report's HTML (section headings, stat
# boxes, Plotly titles), so an unrestricted value is a stored-XSS vector.
# Permissive enough for real biology labels ("tumor", "PDAC", "LUAD-stage.II",
# "normal (adjacent)") but excludes < > " ' & and other HTML-significant
# characters; capped at 64 chars.
CONDITION_RE = re.compile(r'^[A-Za-z0-9 _.+()/-]{1,64}$')

# Upper bound on samples accepted in a single /run_manual submission. The
# global MAX_CONTENT_LENGTH caps upload *bytes*, but a small CSV can still
# enqueue an unbounded number of SRR downloads; this bounds queue/resource
# blow-up (accidental or malicious) from one submission. Generous headroom
# over any real dataset -- raise if a legitimately larger cohort is needed.
MAX_SAMPLES_PER_SUBMISSION = 1000

# Accepted file extensions for the uploaded sample table. Permissive: the
# content is parsed as text regardless, this just rejects an obviously-wrong
# upload early with a clear message.
_SAMPLE_TABLE_EXTS = (".csv", ".tsv", ".txt")


def _normalize_paired(val: str) -> str:
    """Normalize the CSV 'paired' column to 'true'/'false'. Any unrecognized
    value falls back to 'true' (the pipeline default), so an arbitrary string
    from an uploaded CSV never reaches the pipeline's boolean parse."""
    v = (val or "").strip().lower()
    if v in ("false", "f", "0", "no", "n", "single", "se"):
        return "false"
    return "true"


def _validate_accession(acc: str) -> str:
    """Stricter sibling of _validate_project_id for the GEO/SRA accession the
    /run_gse route accepts: must look like a real accession, not just be
    path-safe. Rejects (400) rather than attempting to sanitize and retry."""
    acc = (acc or "").strip().upper()
    if not ACCESSION_RE.match(acc):
        abort(400, description=f"invalid accession format: {acc!r} "
                                f"(expected one of GSE/PRJNA/SRP/SRX/SRS/SRR/ERP/DRP + digits)")
    return acc


def _validate_srr(srr: str, context: str = "") -> str:
    """Validate one run accession from manual entry or CSV upload. Rejects (400)
    rather than silently dropping or sanitizing the bad row -- run_manual calls
    this for every row before writing ANY of them to metadata, so one bad row
    fails the whole submission instead of silently shrinking the sample list.
    `context` (e.g. "CSV row 7", "entry 3") is prepended to the error so the
    caller can see exactly which row was rejected."""
    srr = (srr or "").strip().upper()
    if not SRR_RE.match(srr):
        where = f"{context}: " if context else ""
        abort(400, description=f"invalid run accession ({where}{srr!r}) "
                                f"(expected SRR/ERR/DRR + digits) -- entire "
                                f"submission rejected, no rows were written")
    return srr


def _validate_condition(cond: str, context: str = "") -> str:
    """Validate one sample condition/group label from manual entry or CSV
    upload. The label is interpolated into the generated report's HTML, so an
    unrestricted value like '<img src=x onerror=alert(1)>' would be a stored-
    XSS vector. Restrict to CONDITION_RE and reject (400) otherwise, mirroring
    _validate_srr's fail-the-whole-submission behaviour (one bad row aborts the
    submission rather than silently sanitizing it). Callers pass the label
    already defaulted (e.g. ``cond or "tumor"``) so an empty value never
    reaches here."""
    cond = (cond or "").strip()
    if not CONDITION_RE.match(cond):
        where = f"{context}: " if context else ""
        abort(400, description=f"invalid sample condition label ({where}{cond!r}) "
                                f"(allowed: letters, digits, space, and _ . - + / ( ) ; "
                                f"max 64 chars) -- entire submission rejected, "
                                f"no rows were written")
    return cond


# A local sample name becomes a file name under raw_dir and is written into the
# report, so no path separators and no HTML-significant characters.
SAMPLE_NAME_RE = re.compile(r'^[A-Za-z0-9_][A-Za-z0-9_.+-]{0,127}$')


def _validate_sample_name(name: str, context: str = "") -> str:
    if not SAMPLE_NAME_RE.match(name):
        where = f"{context}: " if context else ""
        abort(400, description=f"invalid sample name ({where}{name!r}) "
                               f"(allowed: letters, digits and _ . - + ; must not start "
                               f"with '.' or '-'; max 128 chars) -- entire submission rejected")
    return name


def _validate_patient_id(pid: str, context: str = "") -> str:
    """Validate a patient_id from an uploaded sample CSV. It becomes a factor in
    the paired DE design (~ patient + condition) and is shown in the report, so
    it must be a clean identifier (same charset as a sample name)."""
    if not SAMPLE_NAME_RE.match(pid):
        where = f"{context}: " if context else ""
        abort(400, description=f"invalid patient_id ({where}{pid!r}) "
                               f"(allowed: letters, digits and _ . - + ; must not start "
                               f"with '.' or '-'; max 128 chars) -- entire submission rejected")
    return pid


def _is_within_root(candidate: Path, root: Path) -> bool:
    """True iff `candidate`, once symlinks are resolved, is `root` itself or
    strictly inside it. Resolves both sides before comparing, so a symlink
    pointing outside root can't pass by having its own (unresolved) path
    look like it's inside.

    Uses Path.relative_to() rather than string-prefix matching
    (`str(p).startswith(str(root))`) -- the prefix-match form is a classic
    confinement bug: it also accepts a SIBLING directory whose name merely
    starts with root's name. E.g. root=/home3/choukaihsuan,
    candidate=/home3/choukaihsuanEVIL/secret.fastq.gz: the string
    "/home3/choukaihsuanEVIL/secret.fastq.gz" does start with
    "/home3/choukaihsuan", but that directory is a sibling, not a
    descendant -- relative_to() correctly rejects it (raises ValueError,
    since it cannot express "choukaihsuanEVIL" as a path relative to
    "choukaihsuan"), while the old prefix check silently accepted it."""
    try:
        candidate.resolve().relative_to(root.resolve())
        return True
    except ValueError:
        return False


def _project_config_path(gse_id: str) -> Path:
    gse_id = _validate_project_id(gse_id)
    return BASE_DIR / "config" / "projects" / f"{gse_id}.yaml"


def _project_meta_dir(gse_id: str) -> Path:
    gse_id = _validate_project_id(gse_id)
    return BASE_DIR / "metadata" / gse_id


def _configfile_for(gse_id: str) -> str:
    """Return configfile path (relative to BASE_DIR) for snakemake --configfile."""
    p = _project_config_path(gse_id)
    if p.exists():
        return str(p.relative_to(BASE_DIR))
    return "config.yaml"


def save_project_snapshot(cfg: dict) -> None:
    """Write config.yaml AND a per-project snapshot in config/projects/{id}.yaml."""
    save_config(cfg)
    gse_id = cfg.get("project_id", "").strip().upper()
    if gse_id:
        cfg["project_id"] = gse_id
        proj_path = _project_config_path(gse_id)
        proj_path.parent.mkdir(parents=True, exist_ok=True)
        with open(proj_path, "w") as f:
            yaml.dump(cfg, f, default_flow_style=False, allow_unicode=True, sort_keys=False)


_DEFAULT_CONFIG_PATH = BASE_DIR / "config" / "default.yaml"
_DEFAULT_CONFIG_REQUIRED_KEYS = (
    "tools", "consensus", "de", "download", "genome", "data_root", "threads",
    "circbase_file", "ciriquant_config",
)


def _default_config() -> dict:
    """Load config/default.yaml -- the clean template build_project_config()
    starts a brand-new project from. Never contains any project's raw_dir/
    trimmed_dir/results_dir/metadata/groups/project_id/study_title; those are
    identity fields build_project_config() always derives fresh from the
    submitted project id. Missing required keys raise immediately rather than
    letting a route proceed with a half-populated cfg and fail confusingly
    deep inside Snakemake later."""
    with open(_DEFAULT_CONFIG_PATH) as f:
        cfg = yaml.safe_load(f)
    missing = [k for k in _DEFAULT_CONFIG_REQUIRED_KEYS if k not in cfg]
    if missing:
        raise RuntimeError(
            f"{_DEFAULT_CONFIG_PATH} is missing required key(s): {missing}")
    return cfg


# Shared form -> config parameter parsing (used by /update).
# Unit test: audit/test_parse_params.py
_PARAM_SPEC = [
    ("slop", ("consensus","slop"), "int", (0, None)),
    ("min_bsj", ("consensus","min_bsj_reads"), "int", (1, None)),
    ("max_junction_ratio", ("consensus","max_junction_ratio"), "float", (0, None, "excl")),
    ("qc_bsj_threshold", ("consensus","qc_bsj_threshold"), "int", (0, None)),
    ("adaptive", ("consensus","adaptive"), "bool", None),
    ("adaptive_ratio", ("consensus","adaptive_ratio"), "float", (0, 1)),
    ("min_confidence", ("consensus","min_confidence"), "float", (0, None)),
    ("anchor", ("tools","ciriquant","anchor"), "int", (1, None)),
    ("no_gene", ("tools","ciriquant","no_gene"), "bool", None),
    ("dcc_count_threshold", ("tools","dcc","count_threshold"), "int", (1, None)),
    ("dcc_replicate_threshold", ("tools","dcc","replicate_threshold"), "int", (1, None)),
    ("dcc_filter_recommended", ("tools","dcc","filter_recommended"), "bool", None),
    ("dcc_filter_mito", ("tools","dcc","filter_mito"), "bool", None),
    ("dcc_end_tol", ("tools","dcc","end_tol"), "int", (0, 9)),
    ("dcc_min_length", ("tools","dcc","min_length"), "int", (1, None)),
    ("dcc_max_length", ("tools","dcc","max_length"), "int", (1, None)),
    ("dcc_threads", ("tools","dcc","threads"), "int", (1, 96)),
    ("de_method", ("de","method"), "choice", ("edgeR_ciriquant","deseq2","limma")),
    ("de_sig_by", ("de","de_sig_by"), "choice", ("auto","pvalue","padj","qvalue")),
    ("fdr", ("de","fdr_cutoff"), "float", (0, 1)),
    ("log2fc", ("de","log2fc_cutoff"), "float", (0, None)),
    ("filter_expr_min_count", ("de","filter_expr_min_count"), "int", (1, None)),
    ("filter_expr_min_total_count", ("de","filter_expr_min_total_count"), "int", (1, None)),
    ("fsj_concordance_lfc", ("de","fsj_concordance_lfc"), "float", (0, None)),
    ("deseq2_size_factor_type", ("de","deseq2_size_factor_type"), "choice", ("poscounts","ratio","iterate")),
    ("paired_design_override", ("de","paired_design_override"), "choice", ("auto","force_paired","force_unpaired")),
    ("isoform_fdr_cutoff", ("de","isoform_fdr_cutoff"), "float", (0, 1)),
    ("delta_iui_cutoff", ("de","delta_iui_cutoff"), "float", (0, None)),
    ("interaction_top_n", ("de","interaction_top_n"), "int", (1, None)),
    ("encori_clip_exp_num", ("de","encori_clip_exp_num"), "int", (0, None)),
    ("encori_program_num", ("de","encori_program_num"), "int", (0, None)),
    ("heatmap_top_n", ("de","heatmap_top_n"), "int", (1, None)),
    ("sig_cap", ("de","biomarker","sig_cap"), "float", (0, None, "excl")),
    ("fc_cap", ("de","biomarker","fc_cap"), "float", (0, None, "excl")),
    ("cross_method_min", ("de","biomarker","cross_method_min"), "int", (1, 3)),
    ("stability_min_ratio", ("de","biomarker","stability_min_ratio"), "float", (0, 1, "excl")),
    ("stability_max_candidates", ("de","biomarker","stability_max_candidates"), "int", (1, None)),
    ("threads", ("threads",), "int", (1, 64)),
]
_BIO_COMPONENTS = ("sig","fc","conf","known","mirna","rbp")

def _set_path(d, path, value):
    for k in path[:-1]:
        d = d.setdefault(k, {})
    d[path[-1]] = value

def _coerce_and_check(field, raw, kind, rule):
    if kind == "choice":
        v = str(raw).strip()
        if v not in rule:
            raise ValueError(f"{field} must be one of {', '.join(rule)}")
        return v
    try:
        v = int(raw) if kind == "int" else float(raw)
    except (TypeError, ValueError):
        raise ValueError(f"{field} must be a {'whole number' if kind=='int' else 'number'}")
    if kind == "float" and not math.isfinite(v):
        raise ValueError(f"{field} must be a finite number")
    lo, hi = rule[0], rule[1]
    excl = len(rule) > 2 and rule[2] == "excl"
    if lo is not None and (v <= lo if excl else v < lo):
        raise ValueError(f"{field} must be {'>' if excl else '>='} {lo}")
    if hi is not None and v > hi:
        raise ValueError(f"{field} must be <= {hi}")
    return v

def _parse_params(form):
    ov = {}
    getlist = form.getlist if hasattr(form, "getlist") else (lambda k: [form.get(k)] if form.get(k) is not None else [])
    if ("min_tools" in form) or getlist("tools"):
        tools = getlist("tools") or ["ciriquant"]
        _set_path(ov, ("consensus","tools"), tools)
        try:
            mt = max(1, int(form.get("min_tools", str(len(tools)))))
        except (TypeError, ValueError):
            raise ValueError("min_tools must be a whole number")
        if mt > max(1, len(tools)):
            raise ValueError("min_tools cannot exceed the number of selected tools")
        _set_path(ov, ("consensus","min_tools"), mt)
    for field, path, kind, rule in _PARAM_SPEC:
        if kind == "bool":
            vals = getlist(field)
            if not vals:
                continue
            _set_path(ov, path, str(vals[-1]).strip().lower() in ("1","true","on","yes"))
            continue
        raw = form.get(field)
        if raw is None or str(raw).strip() == "":
            continue
        _set_path(ov, path, _coerce_and_check(field, raw, kind, rule))
    comps = {}
    for name in _BIO_COMPONENTS:
        enlist = getlist(f"comp_{name}_enabled")
        wraw = form.get(f"comp_{name}_weight")
        if not enlist and (wraw is None or str(wraw).strip() == ""):
            continue
        entry = {"enabled": (str(enlist[-1]).strip().lower() in ("1","true","on","yes")) if enlist else True}
        if wraw is not None and str(wraw).strip() != "":
            try:
                w = float(wraw)
            except ValueError:
                raise ValueError(f"weight for '{name}' must be a number")
            if not math.isfinite(w) or w < 0:
                raise ValueError(f"weight for '{name}' must be >= 0")
            entry["weight"] = w
        comps[name] = entry
    if comps:
        enabled = {n: e for n, e in comps.items() if e.get("enabled", True)}
        if not enabled:
            raise ValueError("at least one biomarker component must be enabled")
        if all(e.get("weight", 1.0) == 0 for e in enabled.values()):
            raise ValueError("enabled biomarker components cannot all have weight 0")
        if set(enabled) == {"known"}:
            raise ValueError("'known' alone is not a valid biomarker weighting")
        _set_path(ov, ("de","biomarker","components"), comps)
    return ov

def _apply_params(cfg, overrides):
    def _merge(dst, src):
        for k, v in src.items():
            if isinstance(v, dict) and isinstance(dst.get(k), dict):
                _merge(dst[k], v)
            else:
                dst[k] = v
    _merge(cfg, overrides)
    return cfg


def _parse_params_or_400(form):
    try:
        return _parse_params(form)
    except ValueError as exc:
        abort(400, description=str(exc))


def _apply_and_validate(cfg, overrides):
    _apply_params(cfg, overrides)
    try:
        validate_config.validate_and_fill_defaults(copy.deepcopy(cfg))
    except (validate_config.ConfigError, TypeError) as exc:
        abort(400, description=str(exc))


def build_project_config(project_id: str, source_type: str, threads: int = 8) -> dict:
    """Single choke point for building/loading a project's config -- used by
    all three submit routes (/run_gse, /run_manual, /run_local) instead of
    each hand-rolling its own load-then-patch sequence. That per-route
    duplication is exactly what let /run_gse skip setting metadata/groups in
    the first place: a brand-new project id fell through to the mutable
    global config.yaml (whatever project was last submitted by anyone,
    including that project's own real sample metadata path), and nothing
    forced metadata/groups back onto the new id before the "does metadata
    already exist" re-run check ran against it. See
    docs/platform_security_notes.md for the full incident writeup.

    Loads the project's OWN existing snapshot if one exists (preserving
    parameters a user previously customized for THIS project via /update),
    else starts from the clean config/default.yaml template -- never from
    the global config.yaml.

    Identity/path fields (project_id, source_type, threads, raw_dir,
    trimmed_dir, results_dir, metadata, groups, download.sra_cache_dir/
    tmp_dir) are then UNCONDITIONALLY (re)derived from project_id in both the
    new-project and existing-project cases, deterministically from data_root
    -- never string-substituted from whatever the loaded config happened to
    already contain (that substitution, in the old _update_paths_for_project,
    is what made a stale/foreign path "look" like it belonged to the new id
    when old_pid happened to already be embedded in it)."""
    project_id = _validate_project_id(project_id)
    existing = _project_config_path(project_id)
    cfg = (yaml.safe_load(existing.read_text())
           if existing.exists() else _default_config())

    cfg["project_id"] = project_id
    cfg["source_type"] = source_type
    cfg["threads"] = threads

    data_root = cfg.get("data_root") or _default_config()["data_root"]
    cfg["data_root"] = data_root
    cfg["raw_dir"]     = f"{data_root}/{project_id}/raw"
    cfg["trimmed_dir"] = f"{data_root}/{project_id}/trimmed"
    cfg["results_dir"] = f"{data_root}/{project_id}_results"
    cfg["metadata"]    = f"metadata/{project_id}/library_info.csv"
    cfg["groups"]      = f"metadata/{project_id}/sample_groups.csv"

    dl = cfg.setdefault("download", {})
    dl["sra_cache_dir"] = f"{data_root}/{project_id}/sra_cache"
    dl["tmp_dir"]       = f"{data_root}/{project_id}/sra_tmp"

    return cfg


def _load_existing_project_config_or_none(project_id: str) -> Optional[dict]:
    """Read-side counterpart of build_project_config(): returns a project's
    own config/projects/{id}.yaml, or None if it doesn't exist -- NEVER
    falling through to any other config (global or default) that could point
    at a different project's real results_dir. Written as its own explicit
    check rather than relying on build_project_config()'s fallback-to-
    default-template behavior being incidentally safe here too -- a reader
    should never guess. Used directly by /api/progress, which is a
    best-effort polling endpoint that degrades gracefully (it supplements a
    log-based progress parse with filesystem evidence when available, and
    must keep working when that supplement isn't); the hard-404 variant
    below is for the three routes that serve an actual report/file and have
    nothing sensible to return without one."""
    project_id = _validate_project_id(project_id)
    p = _project_config_path(project_id)
    if not p.exists():
        return None
    return yaml.safe_load(p.read_text())


def _load_existing_project_config_or_404(project_id: str) -> dict:
    """Hard-404 variant of _load_existing_project_config_or_none(), for
    /report, /download, /qc -- routes that already abort(404) when the job_id
    itself isn't in the registry, so aborting again when that job's own
    project config is missing is consistent with their existing all-or-
    nothing semantics."""
    cfg = _load_existing_project_config_or_none(project_id)
    if cfg is None:
        abort(404, description=f"no config found for project {project_id!r}")
    return cfg


def _pipeline_python() -> str:
    """Single source for "which python interpreter runs pipeline code" --
    agent.py's launch, _snake_bin() (below), and every _run_pipeline_call()
    subprocess all read this instead of each hardcoding their own path.

    Currently just `sys.executable`: web_ui.py itself still runs from the
    ciriquant env (unchanged by this refactor -- see scripts/pipeline_call.py's
    docstring and the commit that introduced it), so "the interpreter running
    this process" and "the interpreter that has pandas/pysradb/snakemake" are
    still the same thing. The only reason this is its own function and not
    inlined at each call site: when the web process later moves to a
    separate, pandas-free env, this is the one place that changes -- every
    caller listed above keeps working unmodified.
    """
    return _sys.executable


def _snake_bin() -> str:
    """Return absolute path to snakemake in the pipeline conda env."""
    return str(Path(_pipeline_python()).parent / "snakemake")


_PIPELINE_CALL_SENTINEL = "===CIRCDEX_RESULT==="


class PipelineCallError(RuntimeError):
    """Raised by _run_pipeline_call() on a non-zero exit, or a response that
    didn't follow the sentinel contract. Always carries a human-readable
    message (including a tail of the subprocess's stderr) -- callers should
    surface str(exc) to the user, not a generic "failed", so a route failing
    never again looks like the GSE999999 incident (a downstream failure with
    no visible reason)."""


class PipelineCallTimeout(PipelineCallError):
    """Raised by _run_pipeline_call() specifically when the subprocess didn't
    finish in time. Deliberately a DIFFERENT exception from PipelineCallError
    (not just the same message with a different string), because a timeout
    and a genuine negative result mean opposite things to the user:
    preflight-accession timing out on a slow NCBI response looks, from the
    caller's position, exactly like "the accession doesn't exist" unless
    this is distinguished -- someone whose real accession is correct would
    otherwise read a timeout as "I typed it wrong" and go second-guess a
    correct id. Callers MUST catch this before the broader PipelineCallError
    and show a distinct, retry-worded message."""


def _run_pipeline_call(args: list, timeout: float) -> dict:
    """Run scripts/pipeline_call.py as a subprocess under the pipeline
    interpreter and return its parsed JSON result.

    Always argv-list + shell=False -- every argument here can originate
    from user input (accession, file paths), so string concatenation into
    a shell command is never acceptable. Raises PipelineCallTimeout on a
    timeout, PipelineCallError on any other failure (non-zero exit or
    malformed output) -- see PipelineCallTimeout's docstring for why these
    are kept separate rather than both being PipelineCallError with
    different text."""
    cmd = [_pipeline_python(), str(Path(__file__).resolve().parent / "pipeline_call.py"), *args]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        raise PipelineCallTimeout(f"pipeline_call.py {args[0]!r} timed out after {timeout:.0f}s")

    lines = proc.stdout.splitlines()
    if _PIPELINE_CALL_SENTINEL in lines:
        idx = lines.index(_PIPELINE_CALL_SENTINEL)
        if idx + 1 < len(lines):
            try:
                return json.loads(lines[idx + 1])
            except json.JSONDecodeError:
                pass  # fall through to the generic failure below

    stderr_tail = proc.stderr.strip()[-2000:]
    raise PipelineCallError(
        f"pipeline_call.py {args[0]!r} failed (exit {proc.returncode}): "
        f"{stderr_tail or '(no stderr output)'}")


def _snake_env() -> dict:
    """Return os.environ copy with working SRA-tool paths prepended to PATH.

    Priority order (front → back):
      1. sra_env    — has fasterq-dump that works on CentOS 7 glibc 2.17
      2. circrna    — has aria2c for fast multi-connection S3 downloads
      3. ciriquant  — has STAR, BWA, HISAT2, samtools, snakemake, etc.
      4. base conda bin — has prefetch / srapath
    """
    import os, sys as _sys
    env = dict(os.environ)
    # envs/ciriquant/bin/python → miniconda3
    conda_root = Path(_sys.executable).parents[3]
    prepend = [
        str(conda_root / "envs" / "sra_env"   / "bin"),
        str(conda_root / "envs" / "circrna"   / "bin"),
        str(conda_root / "envs" / "ciriquant" / "bin"),  # STAR, BWA, HISAT2, DCC, snakemake
        str(conda_root / "bin"),
    ]
    # Also check miniforge3 if present
    miniforge = Path(_sys.executable).parents[3].parent / "miniforge3"
    if miniforge.is_dir():
        prepend += [
            str(miniforge / "envs" / "circrna"   / "bin"),
            str(miniforge / "envs" / "ciriquant" / "bin"),
            str(miniforge / "bin"),
        ]
    path = env.get("PATH", "")
    extra = ":".join(p for p in prepend if p not in path)
    if extra:
        env["PATH"] = extra + ":" + path
    return env


PIPELINE_STAGES = [
    ("download_fastq",         "下載 SRA → FASTQ",    "Download SRA → FASTQ"),
    ("fastqc_raw",             "FastQC (raw)",         "FastQC (raw)"),
    ("fastp_trim",             "fastp 品質過濾",        "fastp Quality Filtering"),
    ("multiqc",                "MultiQC 報告",          "MultiQC Report"),
    ("check_ciriquant_config", "驗證 CIRIquant 設定",   "Verify CIRIquant Config"),
    ("ciriquant",              "CIRIquant",            "CIRIquant"),
    ("star_align",             "STAR paired",          "STAR paired"),
    ("star_align_mate1",       "STAR mate1",           "STAR mate1"),
    ("star_align_mate2",       "STAR mate2",           "STAR mate2"),
    ("dcc",                    "DCC",                  "DCC"),
    ("consensus_filter",       "Consensus filter",     "Consensus filter"),
    ("merge_counts",           "合併計數矩陣",           "Merge Count Matrix"),
    ("annotate_circbase",      "circBase 注釋",         "circBase Annotation"),
    ("de_analysis",            "DE 分析",               "DE Analysis"),
    ("rank_biomarkers",        "Biomarker 排序",        "Biomarker Ranking"),
    ("assign_isoforms",        "Isoform 分組",          "Isoform Grouping"),
    ("isoform_switching",      "Isoform switching",    "Isoform switching"),
    ("generate_report",        "HTML 報告",             "HTML Report"),
]


def _parse_one_run(run_text: str) -> tuple:
    """Parse one Snakemake run section.
    Returns (job_to_rule, rule_started, rule_done, rule_failed, finished_count, total_count).
    """
    job_to_rule: dict[str, str] = {}
    rule_started: dict[str, int] = {}
    rule_done:    dict[str, int] = {}
    rule_failed:  set[str]       = set()
    current_rule: Optional[str] = None
    finished_count = total_count = 0

    for line in run_text.splitlines():
        m = re.match(r"\s*(?:local)?rule\s+(\w+)\s*:", line)
        if m:
            current_rule = m.group(1)
            continue

        if current_rule:
            m = re.match(r"\s+jobid:\s*(\d+)", line)
            if m:
                jid = m.group(1)
                job_to_rule[jid] = current_rule
                rule_started[current_rule] = rule_started.get(current_rule, 0) + 1
                current_rule = None
                continue
            if line and not line[0].isspace():
                current_rule = None

        m = re.search(r"Finished job (\d+)\.", line)
        if m:
            rule = job_to_rule.get(m.group(1))
            if rule:
                rule_done[rule] = rule_done.get(rule, 0) + 1

        m = re.match(r"\s*Error in rule\s+(\w+)\s*:", line)
        if m:
            rule_failed.add(m.group(1))

        m = re.search(r"(\d+) of (\d+) steps", line)
        if m:
            finished_count = int(m.group(1))
            total_count    = int(m.group(2))

    return job_to_rule, rule_started, rule_done, rule_failed, finished_count, total_count


def parse_log_progress(log_text: str) -> dict:
    """Parse a Snakemake log and return per-rule status + overall progress.

    Strategy: parse ALL runs to build the set of rules that ever completed
    (handles steps done in early runs), then use the LAST run to determine
    current active status (error/running).  This prevents re-run retries from
    inflating started counts while still showing historical completions.
    """
    dag_marker = "Building DAG of jobs"
    parts = log_text.split(dag_marker)
    run_texts = [dag_marker + p for p in parts[1:]] if len(parts) > 1 else [log_text]

    # Rules that ever had at least one Finished job across all runs
    rule_ever_done: set[str] = set()
    rule_ever_done_count: dict[str, int] = {}
    for rt in run_texts:
        _, _, rd, _, _, _ = _parse_one_run(rt)
        for rule, cnt in rd.items():
            rule_ever_done.add(rule)
            rule_ever_done_count[rule] = rule_ever_done_count.get(rule, 0) + cnt

    # Find the last "main" Snakemake run start.
    # Subprocess jobs also print "Building DAG..." but have no Snakemake timestamp
    # entries ([Day Mon DD HH:MM:SS YYYY]) in their segment. We want the last
    # Building DAG segment that IS followed by a timestamp — that is the real
    # latest main-process run. We then use everything from that point onward as
    # the authoritative "current run" text so that rules logged before subprocess
    # Building DAG noise are still visible.
    ts_re = re.compile(r'^\[(?:Mon|Tue|Wed|Thu|Fri|Sat|Sun) ', re.MULTILINE)
    dag_positions = [m.start() for m in re.finditer(re.escape(dag_marker), log_text)]
    last_main_dag_pos = dag_positions[0] if dag_positions else 0
    for i, pos in enumerate(dag_positions):
        end = dag_positions[i + 1] if i + 1 < len(dag_positions) else len(log_text)
        if ts_re.search(log_text[pos:end]):
            last_main_dag_pos = pos
    last_run_text = log_text[last_main_dag_pos:]

    # Last run: authoritative for current started/done/failed/progress counts
    _, rule_started, rule_done, rule_failed, finished_count, total_count = \
        _parse_one_run(last_run_text)

    # If generate_report ever completed, all prerequisite steps must be done
    # (they were skipped by Snakemake because outputs already existed)
    pipeline_finished = "generate_report" in rule_ever_done

    stages = []
    for rule_id, label, label_en in PIPELINE_STAGES:
        started = rule_started.get(rule_id, 0)
        done    = rule_done.get(rule_id, 0)
        failed  = rule_id in rule_failed

        if failed and done < started:
            # Last run had an error and not all jobs finished → genuine failure
            status = "error"
        elif started > 0 and done >= started:
            # Last run completed all its jobs for this rule
            status = "done"
        elif started > 0:
            # Last run started but not done yet
            status = "running"
        elif rule_id in rule_ever_done:
            # Completed in an earlier run; not touched in last run
            status = "done"
            done    = rule_ever_done_count.get(rule_id, 1)
            started = done
        elif pipeline_finished:
            # Never appeared in any log (Snakemake skipped because outputs exist)
            # but the final step completed → infer this step was done
            status = "done"
            done    = 1
            started = 1
        else:
            status = "pending"

        stages.append({
            "id":       rule_id,
            "label":    label,
            "label_en": label_en,
            "status":   status,
            "started":  started,
            "done":     done,
        })

    # Second pass: if a later stage is running/done, all earlier pending stages
    # must have completed (Snakemake skipped them because outputs already existed).
    last_active_idx = -1
    for i, s in enumerate(stages):
        if s["status"] in ("running", "done"):
            last_active_idx = i
    for i in range(last_active_idx):
        if stages[i]["status"] == "pending":
            stages[i]["status"]  = "done"
            stages[i]["started"] = 1
            stages[i]["done"]    = 1

    return {
        "stages":         stages,
        "finished_count": finished_count,
        "total_count":    total_count,
    }


def _infer_stages_from_files(results_dir_str: str, stages: list,
                              cfg: Optional[dict] = None) -> list:
    """Supplement log-parsed stage statuses by checking actual output files.

    Called after parse_log_progress so file evidence can upgrade 'pending'
    stages to 'done' when web_ui was restarted after a completed pipeline.
    Also performs per-sample file counting to show N/M progress.
    """
    results_dir = Path(results_dir_str) if results_dir_str else None
    if not results_dir or not results_dir.exists():
        return stages

    stage_map = {s["id"]: s for s in stages}

    def mark_done(*ids):
        for sid in ids:
            # "running" can also be upgraded: milestone file proves the step finished
            if sid in stage_map and stage_map[sid]["status"] in ("pending", "failed", "error", "running"):
                stage_map[sid].update({"status": "done", "started": 1, "done": 1})

    def mark_partial(sid: str, n_done: int, n_total: int):
        """Update a stage's N/M counts from filesystem; upgrade pending/failed/error→running/done."""
        if sid not in stage_map or n_done == 0:
            return
        s = stage_map[sid]
        s["started"] = n_total
        s["done"]    = n_done
        if n_done >= n_total:
            s["status"] = "done"
        elif s["status"] in ("pending", "failed", "error"):
            s["status"] = "running"

    # ── Per-sample counting (requires sample list from config metadata) ──────
    sample_ids: list = []
    if cfg:
        meta_rel = cfg.get("metadata", "")
        if meta_rel:
            meta_path = Path(meta_rel)
            if not meta_path.is_absolute():
                meta_path = BASE_DIR / meta_path
            if meta_path.exists():
                try:
                    import csv as _csv
                    with open(meta_path, newline="") as f:
                        sample_ids = [r["srr_id"] for r in _csv.DictReader(f)
                                      if "srr_id" in r]
                except Exception:
                    pass

    n = len(sample_ids)
    if n > 0:
        raw_dir = Path(cfg.get("raw_dir", "")) if cfg else Path("")

        # download_fastq
        mark_partial("download_fastq",
                     sum(1 for s in sample_ids
                         if (raw_dir / f"{s}_1.fastq.gz").exists()), n)

        # FastQC (raw) — output goes to results_dir/qc/raw/ (one zip per read file)
        fqc_dir = results_dir / "qc" / "raw"
        mark_partial("fastqc_raw",
                     sum(1 for s in sample_ids
                         if (fqc_dir / f"{s}_1_fastqc.zip").exists()), n)

        # fastp
        mark_partial("fastp_trim",
                     sum(1 for s in sample_ids
                         if (results_dir / "qc" / "fastp" / f"{s}.json").exists()), n)

        # CIRIquant
        mark_partial("ciriquant",
                     sum(1 for s in sample_ids
                         if (results_dir / "circRNA" / s / f"{s}.gtf").exists()), n)

        # STAR paired
        mark_partial("star_align",
                     sum(1 for s in sample_ids
                         if (results_dir / "circRNA" / s / "Chimeric.out.junction").exists()), n)

        # STAR mate1
        mark_partial("star_align_mate1",
                     sum(1 for s in sample_ids
                         if (results_dir / "circRNA" / s / "mate1" / "Chimeric.out.junction").exists()), n)

        # STAR mate2
        mark_partial("star_align_mate2",
                     sum(1 for s in sample_ids
                         if (results_dir / "circRNA" / s / "mate2" / "Chimeric.out.junction").exists()), n)

        # DCC
        mark_partial("dcc",
                     sum(1 for s in sample_ids
                         if (results_dir / "circRNA" / s / "DCC" / "CircCoordinates").exists()), n)

        # consensus_filter
        mark_partial("consensus_filter",
                     sum(1 for s in sample_ids
                         if (results_dir / "circRNA" / s / "high_confidence.bed").exists()), n)

    # ── Milestone-based cascade (single-output rules) ─────────────────────────
    # check_ciriquant_config: independent of results_dir; uses project-level touch file
    if (BASE_DIR / "config" / ".ciriquant_ready").exists():
        mark_done("check_ciriquant_config")

    if (results_dir / "qc" / "multiqc_report.html").exists():
        mark_done("download_fastq", "fastqc_raw", "fastp_trim", "multiqc")

    if (results_dir / "circRNA" / "count_matrix.tsv").exists():
        mark_done("download_fastq", "fastqc_raw", "fastp_trim", "multiqc",
                  "check_ciriquant_config", "ciriquant",
                  "star_align", "star_align_mate1", "star_align_mate2",
                  "dcc", "consensus_filter", "merge_counts")

    if (results_dir / "circRNA" / "circbase_annotated.tsv").exists():
        mark_done("annotate_circbase")

    if (results_dir / "circRNA" / "isoform_groups.tsv").exists():
        mark_done("assign_isoforms")

    if (results_dir / "de" / "de_results.tsv").exists():
        mark_done("de_analysis")

    if (results_dir / "de" / "biomarker_candidates.tsv").exists():
        mark_done("rank_biomarkers")

    if (results_dir / "de" / "isoform_switching.tsv").exists():
        mark_done("isoform_switching")

    if (results_dir / "report.html").exists():
        for s in stages:
            if s["status"] == "pending":
                s.update({"status": "done", "started": 1, "done": 1})

    return stages


def tail_log(n: int = 80, path: Optional[Path] = None) -> str:
    p = path or LOG_PATH
    if not p.exists():
        return "(no log file yet)"
    lines = p.read_text(errors="replace").splitlines()
    return "\n".join(lines[-n:])


def _running_gse_id() -> Optional[str]:
    """Return the gse_id of the currently running snakemake pipeline, or None.
    Parses --configfile from the main snakemake process command line.
    """
    try:
        result = subprocess.run(
            ["pgrep", "-fa", "snakemake.*workflow/Snakefile"],
            capture_output=True, text=True,
        )
        for line in result.stdout.splitlines():
            # Only look at the master snakemake process (--configfile singular,
            # not worker subprocesses that use --configfiles)
            if "--configfile " not in line or "--mode 1" in line:
                continue
            parts = line.split()
            for i, p in enumerate(parts):
                if p == "--configfile" and i + 1 < len(parts):
                    cf = parts[i + 1]
                    return Path(cf).stem  # e.g. "GSE229705"
    except Exception:
        pass
    return None


def pipeline_is_running() -> bool:
    """Check if snakemake is actually running the pipeline (not monitoring scripts)."""
    try:
        result = subprocess.run(
            ["pgrep", "-f", "snakemake.*--snakefile.*workflow/Snakefile"],
            capture_output=True, text=True,
        )
        return result.returncode == 0
    except FileNotFoundError:
        return False


def kill_pipeline() -> None:
    """Kill all snakemake-related processes robustly using pgrep + kill -9."""
    import signal
    try:
        result = subprocess.run(
            ["pgrep", "-f", "snakemake.*workflow/Snakefile"],
            capture_output=True, text=True,
        )
        pids = [int(p) for p in result.stdout.split() if p.strip().isdigit()]
        for pid in pids:
            try:
                import os
                os.kill(pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
    except Exception:
        pass


# ── Routes ────────────────────────────────────────────────────────────────────

@app.route("/")
def index():
    cfg = load_config()
    # The analysis-parameter panel always renders the paper values: config.yaml
    # is overwritten by every submission, so it only reflects the last project.
    defaults = _default_config()
    tools = defaults.get("consensus", {}).get("tools", ["ciriquant", "dcc"])
    de_method = defaults.get("de", {}).get("method", "edgeR_ciriquant")
    registry = load_registry()
    recent_jobs = list(reversed(list(registry.items())))[:5]
    # Finished example report linked from the submit page (newest GSE97239 job).
    demo_job = next((jid for jid, job in reversed(list(registry.items()))
                     if job.get("gse_id") == "GSE97239"), None)
    return render_template(
        "index.html",
        demo_job=demo_job,
        config=cfg,
        defaults=defaults,
        selected_tools=tools,
        de_method=de_method,
        running=pipeline_is_running(),
        recent_jobs=recent_jobs,
    )


@app.route("/update", methods=["POST"])
def update():
    cfg = load_config()
    # Before anything is written: both Save and Save & Run overwrite the snapshot.
    _guard_reviewer_published(cfg.get("project_id", ""))

    # Absent fields keep their current value; invalid values are rejected
    # (400), never silently replaced by a default.
    try:
        _apply_params(cfg, _parse_params(request.form))
    except ValueError as exc:
        abort(400, description=str(exc))

    # This is the one write site that takes a human-typed value directly off
    # a form field, never through fetch_study_title()'s network call -- so it
    # is tagged "manual" unconditionally, regardless of whether the typed
    # text happens to match what a GEO/SRA fetch would have returned.
    # The /update form has no study_title field; writing it unconditionally
    # blanked the title on every Save.
    if "study_title" in request.form:
        cfg["study_title"]        = request.form["study_title"].strip()
        cfg["study_title_source"] = "manual"

    save_project_snapshot(cfg)

    if request.form.get("action") == "run":
        cores = cfg["threads"] * 4
        gse_id = _validate_project_id(cfg.get("project_id", "pipeline"))
        job_id = generate_job_id(gse_id)
        log_path = job_log_path(job_id)
        user_email = (request.form.get("notify_email", "").strip()
                      or session.get("email", ""))
        _disk_root = cfg.get("data_root") or str(BASE_DIR)
        cmd = [
            _snake_bin(),
            "--snakefile", "workflow/Snakefile",
            "--configfile", _configfile_for(gse_id),
            "--cores", str(cores),
            "--resources",
            f"mem_gb={cfg.get('resources', {}).get('mem_gb', 300)}",
            f"disk_gb={disk_gb_resource(_disk_root)}",
            "--keep-going",
            "--rerun-incomplete",
        ]
        queue_add(job_id, gse_id, cmd, str(log_path), cores, user_email)
        _notify_queued(user_email, gse_id, job_id)
        return redirect(url_for("queue_page"))

    return redirect(url_for("index"))


@app.route("/run_gse", methods=["POST"])
def run_gse():
    gse_id = request.form.get("gse_id", "").strip().upper()
    cores  = max(1, min(int(request.form.get("cores", 8)), 24))
    if not gse_id:
        return redirect(url_for("index"))
    # Accession-format check first (this is the only route that triggers a
    # fresh network download off a user-supplied id), then the generic
    # path-safety check both routes share.
    gse_id = _validate_accession(gse_id)
    gse_id = _validate_project_id(gse_id)
    _guard_reviewer_published(gse_id)
    # Reject bad parameter values before any state (or network call) happens.
    overrides = _parse_params_or_400(request.form)

    # metadata is now ALWAYS metadata/{gse_id}/library_info.csv -- a pure
    # function of gse_id, computable before anything else runs. "Has this id's
    # own metadata already been prepared" is a real re-run of THIS project,
    # not of whatever project happened to be active globally before.
    _meta_path = BASE_DIR / f"metadata/{gse_id}/library_info.csv"

    # Preflight: for a genuinely new id (no local metadata yet), confirm the
    # accession actually exists BEFORE creating any state -- no config file,
    # no directory, no queue row, no notification email. This is what
    # actually prevents the docs/platform_security_notes.md incident's class
    # of problem for a *nonexistent* id (the config-isolation fix prevents it
    # resolving to a FOREIGN project's data; this prevents it from creating
    # any footprint at all when there's no real dataset behind it in the
    # first place). Skipped for an existing re-run: re-querying the network
    # on every re-run of an already-downloaded dataset would add 1-10s of
    # latency for no safety benefit, since _meta_path already proves this id
    # is real (its own data was downloaded before).
    if not _meta_path.exists():
        try:
            pre = _run_pipeline_call(["preflight-accession", gse_id], timeout=30)
        except PipelineCallTimeout:
            abort(400, description=(
                f"NCBI query timed out (30s) for {gse_id!r} -- please retry. "
                f"This does not mean the accession is wrong -- no job was created"))
        except PipelineCallError as exc:
            abort(400, description=(
                f"preflight check failed for {gse_id!r}: {exc} -- "
                f"no job was created"))
        if not pre["exists"]:
            abort(400, description=(
                f"preflight check failed for {gse_id!r}: "
                f"{pre['error'] or 'accession does not exist'} -- "
                f"no job was created"))

    job_id = generate_job_id(gse_id)
    log_path = job_log_path(job_id)

    cfg = build_project_config(gse_id, source_type="accession", threads=cores)
    assert cfg["metadata"] == f"metadata/{gse_id}/library_info.csv", (
        f"build_project_config() derived {cfg['metadata']!r}, expected the "
        f"same path used for the preflight gate above -- these must agree")

    if _meta_path.exists():
        try:
            _labels = _run_pipeline_call(["detect-group-labels", str(_meta_path)], timeout=10)
            cfg.setdefault("de", {})["tumor_label"]  = _labels["case"]
            cfg.setdefault("de", {})["normal_label"]  = _labels["control"]
        except PipelineCallError as exc:
            # Best-effort convenience prefill, not a hard requirement for
            # this route -- log and fall through to whatever default
            # tumor_label/normal_label the config already has, same as the
            # pre-refactor bare `except Exception: pass` did, but visibly.
            print(f"  [run_gse] label auto-detect failed for {gse_id}: {exc}", flush=True)

    # Auto-fetch title. Previously MISSING entirely on this route --
    # /run_manual was the only path that ever called this, so any dataset
    # created via /run_gse (the direct "paste a GSE id" entry point, likely
    # the most common one) got no title at all, regardless of whether the
    # NCBI request would have succeeded.
    _maybe_autofetch_study_title(cfg, gse_id)

    _apply_and_validate(cfg, overrides)

    if _meta_path.exists():
        page = _cache_check(cfg, gse_id, report_cache.samples_from_project(BASE_DIR, cfg))
        if page:
            return page

    save_project_snapshot(cfg)

    user_email = (request.form.get("notify_email", "").strip()
                  or session.get("email", ""))

    # If project config + metadata already exist (re-run scenario), use snakemake directly
    # to avoid the pysradb dependency in agent.py prepare_metadata step.
    _proj_cfg  = _project_config_path(gse_id)
    _meta_ready = _meta_path.exists()
    if _proj_cfg.exists() and _meta_ready:
        _disk_root = cfg.get("data_root") or str(BASE_DIR)
        cmd = [
            _snake_bin(),
            "--snakefile", "workflow/Snakefile",
            "--configfile", str(_proj_cfg.relative_to(BASE_DIR)),
            "--cores", str(cores),
            "--resources",
            f"mem_gb={cfg.get('resources', {}).get('mem_gb', 300)}",
            f"disk_gb={disk_gb_resource(_disk_root)}",
            "--keep-going",
            "--rerun-incomplete",
        ]
    else:
        # Fresh dataset: agent.py handles metadata download + snakemake launch.
        # This is the one place in the app where a project's own id (not a
        # per-sample SRR id) is passed as a download argument -- assert the
        # structural guarantee explicitly rather than relying on "this branch
        # is only reachable from /run_gse" being true by inspection forever.
        assert cfg.get("source_type") == "accession", (
            f"refusing to build an agent.py --gse download command for "
            f"{gse_id!r}: source_type={cfg.get('source_type')!r}, not 'accession'")
        cmd = [_pipeline_python(), "scripts/agent.py", "--gse", gse_id, "--cores", str(cores),
               "--config", _configfile_for(gse_id)]

    queue_add(job_id, gse_id, cmd, str(log_path), cores, user_email)
    _notify_queued(user_email, gse_id, job_id)
    return redirect(url_for("queue_page"))


@app.route("/run_manual", methods=["POST"])
def run_manual():
    """Start pipeline from manual SRR list or uploaded CSV."""
    cores      = max(1, min(int(request.form.get("cores", 8)), 24))
    project_id = _validate_project_id(request.form.get("project_id", "").strip().upper() or "CUSTOM")
    _guard_reviewer_published(project_id)
    tumor_label  = request.form.get("tumor_label",  "tumor").strip()  or "tumor"
    normal_label = request.form.get("normal_label", "normal").strip() or "normal"
    tumor_label  = _validate_condition(tumor_label, context="case label")
    normal_label = _validate_condition(normal_label, context="control label")
    # Validate on a throwaway cfg (build_project_config only reads) so both
    # per-field and cross-field errors are rejected before metadata is written.
    overrides = _parse_params_or_400(request.form)
    probe = build_project_config(project_id, source_type="local", threads=cores)
    _apply_and_validate(probe, overrides)

    # ── Build library_info rows ────────────────────────────────────────────────
    rows: list[dict] = []

    # Option A: uploaded CSV file
    # csv_text carries an uploaded file through the "already analysed" page.
    csv_file = request.files.get("csv_file")
    csv_text = request.form.get("csv_text", "")
    if csv_file and csv_file.filename:
        # Light extension sanity check (content is parsed as text regardless;
        # this just rejects an obviously-wrong upload early, e.g. an .xlsx/.bam).
        if not csv_file.filename.lower().endswith(_SAMPLE_TABLE_EXTS):
            abort(400, description="sample table must be a .csv/.tsv/.txt file "
                                   "-- submission rejected")
        # Decode as text; a binary / non-UTF-8 upload is a clear 400, not a 500.
        try:
            csv_text = csv_file.read().decode("utf-8-sig")
        except UnicodeDecodeError:
            abort(400, description="sample table is not valid UTF-8 text "
                                   "(expected a plain CSV) -- submission rejected")
    if csv_text:
        reader  = csv.DictReader(io.StringIO(csv_text))
        for line_no, r in enumerate(reader, start=2):  # row 1 is the header
            srr = (r.get("srr_id") or r.get("SRR_ID") or r.get("run") or "").strip()
            if not srr:
                continue
            # Validate before appending ANYTHING -- one bad row aborts the whole
            # upload (no partial write of the rows already seen), per the
            # requirement that a short-circuit never silently shrink the
            # sample list down to whatever happened to validate.
            srr = _validate_srr(srr, context=f"CSV row {line_no}")
            cond = (r.get("condition") or r.get("group") or "tumor").strip()
            cond = _validate_condition(cond, context=f"CSV row {line_no}")
            row = {
                "srr_id":    srr,
                "condition": cond,
                "paired":    _normalize_paired(r.get("paired")),
            }
            # Optional patient_id column -> paired DE design (~ patient + condition)
            # and a consistent cache fingerprint on re-submit. Preserved here so a
            # matched-pair upload no longer needs manual patching of the groups file.
            pid = (r.get("patient_id") or r.get("patient") or "").strip()
            if pid:
                row["patient_id"] = _validate_patient_id(pid, context=f"CSV row {line_no}")
            rows.append(row)
            if len(rows) > MAX_SAMPLES_PER_SUBMISSION:
                abort(400, description=f"too many samples in one submission "
                                       f"(limit {MAX_SAMPLES_PER_SUBMISSION}) "
                                       f"-- submission rejected")
    else:
        # Option B: manual SRR entries from the form
        srr_ids    = request.form.getlist("srr_id[]")
        conditions = request.form.getlist("condition[]")
        for i, (srr, cond) in enumerate(zip(srr_ids, conditions), start=1):
            srr  = srr.strip()
            cond = cond.strip()
            if not srr:
                continue
            srr = _validate_srr(srr, context=f"entry {i}")
            cond = _validate_condition(cond or "tumor", context=f"entry {i}")
            rows.append({"srr_id": srr, "condition": cond, "paired": "true"})
            if len(rows) > MAX_SAMPLES_PER_SUBMISSION:
                abort(400, description=f"too many samples in one submission "
                                       f"(limit {MAX_SAMPLES_PER_SUBMISSION}) "
                                       f"-- submission rejected")

    if not rows:
        return redirect(url_for("index"))

    # patient_id is all-or-none: a paired design needs every sample assigned to a
    # patient, and keeping the groups table either 2-column or 3-column (never
    # mixed) keeps its cache fingerprint well-defined. A partial column is rejected.
    _n_pid = sum(1 for r in rows if r.get("patient_id"))
    if _n_pid and _n_pid != len(rows):
        abort(400, description="patient_id must be given for every sample or for none "
                               "(a paired design needs all samples assigned to a patient) "
                               "-- submission rejected")

    # Before anything is written: is there already a report for exactly this?
    probe.setdefault("de", {}).update(tumor_label=tumor_label, normal_label=normal_label)
    extra = (("csv_text", csv_text),) if csv_text and "csv_text" not in request.form else ()
    page = _cache_check(probe, project_id, _submitted_samples(rows), extra)
    if page:
        return page

    # ── Write metadata files (shared + per-project copy) ──────────────────────
    meta_dir     = BASE_DIR / "metadata"
    proj_meta    = _project_meta_dir(project_id)
    meta_dir.mkdir(exist_ok=True)
    proj_meta.mkdir(parents=True, exist_ok=True)

    lib_path      = meta_dir     / "library_info.csv"
    grp_path      = meta_dir     / "sample_groups.csv"
    proj_lib_path = proj_meta    / "library_info.csv"
    proj_grp_path = proj_meta    / "sample_groups.csv"

    for lp in (lib_path, proj_lib_path):
        with open(lp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["srr_id", "paired"])
            w.writeheader()
            for r in rows:
                w.writerow({"srr_id": r["srr_id"], "paired": r.get("paired", "true")})

    _grp_fields = ["srr_id", "condition"] + (["patient_id"] if _n_pid else [])
    for gp in (grp_path, proj_grp_path):
        with open(gp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=_grp_fields)
            w.writeheader()
            for r in rows:
                grp_row = {"srr_id": r["srr_id"], "condition": r["condition"]}
                if _n_pid:
                    grp_row["patient_id"] = r["patient_id"]
                w.writerow(grp_row)

    # ── Update config ───────────────────────────────────────────────────────────
    cfg = build_project_config(project_id, source_type="local", threads=cores)
    _apply_params(cfg, overrides)
    assert cfg["metadata"] == str(proj_lib_path.relative_to(BASE_DIR)), (
        f"build_project_config() derived {cfg['metadata']!r} but the metadata "
        f"file was actually written to {proj_lib_path!r} -- these must agree")
    assert cfg["groups"] == str(proj_grp_path.relative_to(BASE_DIR)), (
        f"build_project_config() derived {cfg['groups']!r} but the groups "
        f"file was actually written to {proj_grp_path!r} -- these must agree")
    cfg["de"]["tumor_label"]   = tumor_label
    cfg["de"]["normal_label"]  = normal_label
    notify_email = request.form.get("notify_email", "").strip()
    if notify_email:
        cfg.setdefault("notify", {})["email_to"] = notify_email
    _maybe_autofetch_study_title(cfg, project_id)
    save_project_snapshot(cfg)

    # ── Enqueue job (FIFO) ──────────────────────────────────────────────────────
    job_id   = generate_job_id(project_id)
    log_path = job_log_path(job_id)
    user_email = notify_email or session.get("email", "")
    _disk_root = cfg.get("data_root") or str(BASE_DIR)
    cmd = [
        _snake_bin(),
        "--snakefile", "workflow/Snakefile",
        "--configfile", _configfile_for(project_id),
        "--cores", str(cores),
        "--resources", f"disk_gb={disk_gb_resource(_disk_root)}",
        "--keep-going", "--rerun-incomplete",
    ]
    queue_add(job_id, project_id, cmd, str(log_path), cores, user_email)
    _notify_queued(user_email, project_id, job_id)
    return redirect(url_for("queue_page"))


@app.route("/api/scan_fastq")
def api_scan_fastq():
    """Scan a server-side directory for paired FASTQ files.

    This route previously accepted ANY path a caller supplied with no
    confinement at all -- not even the classic ".." traversal case, since
    it took absolute paths directly: `?path=/etc` would have listed
    `/etc`'s contents (filtered to FASTQ-suffix filenames, but the full
    resolved path of every match is returned in the response regardless).
    Confined to data_root (the same root project data is created under)
    for the same reason /run_local's symlink target is confined: an
    authenticated user should be able to browse the server's own data area
    for FASTQ files to import, not arbitrary server paths."""
    path = request.args.get("path", "").strip()
    if not path:
        return jsonify({"error": "No path specified"}), 400
    p = Path(path)
    if not p.exists():
        return jsonify({"error": f"Path does not exist: {path}"}), 404
    if not p.is_dir():
        return jsonify({"error": f"Not a directory: {path}"}), 400
    _scan_root = Path(_default_config().get("data_root") or str(BASE_DIR))
    if not _is_within_root(p, _scan_root):
        return jsonify({"error": f"Path is outside the allowed root (must be under {_scan_root}): {path}"}), 403

    PAIR_PATTERNS = [
        ("_1.fastq.gz",      "_2.fastq.gz"),
        ("_R1.fastq.gz",     "_R2.fastq.gz"),
        ("_R1_001.fastq.gz", "_R2_001.fastq.gz"),
        ("_1.fq.gz",         "_2.fq.gz"),
        ("_R1.fq.gz",        "_R2.fq.gz"),
        ("_1.fastq",         "_2.fastq"),
        ("_R1.fastq",        "_R2.fastq"),
    ]

    seen: set = set()
    samples: list = []
    for r1_suf, r2_suf in PAIR_PATTERNS:
        for r1 in sorted(p.glob(f"*{r1_suf}")):
            r2 = p / (r1.name[: -len(r1_suf)] + r2_suf)
            if not r2.exists():
                continue
            base = r1.name[: -len(r1_suf)]
            if base in seen:
                continue
            seen.add(base)
            samples.append({
                "name":      base,
                "r1":        str(r1),
                "r2":        str(r2),
                "r1_name":   r1.name,
                "r2_name":   r2.name,
                "condition": "tumor",
            })

    return jsonify({"samples": samples, "count": len(samples), "path": str(p)})


@app.route("/run_local", methods=["POST"])
def run_local():
    """Start pipeline with local FASTQ files (server-side paths via symlinks)."""
    project_id   = _validate_project_id(request.form.get("project_id", "").strip().upper() or "LOCAL")
    _guard_reviewer_published(project_id)
    tumor_label  = request.form.get("tumor_label",  "tumor").strip() or "tumor"
    normal_label = request.form.get("normal_label", "normal").strip() or "normal"
    cores        = max(1, min(int(request.form.get("cores", 8)), 24))
    samples_json = request.form.get("samples_json", "[]")

    try:
        samples = json.loads(samples_json)
    except json.JSONDecodeError:
        return "Invalid samples JSON", 400

    if not samples:
        return redirect(url_for("index"))

    tumor_label  = _validate_condition(tumor_label, context="case label")
    normal_label = _validate_condition(normal_label, context="control label")
    if not isinstance(samples, list) or not all(isinstance(s, dict) for s in samples):
        abort(400, description="invalid samples list")
    for i, s in enumerate(samples, start=1):
        name = str(s.get("name") or "").strip()
        if name:
            _validate_sample_name(name, context=f"sample {i}")
        _validate_condition(str(s.get("condition") or "tumor"), context=f"sample {i}")

    overrides = _parse_params_or_400(request.form)

    cfg     = build_project_config(project_id, source_type="local", threads=cores)
    _apply_and_validate(cfg, overrides)
    raw_dir = Path(cfg["raw_dir"])

    # Before any directory or symlink is touched: is there already a report for exactly this?
    probe = copy.deepcopy(cfg)
    probe.setdefault("de", {}).update(tumor_label=tumor_label, normal_label=normal_label)
    submitted = []
    for s in samples:
        name, r1, r2 = [(s.get(k) or "").strip() for k in ("name", "r1", "r2")]
        if not name or not r1:
            continue
        row = {"srr_id": name, "condition": (s.get("condition") or "tumor").strip()}
        for n, target in (("1", r1), ("2", r2)):
            if target and _is_within_root(Path(target), raw_dir.resolve().parent):
                row[f"fastq_{n}"] = report_cache.file_identity(target)
        submitted.append(row)
    page = _cache_check(probe, project_id, _submitted_samples(submitted))
    if page:
        return page

    raw_dir.mkdir(parents=True, exist_ok=True)

    # Allowed root: parent of raw_dir (e.g. /home3/choukaihsuan/)
    # Symlink targets must resolve under this prefix to prevent path traversal.
    _fastq_allowed_root = Path(cfg.get("raw_dir", "")).resolve().parent

    rows: list = []
    for s in samples:
        name = (s.get("name") or "").strip()
        r1   = (s.get("r1")   or "").strip()
        r2   = (s.get("r2")   or "").strip()
        cond = (s.get("condition") or "tumor").strip()
        if not name or not r1:
            continue
        for link, target in [(raw_dir / f"{name}_1.fastq.gz", r1),
                             (raw_dir / f"{name}_2.fastq.gz", r2)]:
            if link.exists() or link.is_symlink():
                link.unlink()
            if target:
                # Validate target resolves within allowed root (prevent symlink/
                # path-traversal attack). _is_within_root() resolves both sides
                # and checks real containment -- not a string-prefix match,
                # which would also wrongly accept a sibling directory whose
                # name happens to start with the allowed root's name.
                try:
                    if not _is_within_root(Path(target), _fastq_allowed_root):
                        app.logger.warning(
                            f"run_local: rejected symlink target outside allowed root: {target}")
                        continue
                except Exception:
                    continue
                link.symlink_to(target)
        rows.append({"srr_id": name, "condition": cond})

    if not rows:
        return redirect(url_for("index"))

    meta_dir  = BASE_DIR / "metadata"
    proj_meta = _project_meta_dir(project_id)
    meta_dir.mkdir(exist_ok=True)
    proj_meta.mkdir(parents=True, exist_ok=True)

    for lp in (meta_dir / "library_info.csv", proj_meta / "library_info.csv"):
        with open(lp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["srr_id", "paired"])
            w.writeheader()
            for r in rows:
                w.writerow({"srr_id": r["srr_id"], "paired": "true"})

    for gp in (meta_dir / "sample_groups.csv", proj_meta / "sample_groups.csv"):
        with open(gp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["srr_id", "condition"])
            w.writeheader()
            for r in rows:
                w.writerow({"srr_id": r["srr_id"], "condition": r["condition"]})

    assert cfg["metadata"] == str((proj_meta / "library_info.csv").relative_to(BASE_DIR)), (
        f"build_project_config() derived {cfg['metadata']!r} but the metadata "
        f"file was actually written under {proj_meta!r} -- these must agree")
    assert cfg["groups"] == str((proj_meta / "sample_groups.csv").relative_to(BASE_DIR)), (
        f"build_project_config() derived {cfg['groups']!r} but the groups "
        f"file was actually written under {proj_meta!r} -- these must agree")
    cfg.setdefault("de", {})["tumor_label"]  = tumor_label
    cfg["de"]["normal_label"]                = normal_label
    notify_email = request.form.get("notify_email", "").strip()
    if notify_email:
        cfg.setdefault("notify", {})["email_to"] = notify_email

    # Local FASTQ projects are usually given an arbitrary label (default
    # "LOCAL"), not an NCBI accession, so this will mostly return
    # ("", "fetch_failed") via fetch_study_title()'s format-mismatch branch --
    # included anyway for the case where the project_id the user typed
    # happens to be a real accession (e.g. re-importing local copies of a
    # published dataset's FASTQs under its own GSE id), and for consistency
    # with every other project-creating route.
    _maybe_autofetch_study_title(cfg, project_id)

    save_project_snapshot(cfg)

    job_id     = generate_job_id(project_id)
    log_path   = job_log_path(job_id)
    user_email = notify_email or session.get("email", "")
    _disk_root = cfg.get("data_root") or str(BASE_DIR)
    cmd = [
        _snake_bin(),
        "--snakefile", "workflow/Snakefile",
        "--configfile", _configfile_for(project_id),
        "--cores", str(cores),
        "--resources", f"disk_gb={disk_gb_resource(_disk_root)}",
        "--keep-going", "--rerun-incomplete",
    ]
    queue_add(job_id, project_id, cmd, str(log_path), cores, user_email)
    _notify_queued(user_email, project_id, job_id)
    return redirect(url_for("queue_page"))


@app.route("/status")
def status():
    registry = load_registry()
    if registry:
        latest = list(registry.keys())[-1]
        return redirect(url_for("status_job", job_id=latest))
    return render_template(
        "status.html",
        log=tail_log(),
        running=pipeline_is_running(),
        job=None,
        job_id=None,
    )


@app.route("/queue")
def queue_page():
    _self_heal_failed_jobs()
    jobs = queue_list()
    pending_pos = 0
    ext_gse = _running_gse_id()  # gse_id of externally-started pipeline (or None)
    for j in jobs:
        if j["status"] == "pending":
            pending_pos += 1
            j["position"] = pending_pos
        else:
            j["position"] = None
        # Mark jobs whose pipeline is running outside the queue system
        j["running_externally"] = (
            j["status"] == "failed"
            and ext_gse is not None
            and j["gse_id"].upper() == ext_gse.upper()
        )
    return render_template("queue.html", jobs=jobs, ext_gse=ext_gse)


@app.route("/api/queue")
def api_queue():
    _self_heal_failed_jobs()
    jobs = queue_list()
    return jsonify({"jobs": jobs, "count": len(jobs)})


@app.route("/api/queue/position/<job_id>")
def api_queue_position(job_id: str):
    qjob = queue_get(job_id)
    if qjob is None:
        return jsonify({"job_id": job_id, "status": "unknown", "position": 0})
    pos = queue_position(job_id) if qjob["status"] == "pending" else 0
    return jsonify({
        "job_id":   job_id,
        "status":   qjob["status"],
        "position": pos,
        "gse_id":   qjob["gse_id"],
        "submitted_at": qjob["submitted_at"],
    })


@app.route("/status/<job_id>")
def status_job(job_id: str):
    registry = load_registry()
    job = registry.get(job_id)
    # Job might be queued but not yet started (not in registry yet)
    qjob = queue_get(job_id)
    if job is None and qjob is None:
        return render_template(
            "status.html",
            log=f"Job ID not found: {job_id}",
            running=False,
            job=None,
            job_id=job_id,
            queue_status=None,
        ), 404
    # Pending job: not started yet, show queue position
    if qjob and qjob["status"] == "pending":
        pos = queue_position(job_id)
        return render_template(
            "status.html",
            log="",
            running=False,
            job={"job_id": job_id, "gse_id": qjob["gse_id"],
                 "start_time": qjob["submitted_at"], "cores": qjob["cores"],
                 "log": f"logs/pipeline_{job_id}.log"},
            job_id=job_id,
            queue_status={"status": "pending", "position": pos},
        )
    log_path = BASE_DIR / (job or {}).get("log", f"logs/pipeline_{job_id}.log")
    return render_template(
        "status.html",
        log=tail_log(path=log_path),
        running=pipeline_is_running(),
        job=job or qjob,
        job_id=job_id,
        queue_status={"status": qjob["status"]} if qjob else None,
    )


@app.route("/status-query")
def status_query():
    job_id = request.args.get("job_id", "").strip()
    if not job_id:
        return redirect(url_for("index"))
    return redirect(url_for("status_job", job_id=job_id))


@app.route("/api/log")
def api_log():
    job_id = request.args.get("job")
    path: Optional[Path] = None
    if job_id:
        registry = load_registry()
        job = registry.get(job_id)
        if job:
            path = BASE_DIR / job["log"]
    return jsonify({"log": tail_log(50, path=path), "running": pipeline_is_running()})


@app.route("/api/progress")
def api_progress():
    job_id = request.args.get("job")
    path: Optional[Path] = None
    gse_id = None
    if job_id:
        registry = load_registry()
        job = registry.get(job_id)
        if job:
            path = BASE_DIR / job["log"]
            gse_id = job.get("gse_id")
    log_text = (path or LOG_PATH).read_text(errors="replace") \
               if (path or LOG_PATH).exists() else ""
    data = parse_log_progress(log_text)
    data["running"] = pipeline_is_running()
    # Supplement with filesystem evidence so status survives web_ui restarts
    report_exists = False
    qc_exists = False
    if gse_id:
        cfg = _load_existing_project_config_or_none(gse_id)
        results_dir = cfg.get("results_dir", "") if cfg else ""
        if results_dir:
            data["stages"] = _infer_stages_from_files(results_dir, data["stages"], cfg)
            report_exists = (Path(results_dir) / "report.html").exists()
            qc_exists = (Path(results_dir) / "qc" / "multiqc_report.html").exists()
            if report_exists:
                # report.html existing is unambiguous proof the whole pipeline
                # finished. Without this, a job whose own log couldn't be
                # parsed for a final "X of Y steps" summary (e.g. web_ui was
                # restarted after the run completed, or the job_id wasn't in
                # the in-memory registry) would show all stages below as done
                # while the progress bar above stayed stuck at "0 / 0" / idle.
                data["finished_count"] = len(data["stages"])
                data["total_count"] = len(data["stages"])
                data["running"] = False
                data["completed"] = True
    data["report_exists"] = report_exists
    data["qc_exists"] = qc_exists
    return jsonify(data)


# Generic, content-free titles NCBI auto-generates when a submitter never
# provided a real one (e.g. "Homo sapiens Transcriptome or Gene expression",
# seen verbatim from both db=bioproject's project_title and db=sra's Study
# name for PRJNA553289 during this feature's own verification) -- these are
# worse than no title at all, since they read as a real answer but carry no
# information. Applied uniformly to every source, not just bioproject.
_GENERIC_TITLE_RE = re.compile(
    r'^[A-Z][a-z]+ [a-z]+ (Transcriptome|Genome|Raw sequence reads)')

# db=sra's esummary wraps its real content in an "expxml" field that is
# itself an XML-ish string, not structured JSON. A single narrow regex pulls
# just the one attribute needed; expxml is untrusted external content from
# NCBI, and handing an entire XML parser a blob of it is a bigger attack
# surface than matching one attribute pattern.
_SRA_STUDY_NAME_RE = re.compile(r'<Study[^>]*\sname="([^"]*)"')

# eUtils request identification, per NCBI's usage guidelines -- this app's
# name, not a contact address. The user who runs this pipeline declined to
# publish their own email in an outbound request header/query string, which
# is their call to make; `tool` alone is sufficient for NCBI's own stated
# purpose (identifying which software is making the request), `email` is not
# required to get the normal (non-API-key) 3 req/sec rate, and nothing here
# depends on NCBI being able to reach back to a human.
_EUTILS_TOOL_PARAM = "tool=circDEX"


def _normalize_ws(text: str) -> str:
    """Collapse runs of whitespace to a single space. GEO's own esummary
    title text sometimes contains doubled spaces verbatim (seen in
    GSE121842's actual GEO record, not a transcription error on this side) --
    comparing a freshly-fetched title against a stored one for the
    study_title_source backfill must not report a mismatch over whitespace
    NCBI itself is inconsistent about. Applied to every source uniformly,
    not special-cased for GEO, since the next source to show this quirk is
    only a matter of which record happens to have it."""
    return " ".join((text or "").split())


def _reject_if_generic(title: str, source: str) -> tuple:
    title = _normalize_ws(title)
    if title and _GENERIC_TITLE_RE.match(title):
        return "", "generic_rejected"
    return title, source


def fetch_study_title(accession: str) -> tuple:
    """Single entry point for fetching a dataset's study title from NCBI --
    used by every route that creates a project config, instead of each
    maintaining its own copy (that duplication is exactly how /run_gse ended
    up never fetching a title at all; see docs/platform_security_notes.md).

    Returns (text, source), where source is always exactly one of:
    "geo", "sra_study", "bioproject_desc", "generic_rejected", "fetch_failed".
    ("manual" is NOT returned by this function -- it's set by the one write
    site, /update, that takes a human-typed value directly, never through
    a network fetch.)

    Dispatch is purely by accession format, matching exactly what each
    prefix's own dedicated eUtils db actually returns useful content from
    (verified empirically, not assumed symmetric across prefixes -- SRP's
    best source is db=sra's Study name; PRJNA's is db=bioproject's
    project_description, NOT its project_title, which was observed to be
    exactly the kind of generic placeholder _GENERIC_TITLE_RE exists to
    catch). GSE failing does not fall back to SRA -- a GSE id's own GEO
    record is authoritative for it; treating a fallback's answer as
    equivalent would blur exactly the "where did this text come from"
    question this function and its source tag exist to answer.

    Never raises: a request failure, timeout, or unexpected response shape
    all return ("", "fetch_failed") -- logged with the accession, db, and
    exception type/message first, not silently swallowed. The previous
    version's bare `except Exception: return ""` is exactly why it was
    impossible to tell, after the fact, whether GSE229705's empty title came
    from a failed request or something else -- there was nothing left to
    look at."""
    acc = (accession or "").strip().upper()
    try:
        if re.match(r'^GSE\d+$', acc):
            # GEO's Series UID is "200" + the GSE number zero-padded to 6
            # digits -- NOT a bare concatenation. Missing the zfill(6) silently
            # breaks every GSE accession under 6 digits (verified against
            # GSE58135/GSE77509/GSE97239 during this feature's own testing:
            # "200" + "58135" produces an 8-digit UID that matches no record,
            # so esummary.fcgi returns an empty result and this fell through
            # to fetch_failed with no indication the UID itself was wrong).
            uid = "200" + acc[3:].zfill(6)
            url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
                   f"?db=gds&id={uid}&retmode=json&{_EUTILS_TOOL_PARAM}")
            with urllib.request.urlopen(url, timeout=8) as resp:
                data = json.loads(resp.read())
            title = data.get("result", {}).get(uid, {}).get("title", "")
            if not title:
                return "", "fetch_failed"
            return _reject_if_generic(title, "geo")

        elif re.match(r'^SRP\d+$', acc):
            search_url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
                          f"?db=sra&term={acc}&retmode=json&{_EUTILS_TOOL_PARAM}")
            with urllib.request.urlopen(search_url, timeout=8) as resp:
                sdata = json.loads(resp.read())
            ids = sdata.get("esearchresult", {}).get("idlist", [])
            if not ids:
                return "", "fetch_failed"
            sum_url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
                       f"?db=sra&id={ids[0]}&retmode=json&{_EUTILS_TOOL_PARAM}")
            with urllib.request.urlopen(sum_url, timeout=8) as resp:
                data = json.loads(resp.read())
            expxml = data.get("result", {}).get(ids[0], {}).get("expxml", "")
            m = _SRA_STUDY_NAME_RE.search(expxml)
            if not m:
                return "", "fetch_failed"
            title = html.unescape(m.group(1))
            if not title:
                return "", "fetch_failed"
            return _reject_if_generic(title, "sra_study")

        elif re.match(r'^PRJNA\d+$', acc):
            search_url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
                          f"?db=bioproject&term={acc}&retmode=json&{_EUTILS_TOOL_PARAM}")
            with urllib.request.urlopen(search_url, timeout=8) as resp:
                sdata = json.loads(resp.read())
            ids = sdata.get("esearchresult", {}).get("idlist", [])
            if not ids:
                return "", "fetch_failed"
            sum_url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
                       f"?db=bioproject&id={ids[0]}&retmode=json&{_EUTILS_TOOL_PARAM}")
            with urllib.request.urlopen(sum_url, timeout=8) as resp:
                data = json.loads(resp.read())
            desc = data.get("result", {}).get(ids[0], {}).get("project_description", "")
            if not desc:
                return "", "fetch_failed"
            return _reject_if_generic(desc, "bioproject_desc")

        else:
            return "", "fetch_failed"
    except Exception as exc:
        print(f"[fetch_study_title] failed for accession={acc!r}: "
              f"{type(exc).__name__}: {exc}", file=_sys.stderr)
        return "", "fetch_failed"


def _maybe_autofetch_study_title(cfg: dict, accession: str) -> None:
    """Set cfg['study_title']/cfg['study_title_source'] via fetch_study_title(),
    unless a human already typed a title through /update's settings form
    ("manual" source) -- a manual entry is a deliberate choice and must never
    be silently clobbered by a later automatic fetch, no matter which route
    (/run_gse, /run_manual, /run_local) happens to re-save this project's
    config afterward. This is a single explicit branch every such route
    calls, not a rule each caller has to remember to apply itself -- the
    previous "if not cfg.get('study_title')" check at each call site had no
    way to express "but don't touch it if it was set on purpose."""
    if cfg.get("study_title") and cfg.get("study_title_source") == "manual":
        return
    cfg["study_title"], cfg["study_title_source"] = fetch_study_title(accession)


@app.route("/api/preflight")
def api_preflight():
    """Validate-only existence/scale check for an accession, with ZERO side
    effects -- no config written, no directory created, no queue row, no
    subprocess. This is the route a "check before submit" UI control should
    call; /run_gse also calls preflight_accession() itself for a genuinely
    new id before creating any state, so this endpoint is for showing the
    user what to expect before they click submit, not the only enforcement
    point (the server-side one in /run_gse is -- never trust the client to
    have called this first)."""
    gse_id = request.args.get("accession", "").strip().upper()
    if not gse_id:
        return jsonify({"error": "missing accession"}), 400
    gse_id = _validate_accession(gse_id)
    try:
        result = _run_pipeline_call(["preflight-accession", gse_id], timeout=30)
    except PipelineCallTimeout:
        return jsonify({
            "error": "NCBI query timed out (30s) -- please retry. "
                     "This does not mean the accession is wrong.",
            "accession": gse_id,
        }), 504
    except PipelineCallError as exc:
        return jsonify({"error": str(exc), "accession": gse_id}), 502
    result["accession"] = gse_id
    result["total_bytes_human"] = (
        _human_bytes(result["total_bytes"]) if result["total_bytes"] else None)
    return jsonify(result)


def _human_bytes(n: int) -> str:
    size = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if size < 1024 or unit == "TB":
            return f"{size:.1f} {unit}"
        size /= 1024
    return f"{size:.1f} TB"


@app.route("/api/detect_labels")
def api_detect_labels():
    """Detect case/control labels and GEO title for a given GSE."""
    gse_id = request.args.get("gse", "").strip().upper()
    if not gse_id:
        return jsonify({"error": "missing gse"}), 400

    # Fetch title from NCBI eUtils for frontend preview only -- not written to
    # any config here (non-blocking; empty string on any failure).
    geo_title, _ = fetch_study_title(gse_id)

    # Look for metadata in standard locations
    candidates = [
        BASE_DIR / "metadata" / gse_id / "library_info.csv",
        BASE_DIR / "metadata" / "library_info.csv",
    ]
    meta_path = next((p for p in candidates if p.exists()), None)
    if meta_path is None:
        return jsonify({"detected": False, "case": "tumor", "control": "normal",
                        "geo_title": geo_title, "note": "metadata not found yet"})

    try:
        labels = _run_pipeline_call(["detect-group-labels", str(meta_path)], timeout=10)
        return jsonify({"detected": True, "case": labels["case"], "control": labels["control"],
                        "rows": labels["rows"], "geo_title": geo_title})
    except PipelineCallError as exc:
        return jsonify({"detected": False, "case": "tumor", "control": "normal",
                        "geo_title": geo_title, "error": str(exc)})


@app.route("/report/<job_id>")
def serve_report(job_id: str):
    """Serve the HTML report, rewriting the MultiQC placeholder to the /qc/ URL."""
    from flask import abort, Response
    registry = load_registry()
    job = registry.get(job_id)
    if not job:
        abort(404)
    gse_id = job["gse_id"]
    cfg = _load_existing_project_config_or_404(gse_id)
    results_dir = cfg.get("results_dir", "")
    report_path = Path(results_dir) / "report.html"
    if not report_path.exists():
        abort(404)
    html = report_path.read_text(encoding="utf-8", errors="replace")
    html = html.replace("__MULTIQC_URL__", f"/qc/{job_id}", 1)
    return Response(html, mimetype="text/html")


@app.route("/report/dataset/<gse_id>")
def serve_report_by_dataset(gse_id: str):
    """Serve a dataset's report by accession, independent of the job registry.
    The cross-dataset table keys on the accession and every dataset shown there
    has results on disk, so this links them all -- including early datasets whose
    registry entries were lost. _load_existing_project_config_or_404 validates the
    id (the path-traversal choke point) and 404s when no such project exists."""
    from flask import abort, Response
    cfg = _load_existing_project_config_or_404(gse_id)
    results_dir = cfg.get("results_dir", "")
    report_path = Path(results_dir) / "report.html"
    if not report_path.exists():
        abort(404)
    html = report_path.read_text(encoding="utf-8", errors="replace")
    # Older reports use the MultiQC placeholder; point it at a registry job's /qc/
    # when one exists (newer reports embed MultiQC as a data: iframe and have no
    # placeholder, so this is a no-op for them).
    if "__MULTIQC_URL__" in html:
        _reg = load_registry()
        _jid = next((k for k, v in _reg.items()
                     if str(v.get("gse_id", "")).strip().upper() == str(gse_id).strip().upper()), None)
        html = html.replace("__MULTIQC_URL__", f"/qc/{_jid}" if _jid else "about:blank", 1)
    return Response(html, mimetype="text/html")


@app.route("/download/<job_id>")
def download_report(job_id: str):
    """Force-download the HTML report."""
    from flask import send_file, abort
    registry = load_registry()
    job = registry.get(job_id)
    if not job:
        abort(404)
    gse_id = job["gse_id"]
    cfg = _load_existing_project_config_or_404(gse_id)
    results_dir = cfg.get("results_dir", "")
    report_path = Path(results_dir) / "report.html"
    if not report_path.exists():
        abort(404)
    return send_file(str(report_path), mimetype="text/html",
                     as_attachment=True, download_name=f"{gse_id}_report.html")


@app.route("/qc/<job_id>")
def serve_qc(job_id: str):
    """Serve the MultiQC report for a finished job."""
    from flask import send_file
    registry = load_registry()
    job = registry.get(job_id)
    if not job:
        return "<h2>Job not found.</h2>", 404
    gse_id = job["gse_id"]
    cfg = _load_existing_project_config_or_404(gse_id)
    results_dir = cfg.get("results_dir", "")
    qc_path = Path(results_dir) / "qc" / "multiqc_report.html"
    if not qc_path.exists():
        return (
            f"<html><head><meta charset='utf-8'></head><body style='font-family:sans-serif;padding:40px'>"
            f"<h2>⏳ MultiQC report not generated yet</h2>"
            f"<p>MultiQC runs only after FastQC completes for every sample.<br>"
            f"Some samples are still downloading or in QC — please wait until the pipeline finishes and try again.</p>"
            f"<p style='color:#888'>Expected path: {qc_path}</p>"
            f"<a href='javascript:history.back()'>← Back</a>"
            f"</body></html>"
        ), 202
    return send_file(str(qc_path), mimetype="text/html",
                     as_attachment=False, download_name=f"{gse_id}_multiqc_report.html")


# ── Cross-dataset analysis ────────────────────────────────────────────────────

# Known metadata for each dataset (cancer type, comparison, etc.)
_DATASET_META = {
    "GSE113230":  {"cancer": "Triple-Negative Breast Cancer",  "cancer_zh": "三陰性乳癌",    "organ": "Breast",    "n_pairs": 3},
    "GSE58135":   {"cancer": "Breast Cancer",                   "cancer_zh": "乳癌",          "organ": "Breast",    "n_pairs": 5},
    "GSE323364":  {"cancer": "TNBC Cell Line (EZH2i)",          "cancer_zh": "TNBC 細胞株",   "organ": "Cell Line", "n_pairs": 3},
    "GSE133998":  {"cancer": "Breast Cancer",                   "cancer_zh": "乳癌",          "organ": "Breast",    "n_pairs": 6},
    "SRP156355":  {"cancer": "Early-stage IDC Breast Cancer",   "cancer_zh": "早期乳癌 IDC",  "organ": "Breast",    "n_pairs": 6},
    "GSE77509":   {"cancer": "Hepatocellular Carcinoma",        "cancer_zh": "肝癌 HCC",      "organ": "Liver",     "n_pairs": 6},
    "GSE130078":  {"cancer": "Esophageal Squamous Carcinoma",   "cancer_zh": "食道鱗狀癌 ESCC","organ": "Esophagus","n_pairs": 6},
    "GSE248612":  {"cancer": "Gastric Cancer",                  "cancer_zh": "胃癌",          "organ": "Stomach",   "n_pairs": 6},
    "GSE221107":  {"cancer": "Prostate Cancer",                 "cancer_zh": "攝護腺癌",      "organ": "Prostate",  "n_pairs": 4},
    "PRJNA553289":{"cancer": "Small Cell Lung Cancer",          "cancer_zh": "小細胞肺癌 SCLC","organ": "Lung",     "n_pairs": 6},
    "GSE229705":  {"cancer": "Lung Adenocarcinoma",             "cancer_zh": "肺腺癌 LUAD",   "organ": "Lung",      "n_pairs": 6},
    "GSE148036":  {"cancer": "Lung Adenocarcinoma",             "cancer_zh": "肺腺癌 LUAD",   "organ": "Lung",      "n_pairs": 5},
    "GSE121842":  {"cancer": "Colorectal Cancer",               "cancer_zh": "大腸直腸癌 CRC","organ": "Colon",     "n_pairs": 3},
    "GSE136569":  {"cancer": "Pancreatic Ductal Adenocarcinoma","cancer_zh": "胰臟癌 PDAC",   "organ": "Pancreas",  "n_pairs": 5},
    "GSE143797":  {"cancer": "Nasopharyngeal Carcinoma",        "cancer_zh": "鼻咽癌 NPC",    "organ": "Nasopharynx","n_pairs": 4},
    "GSE108735":  {"cancer": "Renal Cell Carcinoma",            "cancer_zh": "腎細胞癌 RCC",  "organ": "Kidney",    "n_pairs": 7},
    "GSE171011":  {"cancer": "Papillary Thyroid Cancer",        "cancer_zh": "甲狀腺乳突癌 PTC","organ": "Thyroid", "n_pairs": 4},
    "GSE97239":   {"cancer": "Bladder Cancer",                  "cancer_zh": "膀胱癌",          "organ": "Bladder", "n_pairs": 3},
    "GSE192410":  {"cancer": "Ovarian Cancer",                  "cancer_zh": "卵巢癌",          "organ": "Ovary",   "n_pairs": 3},
    "GSE192849":  {"cancer": "Node-positive Breast Cancer",     "cancer_zh": "淋巴結陽性乳癌",  "organ": "Breast",  "n_pairs": 3},
}


def _load_cross_dataset_data() -> dict:
    """Read all completed project configs and their DE/annotation results."""
    import pandas as pd

    projects_dir = BASE_DIR / "config" / "projects"
    results = {}

    for yaml_file in sorted(projects_dir.glob("*.yaml")):
        gse_id = yaml_file.stem
        try:
            with open(yaml_file) as f:
                cfg = yaml.safe_load(f) or {}
        except Exception:
            continue

        results_dir = cfg.get("results_dir", "")
        if not results_dir:
            continue

        de_file = Path(results_dir) / "de" / "de_results.tsv"
        if not de_file.exists():
            continue

        try:
            import pandas as pd
            df = pd.read_csv(de_file, sep="\t", low_memory=False)
            if "circ_id" not in df.columns:
                continue

            de_cfg  = cfg.get("de", {})
            fdr     = float(de_cfg.get("fdr_cutoff", 0.05))
            lfc_thr = float(de_cfg.get("log2fc_cutoff", 1.0))
            sig_by  = de_cfg.get("de_sig_by", "pvalue")
            # de_results.tsv uses lowercase columns: pvalue / padj
            # Older runs may use PValue / FDR_bsj — try both casings
            p_col_candidates = (
                ["pvalue", "PValue"]   if sig_by == "pvalue"
                else ["padj", "FDR_bsj", "PValue"]
            )
            p_col = next((c for c in p_col_candidates if c in df.columns), None)
            if not p_col or "log2FC" not in df.columns:
                continue

            df["circ_id"] = df["circ_id"].astype(str)
            sig_mask = (df[p_col] < fdr) & (df["log2FC"].abs() > lfc_thr)
            sig = df[sig_mask].copy()

            # Gene names from isoform_groups.tsv
            gene_map: dict = {}
            tx_map: dict = {}
            iso_file = Path(results_dir) / "circRNA" / "isoform_groups.tsv"
            if iso_file.exists():
                try:
                    iso = pd.read_csv(iso_file, sep="\t", low_memory=False)
                    if "circ_id" in iso.columns and "gene_name" in iso.columns:
                        gene_map = dict(zip(iso["circ_id"].astype(str),
                                            iso["gene_name"].astype(str)))
                    # transcript_id only present in isoform_groups.tsv produced
                    # after the transcript-id annotation change; absent -> empty.
                    if "circ_id" in iso.columns and "transcript_id" in iso.columns:
                        tx_map = {k: v for k, v in zip(iso["circ_id"].astype(str),
                                                       iso["transcript_id"].astype(str))
                                  if v and str(v) not in ("nan", "None", "")}
                except Exception:
                    pass

            # CircBase IDs from circbase_annotated.tsv
            cb_map: dict = {}
            cb_file = Path(results_dir) / "circRNA" / "circbase_annotated.tsv"
            if cb_file.exists():
                try:
                    cb = pd.read_csv(cb_file, sep="\t", low_memory=False)
                    if "circ_id" in cb.columns and "circbase_id" in cb.columns:
                        known = cb[cb.get("in_circbase", pd.Series(dtype=int)) == 1] if "in_circbase" in cb.columns else cb[cb["circbase_id"] != "novel"]
                        cb_map = dict(zip(known["circ_id"].astype(str),
                                          known["circbase_id"].astype(str)))
                except Exception:
                    pass

            results[gse_id] = {
                "n_tested":    int(len(df)),
                "n_sig":       int(len(sig)),
                "n_up":        int((sig["log2FC"] > 0).sum()),
                "n_down":      int((sig["log2FC"] < 0).sum()),
                "sig_ids":     set(sig["circ_id"].tolist()),
                "lfc_map":     dict(zip(sig["circ_id"].tolist(),
                                        sig["log2FC"].round(3).tolist())),
                "pval_map":    dict(zip(sig["circ_id"].tolist(),
                                        sig[p_col].tolist())),
                "type_map":    dict(zip(df["circ_id"].tolist(),
                                        df.get("Type", df.get("type_", "")).tolist()))
                                if "Type" in df.columns else {},
                "gene_map":    gene_map,
                "tx_map":      tx_map,
                "cb_map":      cb_map,
                "study_title": cfg.get("study_title", ""),
                "tumor_label": de_cfg.get("tumor_label", "tumor"),
                "normal_label": de_cfg.get("normal_label", "normal"),
                "is_legacy_generation": is_legacy_biomarker_generation(results_dir),
            }
        except Exception as exc:
            print(f"[cross_dataset] Error loading {gse_id}: {exc}", file=_sys.stderr)

    return results


@app.route("/cross_dataset")
def cross_dataset():
    dataset_results = _load_cross_dataset_data()

    if not dataset_results:
        return render_template("cross_dataset.html",
                               datasets={}, dataset_order=[],
                               recurrent=[], heatmap_json="null",
                               organ_groups={}, organ_groups_json="{}",
                               upset_json="null",
                               dataset_meta=_DATASET_META, report_urls={},
                               total_datasets=0, total_recurrent=0)

    # Canonical dataset order: tissue first, then by n_sig descending
    def _sort_key(gse_id: str) -> tuple:
        meta = _DATASET_META.get(gse_id, {})
        is_cell_line = 1 if "cell" in meta.get("organ", "").lower() else 0
        return (is_cell_line, -dataset_results[gse_id].get("n_sig", 0))

    dataset_order = sorted(dataset_results.keys(), key=_sort_key)

    # Count how many datasets each circRNA appears in
    from collections import Counter
    id_counter: Counter = Counter()
    for res in dataset_results.values():
        # sorted(), not a bare set iteration: a Python set's string iteration
        # order is hash-randomized per process, and this loop's order feeds
        # id_counter's insertion order, which feeds recurrent.sort()'s
        # tie-break below for circRNAs sharing both n_datasets and
        # avg_abs_lfc -- a tie there would otherwise resolve differently
        # across runs, on the one list a reader sees directly.
        for cid in sorted(res["sig_ids"]):
            id_counter[cid] += 1

    # Build recurrent list (≥2 datasets)
    recurrent = []
    for cid, n_ds in id_counter.most_common():
        if n_ds < 2:
            break

        appearances: dict = {}
        for gse_id in dataset_order:
            res = dataset_results.get(gse_id, {})
            if cid in res.get("sig_ids", set()):
                appearances[gse_id] = {
                    "lfc":  res["lfc_map"].get(cid, 0.0),
                    "pval": res["pval_map"].get(cid, 1.0),
                }

        # Prefer gene_name / cb_id from datasets where available
        gene_name = next((dataset_results[g]["gene_map"].get(cid, "")
                          for g in dataset_order if cid in dataset_results.get(g, {}).get("gene_map", {})),
                         "")
        cb_id = next((dataset_results[g]["cb_map"].get(cid, "")
                      for g in dataset_order if cid in dataset_results.get(g, {}).get("cb_map", {})),
                     "")
        transcript_id = next((dataset_results[g]["tx_map"].get(cid, "")
                              for g in dataset_order if cid in dataset_results.get(g, {}).get("tx_map", {})),
                             "")

        lfcs = [v["lfc"] for v in appearances.values()]
        all_up = all(l > 0 for l in lfcs)
        all_dn = all(l < 0 for l in lfcs)
        direction = "up" if all_up else ("down" if all_dn else "mixed")

        # Cancer type labels for the datasets where this circRNA is significant
        organs = sorted({_DATASET_META.get(g, {}).get("organ", g)
                         for g in appearances})

        recurrent.append({
            "circ_id":     cid,
            "gene_name":   gene_name or "—",
            "transcript_id": transcript_id or "—",
            "circbase_id": cb_id or "novel",
            "n_datasets":  n_ds,
            "appearances": appearances,
            "direction":   direction,
            "avg_abs_lfc": round(sum(abs(l) for l in lfcs) / len(lfcs), 2),
            "organs":      organs,
        })

    # Sort: n_datasets desc → avg_abs_lfc desc
    recurrent.sort(key=lambda x: (-x["n_datasets"], -x["avg_abs_lfc"]))

    # Build heatmap JSON: top 60 recurrent circRNAs × all datasets
    import json as _json
    top_n = 60
    top_r = recurrent[:top_n]
    heatmap_payload = {
        "circ_ids":  [r["circ_id"]    for r in top_r],
        "gene_names":[r["gene_name"]  for r in top_r],
        "cb_ids":    [r["circbase_id"] for r in top_r],
        "datasets":  dataset_order,
        "matrix":    [
            [r["appearances"].get(gse_id, {}).get("lfc", None)
             for gse_id in dataset_order]
            for r in top_r
        ],
    }
    heatmap_json = _json.dumps(heatmap_payload, ensure_ascii=False)

    # Group datasets that share the same organ/cancer type, so datasets of the
    # same cancer (e.g. GSE229705 + GSE148036, both LUAD) can be compared
    # against each other rather than only against the full heterogeneous set.
    # A distinct "Cell Line" organ value naturally keeps cell-line datasets
    # (e.g. GSE323364) out of tissue-level comparisons.
    from collections import defaultdict as _defaultdict
    _organ_map: dict = _defaultdict(list)
    for gse_id in dataset_order:
        organ = _DATASET_META.get(gse_id, {}).get("organ", "Other")
        _organ_map[organ].append(gse_id)
    organ_groups = {organ: ids for organ, ids in _organ_map.items() if len(ids) >= 2}
    organ_groups_json = _json.dumps(organ_groups, ensure_ascii=False)

    # ── UpSet plot data ───────────────────────────────────────────────────────
    _circ_to_gses: dict = {}
    for _gse_id in dataset_order:
        # sorted(): sig_ids is a Python set, whose string iteration order is
        # hash-randomized per process. Unsorted, this loop's insertion order
        # into _circ_to_gses (and, downstream, into the _inter_counts dict
        # built from it below) changes the *list order* of
        # upset_data["intersections"] across runs on identical input --
        # confirmed via PYTHONHASHSEED sweep: the JSON byte content differed
        # on every one of 5 seeds before this fix.
        for _cid in sorted(dataset_results.get(_gse_id, {}).get("sig_ids", set())):
            _circ_to_gses.setdefault(_cid, []).append(_gse_id)
    _inter_counts: dict = _defaultdict(int)
    for _gse_list in _circ_to_gses.values():
        _inter_counts[tuple(sorted(_gse_list))] += 1
    # Send all intersections unsorted; JS handles both sort modes and top-N slicing.
    upset_intersections = [{"combo": list(k), "count": v} for k, v in _inter_counts.items()]
    upset_data = {
        "sets": dataset_order,
        "set_sizes": {g: dataset_results.get(g, {}).get("n_sig", 0)
                      for g in dataset_order},
        "intersections": upset_intersections,
        "labels":    {g: _DATASET_META.get(g, {}).get("cancer_zh", g)
                      for g in dataset_order},
        "labels_en": {g: _DATASET_META.get(g, {}).get("cancer", g)
                      for g in dataset_order},
    }
    upset_json = _json.dumps(upset_data, ensure_ascii=False)

    # Per-dataset report links for the Dataset Overview table, keyed on the
    # accession (the table's own key) via /report/dataset/<accession>. This is
    # registry-independent: every dataset shown here has results on disk, so all
    # of them link -- including early datasets whose registry job entries were
    # lost (the earlier job-id-based build left those unlinked).
    report_urls = {_g: url_for("serve_report_by_dataset", gse_id=_g)
                   for _g in dataset_results}

    return render_template(
        "cross_dataset.html",
        datasets=dataset_results,
        dataset_order=dataset_order,
        dataset_meta=_DATASET_META,
        report_urls=report_urls,
        recurrent=recurrent,
        heatmap_json=heatmap_json,
        organ_groups=organ_groups,
        organ_groups_json=organ_groups_json,
        upset_json=upset_json,
        total_datasets=len(dataset_results),
        total_recurrent=len(recurrent),
    )


# ── Entry point ───────────────────────────────────────────────────────────────

# ── Startup actions, deliberately NOT run at module level ────────────────────
# `import web_ui` (by a test, a tool script, or a WSGI server loading
# web_ui:app) must be a no-op with zero side effects. Neither function below
# is called anywhere except inside `if __name__ == "__main__":` and inside
# gunicorn_conf.py's own hooks (on_starting / post_worker_init) -- never at
# module import time. The reason this matters: start_background_workers()
# launches the Queue Worker thread, which polls the SQLite job queue and, on
# finding a pending job, actually runs Snakemake for it. If that happened as
# an unconditional import side effect, every test run, every ad-hoc script
# that does `from web_ui import X`, and any future preflight-style import
# check would risk silently picking up and executing a real pipeline job --
# this is exactly the kind of unintended-pipeline-run the project's standing
# rules exist to prevent. Both functions must stay explicit opt-in calls.

_background_workers_started = False


def run_preflight() -> None:
    """Import-chain preflight: refuse to start the service rather than start
    it with a pipeline step that will fail the first time a user reaches
    it. See scripts/preflight_imports.py for what this does and does not
    check, and the run_params.py incident it exists because of."""
    _preflight = subprocess.run(
        [_sys.executable, str(Path(__file__).resolve().parent / "preflight_imports.py")],
        capture_output=True, text=True,
    )
    if _preflight.returncode != 0:
        print(_preflight.stdout, end="")
        print(_preflight.stderr, end="", file=_sys.stderr)
        print("  [Preflight] FAILED -- refusing to start web_ui.py. "
              "A silently missing dependency is more dangerous than a "
              "service that does not come up.", flush=True)
        raise SystemExit(1)
    print(_preflight.stdout.strip(), flush=True)


def start_background_workers() -> None:
    """Initialise the queue DB and start the Queue Worker thread.

    Idempotent: under gunicorn with multiple worker PROCESSES this would
    still be called once per process (via post_worker_init), which is
    correct -- the danger this guards against is a second call *within
    the same process* (e.g. a reload, or a caller invoking this function
    more than once), which would start a second Queue Worker thread
    competing with the first over the same SQLite queue and risking a job
    being picked up and run twice. A second call is a no-op.
    """
    global _background_workers_started
    if _background_workers_started:
        return
    _background_workers_started = True
    init_queue_db()
    _worker = threading.Thread(target=_queue_worker, daemon=True)
    _worker.start()
    print("  [Queue Worker] started (FIFO, SQLite)", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--host", default="127.0.0.1")  # bind localhost only; nginx fronts the public hostname. Pass --host 0.0.0.0 explicitly for a deliberately LAN-exposed dev run.
    parser.add_argument("--port", type=int, default=5000)
    args = parser.parse_args()

    run_preflight()
    start_background_workers()

    print(f"  CircDEX  →  http://{args.host}:{args.port}")
    app.run(host=args.host, port=args.port, debug=False)
