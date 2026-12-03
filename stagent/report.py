"""A problem report: what the user did with the agent and what the app logged, as one zip the user chooses to send.

Report bug... (right of Export in the toolbar) saves it. It holds no expression data or cell tables, and no images but
the screenshots the user adds:
- README.txt: what the report holds, the version and the system; note.txt: what the user wrote;
- screenshots/: up to 3 pictures the user added (chosen, dropped or pasted in the dialog);
- about.json: the About information (version, build, data folder, Claude Code found / connected, libraries);
- agent/<id>.jsonl: the Claude Code conversations of the agent (Ask Agent's workspace, the app's chat box) touched
  in the last days, with images left out;
- agent_calls.jsonl: every call of the app's agent tools in those days (tool, arguments, time, result or error),
  written by log_call;
- analysis_runs.jsonl: the analyses the user ran in the app in those days, in every annotation (what, its settings,
  when, how long, done / failed / stopped; no results), written by log_analysis;
- proposals/: the changes the agent proposed in those days and what became of them (Accept, Dismiss, error);
- annotation/: the open annotation's history (versions, priors, corrections, analyses run, chat), no cell tables;
- app.log: the end of the app's log.
The user sees what goes in before saving; nothing is sent by the app.
"""
import json
import os
import platform
import re
import time
import zipfile
from pathlib import Path

from . import config

CALLS = config.HOME / "agent_calls.jsonl"
CALLS_MAX = 8 * 2 ** 20      # agent_calls.jsonl keeps its newer half past this size
ARG_MAX = 4000               # characters of one argument / result kept in the call log
LOG_TAIL = 2 * 2 ** 20       # the end of app.log that goes into a report
TRANSCRIPT_MAX = 40 * 2 ** 20  # all conversations together; the newest first
SESSION_FILE_MAX = 2 * 2 ** 20
MAX_VERSIONS = 10  # the annotation's latest versions: a bug is in what happened last
ANNOTATION_MAX = 40 * 2 ** 20  # the annotation's files together (a long history has many versions of ~1 MB); the
                               # whole report then stays under the upload's 35 MB once zipped (text: ~4x smaller)
SESSION_TYPES = {".json", ".jsonl", ".md", ".txt"}
RUNS = config.HOME / "analysis_runs.jsonl"
RUNS_MAX = 2 * 2 ** 20       # analysis_runs.jsonl keeps its newer half past this size
SETTING_MAX = 500            # characters of one setting kept in the analysis log


# ---------------- the agent's tool calls ----------------
def _short(v):
    s = v if isinstance(v, str) else json.dumps(v, default=str, ensure_ascii=False)
    return s if len(s) <= ARG_MAX else s[:ARG_MAX] + f"… ({len(s)} characters)"


TRACE_MAX = 12000


def log_call(tool, args, seconds, result=None, error=None, session=None, via=None, trace=None):
    """One line per call of an agent tool (mcp_server wraps every tool with it), with the traceback when it failed:
    the tools run in the process Claude Code starts, whose own output reaches no log. Never raises."""
    try:
        rec = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "tool": tool, "seconds": round(seconds, 2),
               "session": session, "via": via, "args": {k: _short(v) for k, v in (args or {}).items()}}
        if error is not None:
            rec["error"] = _short(error)
            if trace:
                rec["traceback"] = trace[-TRACE_MAX:]
        else:
            rec["result"] = _short(result)
        _append(CALLS, rec, CALLS_MAX)
    except Exception:
        pass


def _append(path, rec, cap):
    """One JSON line added to a log, which keeps its newer half past cap bytes."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False, default=str) + "\n")
    if path.stat().st_size > cap:
        lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
        path.write_text("".join(lines[len(lines) // 2:]), encoding="utf-8")


def _settings(request):
    """An analysis' settings as the log keeps them: no cell lists (their number), no marker list (its lines), each
    value cut at SETTING_MAX characters."""
    out = {}
    for k, v in (request or {}).items():
        if k in ("session", "version", "estimate_s", "kind"):  # (the kind: its own field)
            continue
        if k == "selection":
            out["selection_cells"] = sum(len(x) for x in v.values()) if isinstance(v, dict) else None
        elif k == "markers_text":
            out["marker_lines"] = len([x for x in str(v or "").splitlines() if x.strip()])
        elif k == "message":
            out["message"] = bool(str(v or "").strip())  # (the user's words to the agent: in the conversations)
        else:
            t = v if isinstance(v, str) else json.dumps(v, default=str, ensure_ascii=False)
            out[k] = v if len(t) <= SETTING_MAX else t[:SETTING_MAX] + f"… ({len(t)} characters)"
    return out


def log_analysis(section, kind, request=None, seconds=None, outcome="done", error=None, session=None, sample=None,
                 project=None):
    """One line per analysis the user runs in the app (Annotate, Refine, Embed, Niche, Compare, Signal, Trajectory),
    in every annotation, kept in the data folder: what ran, its settings, how long and how it ended (done, error,
    stopped; rejected: refused before it started, e.g. a marker list that does not read). Its results are not kept
    here. The sample is found from the annotation when not given. Never raises."""
    try:
        if session and not sample:
            sample = _session_sample(session)
        rec = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "section": section, "kind": kind, "outcome": outcome,
               "seconds": None if seconds is None else round(seconds, 1), "session": session, "sample": sample,
               "project": project, "settings": _settings(request)}
        if error:
            rec["error"] = _short(error)[:SETTING_MAX]
        _append(RUNS, {k: v for k, v in rec.items() if v is not None}, RUNS_MAX)
    except Exception:
        pass


def _session_sample(sid):
    try:
        return json.loads((config.SESSIONS / str(sid) / "session.json").read_text(encoding="utf-8")).get("sample_id")
    except (OSError, ValueError, AttributeError):
        return None


def _recent_calls(since):
    return _recent_lines(CALLS, since)


def _recent_runs(since):
    return _recent_lines(RUNS, since)


def _recent_lines(path, since):
    if not path.exists():
        return []
    stamp = time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(since))
    out = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        try:
            if json.loads(line).get("time", "") >= stamp:
                out.append(line)
        except ValueError:
            continue
    return out


# ---------------- the Claude Code conversations ----------------
def _claude_dir():
    return Path(os.environ.get("CLAUDE_CONFIG_DIR") or Path.home() / ".claude")


def project_dir(folder):
    """Where Claude Code keeps the conversations it had in this working folder: the folder's path with every
    character other than a letter or digit made '-' (long names are cut at 200 characters and given a hash). The
    path as given is tried first, then resolved (a mapped drive on Windows, a symbolic link)."""
    base = _claude_dir() / "projects"
    cands = []
    for p in dict.fromkeys([str(Path(folder).absolute()), str(Path(folder).resolve())]):
        name = re.sub(r"[^A-Za-z0-9]", "-", p)
        if len(name) <= 200:
            cands.append(base / name)
        elif base.exists():
            cands += sorted(base.glob(name[:200] + "*"))
    return next((d for d in cands if d.is_dir()), cands[0] if cands else base / "none")


def _agent_folders():
    """The working folders the app starts Claude Code in: Ask Agent's workspace (one per server) and the chat box."""
    return [*sorted(config.HOME.glob("claude_workspace*")), config.ROOT]


def _chat_box_ids():
    """The conversations of the app's chat box (their ids are kept with each annotation)."""
    ids = set()
    if config.SESSIONS.is_dir():
        for f in [*config.SESSIONS.glob("*/chat_meta.json"), *config.SESSIONS.glob("*/chat_archive/*_chat_meta.json")]:
            try:
                ids.add(json.loads(f.read_text(encoding="utf-8")).get("claude_session"))
            except (OSError, ValueError):
                continue
    return {i for i in ids if i}


def _codex_dir():
    return Path(os.environ.get("CODEX_HOME") or Path.home() / ".codex")


def _codex_chat_ids():
    ids = set()
    if config.SESSIONS.is_dir():
        for f in [*config.SESSIONS.glob("*/chat_meta.json"), *config.SESSIONS.glob("*/chat_archive/*_chat_meta.json")]:
            try:
                ids.add(json.loads(f.read_text(encoding="utf-8")).get("codex_session"))
            except (OSError, ValueError):
                continue
    return {i for i in ids if i}


def _codex_transcripts(since):
    """Codex's conversations touched since then that are the app's: those started in Ask Agent's workspaces (each
    file's first line names its working folder), and the chat box's own (by id) in the app's folder."""
    base = _codex_dir() / "sessions"
    if not base.is_dir():
        return []
    spaces = {}
    for folder in sorted(config.HOME.glob("claude_workspace*")):
        for p in dict.fromkeys([str(Path(folder).absolute()), str(Path(folder).resolve())]):
            spaces[p] = Path(folder).name
    root = {str(Path(config.ROOT).absolute()), str(Path(config.ROOT).resolve())}
    box = None
    out = []
    for f in base.rglob("rollout-*.jsonl"):
        try:
            if f.stat().st_mtime < since:
                continue
            with open(f, encoding="utf-8", errors="replace") as fh:
                meta = (json.loads(fh.readline()) or {}).get("payload") or {}
        except (OSError, ValueError):
            continue
        cwd = str(meta.get("cwd") or "")
        if cwd in spaces:
            out.append((f, f"agent/codex/{spaces[cwd]}/{f.name}"))
        elif cwd in root:
            box = _codex_chat_ids() if box is None else box
            if str(meta.get("id") or meta.get("session_id") or "") in box:
                out.append((f, f"agent/codex/chat_box/{f.name}"))
    return out


def transcripts(since):
    """Conversation files touched since then, newest first: (path, name in the report). Ask Agent's workspaces hold
    only the app's conversations, so all of them count; the chat box runs in the app's own folder, which (run from
    source) may hold other Claude Code work, so only its own conversations count there."""
    out = []
    for folder in _agent_folders():
        d = project_dir(folder)
        if not d.is_dir():
            continue
        box = Path(folder) == config.ROOT
        ids = _chat_box_ids() if box else None
        tag = "chat_box" if box else Path(folder).name
        for f in d.rglob("*.jsonl"):  # sub-agents' conversations sit in <id>/subagents/
            rel = f.relative_to(d)
            if box and rel.parts[0].removesuffix(".jsonl") not in ids:
                continue
            try:
                if f.stat().st_mtime >= since:
                    out.append((f, f"agent/{tag}/{rel.as_posix()}"))
            except OSError:
                continue
    out += _codex_transcripts(since)
    return sorted(out, key=lambda x: -x[0].stat().st_mtime)


_ACCOUNT_KEYS = re.compile(r"(^|_)(user|account)_id$")  # (Codex's first line names the user's ChatGPT account)
_PRIVATE_KEYS = {"git", "user_instructions"}  # (Codex: the folder's git remote and the user's own AGENTS.md instructions)


def _drop_images(o):
    """Images the tools showed the agent (figures, H&E views) are large and not needed to follow a conversation
    (Claude Code: {"type": "image", "source": ...}; Codex: data URLs and base64 data); account ids are left out."""
    if isinstance(o, dict):
        if o.get("type") == "image" and isinstance(o.get("source"), dict):
            return {"type": "image", "source": {"type": "omitted from the report"}}
        if o.get("type") == "image" and isinstance(o.get("data"), str) and len(o["data"]) > 200:
            return {k: v for k, v in o.items() if k != "data"} | {"data": "omitted from the report"}
        return {k: _drop_images(v) for k, v in o.items() if not _ACCOUNT_KEYS.search(str(k)) and k not in _PRIVATE_KEYS}
    if isinstance(o, str) and o.startswith("data:image/") and len(o) > 200:
        return "data:image omitted from the report"
    if isinstance(o, str) and ("<user_instructions>" in o or o.lstrip().startswith("# AGENTS.md instructions")):
        return "the user's own agent instructions (AGENTS.md), omitted from the report"
    if isinstance(o, list):
        return [_drop_images(v) for v in o]
    return o


def _clean_transcript(path):
    """Line by line (a long conversation with many images can be hundreds of MB before they are left out)."""
    lines = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            try:
                lines.append(json.dumps(_drop_images(json.loads(line)), ensure_ascii=False))
            except ValueError:
                lines.append(line)
    return "\n".join(lines) + "\n"


_TEXT_SIZE = {}


def _text_size(path):
    """Bytes a conversation takes in the report (images left out), without building it: only lines that hold an
    image are parsed; kept per file until it changes."""
    st = path.stat()
    key = (str(path), st.st_mtime, st.st_size)
    if key not in _TEXT_SIZE:
        n = 0
        with open(path, "rb") as f:
            for line in f:
                if b'"image"' in line or b"data:image/" in line:
                    try:
                        n += len(json.dumps(_drop_images(json.loads(line)), ensure_ascii=False).encode()) + 1
                        continue
                    except ValueError:
                        pass
                n += len(line)
        _TEXT_SIZE[key] = n
    return _TEXT_SIZE[key]


def _put(z, name, text):
    """Text into the zip as UTF-8; a broken character (half an emoji cut off in a message) becomes '?' rather than
    stopping the whole report."""
    z.writestr(name, text.encode("utf-8", errors="replace") if isinstance(text, str) else text)


# ---------------- the rest ----------------
def app_logs():
    """The logs and their names in the report: app.log of the built app (its own folder: ~/Library/Caches/STAnnotator
    on macOS, %LOCALAPPDATA%\\STAnnotator on Windows), app-source.log (the data folder's app.log, written when the
    app runs from source), viewer.log (the viewer in a browser, or started by the agent) and remote_viewer.log (the
    viewer this computer serves to the desktop app as a server)."""
    out = {}
    for p in (Path.home() / "Library" / "Caches" / "STAnnotator" / "app.log",
              Path(os.environ.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local") / "STAnnotator" / "app.log"):
        if p.is_file() and "app.log" not in out.values():
            out[p] = "app.log"
    if (config.HOME / "app.log").is_file():
        out[config.HOME / "app.log"] = "app-source.log"
    for n in ("viewer.log", "remote_viewer.log"):
        if (config.HOME / n).is_file():
            out[config.HOME / n] = n
    return list(out.items())


def _proposals(since):
    d = config.HOME / "proposals"
    return sorted((p for p in d.glob("*.json") if p.stat().st_mtime >= since), key=lambda p: p.stat().st_mtime) \
        if d.is_dir() else []


def _session_files(sid):
    if not sid or not re.fullmatch(r"[A-Za-z0-9_.-]+", sid):
        return []
    d = config.SESSIONS / sid
    if not d.is_dir():
        return []
    fs = [f for f in d.rglob("*") if f.is_file() and f.suffix in SESSION_TYPES and f.stat().st_size <= SESSION_FILE_MAX
          and "cache" not in f.relative_to(d).parts]
    return sorted(_capped(fs, ANNOTATION_MAX)[0])


def _capped(fs, limit):
    """The annotation's files within limit: everything but its versions first (smallest first), then its latest
    MAX_VERSIONS versions from the newest back. Returns (kept, left out)."""
    versions = sorted((f for f in fs if f.parent.name == "versions"), key=lambda f: f.name, reverse=True)
    others = sorted((f for f in fs if f.parent.name != "versions"), key=lambda f: f.stat().st_size)
    kept, out, total = [], versions[MAX_VERSIONS:], 0
    for f in others + versions[:MAX_VERSIONS]:
        size = f.stat().st_size
        if total + size > limit:
            out.append(f)
            continue
        kept.append(f)
        total += size
    return kept, out


def _session_left_out(sid):
    """Files of the annotation the cap left out (the oldest versions of a long history)."""
    if not sid or not re.fullmatch(r"[A-Za-z0-9_.-]+", sid) or not (config.SESSIONS / sid).is_dir():
        return []
    d = config.SESSIONS / sid
    fs = [f for f in d.rglob("*") if f.is_file() and f.suffix in SESSION_TYPES and f.stat().st_size <= SESSION_FILE_MAX
          and "cache" not in f.relative_to(d).parts]
    return [f"annotation/{f.relative_to(d).as_posix()}" for f in _capped(fs, ANNOTATION_MAX)[1]]


def install_id():
    """A random id of this installation, made at its first report and kept in the settings: it tells the reports of
    one person apart from another's without saying who they are (the name or email is the user's choice)."""
    st = config.read_settings()
    if not re.fullmatch(r"[0-9a-f]{8}", str(st.get("install_id", ""))):
        import uuid
        st["install_id"] = uuid.uuid4().hex[:8]
        config.write_settings(install_id=st["install_id"])
    return st["install_id"]


def contents(days=3, sid=None):
    """What a report with these settings would hold: counts and sizes per part, for the dialog."""
    since = time.time() - days * 86400
    tr = transcripts(since)
    props = _proposals(since)
    sess = _session_files(sid)
    logs = [p for p, _ in app_logs()]
    return {"days": days, "session": sid if sess else None, "install_id": install_id(),
            "conversations": {"files": len([1 for _, n in tr if "/subagents/" not in n]), "bytes": sum(p.stat().st_size for p, _ in tr),
                              "text_bytes": min(sum(_text_size(p) for p, _ in tr), TRANSCRIPT_MAX),
                              "folders": [str(project_dir(f)) for f in _agent_folders() if project_dir(f).is_dir()]},
            "calls": {"n": len(_recent_calls(since))},
            "analyses": {"n": len(_recent_runs(since))},
            "proposals": {"n": len(props)},
            "annotation": {"files": len(sess)},
            "app_log": {"files": [str(p) for p in logs], "bytes": sum(min(p.stat().st_size, LOG_TAIL) for p in logs)}}


def _readme(about, days, parts, sid, left_out=(), included=None):
    """What the report holds: only the parts that have something in it (included: the counts per part)."""
    if included is not None:
        parts = {p for p in parts if included.get(p, 1)}  # note, about and the sample have no count
    lines = ["STAnnotator problem report", "",
             f"Made {time.strftime('%Y-%m-%d %H:%M')} with STAnnotator {about.get('version')} (build {about.get('build')})",
             f"System: {platform.system()} {platform.release()} ({platform.machine()}), Python {platform.python_version()}",
             f"Installation: {about.get('install_id', '?')} (a random id of the app that sent it)",
             f"Covers the last {days} day(s){f'; annotation {sid}' if sid else ''}", "", "Holds:"]
    what = {"note": "note.txt: what the user wrote", "about": "about.json: the About information",
            "conversations": "agent/: the agent's Claude Code conversations (JSON lines; images left out)",
            "calls": "agent_calls.jsonl: the app's agent tools called (arguments, results or errors with tracebacks, seconds)",
            "analyses": "analysis_runs.jsonl: the analyses run in the app, in every annotation (settings, seconds, how "
                        "each ended; no results)",
            "proposals": "proposals/: changes the agent proposed and what became of them",
            "annotation": "annotation/: the annotation's history (versions, priors, corrections, analyses, chat); "
                          "sample/meta.json: its sample (platform, cells, genes, image, registration)",
            "page_errors": "page_errors.json: errors in the app's window (scripts, failed requests)",
            "app_log": "logs/: the end of the app's logs (app.log, viewer.log, remote_viewer.log)",
            "screenshots": "screenshots/: pictures the user added"}
    lines += [f"- {what[p]}" for p in what if p in parts]
    lines += ["", "local/, when it is there: added on the user's own computer, where Claude Code runs, while the app",
              "worked on a server (that computer's conversations with the agent and its app log); see local/README.txt.",
              "", "No expression data or cell tables are included, and no images but the screenshots the user added."]
    if left_out:
        lines += ["", f"Left out to keep the report small ({len(left_out)}; the oldest first):"] + \
                 [f"- {n}" for n in left_out[:50]] + (["- ..."] if len(left_out) > 50 else [])
    return "\n".join(lines) + "\n"


def _sample_meta(sid):
    """The open annotation's sample: platform, cells, genes, image and its scale, how it was registered (no data)."""
    try:
        sample = json.loads((config.SESSIONS / sid / "session.json").read_text(encoding="utf-8"))["sample_id"]
    except (OSError, ValueError, KeyError, TypeError):
        return None
    f = config.SAMPLES / str(sample) / "meta.json"
    return f if re.fullmatch(r"[A-Za-z0-9_.-]+", str(sample)) and f.is_file() else None


def _page_errors(errors):
    """Errors the app's window noted (scripts, failed requests): a list of small records, kept as they came."""
    if not isinstance(errors, list):
        return []
    out = []
    for e in errors[-200:]:
        if isinstance(e, dict):
            out.append({str(k)[:40]: _short(v) for k, v in list(e.items())[:12]})
    return out


# ---------------- screenshots the user adds ----------------
SHOTS_MAX = 3
SHOT_DIR = "screenshots/"
_IMAGE_TYPES = [(b"\x89PNG\r\n\x1a\n", ".png", "image/png"), (b"\xff\xd8\xff", ".jpg", "image/jpeg"),
                (b"GIF87a", ".gif", "image/gif"), (b"GIF89a", ".gif", "image/gif"), (b"BM", ".bmp", "image/bmp"),
                (b"II*\x00", ".tif", "image/tiff"), (b"MM\x00*", ".tif", "image/tiff")]


def image_type(data):
    """(extension, media type) of an image from its first bytes, or None: what the user adds must be a picture."""
    head = bytes(data[:16])
    if head[:4] == b"RIFF" and head[8:12] == b"WEBP":
        return ".webp", "image/webp"
    if head[4:8] == b"ftyp" and head[8:12] in (b"heic", b"heix", b"mif1", b"msf1", b"heim", b"heis"):
        return ".heic", "image/heic"
    for magic, ext, mime in _IMAGE_TYPES:
        if head.startswith(magic):
            return ext, mime
    return None


def screenshots(items):
    """The user's pictures as [(name in the report, bytes)]: at most SHOTS_MAX, each a picture (any size), named
    1-<their name>.<ext>, 2-..., in the order given."""
    out = []
    for i, (name, data) in enumerate(items or [], 1):
        if len(out) == SHOTS_MAX:
            raise ValueError(f"at most {SHOTS_MAX} screenshots")
        kind = image_type(data)
        if not kind:
            raise ValueError(f"{name or 'a file'} is not a picture (PNG, JPEG, GIF, WebP, BMP, TIFF or HEIC)")
        stem = re.sub(r"[^A-Za-z0-9_-]+", "-", Path(str(name or "")).stem).strip("-")[:60] or "screenshot"
        out.append((f"{SHOT_DIR}{i}-{stem}{kind[0]}", bytes(data)))
    return out


def build(dest, about, days=3, parts=("conversations", "calls", "analyses", "proposals", "annotation", "app_log"), sid=None,
          note="", page_errors=None, shots=None):
    """Write the report to dest (a .zip); returns what went in. shots: the user's screenshots, [(name, bytes)]."""
    about = {**about, "install_id": install_id()}
    since = time.time() - days * 86400
    shots = screenshots(shots)
    parts = set(parts) | {"about"} | ({"note"} if note.strip() else set()) | ({"screenshots"} if shots else set())
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    try:
        return _build(tmp, dest, about, days, since, parts, sid, note, page_errors, shots)
    finally:
        tmp.unlink(missing_ok=True)


def _build(tmp, dest, about, days, since, parts, sid, note, page_errors, shots=()):
    n = {"conversations": 0, "calls": 0, "analyses": 0, "proposals": 0, "annotation": 0, "app_log": 0, "page_errors": 0,
         "screenshots": 0}
    skipped = []
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        if note.strip():
            _put(z, "note.txt", note.strip() + "\n")
        for name, data in shots:  # pictures are compressed already
            z.writestr(name, data, compress_type=zipfile.ZIP_STORED)
            n["screenshots"] += 1
        _put(z, "about.json", json.dumps(about, indent=1, default=str, ensure_ascii=False))
        if "conversations" in parts:
            total = 0
            for p, name in transcripts(since):
                try:
                    text = _clean_transcript(p)
                except OSError:
                    continue
                if total + len(text) > TRANSCRIPT_MAX:
                    skipped.append(name)
                    continue
                total += len(text)
                _put(z, name, text)
                n["conversations"] += "/subagents/" not in name
        if "calls" in parts:
            calls = _recent_calls(since)
            if calls:
                _put(z, "agent_calls.jsonl", "\n".join(calls) + "\n")
            n["calls"] = len(calls)
        if "analyses" in parts:
            runs = _recent_runs(since)
            if runs:
                _put(z, "analysis_runs.jsonl", "\n".join(runs) + "\n")
            n["analyses"] = len(runs)
        if "proposals" in parts:
            for p in _proposals(since):
                z.write(p, f"proposals/{p.name}")
                n["proposals"] += 1
        if "annotation" in parts:
            d = config.SESSIONS / (sid or "")
            for f in _session_files(sid):
                z.write(f, f"annotation/{f.relative_to(d).as_posix()}")
                n["annotation"] += 1
            skipped += _session_left_out(sid)
            meta = _sample_meta(sid) if n["annotation"] else None
            if meta:
                z.write(meta, "sample/meta.json")
        if "page_errors" in parts:
            errs = _page_errors(page_errors)
            if errs:
                _put(z, "page_errors.json", json.dumps(errs, indent=1, ensure_ascii=False))
            n["page_errors"] = len(errs)
        if "app_log" in parts:
            for p, name in app_logs():
                with open(p, "rb") as f:
                    f.seek(max(0, p.stat().st_size - LOG_TAIL))
                    _put(z, f"logs/{name}", f.read())
                n["app_log"] += 1
        _put(z, "README.txt", _readme(about, days, parts, sid if n["annotation"] else None, skipped, n))
    os.replace(tmp, dest)
    return {"saved": str(dest), "bytes": dest.stat().st_size, "included": n, "left_out": skipped}


def add_local(zip_path, days=3, parts=("conversations", "app_log")):
    """With the app working on a server, the report is made there; the conversations (Claude Code runs on this
    computer) and this computer's app.log are added to it here."""
    since = time.time() - days * 86400
    n = {"conversations": 0, "app_log": 0}
    with zipfile.ZipFile(zip_path, "a", zipfile.ZIP_DEFLATED) as z:
        have = set(z.namelist())
        if "conversations" in parts:
            total = 0
            for p, name in transcripts(since):
                name = "local/" + name
                if name in have:
                    continue
                text = _clean_transcript(p)
                if total + len(text) > TRANSCRIPT_MAX:
                    continue
                total += len(text)
                _put(z, name, text)
                n["conversations"] += "/subagents/" not in name
        if "app_log" in parts:
            for p, name in app_logs():
                with open(p, "rb") as f:
                    f.seek(max(0, p.stat().st_size - LOG_TAIL))
                    _put(z, f"local/logs/{name}", f.read())
                n["app_log"] += 1
        if "local/README.txt" not in have:
            held = ([f"- agent/: the agent's Claude Code conversations on this computer ({n['conversations']}; JSON "
                     "lines; images left out)"] if n["conversations"] else []) + \
                   ([f"- logs/: the end of this computer's app logs"] if n["app_log"] else [])
            _put(z, "local/README.txt", "\n".join(
                ["Added on the user's own computer (the app worked on a server; Claude Code runs here)",
                 f"Made {time.strftime('%Y-%m-%d %H:%M')} with STAnnotator {config.build()} on this computer, "
                 f"{platform.system()} {platform.release()} ({platform.machine()}); covers the last {days} day(s)", "",
                 "Holds:"] + (held or ["- nothing from these days"])) + "\n")
    return n


# ---------------- upload to the developers (packaging/report_receiver.gs, a Google Apps Script web app) ----------------
UPLOAD_MAX = 35 * 2 ** 20  # one request, sent as base64 (x 4/3): Apps Script takes requests up to about 50 MB. The
# screenshots go as files of their own, one request each, so a report with pictures can be well over 100 MB in all.
_URL = re.compile(r"https://script\.google(usercontent)?\.com/macros/s/[A-Za-z0-9_-]+/exec")


BUILT_IN = config.PACKAGE / "data" / "report_upload_url.txt"  # put there before building the app; not in git


def _built_in():
    try:
        u = BUILT_IN.read_text(encoding="utf-8").strip()
        return u if _URL.fullmatch(u) else ""
    except OSError:
        return ""


def upload_url():
    """The link the tester saved, else the one the app was built with."""
    return config.read_settings().get("report_upload_url", "") or _built_in()


def link_status():
    """Whether uploading works without asking for a link (the link itself stays out of the page)."""
    if config.read_settings().get("report_upload_url"):
        return {"set": True, "source": "settings"}
    return {"set": bool(_built_in()), "source": "built-in" if _built_in() else None}


def _check_url(url):
    url = (url or "").strip()
    if not _URL.fullmatch(url):
        raise ValueError("this is not an upload link from the developers (it looks like "
                         "https://script.google.com/macros/s/…/exec)")
    return url


def _request(url, payload=None, timeout=120):
    """GET (payload None) or POST JSON; Apps Script answers through a redirect, which urllib follows."""
    import urllib.request
    data = None if payload is None else json.dumps(payload).encode()
    req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"} if data else {})
    from .osutil import https_context
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=https_context()) as r:
            text = r.read().decode("utf-8", errors="replace")
    except OSError as e:  # no internet, a proxy, the server away (urllib's URLError is an OSError)
        raise ValueError("Could not reach the upload server (no internet connection?). Save the report to a file "
                         "and send it later.") from e
    try:
        return json.loads(text)
    except ValueError:
        raise ValueError("the upload link did not answer as expected: check it, or save the report and send it")


def set_upload_url(url):
    """Check the link (the receiver answers a GET) and keep it in the app's settings."""
    url = _check_url(url)
    r = _request(url, timeout=30)
    if not r.get("ok"):
        raise ValueError(r.get("error") or "the upload link did not answer as expected")
    config.write_settings(report_upload_url=url)
    return url


def _take_screenshots(path):
    """The report without its screenshots (a temporary zip next to it, or path itself when it has none) and the
    screenshots, [(name, bytes)]: they are uploaded as files of their own, so the developers see them in the folder."""
    with zipfile.ZipFile(path) as z:
        names = [i for i in z.infolist() if i.filename.startswith(SHOT_DIR) and not i.is_dir()]
        if not names:
            return path, []
        shots = [(i.filename[len(SHOT_DIR):], z.read(i)) for i in names]
        rest = path.with_name(path.name + ".text")
        with zipfile.ZipFile(rest, "w", zipfile.ZIP_DEFLATED) as out:
            for i in z.infolist():
                if i not in names:
                    out.writestr(i, z.read(i), compress_type=i.compress_type)
    return rest, shots


def upload(path, name, about=None, note="", sender="", url=None, extra=None):
    """Send a saved report to the developers' Drive folder: the zip in one request, then each screenshot in it as a
    file of its own (<report name>-screenshot<i>.<ext>, one request each). extra: more fields for the receiver (an
    automatic report sends {"auto": True, "install": <id>}, which it files under autosave/<id>/)."""
    import base64
    url = _check_url(url or upload_url())
    path = Path(path)
    body, shots = _take_screenshots(path)
    try:
        size = body.stat().st_size
        if size > UPLOAD_MAX:
            raise ValueError(f"the report is {size / 2 ** 20:.0f} MB, more than the upload takes (35 MB): "
                             "choose fewer days or leave the conversations out, or save it and send it")
        for i, (n, data) in enumerate(shots, 1):  # checked before anything is sent: no report half uploaded
            if len(data) > UPLOAD_MAX:
                raise ValueError(f"screenshot {i} ({n}) is {len(data) / 2 ** 20:.0f} MB, more than one upload takes "
                                 "(35 MB): leave it out or make it smaller, or save the report and send it")
        about = about or {}
        common = {"version": about.get("version"), "system": about.get("system"), "from": sender[:200],
                  "install": install_id(), **(extra or {})}
        r = _request(url, {"name": name, "data": base64.b64encode(body.read_bytes()).decode(), "note": note[:2000],
                           **common})
        if not r.get("ok"):
            raise ValueError(r.get("error") or "the upload failed")
        stem = name[:-4] if name.lower().endswith(".zip") else name
        for i, (n, data) in enumerate(shots, 1):
            ext, mime = image_type(data) or (Path(n).suffix or ".png", "application/octet-stream")
            rs = _request(url, {"name": f"{stem}-screenshot{i}{ext}", "data": base64.b64encode(data).decode(),
                                "type": mime, "attachment": True, "report": r.get("name", name), **common},
                          timeout=300)
            if not rs.get("ok"):
                raise ValueError(f"the report was uploaded, but screenshot {i} was not: "
                                 f"{rs.get('error') or 'the upload failed'}; save the report and send it")
        return {"uploaded": r.get("name", name), "bytes": size + sum(len(d) for _, d in shots),
                "screenshots": len(shots)}
    finally:
        if body != path:
            body.unlink(missing_ok=True)
