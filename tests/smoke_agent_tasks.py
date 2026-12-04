"""Two agents (Claude Code and Codex) may be open at once; the app notes which one it asked to do what, and when the
other is asked the same while the first is still at it (a Refine round awaiting its proposal, a Review not run yet, a
sample not aligned yet; asked less than 30 minutes ago) it answers 409 agent_busy, unless forced. Once the first is
done (or cancelled), the other may. Runs in a temporary data folder (the example sample)."""
import json, os, shutil, tempfile, time
EX = os.path.join(os.path.dirname(__file__), "..", "examples", "cadinu_merfish")
home = tempfile.mkdtemp(prefix="stagent_tasks_")
os.environ["STAGENT_HOME"] = home
os.environ["STAGENT_SETTINGS_DIR"] = os.path.join(home, "cfg")
from stagent import importer, iterate, claudelink, proposals, advice
from stagent.session import Session
try:
    importer.import_sample("s1", os.path.join(EX, "cadinu_merfish_D0_m3a_1_slice_2.h5ad"), progress=lambda *a: None)
    s = Session.create("s1", "none", method="markers", markers_text=open(os.path.join(EX, "mouse_colon_merfish_markers.txt")).read())
    s.base(progress=lambda *a: None)
    s.result()
    iterate.start_round(s)
    from starlette.testclient import TestClient
    from stagent import webapp
    c = TestClient(webapp.build_app(8799), base_url="http://127.0.0.1:8799")

    # Refine: Claude Code asked; Codex asked the same while it reviews -> 409; forced -> asked; after Cancel -> fine
    r = c.post(f"/api/s/{s.id}/refine/ask", json={"agent": "claude"})
    assert r.status_code == 200, r.text
    r = c.post(f"/api/s/{s.id}/refine/ask", json={"agent": "codex"})
    assert r.status_code == 409 and r.json()["agent_busy"]["agent"] == "claude", r.text
    assert "Claude Code is still reviewing round 1" in r.json()["error"], r.json()["error"]
    r = c.post(f"/api/s/{s.id}/refine/message", json={"agent": "codex", "text": "also check the B cells"})
    assert r.status_code == 409, r.text
    r = c.post(f"/api/s/{s.id}/refine/ask", json={"agent": "claude"})  # (the same agent again: fine)
    assert r.status_code == 200, r.text
    r = c.post(f"/api/s/{s.id}/refine/ask", json={"agent": "codex", "force": True})
    assert r.status_code == 200 and iterate.current(Session(s.id))[1]["asked_agent"] == "codex", r.text
    c.post(f"/api/s/{s.id}/refine/cancel")
    r = c.post(f"/api/s/{s.id}/refine/ask", json={"agent": "claude"})
    assert r.status_code == 200, r.text
    print("Refine: the other agent waits while one reviews; forced or after Cancel it is asked")

    # Review: Codex asked to review the spatial organization (a scope that needs no analysis run first)
    r = c.post("/api/claude/review", json={"session": s.id, "scope": "organization", "agent": "codex"})
    assert r.status_code == 200 and advice.status(Session(s.id), "organization")["preparing"], r.text
    r = c.post("/api/claude/review", json={"session": s.id, "scope": "organization", "agent": "claude"})
    assert r.status_code == 409 and r.json()["agent_busy"]["name"] == "Codex", r.text
    st = advice.load(Session(s.id))
    st["runs"].append({"scope": "organization", "time": advice._now(), "labels_key": "x"})  # (its review recorded)
    advice._save(Session(s.id), st)
    r = c.post("/api/claude/review", json={"session": s.id, "scope": "organization", "agent": "claude"})
    assert r.status_code == 200, r.text
    print("Review: the other agent waits until the first one's review is in")

    # Align with Agent: Claude Code aligning s1; Codex asked the same -> 409; once an alignment is proposed -> fine
    r = c.post("/api/claude/align", json={"sample": "s1", "agent": "claude"})
    assert r.status_code == 200, r.text
    r = c.post("/api/claude/align", json={"sample": "s1", "agent": "codex"})
    assert r.status_code == 409, r.text
    proposals.create(tool="apply_alignment", args={}, title="t", details=[], session_id=s.id, sample_id="s1")
    r = c.post("/api/claude/align", json={"sample": "s1", "agent": "codex"})
    assert r.status_code == 200, r.text
    print("Align with Agent: the other agent waits until the first one proposed an alignment")

    # several samples at once: all checked before any is noted (s2 busy with Codex: s1 is not noted for Claude Code)
    importer.import_sample("s2", os.path.join(EX, "cadinu_merfish_D0_m3a_1_slice_2.h5ad"), progress=lambda *a: None)
    assert c.post("/api/claude/align", json={"sample": "s2", "agent": "codex"}).status_code == 200
    r = c.post("/api/claude/align", json={"sample": "s1", "samples": ["s1", "s2"], "agent": "claude"})
    assert r.status_code == 409 and claudelink.tasks()["align:s1"]["agent"] == "codex", (r.text, claudelink.tasks())
    # an agent that proposes nothing (Align again: it may keep the placement): done once its align steps are quiet
    t = claudelink.tasks()
    t["align:s2"]["time"] = time.time() - webapp.ALIGN_QUIET_S - 5
    claudelink._tasks_file().write_text(json.dumps(t))
    claudelink.note_activity("align", "s2", "looking")  # (a step just now: still at it)
    assert claudelink.task_busy("align:s2", "claude", webapp._align_running("s2")) is not None
    a = claudelink.activity(); a["time"] = time.time() - webapp.ALIGN_QUIET_S - 5
    claudelink._vfile("agent_activity.json").write_text(json.dumps(a))
    assert claudelink.task_busy("align:s2", "claude", webapp._align_running("s2")) is None
    print("Align: several samples all checked before any is noted; an agent quiet for 10 minutes is done")
    # a task asked long ago (the agent stopped without a word) no longer holds the other back
    t = claudelink.tasks()
    t["align:s1"]["time"] = time.time() - claudelink.AGENT_TASK_S - 5
    claudelink._tasks_file().write_text(json.dumps(t))
    assert claudelink.task_busy("align:s1", "claude", lambda t: True) is None
    print("a task asked more than 30 minutes ago: given up")
    # the desktop app: an agent whose window is gone (it gave up, the user closed it) holds nothing back
    t = claudelink.tasks()
    t["align:s1"]["time"] = time.time()
    claudelink._tasks_file().write_text(json.dumps(t))
    ws = claudelink.workspace()
    (ws / "codex_console.txt").write_text("999999")  # (a console process that has ended)
    old = time.time() - claudelink.AGENT_START_S - 5
    os.utime(ws / "codex_console.txt", (old, old))  # (opened a while ago: not starting any more)
    real_win, real_alive = claudelink.osutil.WINDOWS, claudelink.osutil.pid_alive
    os.environ["STAGENT_DESKTOP"] = "1"
    claudelink.osutil.WINDOWS, claudelink.osutil.pid_alive = True, lambda pid: False
    real_kids = claudelink.osutil.child_names
    try:
        claudelink.osutil.pid_alive = lambda pid: True  # the console still open (cmd.exe /k) ...
        claudelink.osutil.child_names = lambda pid: ["codex.exe", "conhost.exe"]
        assert claudelink.agent_alive("codex") is True  # ... with Codex in it
        claudelink.osutil.child_names = lambda pid: ["conhost.exe"]
        assert claudelink.agent_alive("codex") is False  # ... Codex ended in it
        os.utime(ws / "codex_console.txt")  # ... or the console opened just now, Codex not started yet: still its
        assert claudelink.agent_alive("codex") is True
        os.utime(ws / "codex_console.txt", (old, old))
        claudelink.osutil.pid_alive = lambda pid: False
        assert claudelink.agent_alive("codex") is False
        assert not webapp._agent_still_open("codex")
        assert webapp._agent_busy({"agent": "claude"}, "align:s1", "aligning", webapp._align_running("s1"), start=False) is None
    finally:
        claudelink.osutil.WINDOWS, claudelink.osutil.pid_alive = real_win, real_alive
        claudelink.osutil.child_names = real_kids
        os.environ.pop("STAGENT_DESKTOP", None)
    print("desktop app: the other agent's window closed: no longer waited for")
    # Review: a review whose agent stopped before finishing is no longer shown as under way
    s3 = Session(s.id)
    advice.request(s3, "niches")
    assert advice.status(s3, "niches")["preparing"]
    st = advice.load(s3)
    st["requests"][-1]["time"] = time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(time.time() - claudelink.AGENT_TASK_S - 5))
    advice._save(s3, st)
    v = advice.status(s3, "niches")
    assert not v["preparing"] and v["stopped"], v
    advice.request(s3, "niches")
    claudelink.task_start(f"review:{s.id}:niches", "codex", "reviewing")
    real_alive = claudelink.agent_alive
    os.environ["STAGENT_DESKTOP"] = "1"
    try:
        claudelink.agent_alive = lambda a=None: True
        assert advice.status(s3, "niches")["preparing"]
        claudelink.agent_alive = lambda a=None: False  # (its window closed)
        v = advice.status(s3, "niches")
        assert not v["preparing"] and v["stopped"], v
    finally:
        claudelink.agent_alive = real_alive
        os.environ.pop("STAGENT_DESKTOP", None)
    print("Review: asked 30 minutes ago or its agent's window closed: shown as stopped, not under way")
    print("ok")
finally:
    shutil.rmtree(home, ignore_errors=True)
