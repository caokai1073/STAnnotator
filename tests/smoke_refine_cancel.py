"""Cancel while the agent reviews a Refine round: the round no longer waits, a proposal the agent still sends is
refused (until the user asks again: Agent review), and the agent is stopped: the server viewer's chat ends its run for
the annotation (the desktop app ends the agent it opened, claudelink.close_claude_code). Runs in a temporary data
folder (the example sample)."""
import json, os, shutil, subprocess, sys, tempfile
EX = os.path.join(os.path.dirname(__file__), "..", "examples", "cadinu_merfish")
home = tempfile.mkdtemp(prefix="stagent_rfcancel_")
os.environ["STAGENT_HOME"] = home
os.environ["STAGENT_SETTINGS_DIR"] = os.path.join(home, "cfg")
from stagent import importer, iterate
from stagent.session import Session
try:
    importer.import_sample("s1", os.path.join(EX, "cadinu_merfish_D0_m3a_1_slice_2.h5ad"), progress=lambda *a: None)
    s = Session.create("s1", "none", method="markers", markers_text=open(os.path.join(EX, "mouse_colon_merfish_markers.txt")).read())
    s.base(progress=lambda *a: None)
    s.result()
    iterate.start_round(s)
    iterate.mark_asked(s)
    assert iterate.awaiting(s)
    from starlette.testclient import TestClient
    from stagent import webapp, review_app
    c = TestClient(webapp.build_app(8799), base_url="http://127.0.0.1:8799")
    assert c.get(f"/api/s/{s.id}/refine").json()["awaiting"]
    # the chat box's agent running for this annotation (a stand-in process)
    p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    webapp._AGENT_PROCS.setdefault(s.id, set()).add(p)
    r = c.post(f"/api/s/{s.id}/refine/cancel").json()
    assert r["cancelled"] and r["agent_here"] and r["ended"] == 1, r
    assert p.wait(10) is not None, "the agent's run was not ended"
    webapp._AGENT_PROCS[s.id].discard(p)
    st = c.get(f"/api/s/{s.id}/refine").json()
    assert not st["awaiting"] and st["rounds"][-1].get("cancelled_t"), st["rounds"][-1].keys()
    print("Cancel: the round no longer waits, the agent's run ended")
    s2 = review_app._session(s.id)
    try:
        iterate.propose(s2, "late", [])
        raise AssertionError("a proposal after Cancel was taken")
    except ValueError as e:
        assert "cancelled" in str(e), e
    from stagent import mcp_server
    mcp_server._active["session"] = s2
    try:
        mcp_server.propose_marker_list(s2.scheme["text"], "late")
        raise AssertionError("a late marker list after Cancel was taken")
    except ValueError as e:
        assert "cancelled" in str(e), e
    print("a proposal the agent still sends (edits or a marker list): refused")
    iterate.mark_asked(s2)  # Agent review again
    assert iterate.awaiting(s2)
    iterate.propose(s2, "now", [])
    assert not iterate.awaiting(s2) and iterate.current(s2)[1]["proposal"]["summary"] == "now"
    print("asked again: its proposal is taken")
    # Cancel ends only the agent the round was asked of (Claude Code here), even after the box chose Codex since
    from stagent import claudelink
    iterate.mark_asked(s2, "claude")
    claudelink.set_agent("codex")
    closed = []
    real = claudelink.close_claude_code
    claudelink.close_claude_code = lambda wait=3.0, agents=None: closed.append(agents) or []
    os.environ["STAGENT_DESKTOP"] = "1"
    try:
        r = c.post(f"/api/s/{s.id}/refine/cancel").json()
    finally:
        claudelink.close_claude_code = real
        os.environ.pop("STAGENT_DESKTOP", None)
    assert r["agent"] == "claude" and closed == [["claude"]], (r, closed)
    print("Cancel ends only the agent asked (Claude Code), not the other one (Codex)")
    # a clock that has not moved between the writes (Windows: ~15.6 ms steps): ask, propose, cancel, ask keep their order
    import time as _t
    from unittest import mock
    with mock.patch.object(_t, "time", lambda: 2e9):
        iterate.mark_asked(s2)
        assert iterate.awaiting(s2)
        iterate.propose(s2, "same tick", [])
        assert not iterate.awaiting(s2)
        iterate.mark_asked(s2)
        iterate.cancel(s2)
        assert not iterate.awaiting(s2)
        iterate.mark_asked(s2)
        assert iterate.awaiting(s2) and not iterate._cancelled(iterate.current(s2)[1])
    print("the same clock tick: the ask, proposal and cancel keep their order")
    print("ok")
finally:
    shutil.rmtree(home, ignore_errors=True)
