"""The agent can be Codex as well as Claude Code (the setting "agent" of this computer): the switch and the model,
the workspace (AGENTS.md beside CLAUDE.md), Codex's command line (each -c value valid TOML, also with Windows paths;
the stagent MCP server approved, its calls allowed to run long, the workspace trusted), the chat box's command line
and its JSON events for both agents, Codex's conversations found for a bug report (account ids and images left out),
and /api/config and /api/claude/model. Needs no Claude Code or Codex. Runs in a temporary data folder."""
import asyncio, json, os, re, shutil, sys, tempfile, tomllib
home = tempfile.mkdtemp(prefix="stagent_agent_")
os.environ["STAGENT_HOME"] = home
os.environ["STAGENT_SETTINGS_DIR"] = os.path.join(home, "cfg")
os.environ["CODEX_HOME"] = os.path.join(home, "codex_home")
from stagent import claudelink, config, report


def toml_of(arg):
    """A -c key=value as Codex reads it: TOML."""
    k, v = arg.split("=", 1)
    return tomllib.loads(f"{k} = {v}")


try:
    # 1. the switch and the model
    assert claudelink.agent() == "claude" and claudelink.status()["agent_name"] == "Claude Code"
    assert claudelink.set_model("opus") == {"model": "opus", "agent": "claude"} and claudelink.model() == "opus"
    assert claudelink.set_model("", "codex") == {"model": "", "agent": "codex"}
    assert claudelink.agent() == "codex" and claudelink.model() == "" and claudelink.model_args() == []
    try:
        claudelink.set_model("opus")
        raise AssertionError("a Claude model was accepted for Codex")
    except ValueError:
        pass
    st = claudelink.status()
    assert st["agent"] == "codex" and st["agent_name"] == "Codex" and re.search(r"codex(\.cmd)? login", st["install"]), st
    try:
        claudelink.set_agent("gemini")
        raise AssertionError("an unknown agent was accepted")
    except ValueError:
        pass
    print("switch: Claude Code <-> Codex; Codex takes no Claude model")
    # Codex carried by the OpenAI extension of VS Code / Cursor (not on PATH): found, the newest extension's
    fake = os.path.join(home, "fakehome")
    for ed, ver in ((".vscode", "26.1123.9"), (".cursor", "26.1201.3"), (".vscode", "25.900.1")):
        d = os.path.join(fake, ed, "extensions", f"openai.chatgpt-{ver}-x", "bin", "plat")
        os.makedirs(d)
        exe = os.path.join(d, "codex.exe" if os.name == "nt" else "codex")
        open(exe, "w").write("")
        os.chmod(exe, 0o755)
    old_home = {k: os.environ.get(k) for k in ("HOME", "USERPROFILE")}  # (Windows: Path.home() is USERPROFILE)
    os.environ.update(HOME=fake, USERPROFILE=fake)
    try:
        got = claudelink._codex_of_extension()
    finally:
        for k, v in old_home.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    assert got and "26.1201.3" in got, got
    print("Codex of an editor's OpenAI extension: found (the newest)")
    # Windows: the PATH of a new terminal (installed since the app started: Node.js, npm's codex), the old entries after
    from stagent import osutil
    BS = chr(92)
    sysdir, node, npm, old = f"C:{BS}Windows{BS}system32", f"C:{BS}Program Files{BS}nodejs{BS}", f"C:{BS}Users{BS}u{BS}npm", f"C:{BS}old"
    reg = {"HKEY_LOCAL_MACHINE": f"{sysdir};{node}", "HKEY_CURRENT_USER": npm}
    fp = osutil.fresh_path(current=f"{sysdir};{old}", read=lambda root, key: reg[root])
    assert fp.split(";") == [sysdir, node, npm, old], fp
    assert os.name == "nt" or osutil.fresh_path(current="/usr/bin:/bin") == "/usr/bin:/bin"
    print("Windows: the PATH from the registry (an agent installed while the app runs is found and runs)")

    # 2. the workspace and Codex's command line
    cmd, ws = claudelink.claude_code_command("I am looking at sample s1. Call use_viewer_session to load it.")
    assert (ws / "AGENTS.md").exists() and (ws / "CLAUDE.md").exists() and "Codex" in (ws / "AGENTS.md").read_text()
    args = claudelink.codex_args(ws)
    cs = [args[i + 1] for i in range(0, len(args), 2)]
    assert all(args[i] == "-c" for i in range(0, len(args), 2))
    cfg = {a: toml_of(a) for a in cs}
    srv = {}
    for a, t in cfg.items():
        if a.startswith("mcp_servers.stagent."):
            srv.update(t["mcp_servers"]["stagent"])
    entry = json.loads((ws / "stagent_mcp.json").read_text())["mcpServers"]["stagent"]
    assert srv["command"] == entry["command"] and srv["args"] == entry["args"], (srv, entry)
    assert srv["env"]["STAGENT_HOME"] == str(config.HOME) and srv["env"]["STAGENT_VIA"] == "Codex"
    assert srv["default_tools_approval_mode"] == "approve" and srv["tool_timeout_sec"] >= 86400
    assert srv["required"] is True  # (the first turn waits for the server: on Windows it takes seconds to start)
    assert any(t.get("features", {}).get("shell_tool") is False for t in cfg.values())  # (no shell: only stagent's tools)
    trust = [t for a, t in cfg.items() if a.startswith("projects.")]
    assert trust and trust[0]["projects"][str(ws)]["trust_level"] == "trusted", trust
    assert os.name == "nt" or (cmd.startswith(f'cd "{ws}" && codex ') and
                               cmd.endswith("'I am looking at sample s1. Call use_viewer_session to load it.'"))
    # Windows: paths with backslashes and spaces, and a % (doubled in a .cmd file)
    win = r"C:\Program Files\STAnnotator 100%\STAnnotator.exe"
    v = claudelink.toml_value({"command": win, "args": ["mcp"], "env": {"STAGENT_HOME": r"D:\data\it's here"}})
    t = tomllib.loads(f"x = {v}")["x"]
    assert t["command"] == win and t["env"]["STAGENT_HOME"] == r"D:\data\it's here", t
    wkey = r"C:\Users\a b\ws"  # (no backslash inside an f-string's braces: Python 3.11)
    assert tomllib.loads("projects." + claudelink.toml_key(wkey) + ".trust_level = 'trusted'")["projects"][wkey]
    assert claudelink._win_arg("a=b 100%") == '"a=b 100%%"'
    for path in (r"C:\Users\O'Brien\stagent", "/Users/a b/data 😀", "/x/end'"):  # (as a Windows command line passes it)
        arg = claudelink._win_arg("x=" + claudelink.toml_value({"STAGENT_HOME": path}))[1:-1].replace("%%", "%")
        assert tomllib.loads(arg)["x"]["STAGENT_HOME"] == path, (path, arg)
    # on a server: the variable goes in the server's command (a local one does not cross ssh)
    rws = claudelink.workspace({"host": "user@server.lab.edu", "home": "~/stagent", "command": "~/STAnnotator/.venv/bin/stagent"})
    ra = claudelink.codex_args(rws)
    rsrv = {}
    for x in [ra[i + 1] for i in range(0, len(ra), 2)]:
        rsrv.update(toml_of(x).get("mcp_servers", {}).get("stagent", {}))
    assert rsrv["args"][-1].startswith("env STAGENT_VIA=Codex ") and rsrv["args"][-1].endswith(" mcp"), rsrv["args"]
    print("Codex's command line: every -c value valid TOML (Windows paths too); MCP server approved, long calls, workspace trusted")
    # Windows: npm's launchers (codex.cmd, claude.cmd) run without cmd.exe, which cuts a prompt at a newline and
    # reads & " % in it: Codex's own codex.exe; Claude Code's cli.js with node
    npmdir = os.path.join(home, "npm")
    vend = os.path.join(npmdir, "node_modules", "@openai", "codex", "node_modules", "@openai", "codex-win32-x64",
                        "vendor", "x86_64-pc-windows-msvc", "bin")
    os.makedirs(vend)
    open(os.path.join(vend, "codex.exe"), "w").write("")
    open(os.path.join(npmdir, "codex.cmd"), "w").write("@ECHO off\r\n")
    open(os.path.join(npmdir, "claude.cmd"), "w").write(
        '@ECHO off\r\nGOTO start\r\n:start\r\nSETLOCAL\r\n"%_prog%"  "%dp0%\\node_modules\\@anthropic-ai\\claude-code\\cli.js" %*\r\n')
    open(os.path.join(npmdir, "node"), "w").write("")
    os.chmod(os.path.join(npmdir, "node"), 0o755)
    real_win, real_machine = osutil.WINDOWS, claudelink.platform.machine
    osutil.WINDOWS, claudelink.platform.machine = True, lambda: "AMD64"
    try:
        assert claudelink.direct_exe(os.path.join(npmdir, "codex.cmd")) == os.path.join(vend, "codex.exe")
        assert claudelink.direct_command(os.path.join(npmdir, "codex.cmd")) == [os.path.join(vend, "codex.exe")]
        dc = claudelink.direct_command(os.path.join(npmdir, "claude.cmd"))
        assert len(dc) == 2 and os.path.splitext(os.path.basename(dc[0]))[0].lower() == "node" and dc[1].replace(BS, "/").endswith(
            "node_modules/@anthropic-ai/claude-code/cli.js"), dc
        assert claudelink.direct_command(r"C:\x\claude.exe") == [r"C:\x\claude.exe"]
        # Claude Code 2.1.3xx from npm: claude.cmd runs the package's bin\claude.exe (no node); node.exe beside the
        # launcher (Node.js installer's folder) is not taken for the agent
        npm2 = os.path.join(home, "npm2")
        cbin = os.path.join(npm2, "node_modules", "@anthropic-ai", "claude-code", "bin")
        os.makedirs(cbin)
        open(os.path.join(cbin, "claude.exe"), "w").write("")
        open(os.path.join(npm2, "node.exe"), "w").write("")
        open(os.path.join(npm2, "claude.cmd"), "w").write(
            '@ECHO off\r\nIF EXIST "%dp0%\\node.exe" (echo x)\r\n"%dp0%\\node_modules\\@anthropic-ai\\claude-code\\bin\\claude.exe"   %*\r\n')
        assert claudelink.direct_command(os.path.join(npm2, "claude.cmd")) == [os.path.join(cbin, "claude.exe")], \
            claudelink.direct_command(os.path.join(npm2, "claude.cmd"))
        # codex.exe run directly gets what npm's codex.js gives it (codex doctor: installed by npm)
        ne = claudelink.with_npm_env({"PATH": "p", "CODEX_MANAGED_BY_PNPM": "1"}, os.path.join(vend, "codex.exe"))
        assert ne["CODEX_MANAGED_BY_NPM"] == "1" and "CODEX_MANAGED_BY_PNPM" not in ne and ne["PATH"] == "p", ne
        assert os.path.realpath(ne["CODEX_MANAGED_PACKAGE_ROOT"]) == os.path.realpath(
            os.path.join(npmdir, "node_modules", "@openai", "codex")), ne
        assert claudelink.with_npm_env({"PATH": "p"}, r"C:\x\claude.exe") == {"PATH": "p"}
    finally:
        osutil.WINDOWS, claudelink.platform.machine = real_win, real_machine
    assert claudelink.direct_command("/usr/bin/codex") == ["/usr/bin/codex"]
    print("Windows: npm's launchers run without cmd.exe (codex.exe; node and Claude Code's cli.js)")
    # macOS: the request is typed into the agent's own tab, found by window id (a window's place changes when it is
    # brought to the front: "window 2" was then another window, another agent or the user's shell), its kind checked
    fs = claudelink.FOCUS_SCRIPT
    assert "repeat with w in windows" not in fs and "set index of window id wid to 1" in fs and \
        "do script theText in t" in fs and 'theAgent is "codex" and ps contains "codex"' in fs
    print("macOS: a request goes to the agent's own Terminal tab (by window id, the agent's kind checked)")

    # 3. the chat box's command line and events
    from stagent import webapp
    webapp.CHAT_MCP.write_text(json.dumps({"mcpServers": {"stagent": {"type": "http", "url": "http://127.0.0.1:8799/mcp"}}}))
    a = webapp._agent_args("hello", "SYSTEM", blocked=["list_samples"], resume="T1")
    x = a.index("exec")  # (Windows: [node, script] or codex.exe before it)
    assert a[x:x + 3] == ["exec", "--json", "--skip-git-repo-check"] and a[-3:] == ["resume", "T1", "hello"], a
    assert any(toml_of(x).get("features", {}).get("shell_tool") is False for x in [a[i + 1] for i, y in enumerate(a) if y == "-c"]), a  # (no shell, as Claude Code has no tools)
    kv = [a[i + 1] for i, x in enumerate(a) if x == "-c"]
    srv = {}
    for x in kv:
        srv.update(toml_of(x).get("mcp_servers", {}).get("stagent", {}))
    assert srv["url"] == "http://127.0.0.1:8799/mcp" and srv["default_tools_approval_mode"] == "approve", srv
    assert any(toml_of(x).get("approval_policy") == "never" for x in kv) and any(toml_of(x).get("sandbox_mode") == "read-only" for x in kv)
    assert any(toml_of(x).get("developer_instructions") == "SYSTEM" for x in kv)
    assert any(toml_of(x).get("mcp_servers", {}).get("stagent", {}).get("disabled_tools") == ["list_samples"] for x in kv)
    d = webapp._agent_args("hi", "S", allowed=["get_panel_genes", "check_marker_list"])
    assert any(toml_of(x).get("mcp_servers", {}).get("stagent", {}).get("enabled_tools") == ["get_panel_genes", "check_marker_list"]
               for x in [d[i + 1] for i, y in enumerate(d) if y == "-c"]) and "resume" not in d
    claudelink.set_agent("claude")
    c = webapp._agent_args("hello", "SYSTEM", blocked=["list_samples"], new_id="U1")
    x = c.index("-p")
    assert c[x:x + 2] == ["-p", "hello"] and c[c.index("--allowedTools") + 1] == "mcp__stagent" and \
        c[c.index("--disallowedTools") + 1] == "mcp__stagent__list_samples" and c[-2:] == ["--session-id", "U1"], c
    c2 = webapp._agent_args("hello", "SYSTEM", resume="U1")
    assert c2[-2:] == ["--resume", "U1"] and "--disallowedTools" not in c2
    claudelink.set_agent("codex")

    def events(lines):
        prog = "import sys\nfor l in sys.argv[1:]: print(l)"
        async def go():
            return [e async for e in webapp._agent_events([sys.executable, "-c", prog, *lines])]
        return asyncio.run(go())
    codex_lines = [json.dumps({"type": "thread.started", "thread_id": "T9"}),
                   json.dumps({"type": "item.started", "item": {"type": "mcp_tool_call", "tool": "session_summary"}}),
                   json.dumps({"type": "item.completed", "item": {"type": "mcp_tool_call", "tool": "session_summary"}}),
                   json.dumps({"type": "item.completed", "item": {"type": "agent_message", "text": "32,002 cells"}}),
                   json.dumps({"type": "turn.failed", "error": {"message": "quota"}}), "not json"]
    ev = events(codex_lines)
    # an error in the system's code page (Chinese Windows: cp936), not UTF-8: read as such
    import locale
    from unittest import mock
    gbk = "import sys; sys.stderr.buffer.write('找不到 codex'.encode('gbk')); sys.exit(1)"
    async def run_gbk():
        return [e async for e in webapp._agent_events([sys.executable, "-c", gbk])]
    with mock.patch.object(locale, "getpreferredencoding", lambda *a: "cp936"):
        end = [e for e in asyncio.run(run_gbk()) if e["kind"] == "end"][0]
    assert end["stderr"] == "找不到 codex" and end["returncode"] == 1, end
    kinds = [(e["kind"], e.get("id") or e.get("name") or e.get("text")) for e in ev if e["kind"] != "end"]
    assert kinds == [("thread", "T9"), ("tool", "session_summary"), ("text", "32,002 cells"), ("error", "quota")], kinds
    claude_lines = [json.dumps({"type": "assistant", "message": {"content": [{"type": "tool_use", "name": "mcp__stagent__list_clusters"},
                                                                             {"type": "text", "text": "Done."}]}}),
                    json.dumps({"type": "result", "is_error": True, "result": "limit"})]
    ev = events(claude_lines)
    kinds = [(e["kind"], e.get("name") or e.get("text")) for e in ev if e["kind"] != "end"]
    assert kinds == [("tool", "list_clusters"), ("text", "Done."), ("error", "limit")], kinds
    assert ev[-1]["kind"] == "end" and ev[-1]["returncode"] == 0
    # the page goes away mid-answer: the agent's run ends too (Cancel could no longer reach it)
    async def drop():
        gen = webapp._agent_events([sys.executable, "-c", "import time; print('{}', flush=True); time.sleep(60)"], key="K1")
        await gen.__anext__()
        p = next(iter(webapp._AGENT_PROCS["K1"]))
        await gen.aclose()
        await asyncio.wait_for(p.wait(), 10)
        return p.returncode, webapp._AGENT_PROCS["K1"]
    rc, left = asyncio.run(drop())
    assert rc is not None and not left, (rc, left)
    print("chat box: Codex's exec (resume, enabled / disabled tools, instructions) and Claude Code's print mode; both JSON streams read")

    # 4. Codex's conversations in a bug report: the workspace's and the chat box's own, account ids and images left out
    sess = config.SESSIONS / "x_session"
    sess.mkdir(parents=True)
    (sess / "chat_meta.json").write_text(json.dumps({"codex_session": "BOX1"}))
    day = os.path.join(os.environ["CODEX_HOME"], "sessions", "2026", "12", "03")
    os.makedirs(day)

    def rollout(name, cwd, sid):
        p = os.path.join(day, name)
        with open(p, "w") as f:
            f.write(json.dumps({"type": "session_meta", "payload": {"id": sid, "cwd": cwd, "creator_user_id": "user-x",
                                                                    "creator_account_id": "acct-y"}}) + "\n")
            f.write(json.dumps({"type": "response_item", "payload": {"content": [
                {"type": "input_image", "image_url": "data:image/png;base64," + "A" * 5000}]}}) + "\n")
        return p
    rollout("rollout-a-WS1.jsonl", str(ws), "WS1")
    rollout("rollout-b-BOX1.jsonl", str(config.ROOT), "BOX1")
    rollout("rollout-c-OTHER.jsonl", str(config.ROOT), "OTHER")       # someone's own Codex work in the same folder
    rollout("rollout-d-ELSE.jsonl", "/somewhere/else", "ELSE")
    tr = report.transcripts(0)
    names = sorted(n for _, n in tr if "/codex/" in n)
    assert names == ["agent/codex/chat_box/rollout-b-BOX1.jsonl", "agent/codex/claude_workspace/rollout-a-WS1.jsonl"], names
    txt = report._clean_transcript(next(p for p, n in tr if n.endswith("WS1.jsonl")))
    assert "user-x" not in txt and "acct-y" not in txt and "AAAA" not in txt and '"cwd"' in txt, txt[:300]
    print("bug report: Codex's conversations of the workspace and the chat box only, without account ids or images")

    # 5. the page's settings
    from starlette.testclient import TestClient
    cl = TestClient(webapp.build_app(8799), base_url="http://127.0.0.1:8799")
    cf = cl.get("/api/config").json()
    assert cf["agent"] == "codex" and cf["agent_name"] == "Codex", cf
    r = cl.post("/api/claude/model", json={"model": "sonnet", "agent": "claude"}).json()
    assert r == {"model": "sonnet", "agent": "claude"} and cl.get("/api/claude/status").json()["agent"] == "claude"
    r = cl.post("/api/claude/model", json={"model": "sonnet", "agent": "codex"})
    assert r.status_code == 400 and claudelink.agent() == "codex"  # (the agent switched; no model for Codex)
    print("settings: /api/config names the agent, /api/claude/model switches it")
    print("ok")
finally:
    shutil.rmtree(home, ignore_errors=True)
