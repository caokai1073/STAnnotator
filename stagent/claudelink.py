"""Connecting the app to the user's own agent, Claude Code or Codex (the setting "agent" of this computer): a workspace
whose MCP configuration points at this installation, opened in Terminal (macOS) or a console window (Windows). The app
never signs in itself; each user talks to the agent with their own account (Claude, or ChatGPT for Codex).

The viewer and the MCP server (started by Claude) are separate processes. They share two small files in the data
folder: viewer.json (what the viewer shows: port, sample, session) and viewer_request.json (a session the agent
asks the viewer to show).
"""
import glob, json, os, platform, re, shutil, subprocess, sys, time
from pathlib import Path
from . import config, osutil

# where Claude Code usually lives; a Dock-launched app has a minimal PATH
CLAUDE_PATHS = ["~/.local/bin", "~/.claude/local", "/opt/homebrew/bin", "/usr/local/bin", "~/.npm-global/bin",
                "~/.bun/bin", "~/.volta/bin"]


def server_entry():
    cmd = config.self_command("mcp")
    return {"command": cmd[0], "args": cmd[1:], "env": {"STAGENT_HOME": str(config.HOME)}}


_shell_found = {}  # executable name -> its path found by the login shell ("" none)


def _find(name, windows_dirs=(), shell=True):
    """An agent's executable: the app's PATH, the usual install folders (nvm included; Windows: the native installer's
    %USERPROFILE%\\.local\\bin and npm's %APPDATA%\\npm), and on macOS the user's interactive login shell, where nvm,
    conda or Homebrew set PATH up (~/.zshrc)."""
    extra = [str(Path(p).expanduser()) for p in CLAUDE_PATHS]
    if osutil.WINDOWS:
        extra += [str(Path(os.environ.get(v, "")) / sub) for v, sub in (("APPDATA", "npm"), *windows_dirs)
                  if os.environ.get(v)]
    extra += sorted(glob.glob(str(Path.home() / ".nvm" / "versions" / "node" / "*" / "bin")), reverse=True)
    hit = shutil.which(name, path=os.pathsep.join([osutil.fresh_path()] + extra))  # (Windows: one installed since the app started too)
    if hit or platform.system() != "Darwin" or (not shell and name not in _shell_found):
        return hit
    if name not in _shell_found:
        try:
            out = subprocess.run([os.environ.get("SHELL") or "/bin/zsh", "-ilc",
                                  f"whence -p {name} 2>/dev/null || type -P {name} 2>/dev/null || command -v {name}"],
                                 capture_output=True, text=True, timeout=15, stdin=subprocess.DEVNULL).stdout
            paths = [l.strip() for l in out.splitlines() if l.strip().startswith("/")]
            _shell_found[name] = paths[-1] if paths and os.access(paths[-1], os.X_OK) else ""
        except (OSError, subprocess.SubprocessError):
            _shell_found[name] = ""
    return _shell_found[name] or None


def claude_code_path():
    """Claude Code's executable (claude), or None."""
    return _find("claude", (("LOCALAPPDATA", "Programs\\claude"),))


def codex_path(shell=True):
    """Codex's executable (codex: npm's @openai/codex, Homebrew's codex, or the standalone install), else the one the
    OpenAI extension of VS Code or Cursor carries (the same command-line Codex, not on PATH), or None. shell: also ask
    the login shell on macOS (up to seconds the first time)."""
    hit = _find("codex", (("LOCALAPPDATA", "Programs\\codex"), ("USERPROFILE", ".codex\\bin")), shell)
    return hit or _codex_of_extension()


def _codex_of_extension():
    """The codex of the newest OpenAI extension (openai.chatgpt-<version>-<platform>) of VS Code, Cursor or Windsurf."""
    found = []
    system = {"darwin": "darwin", "win32": "win32"}.get(sys.platform, "linux")
    arch = "arm64" if platform.machine().lower() in ("arm64", "aarch64") else "x64"
    for editor in (".vscode", ".vscode-insiders", ".cursor", ".windsurf", ".vscode-server"):
        for d in glob.glob(str(Path.home() / editor / "extensions" / "openai.chatgpt-*")):
            m = re.search(r"-(darwin|linux|win32|alpine)-(x64|arm64|armhf)$", d)
            if m and (m.group(1) != system or m.group(2) != arch):  # (a home shared by machines of other kinds)
                continue
            for exe in glob.glob(os.path.join(d, "bin", "*", "codex.exe" if osutil.WINDOWS else "codex")):
                if os.access(exe, os.X_OK):
                    found.append(exe)
    def version(p):  # (by the extension's version, e.g. openai.chatgpt-26.1123.92249-...)
        m = re.search(r"openai\.chatgpt-([0-9.]+)", p)
        return tuple(int(x) for x in m.group(1).split(".") if x.isdigit()) if m else ()
    return max(found, key=version) if found else None


# ---------------- which agent: Claude Code or Codex ----------------
AGENTS = {"claude": "Claude Code", "codex": "Codex"}
INSTALL = {"claude": "Install it (docs.claude.com → Claude Code → Setup), log in once with your own Claude account in a "
                     "terminal",
           "codex": ("Open PowerShell from the Start menu (not as administrator, and not a terminal built into another "
                     "app, which installs into that app's private folder). Install Node.js: winget install "
                     "OpenJS.NodeJS.LTS (or the Windows installer of the LTS version from nodejs.org); then in a new "
                     "PowerShell window: npm.cmd install -g @openai/codex, and log in once: codex.cmd login (with your "
                     "ChatGPT account). (npm.cmd and codex.cmd: PowerShell's default policy blocks npm and codex)"
                     if osutil.WINDOWS else
                     "Install it in Terminal (brew install --cask codex, or npm install -g @openai/codex with Node.js), "
                     "log in once (codex login, with your ChatGPT account)")}


def agent():
    """The agent the app opens on this computer: "claude" (Claude Code, the default) or "codex" (Codex)."""
    a = str(config.read_settings().get("agent") or "claude")
    return a if a in AGENTS else "claude"


def agent_name(a=None):
    return AGENTS[a or agent()]


def agent_path(a=None):
    return codex_path() if (a or agent()) == "codex" else claude_code_path()


def set_agent(a):
    a = str(a or "").strip().lower()
    if a not in AGENTS:
        raise ValueError(f"agent one of {', '.join(AGENTS)}")
    config.write_settings(agent=a)
    return {"agent": a, "name": AGENTS[a]}


def mcp_seen():
    """When Claude last used the tools (the MCP server notes it), and whether that Claude Code is still running."""
    p = config.HOME / "mcp_seen.json"
    if not p.exists():
        return {"seen": False}
    d = json.load(open(p))
    alive = osutil.pid_alive(d.get("pid"))  # (os.kill(pid, 0) would end the process on Windows)
    return {"seen": True, "last": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(d["time"])), "via": d.get("via"),
            "running": alive}


def status():
    """The agent chosen, whether it is installed (shown when the app's Agent button cannot open it) and its model."""
    a = agent()
    path = agent_path(a)
    return {"platform": platform.system(), "agent": a, "agent_name": AGENTS[a], "agent_path": path,
            "install": INSTALL[a], "claude_code": claude_code_path() if a == "claude" else path, "model": model()}


MODELS = ("fable", "opus", "sonnet", "haiku")  # Claude Code's aliases: each the latest model of its family


def model():
    """The model the user chose for Claude Code in the app ("" for Claude Code's own default), kept in the app's
    settings on the computer Claude Code runs on. Codex: always "" (the model of the user's own Codex settings)."""
    if agent() == "codex":
        return ""
    m = str(config.read_settings().get("claude_model") or "")
    return m if m in MODELS else ""


def set_model(m, a=None):
    """The model of Claude Code (an alias, or "" for its default); with a: also the agent ("codex": its own model)."""
    if a:
        set_agent(a)
    m = str(m or "").strip().lower()
    if agent() == "codex":
        if m:
            raise ValueError("Codex uses the model of your own Codex settings")
        return {"model": "", "agent": "codex"}
    if m and m not in MODELS:
        raise ValueError(f"model one of {', '.join(MODELS)} (or empty for Claude Code's default)")
    config.write_settings(claude_model=m)
    return {"model": m, "agent": "claude"}


def model_args():
    """The --model argument of a Claude Code command line (none for its default)."""
    m = model()
    return ["--model", m] if m else []


# ---------------- Claude Code workspace ----------------
CLAUDE_MD = """# STAnnotator workspace

This folder connects the agent ({agent}) to the STAnnotator app (stagent tools, data folder {home}).
Use only the stagent tools. The user looks at the sample in the app; call use_viewer_session to load what
they are looking at before acting, and open_viewer after starting a new annotation (it shows it in the app). Follow the instructions of
the stagent MCP server. Reply in the user's language.
"""


def workspace(remote=None):
    """A folder for Claude Code with this installation's MCP server and its tools allowed. remote: a server connection
    (remote.py); the tools then run on the server through ssh, with the server's data folder."""
    if remote:
        from . import remote as rm
        ws = config.HOME / f"claude_workspace_{re.sub(r'[^A-Za-z0-9_.-]+', '_', remote['host'])}"
        entry, home = rm.mcp_entry(remote), f"{remote.get('home') or '~/stagent'} on {remote['host']}"
    else:
        ws, entry, home = config.HOME / "claude_workspace", server_entry(), config.HOME
    (ws / ".claude").mkdir(parents=True, exist_ok=True)
    (ws / "stagent_mcp.json").write_text(json.dumps({"mcpServers": {"stagent": entry}}, indent=2), encoding="utf-8")
    (ws / ".claude" / "settings.json").write_text(json.dumps({"permissions": {"allow": ["mcp__stagent"]}}, indent=2), encoding="utf-8")
    (ws / "CLAUDE.md").write_text(CLAUDE_MD.format(home=home, agent="Claude Code"), encoding="utf-8")
    (ws / "AGENTS.md").write_text(CLAUDE_MD.format(home=home, agent="Codex"), encoding="utf-8")  # (Codex reads this one)
    return ws


def _entry(ws):
    """The MCP server entry the workspace was made with (workspace)."""
    return json.loads((ws / "stagent_mcp.json").read_text(encoding="utf-8"))["mcpServers"]["stagent"]


CODEX_TOOL_TIMEOUT_S = 7 * 86400  # Codex's limit on one tool call (default 300 s): an annotation can take hours


def toml_value(v):
    """A value for Codex's -c key=value (TOML): strings as literal strings (no escapes, so Windows paths stay as they
    are; one with a ' as a basic string), lists and tables of them."""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        return str(v)
    if isinstance(v, dict):
        return "{" + ", ".join(f"{k} = {toml_value(x)}" for k, x in v.items()) + "}"
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(toml_value(x) for x in v) + "]"
    v = str(v)
    if "\n" not in v and "'" not in v:
        return f"'{v}'"
    if "\n" not in v and "\r" not in v and "\'\'\'" not in v:
        return f"\'\'\'{v}\'\'\'"  # (a literal string that holds a ': no " to quote for a Windows command line)
    return json.dumps(v, ensure_ascii=False)  # (a newline: a basic string; characters beyond the BMP as they are)


def toml_key(k):
    return f"'{k}'" if "'" not in k else json.dumps(k, ensure_ascii=False)


def codex_args(ws):
    """Codex's command line options that connect it to this installation: the stagent MCP server (its tools approved
    once, as Claude Code's workspace allows mcp__stagent; calls allowed to run for hours) and the workspace trusted
    (no question about the folder at the start). Given with -c: the user's own Codex settings stay as they are."""
    e = _entry(ws)
    args = list(e.get("args") or [])
    env = {**(e.get("env") or {}), "STAGENT_VIA": "Codex"}  # (the review window: "proposed ... in Codex")
    if Path(str(e["command"])).stem.lower() == "ssh" and args and str(args[-1]).startswith("env "):
        # on a server (remote.mcp_entry: ssh host "env ... stagent mcp"): the variable goes in the server's command
        # (a local one does not cross ssh), and ssh gets the ssh-agent's socket (Codex passes its MCP servers only a
        # few variables of its own)
        args[-1] = "env STAGENT_VIA=Codex " + str(args[-1])[len("env "):]
        if os.environ.get("SSH_AUTH_SOCK"):
            env["SSH_AUTH_SOCK"] = os.environ["SSH_AUTH_SOCK"]
    cfg = {"command": e["command"], "args": args, "env": env}
    out = []
    for k, v in cfg.items():
        out += ["-c", f"mcp_servers.stagent.{k}={toml_value(v)}"]
    out += ["-c", "mcp_servers.stagent.default_tools_approval_mode='approve'",
            "-c", f"mcp_servers.stagent.tool_timeout_sec={CODEX_TOOL_TIMEOUT_S}",
            "-c", "mcp_servers.stagent.startup_timeout_sec=120",
            # (wait for it before the first turn: its start takes seconds on Windows, and a first turn without its
            # tools gave up "STAnnotator tools unavailable")
            "-c", "mcp_servers.stagent.required=true",
            "-c", "features.shell_tool=false"]  # (only stagent's tools: on Windows a shell call asks for an admin sandbox)
    if "'" not in str(ws):  # (a folder with ' could not be given in a Windows command line: Codex may then ask once)
        out += ["-c", f"projects.{toml_key(str(ws))}.trust_level='trusted'"]
    return out


def claude_code_command(prompt=None, remote=None):
    """The command that starts the agent chosen (Claude Code or Codex) connected to this app, as the user would type
    it in a terminal (shown when the app cannot open a window itself), and the workspace."""
    ws = workspace(remote)
    if agent() == "codex":
        if osutil.WINDOWS:
            cmd = f'cd /d "{ws}" && codex ' + " ".join(_win_arg(x) for x in codex_args(ws)) + (f" {_cmd_quote(prompt)}" if prompt else "")
        else:
            cmd = f'cd "{ws}" && codex ' + " ".join(_sh_arg(x) for x in codex_args(ws)) + (f" '{prompt}'" if prompt else "")
        return cmd, ws
    # the prompt goes first: --mcp-config takes several values and would swallow it
    if osutil.WINDOWS:
        cmd = f'cd /d "{ws}" && claude ' + (f"{_cmd_quote(prompt)} " if prompt else "") + _model_flag() + f'--mcp-config "{ws / "stagent_mcp.json"}"'
    else:
        cmd = f'cd "{ws}" && claude ' + (f"'{prompt}' " if prompt else "") + _model_flag() + f'--mcp-config "{ws / "stagent_mcp.json"}"'
    return cmd, ws


def direct_exe(path):
    """Windows: the program behind an npm launcher (codex.cmd: the codex.exe its package carries), so that it runs
    without cmd.exe, which cuts arguments at a newline and reads & " ^ % in them; else path as it is."""
    p = Path(str(path or ""))
    if not osutil.WINDOWS or p.suffix.lower() not in (".cmd", ".bat", ".ps1") or p.stem.lower() != "codex":
        return str(path) if path else path
    pkg = p.parent / "node_modules" / "@openai" / "codex"
    hits = sorted(glob.glob(str(pkg / "node_modules" / "@openai" / "codex-win32-*" / "vendor" / "*" / "bin" / "codex.exe")) +
                  glob.glob(str(pkg / "vendor" / "*" / "bin" / "codex.exe")))
    arch = "arm64" if platform.machine().lower() in ("arm64", "aarch64") else "x64"
    mine = [h for h in hits if f"win32-{arch}" in h or ("aarch64" in h) == (arch == "arm64")]
    return (mine or hits or [str(path)])[0]


def npm_env(exe):
    """The variables npm's launcher of Codex gives codex.exe (bin/codex.js), when exe is the codex.exe of an npm
    package run directly: Codex then knows it was installed by npm (codex doctor, its update hint)."""
    p = Path(str(exe or ""))
    for d in p.parents:
        if d.name == "codex" and d.parent.name == "@openai" and d.parent.parent.name == "node_modules":
            try:
                root = str(d.resolve())
            except OSError:
                root = str(d)
            return {"CODEX_MANAGED_PACKAGE_ROOT": root, "CODEX_MANAGED_BY_NPM": "1"}
    return {}


def with_npm_env(env, exe):
    """env for running exe: npm_env added (the other package managers' marks taken out, as codex.js does)."""
    extra = npm_env(exe)
    if not extra:
        return env
    env = {k: v for k, v in env.items() if k not in ("CODEX_MANAGED_BY_NPM", "CODEX_MANAGED_BY_BUN",
                                                       "CODEX_MANAGED_BY_PNPM", "CODEX_MANAGED_BY_VITE_PLUS")}
    return {**env, **extra}


def direct_command(path):
    """The command line start of an agent run without a shell (the chat box): [exe], or for a Windows npm launcher
    (.cmd) what it runs: the package's own program (Claude Code 2.1.3xx: bin\\claude.exe; Codex: codex.exe), else
    [node, script] (earlier Claude Code: cli.js), so no cmd.exe parses the prompt."""
    exe = direct_exe(path)
    if not osutil.WINDOWS or Path(str(exe)).suffix.lower() not in (".cmd", ".bat", ".ps1"):
        return [exe]
    try:  # npm's launcher names its target: "%dp0%\node_modules\...\claude.exe" %* or "...\cli.js" %*
        text = Path(exe).read_text(encoding="utf-8", errors="replace")
        for m in re.finditer(r'"%(?:~)?dp0%\\?(node_modules\\[^"%]+?\.(?:exe|[cm]?js))"', text, re.I):  # (not its node.exe)
            target = Path(exe).parent.joinpath(*re.split(r"[\\/]", m.group(1)))
            if m.group(1).lower().endswith(".exe"):
                if target.exists():
                    return [str(target)]
                continue
            node = shutil.which("node", path=osutil.fresh_path() + os.pathsep + str(Path(exe).parent))
            if node:
                return [node, str(target)]
    except OSError:
        pass
    return [exe]


AGENT_START_S = 30  # a window opened (or sent a request) this recently counts as the agent's, before the agent shows


def agent_alive(a=None):
    """Whether the agent a (claude / codex) the app opened still runs: True / False from its console's process
    (Windows) or its Terminal tab (macOS), None when the app cannot tell (not opened by it, another system)."""
    a = a or agent()
    recs = sorted(config.HOME.glob(f"claude_workspace*/{a}_console.txt" if osutil.WINDOWS else f"claude_workspace*/{a}_tab.txt"))
    if not recs:
        return None
    for rec in recs:
        try:
            v = rec.read_text(encoding="utf-8").strip()
        except OSError:
            continue
        try:  # (opened or sent a request just now: the agent may not have started in it yet)
            starting = time.time() - rec.stat().st_mtime < AGENT_START_S
        except OSError:
            starting = False
        if osutil.WINDOWS and v.isdigit() and osutil.pid_alive(int(v)):
            if starting:
                return True
            # (the console is cmd.exe /k: it stays open after the agent ends; the agent is its child program)
            kids = osutil.child_names(int(v))
            if kids is None or [x for x in kids if x not in ("conhost.exe", "openconsole.exe")]:
                return True
        if not osutil.WINDOWS and platform.system() == "Darwin" and v.startswith("/dev/tty"):
            if starting:
                return True
            ps = subprocess.run(["ps", "-t", v[len("/dev/"):], "-o", "comm="], capture_output=True, text=True).stdout
            if any(Path(x.strip()).name in (a, "node") for x in ps.splitlines()):
                return True
    return False if (osutil.WINDOWS or platform.system() == "Darwin") else None


def _sh_arg(x):
    """One argument of a zsh / bash line: in double quotes when that keeps it as it is (Codex's -c values use single
    quotes inside), else quoted by shlex."""
    import shlex
    x = str(x)
    if re.fullmatch(r"[A-Za-z0-9_./=:@+-]+", x):
        return x
    return f'"{x}"' if not any(c in x for c in '"$`\\!') else shlex.quote(x)


def _win_arg(x):
    """One argument of a Windows .cmd line, in double quotes (Codex's -c values use single quotes inside)."""
    return '"' + str(x).replace('"', "'").replace("%", "%%") + '"'


def _rec(ws, a, what):
    """The file in the workspace that records the agent's window: Terminal's tab (what "tab") or the console's process
    ("console"); Claude Code's keep their names from before Codex."""
    return ws / f"{a}_{what}.txt"


def _title(a=None):
    return f"STAnnotator - {AGENTS[a or agent()]}"


def _model_flag():
    """ "--model <alias> " before --mcp-config (which takes several values), or nothing."""
    m = model()
    return f"--model {m} " if m else ""


def _cmd_quote(text):
    """A prompt as one argument of a Windows .cmd line (cmd.exe expands %, and " would end it)."""
    return '"' + " ".join(str(text).split()).replace('"', "'").replace("%", "%%") + '"'


def _open_windows(ws, prompt, exe, send=None):
    """Windows: the agent in its own console window (cmd.exe), its process recorded in the workspace. A window that
    is still open is left as it is when there is nothing to send (send: a request the user made, not the greeting
    every opening carries); with one it is replaced by a new one that continues the same conversation
    (claude --continue, codex resume --last): text cannot be typed into another console."""
    a = agent()
    rec = _rec(ws, a, "console")
    old = rec.read_text(encoding="utf-8").strip() if rec.exists() else ""
    running = old.isdigit() and osutil.pid_alive(int(old))
    if running and not send:  # (the agent may be in the middle of a task: never ended only to bring it forward)
        return {"opened": True, "reused": True, "console": True, "claude_code": exe, "agent": a}
    if running:
        osutil.terminate(int(old), tree=True)
    if a == "codex":
        line = (f'"{direct_exe(exe)}"' if exe else "codex") + (" resume --last" if running else "") + " " + \
            " ".join(_win_arg(x) for x in codex_args(ws)) + (f" {_cmd_quote(prompt)}" if prompt else "")
    else:
        line = (" ".join(f'"{x}"' for x in direct_command(exe)) if exe else "claude") + (" --continue" if running else "") + \
            (f" {_cmd_quote(prompt)}" if prompt else "") + " " + _model_flag() + f'--mcp-config "{ws / "stagent_mcp.json"}"'
    body = ["@echo off", "chcp 65001 >nul", f"title {_title(a)}", f'cd /d "{ws}"']
    if not exe:
        name = AGENTS[a]
        body += [f"where {a} >nul 2>nul || (",
                 f"  echo {name} was not found. " + INSTALL[a].replace("(", "^(").replace(")", "^)") + ",",
                 "  echo then press the button in the app again.",
                 "  pause", "  exit /b 1", ")"]
    body.append(line)
    script = ws / f"start_{a}.cmd"
    script.write_text("\r\n".join(body) + "\r\n", encoding="utf-8")
    # the PATH of a new terminal: an agent (or Node.js for npm's codex.cmd) installed since the app started is found
    env = dict(os.environ, PATH=osutil.fresh_path())
    if a == "codex" and exe:
        env = with_npm_env(env, direct_exe(exe))
    p = subprocess.Popen(["cmd.exe", "/k", str(script)], cwd=str(ws), env=env, creationflags=subprocess.CREATE_NEW_CONSOLE)
    rec.write_text(str(p.pid), encoding="utf-8")
    return {"opened": True, "reused": running, "continued": running, "console": True, "claude_code": exe, "agent": a}


TAB_TITLE = "STAnnotator - Claude Code"  # (Claude Code's; _title gives each agent's)
# Bring the Terminal tab that runs this app's Claude Code to the front (found by the tty recorded when it was opened,
# still running claude) and type the given message into it; otherwise open it in a new window (the message goes in as
# the first prompt). Prints "existing <tty>" or "new <tty>" ("moved <tty>": its tab changed meanwhile, nothing typed).
# (Claude Code changes the tab's title while it runs, so the title cannot identify the tab.)
FOCUS_SCRIPT = """on run argv
  set theTTY to item 1 of argv
  set theScript to item 2 of argv
  set theTitle to item 3 of argv
  set theText to item 4 of argv
  set theAgent to item 5 of argv
  tell application "Terminal"
    if theTTY is not "" then
      -- windows by their id, not their place: "window 2" is another window once the target is brought to the front,
      -- and the text would go there (another agent, or the user's own shell)
      set wids to id of every window
      repeat with wref in wids
        set wid to contents of wref
        try
          set nt to count of tabs of window id wid
        on error
          set nt to 0
        end try
        repeat with k from 1 to nt
          try
            if (tty of tab k of window id wid) is theTTY and (busy of tab k of window id wid) then
              set ps to processes of tab k of window id wid
              if (theAgent is "codex" and ps contains "codex") or (theAgent is not "codex" and (ps contains "claude" or ps contains "node")) then
                set selected of tab k of window id wid to true
                set index of window id wid to 1
                activate
                if theText is not "" then
                  set t to tab k of window id wid
                  if (tty of t) is not theTTY then return "moved " & theTTY -- (never typed into another tab)
                  do script theText in t
                  -- Claude Code takes text that arrives at once as a paste, return included, and waits for
                  -- Enter: a lone return a moment later submits it (an Enter on an empty prompt does nothing)
                  delay 0.7
                  if (tty of t) is theTTY then do script "" in t
                end if
                return "existing " & theTTY
              end if
            end if
          end try
        end repeat
      end repeat
    end if
    set t to do script quoted form of theScript
    try
      set custom title of t to theTitle
    end try
    activate
    return "new " & (tty of t)
  end tell
end run
"""


class Offline(ValueError):
    """The agent cannot be reached: no internet connection (Claude Code and Codex run on their makers' servers)."""


OFFLINE = ("No internet connection: the agent cannot be reached; nothing was sent. Everything else "
           "works offline; ask the agent again once you are online.")


def _has_route():
    """Whether this computer has a network to send to at all: a UDP socket "connected" to a public address gets a local
    address only when a route exists (Wi-Fi off, cable out: none). Nothing is sent, nothing waits."""
    import socket
    for fam, addr in ((socket.AF_INET, ("8.8.8.8", 53)), (socket.AF_INET6, ("2001:4860:4860::8888", 53))):
        try:
            with socket.socket(fam, socket.SOCK_DGRAM) as so:
                so.connect(addr)
                ip = so.getsockname()[0]
            if ip and not ip.startswith(("127.", "0.", "::1", "fe80")) and ip != "::":
                return True
        except OSError:
            continue
    return False


def check_online():
    """Raise Offline when the computer has no network at all (Wi-Fi off, cable out): the agent's request would only
    fail in Claude Code's window, which the app cannot see. Only that is checked, locally: a network that is up but
    cannot reach Anthropic directly is not refused, since Claude Code may go through a proxy or relay the app does not
    know of (set in the user's shell or Claude Code's settings); there the Refine window's 10-minute notice points to
    Claude Code's window. STAGENT_SKIP_ONLINE_CHECK=1: never refused."""
    if os.environ.get("STAGENT_SKIP_ONLINE_CHECK") == "1":
        return
    if not _has_route():
        raise Offline(OFFLINE)


def open_claude_code(sample=None, session=None, request=None, send_if_open=False, remote=None):
    """Open the user's own agent (Claude Code or Codex, the setting "agent") in Terminal (macOS) or a console window
    (Windows), connected to this app; elsewhere return the command. request: the first message (otherwise the agent
    loads the session and waits); with send_if_open it is also typed into the agent's window that is already open. On a
    server the app reaches over SSH, the agent runs on the user's computer: the request goes back to the app there
    (which calls this with remote=its connection)."""
    if remote is None and os.environ.get("STAGENT_REMOTE") == "1":
        return {"remote": True, "args": {"sample": sample, "session": session, "request": request,
                                         "send_if_open": send_if_open}}
    if request:  # (a request the agent cannot get: said here, not left to the agent's window)
        check_online()
    prompt = None
    if session:
        prompt = (f"I am looking at sample {sample} (session {session}) in the STAnnotator app. "
                  "Call use_viewer_session to load it, then "
                  + (f"do this: {request}" if request else "wait for my request."))
    elif request:
        prompt = request
    if prompt:
        prompt = prompt.replace("'", "\u2019")  # it is passed in single quotes to the shell
    send = prompt if (send_if_open and request) else None
    a = agent()
    cmd, ws = claude_code_command(prompt, remote)
    exe = agent_path(a)
    if osutil.WINDOWS:
        return _open_windows(ws, prompt, exe, send) | {"command": cmd}
    if platform.system() != "Darwin":
        return {"opened": False, "command": cmd, "agent": a}
    script = ws / f"start_{a}.command"
    if a == "codex":
        args = " ".join(_sh_arg(x) for x in codex_args(ws)) + (f" '{prompt}'" if prompt else "")
    else:  # the prompt goes first: --mcp-config takes several values and would swallow it
        args = (f"'{prompt}' " if prompt else "") + _model_flag() + f'--mcp-config "{ws / "stagent_mcp.json"}"'
    body = ["#!/bin/zsh -il", f'cd "{ws}"']  # interactive login shell: the same PATH as the user's Terminal
    if exe:
        body.append(f'exec "{exe}" {args}')
    else:
        body += [f'if ! command -v {a} >/dev/null 2>&1; then',
                 f'  echo "{AGENTS[a]} was not found. {INSTALL[a]},"',
                 '  echo "then press the button in the app again."',
                 '  read -r; exit 1',
                 'fi',
                 f'exec {a} {args}']
    script.write_text("\n".join(body) + "\n", encoding="utf-8")
    script.chmod(0o755)
    focus, tab = ws / "focus_claude.applescript", _rec(ws, a, "tab")
    focus.write_text(FOCUS_SCRIPT, encoding="utf-8")
    tty = tab.read_text(encoding="utf-8").strip() if tab.exists() else ""
    r = subprocess.run(["osascript", str(focus), tty, str(script), _title(a), send or "", a], capture_output=True,
                       text=True, check=False)
    out = r.stdout.strip().split(" ", 1)
    if r.returncode == 0 and out[0] == "moved":  # (its tab changed under the script: nothing typed; a new window has the request)
        r = subprocess.run(["osascript", str(focus), "", str(script), _title(a), "", a], capture_output=True, text=True,
                           check=False)
        out = r.stdout.strip().split(" ", 1)
    if r.returncode != 0 or len(out) < 2:  # e.g. the user did not allow the app to control Terminal
        subprocess.run(["open", "-a", "Terminal", str(script)], check=False)
        return {"opened": True, "reused": False, "command": cmd, "claude_code": exe, "agent": a}
    tab.write_text(out[1], encoding="utf-8")
    return {"opened": True, "reused": out[0] == "existing", "command": cmd, "claude_code": exe, "agent": a}


# Close the window of the Terminal tab on theTTY once nothing runs in it any more (Claude Code was ended first);
# a tab that runs something else, or shares its window with other tabs, is left alone. Prints what it did.
CLOSE_SCRIPT = """on run argv
  set theTTY to item 1 of argv
  tell application "Terminal"
    repeat with w in windows
      repeat with t in tabs of w
        try
          if (tty of t) is theTTY then
            if (busy of t) then return "busy"
            if (count of tabs of w) is not 1 then return "shared"
            close w
            return "closed"
          end if
        end try
      end repeat
    end repeat
  end tell
  return "gone"
end run
"""


def close_claude_code(wait=3.0, agents=None):
    """When the app quits: end the agents (Claude Code, Codex) it opened in Terminal (each workspace records its tabs'
    ttys) and close their windows. Only processes named claude / node / codex on that tty are ended, so a tab reused
    for something else stays. agents: only these ("claude", "codex"; Cancel ends the agent a review was asked of), default
    both (the app quits)."""
    import signal
    if osutil.WINDOWS:  # the console windows the app opened (their whole process tree: cmd, claude, node)
        done = []
        for rec in sorted(r for a in (agents or AGENTS) for r in config.HOME.glob(f"claude_workspace*/{a}_console.txt")):
            pid = rec.read_text(encoding="utf-8").strip()
            rec.unlink(missing_ok=True)
            if pid.isdigit() and osutil.pid_alive(int(pid)):
                osutil.terminate(int(pid), tree=True)
                done.append(pid)
        return done
    if platform.system() != "Darwin":
        return []
    done = []
    for tab in sorted(t for a in (agents or AGENTS) for t in config.HOME.glob(f"claude_workspace*/{a}_tab.txt")):
        tty = tab.read_text(encoding="utf-8").strip()
        tab.unlink(missing_ok=True)
        if not tty.startswith("/dev/tty"):
            continue
        ps = subprocess.run(["ps", "-t", tty[len("/dev/"):], "-o", "pid=,comm="], capture_output=True, text=True).stdout
        pids = [int(l.split(None, 1)[0]) for l in ps.splitlines()
                if len(l.split(None, 1)) == 2 and Path(l.split(None, 1)[1].strip()).name in ("claude", "node", "codex")]
        for pid in pids:
            try:
                os.kill(pid, signal.SIGTERM)
            except OSError:
                pass
        end = time.time() + wait
        while pids and time.time() < end:
            pids = [p for p in pids if _alive(p)]
            time.sleep(0.1)
        script = tab.parent / "close_claude.applescript"
        script.write_text(CLOSE_SCRIPT, encoding="utf-8")
        r = subprocess.run(["osascript", str(script), tty], capture_output=True, text=True, check=False, timeout=10)
        done.append((tty, r.stdout.strip() or r.stderr.strip()))
    return done


def _alive(pid):
    return osutil.pid_alive(pid)


# ---------------- viewer <-> agent ----------------
def _vfile(name):
    return config.HOME / name


def write_viewer_state(**kw):
    p = _vfile("viewer.json")
    try:
        cur = json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}
    except ValueError:
        cur = {}
    cur.update(kw, updated=time.time())
    p.write_text(json.dumps(cur), encoding="utf-8")


def viewer_state():
    p = _vfile("viewer.json")
    try:
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}
    except ValueError:
        return {}


def write_viewer_selection(sel):
    """The cells selected in the viewer ({sample_id: rows}, or None), as of the last analysis run there."""
    _vfile("viewer_selection.json").write_text(json.dumps({"selection": sel, "updated": time.time()}), encoding="utf-8")


def viewer_selection():
    try:
        return json.loads(_vfile("viewer_selection.json").read_text(encoding="utf-8")).get("selection")
    except (OSError, ValueError):
        return None


def viewer_alive(state=None):
    """The viewer recorded in viewer.json answers on its port."""
    import urllib.request
    st = state or viewer_state()
    if not st.get("port"):
        return False
    try:
        urllib.request.urlopen(f"http://127.0.0.1:{st['port']}/api/config", timeout=2)
        return True
    except Exception:
        return False


def request_show(sample, session):
    _vfile("viewer_request.json").write_text(json.dumps({"sample": sample, "session": session, "time": time.time()}), encoding="utf-8")


# ---------------- what each agent was asked to do (two agents open at once must not do the same thing) ----------------
AGENT_TASK_S = 30 * 60  # a task not finished this long after it was asked counts as given up (an agent that stopped)


def _tasks_file():
    return _vfile("agent_tasks.json")


def tasks():
    try:
        return json.loads(_tasks_file().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def task_start(key, agent, label, **info):
    """Note that agent (claude / codex) was asked to do task key (e.g. "refine:<annotation>"), label saying what."""
    t = tasks()
    now = time.time()
    t = {k: v for k, v in t.items() if now - float(v.get("time") or 0) < AGENT_TASK_S}  # (old ones go)
    t[key] = {"agent": agent, "label": label, "time": now, **info}
    try:
        _tasks_file().write_text(json.dumps(t), encoding="utf-8")
    except OSError:
        pass


def task_busy(key, agent, running):
    """The task key when another agent than agent was asked to do it and is still at it (running(task) says so, and it
    was asked less than AGENT_TASK_S ago), else None."""
    t = tasks().get(key)
    if not t or t.get("agent") == agent or time.time() - float(t.get("time") or 0) >= AGENT_TASK_S:
        return None
    try:
        return t if running(t) else None
    except Exception:
        return None


def note_activity(kind, sample, what):
    """What the agent is doing now (its tools say so), for the app's status line: e.g. kind "align", the sample and the
    step. The tools may run in Claude Code's own process: kept in a file of the data folder."""
    try:
        _vfile("agent_activity.json").write_text(json.dumps({"kind": kind, "sample": sample, "what": what,
                                                             "time": time.time()}), encoding="utf-8")
    except OSError:
        pass


def activity():
    try:
        return json.loads(_vfile("agent_activity.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def viewer_request():
    p = _vfile("viewer_request.json")
    try:
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}
    except ValueError:
        return {}
