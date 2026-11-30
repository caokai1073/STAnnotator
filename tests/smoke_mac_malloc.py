"""macOS: the app, the stagent command and the MCP server start again with MallocLargeCache=0 (osutil.
mac_malloc_restart: os.execve of the same command with the variable set), so the memory an analysis frees goes back
to the system (macOS's malloc keeps freed large blocks otherwise). Checked here by pretending to be macOS and
recording the execve instead of running it; elsewhere, or with the variable set (the process started again, or the
user's own value), nothing happens. No process is started."""
import os, sys
from stagent import osutil
calls = []
real_execve, real_platform = os.execve, sys.platform
os.execve = lambda path, argv, env: calls.append((path, list(argv), dict(env)))
try:
    os.environ.pop("MallocLargeCache", None)
    osutil.mac_malloc_restart()   # (this system: Linux or Windows)
    assert not calls or real_platform == "darwin", calls
    sys.platform = "darwin"
    calls.clear()
    osutil.mac_malloc_restart(["python", "-m", "stagent.mcp_server"])
    assert len(calls) == 1 and calls[0][0] == sys.executable and calls[0][1] == ["python", "-m", "stagent.mcp_server"], calls
    assert calls[0][2]["MallocLargeCache"] == "0" and calls[0][2].get("PATH") == os.environ.get("PATH"), "the environment is not kept"
    calls.clear()
    osutil.mac_malloc_restart()   # (the default: this interpreter's own command line)
    assert len(calls) == 1 and calls[0][1] == list(sys.orig_argv), calls
    os.environ["MallocLargeCache"] = "1"   # started again already, or the user's own value: kept, no restart
    calls.clear()
    osutil.mac_malloc_restart()
    assert not calls, calls
    print("macOS: started again once with MallocLargeCache=0, the command and environment kept; not when set")
    print("ok")
finally:
    os.execve, sys.platform = real_execve, real_platform
    os.environ.pop("MallocLargeCache", None)
