"""What differs between Windows and macOS / Linux: file locks, whether a process still runs, ending one, and starting
helper processes (ssh, git) without a console window popping up from the windowed app.

On Windows os.kill(pid, 0) does not test a process: it ends it (TerminateProcess with exit code 0), so pid_alive()
asks the system instead.
"""
import os, subprocess, threading, time, uuid
from contextlib import contextmanager

WINDOWS = os.name == "nt"
NO_WINDOW = subprocess.CREATE_NO_WINDOW if WINDOWS else 0  # creationflags of helper processes


def _unique():
    """A temporary file's name part of its own: the process, the thread and a random part (two threads, or two calls
    of one, writing the same file must not share it: one rename would find it gone)."""
    return f"{os.getpid()}.{threading.get_ident()}.{uuid.uuid4().hex[:8]}"


def dump_json(obj, path, **kw):
    """json.dump into path through a temporary file next to it, then one rename: another process (the agent's tools,
    the app) reading it meanwhile sees the old file or the new one, never half of one. On Windows a rename onto a
    file another process has open can fail for a moment: it is tried again, then written in place."""
    import json
    from pathlib import Path
    path = Path(path)
    tmp = path.with_name(f".{path.name}.{_unique()}.tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, **kw)
    for i in range(20):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            time.sleep(0.05 * (i + 1))
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, **kw)
    try:
        os.remove(tmp)
    except OSError:
        pass


def release_memory():
    """Hand memory Python has freed back to the system (glibc on Linux and Apple's malloc keep freed blocks for
    reuse, so the app would still look as large to the system after its data is gone)."""
    import ctypes, gc, sys
    gc.collect()
    try:
        if sys.platform.startswith("linux"):
            ctypes.CDLL("libc.so.6").malloc_trim(0)
        elif sys.platform == "darwin":
            ctypes.CDLL("/usr/lib/libSystem.B.dylib").malloc_zone_pressure_relief(None, 0)
    except (OSError, AttributeError):
        pass


MAC_MALLOC_ENV = {"MallocLargeCache": "0"}  # macOS: read by malloc when the process starts


def mac_malloc_restart(argv=None):
    """macOS: start this process again with MallocLargeCache=0 when it was started without it. macOS's malloc keeps
    freed large blocks in the process and counts them in its memory (Activity Monitor), and malloc_zone_pressure_relief
    does not hand them back: an analysis's freed arrays stayed (a Mac tester, 485k cells, All slices: 6.4 GB after
    Signal by default, 0.76 GB with it; analyses about 18% slower). Set in Python it is too late: so the process
    replaces itself (os.execv: same pid, stdin / stdout kept, which the MCP server talks over) with the variable set.
    argv: the command to run again (default: sys.orig_argv, or the frozen app's executable and arguments). Elsewhere,
    when already set, or when the user set MallocLargeCache themselves: nothing. Never raises."""
    import sys
    if sys.platform != "darwin" or os.environ.get("STAGENT_NO_MALLOC_RESTART") or \
            any(k in os.environ for k in MAC_MALLOC_ENV):
        return
    try:
        if argv is None:
            argv = ([sys.executable] + sys.argv[1:]) if getattr(sys, "frozen", False) else list(getattr(sys, "orig_argv", []) or [])
        if not argv:
            return
        env = dict(os.environ, **MAC_MALLOC_ENV)
        sys.stdout and sys.stdout.flush()
        sys.stderr and sys.stderr.flush()
        os.execve(sys.executable, argv, env)
    except Exception:
        pass  # (as before: the memory is given back to malloc only)


def memory_mb():
    """The app's memory as the system counts it, in MB: {"footprint", "resident", "reusable"}, None where unknown.
    macOS: phys_footprint is what Activity Monitor shows as Memory; pages the allocator gave back as reusable
    (release_memory) still count as resident until the system takes them, but not in the footprint. Linux: VmRSS.
    Windows: the working set. Never raises."""
    import sys
    out = {"footprint": None, "resident": None, "reusable": None}
    try:
        if sys.platform.startswith("linux"):
            with open("/proc/self/status") as f:
                rss = next(int(l.split()[1]) for l in f if l.startswith("VmRSS")) // 1024
            out.update(footprint=rss, resident=rss)
        elif sys.platform == "darwin":
            import ctypes
            lib = ctypes.CDLL("/usr/lib/libSystem.B.dylib")
            task = ctypes.c_uint.in_dll(lib, "mach_task_self_")
            buf = (ctypes.c_uint64 * 64)()                       # task_vm_info, larger than any revision of it
            count = ctypes.c_uint(ctypes.sizeof(buf) // 4)       # (in natural_t units)
            if lib.task_info(task, 22, ctypes.byref(buf), ctypes.byref(count)) == 0:   # 22: TASK_VM_INFO
                mb = lambda off: buf[off // 8] // 2 ** 20
                out.update(resident=mb(16), reusable=mb(80))     # resident_size, reusable
                if count.value * 4 >= 152:                       # phys_footprint at byte 144 (revision 1 on)
                    out["footprint"] = mb(144)
        elif sys.platform == "win32":
            import ctypes
            from ctypes import wintypes

            class PMC(ctypes.Structure):
                _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + \
                           [(n, ctypes.c_size_t) for n in ("PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage",
                                                         "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage",
                                                         "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage")]
            pmc = PMC(); pmc.cb = ctypes.sizeof(PMC)
            if ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.windll.kernel32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
                out.update(footprint=pmc.WorkingSetSize // 2 ** 20, resident=pmc.WorkingSetSize // 2 ** 20)
    except Exception:
        pass
    return out


def save_counts(path, X):
    """A sparse matrix as scipy.sparse.save_npz writes it (load_npz reads it, older versions of the app too), with the
    fastest zip compression: about 4x faster to write than save_npz's default for ~25% more bytes (a 177,000 x 5,000
    panel: 10 s -> 2.4 s, 79 -> 98 MB). Written at a temporary name, then put in place."""
    import zipfile
    import numpy as np
    X = X.tocsr() if X.format not in ("csr", "csc") else X

    def write(tmp):
        arrays = {"indices": X.indices, "indptr": X.indptr, "format": np.array(X.format.encode("ascii")),
                  "shape": np.array(X.shape), "data": X.data}
        with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1) as z:
            for k, a in arrays.items():
                with z.open(k + ".npy", "w", force_zip64=True) as fh:
                    np.lib.format.write_array(fh, np.asanyarray(a), allow_pickle=False)
    replace_atomic(path, write)


REPLACE_WAIT_S = 30  # (Windows refuses the rename while a reader has the file open; the app reads it now and then)


def replace_atomic(path, write):
    """write(tmp_path) makes the file at a temporary name next to path, then one rename puts it in place (a reader or
    a stopped run never leaves half a file that later reads would trust). The temporary name keeps path's suffix
    (numpy adds .npy / .npz otherwise)."""
    from pathlib import Path
    path = Path(path)
    tmp = path.with_name(f".{_unique()}.{path.name}")
    try:
        write(tmp)
        end, i = time.monotonic() + REPLACE_WAIT_S, 0
        while True:
            try:
                os.replace(tmp, path)
                return
            except PermissionError as e:  # Windows: a reader has it open for a moment
                if time.monotonic() >= end:
                    raise PermissionError(f"{path.name} could not be replaced: another program kept it open for "
                                          f"{REPLACE_WAIT_S} s (another STAnnotator window or the agent reading "
                                          "it, an antivirus scan, a sync folder); try again in a moment") from e
                i += 1
                time.sleep(min(0.05 * i, 0.5))
    finally:
        if tmp.exists():
            try:
                os.remove(tmp)
            except OSError:
                pass


def read_text(path):
    """A text file the user gave (a marker list, a CSV): UTF-8 (a BOM too), else the system's encoding (a file saved
    by Windows Notepad or Excel in GBK), never failing on a stray byte."""
    from pathlib import Path
    b = Path(path).expanduser().read_bytes()
    try:
        return b.decode("utf-8-sig")
    except UnicodeDecodeError:
        import locale
        return b.decode(locale.getpreferredencoding(False), errors="replace")


@contextmanager
def locked(f, wait=None):
    """An exclusive lock on the open file f for the duration of the block (several processes write the same file:
    the agent, the viewer, reviewers). wait(): called once when another process holds it (the block then waits)."""
    if WINDOWS:
        import msvcrt
        f.flush()
        here = f.tell()
        f.seek(0)
        told = False
        while True:
            try:
                msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
                break
            except OSError:
                if wait and not told:
                    told = True
                    wait()
                time.sleep(0.05)
        f.seek(here)
        try:
            yield
        finally:
            f.flush()
            here = f.tell()
            f.seek(0)
            msvcrt.locking(f.fileno(), msvcrt.LK_UNLCK, 1)
            f.seek(here)
    else:
        import fcntl
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            if wait:
                wait()
            fcntl.flock(f, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)


def fresh_path(current=None, read=None):
    """Windows: the PATH a new terminal would get now (the system's then the user's, from the registry), with the
    entries of the running process's PATH after them. A program installed while the app runs (Node.js and npm's
    codex, Claude Code) puts its folder there; Windows does not pass it to programs already running, so the app and
    the agent windows it opens would not find it, nor npm's codex.cmd find node, until the app restarts. Elsewhere,
    or when the registry cannot be read: the current PATH. read(root, key): the registry's Path (for tests)."""
    current = os.environ.get("PATH", "") if current is None else current
    if not WINDOWS and read is None:
        return current
    if read is None:
        def read(root, key):
            import winreg
            with winreg.OpenKey(getattr(winreg, root), key) as k:
                v, kind = winreg.QueryValueEx(k, "Path")
            return winreg.ExpandEnvironmentStrings(v) if kind == winreg.REG_EXPAND_SZ else v
    parts = []
    for root, key in (("HKEY_LOCAL_MACHINE", r"SYSTEM\CurrentControlSet\Control\Session Manager\Environment"),
                      ("HKEY_CURRENT_USER", "Environment")):
        try:
            parts += [x for x in str(read(root, key) or "").split(";") if x.strip()]
        except Exception:  # (no such value, no access: that part as before)
            continue
    if not parts:
        return current
    seen, out = set(), []
    for x in parts + [x for x in current.split(";") if x.strip()]:  # (Windows' separator, also in tests elsewhere)
        k = os.path.normcase(os.path.normpath(x.strip()))
        if k not in seen:
            seen.add(k)
            out.append(x.strip())
    return ";".join(out)


def pid_alive(pid):
    """True while process pid runs (never signals it)."""
    try:
        pid = int(pid)
    except (TypeError, ValueError):
        return False
    if pid <= 0:
        return False
    if WINDOWS:
        import ctypes
        k = ctypes.windll.kernel32
        h = k.OpenProcess(0x1000, False, pid)  # PROCESS_QUERY_LIMITED_INFORMATION
        if not h:
            return False
        try:
            code = ctypes.c_ulong()
            return bool(k.GetExitCodeProcess(h, ctypes.byref(code))) and code.value == 259  # STILL_ACTIVE
        finally:
            k.CloseHandle(h)
    try:
        os.kill(pid, 0)
        return True
    except PermissionError:  # runs, under another user
        return True
    except OSError:
        return False


def child_names(pid):
    """Windows: the program names (lowercase) of process pid's child processes (Toolhelp snapshot); [] elsewhere, None
    when they cannot be read."""
    if not WINDOWS:
        return []
    import ctypes
    from ctypes import wintypes

    class PE(ctypes.Structure):
        _fields_ = [("dwSize", wintypes.DWORD), ("cntUsage", wintypes.DWORD), ("th32ProcessID", wintypes.DWORD),
                    ("th32DefaultHeapID", ctypes.c_size_t), ("th32ModuleID", wintypes.DWORD),
                    ("cntThreads", wintypes.DWORD), ("th32ParentProcessID", wintypes.DWORD),
                    ("pcPriClassBase", ctypes.c_long), ("dwFlags", wintypes.DWORD), ("szExeFile", ctypes.c_wchar * 260)]
    k = ctypes.windll.kernel32
    k.CreateToolhelp32Snapshot.restype = wintypes.HANDLE
    k.CreateToolhelp32Snapshot.argtypes = [wintypes.DWORD, wintypes.DWORD]
    for f in (k.Process32FirstW, k.Process32NextW):
        f.argtypes, f.restype = [wintypes.HANDLE, ctypes.POINTER(PE)], wintypes.BOOL
    k.CloseHandle.argtypes = [wintypes.HANDLE]
    snap = k.CreateToolhelp32Snapshot(0x2, 0)  # (TH32CS_SNAPPROCESS)
    if not snap or snap == wintypes.HANDLE(-1).value:
        return None
    out = []
    try:
        e = PE()
        e.dwSize = ctypes.sizeof(PE)
        ok = k.Process32FirstW(snap, ctypes.byref(e))
        while ok:
            if e.th32ParentProcessID == int(pid):
                out.append(e.szExeFile.lower())
            ok = k.Process32NextW(snap, ctypes.byref(e))
    finally:
        k.CloseHandle(snap)
    return out


def terminate(pid, tree=False):
    """Ask process pid to end (Windows: taskkill, with its child processes when tree)."""
    if WINDOWS:
        subprocess.run(["taskkill", "/PID", str(int(pid)), *(["/T"] if tree else []), "/F"], capture_output=True,
                       creationflags=NO_WINDOW, check=False)
        return
    import signal
    try:
        os.kill(int(pid), signal.SIGTERM)
    except OSError:
        pass


def open_folder(path):
    """Show a folder in the system's file manager (Explorer, Finder, the desktop's)."""
    path = str(path)
    if WINDOWS:
        os.startfile(path)  # noqa: S606 (a folder, opened by Explorer)
    elif __import__("sys").platform == "darwin":
        subprocess.Popen(["open", path])
    else:
        subprocess.Popen(["xdg-open", path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def https_context():
    """TLS for the app's own requests to the internet (updates, bug reports): the system's certificates and certifi's.
    The built app's Python may not find the system's (macOS keeps them in the Keychain, out of OpenSSL's reach);
    certifi comes with the app."""
    import ssl
    ctx = ssl.create_default_context()
    try:
        import certifi
        ctx.load_verify_locations(certifi.where())
    except Exception:
        pass
    return ctx
