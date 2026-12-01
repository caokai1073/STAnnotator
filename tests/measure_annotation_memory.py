"""How much memory the app keeps after annotating: annotates a project (all slices, as Annotate does) several times
through the app's own web interface and records the app's memory (macOS: Activity Monitor's Memory, the footprint)
before, at the peak of and after each run, after the page opens the new annotation, after the statistics of the
Refine window that opens then, and after Refresh.

Not a pass/fail test: it prints a table to paste back and saves it as JSON. Your data is not touched: the project's
slices are copied into a temporary data folder, which is deleted at the end.

  python tests/measure_annotation_memory.py                       # the example project in the repository (3 slices, 32k cells)
  python tests/measure_annotation_memory.py --project "My project" # a project of your data folder (name or id), copied
  python tests/measure_annotation_memory.py --sample <sample id>  # one sample of your data folder
Options: --runs N (default 3), --markers file.txt (default: the marker list of the latest annotation of these slices),
--no-malloc-restart (macOS: without MallocLargeCache=0, to compare with how 0.2.64 ran), --out file.json.

How to read it: what stays after the first run that Refresh does not give back is the libraries and compiled code
loaded once (numba, igraph...), reused by every later run; after the second run the memory should stay about level.
Memory that grows by about the same amount with every run is what we are looking for."""
import argparse, json, os, platform, shutil, subprocess, sys, tempfile, threading, time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)


def parse():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--project")
    ap.add_argument("--sample")
    ap.add_argument("--runs", type=int, default=3)
    ap.add_argument("--markers")
    ap.add_argument("--no-malloc-restart", action="store_true")
    ap.add_argument("--out")
    ap.add_argument("--child", help=argparse.SUPPRESS)
    return ap.parse_args()


# ---------------- the parent: find the data, copy it, run the measurement in a fresh process ----------------
def latest_markers(src, sample_ids):
    """The marker list of the most recent marker annotation of these samples in the data folder src."""
    best = None
    sess = os.path.join(src, "sessions")
    for sid in os.listdir(sess) if os.path.isdir(sess) else []:
        f = os.path.join(sess, sid, "session.json")
        try:
            m = json.load(open(f, encoding="utf-8"))
        except (OSError, ValueError):
            continue
        sch = m.get("scheme")
        if m.get("sample_id") in sample_ids and m.get("method") == "markers" and isinstance(sch, dict) and sch.get("text"):
            if best is None or m.get("created_at", "") > best[0]:
                best = (m.get("created_at", ""), sch["text"])
    return best[1] if best else None


def parent(a):
    tmp = tempfile.mkdtemp(prefix="stagent_annot_mem_")
    try:
        job = {"runs": a.runs, "mode": "example"}
        if a.project or a.sample:
            from stagent import config  # (the data folder the app uses: $STAGENT_HOME or the one chosen in the app)
            src = str(config.HOME)
            os.makedirs(os.path.join(tmp, "samples"))
            if a.project:
                pdir = os.path.join(src, "projects")
                found = None
                for f in os.listdir(pdir) if os.path.isdir(pdir) else []:
                    if f.endswith(".json"):
                        p = json.load(open(os.path.join(pdir, f), encoding="utf-8"))
                        if a.project in (f[:-5], p.get("name"), p.get("id")):
                            found = (f, p)
                if not found:
                    sys.exit(f"no project {a.project!r} in {pdir}")
                os.makedirs(os.path.join(tmp, "projects"))
                shutil.copy(os.path.join(pdir, found[0]), os.path.join(tmp, "projects", found[0]))
                ids = list(found[1]["samples"])
                job.update(mode="project", project=found[0][:-5])
            else:
                ids = [a.sample]
                job.update(mode="sample", sample=a.sample)
            print(f"copying {len(ids)} slice(s) from {src} into a temporary folder ...", flush=True)
            for s in ids:
                d = os.path.join(src, "samples", s)
                if not os.path.isdir(d):
                    sys.exit(f"no sample {s} in {src}")
                shutil.copytree(d, os.path.join(tmp, "samples", s))
            text = open(a.markers, encoding="utf-8").read() if a.markers else latest_markers(src, set(ids))
            if not text:
                sys.exit("no marker annotation of these slices found: give a marker list with --markers file.txt")
        else:
            ex = os.path.join(REPO, "examples", "cadinu_merfish")
            text = open(a.markers, encoding="utf-8").read() if a.markers else \
                open(os.path.join(ex, "mouse_colon_merfish_markers.txt"), encoding="utf-8").read()
        job["markers_text"] = text
        json.dump(job, open(os.path.join(tmp, "job.json"), "w", encoding="utf-8"))
        env = dict(os.environ, STAGENT_HOME=tmp, STAGENT_SETTINGS_DIR=os.path.join(tmp, "cfg"))
        if a.no_malloc_restart:
            env["STAGENT_NO_MALLOC_RESTART"] = "1"
            env.pop("MallocLargeCache", None)
        cmd = [sys.executable, os.path.abspath(__file__), "--child", tmp] + (["--out", a.out] if a.out else []) + \
              (["--no-malloc-restart"] if a.no_malloc_restart else [])
        sys.exit(subprocess.call(cmd, env=env))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ---------------- the child: the app in this process, measured ----------------
def child(a):
    if not a.no_malloc_restart:
        from stagent.osutil import mac_malloc_restart
        mac_malloc_restart()  # (as the app starts on macOS: with MallocLargeCache=0)
    import gc, logging, warnings
    warnings.filterwarnings("ignore")
    logging.getLogger("httpx").setLevel(logging.WARNING)
    from stagent.osutil import memory_mb
    home = a.child
    job = json.load(open(os.path.join(home, "job.json"), encoding="utf-8"))
    rows, peak = [], {"mb": 0}

    def now():
        m = memory_mb()
        return m["footprint"] if m["footprint"] is not None else m["resident"]

    def sampler():  # the peak of each phase, read every quarter second
        while True:
            v = now() or 0
            peak["mb"] = max(peak["mb"], v)
            time.sleep(0.25)
    threading.Thread(target=sampler, daemon=True).start()

    def note(tag, with_peak=False):
        m = memory_mb()
        r = {"step": tag, "memory_mb": m["footprint"] if m["footprint"] is not None else m["resident"],
             "resident_mb": m["resident"], "reusable_mb": m["reusable"]}
        if with_peak:
            r["peak_mb"] = peak["mb"]
        rows.append(r)
        print(f"  {tag:44s} {r['memory_mb']!s:>7} MB" + (f"   (peak during it {r['peak_mb']} MB)" if with_peak else ""), flush=True)
        peak["mb"] = r["memory_mb"] or 0

    from stagent import importer, projects, jobs, review_app, webapp, __version__
    if job["mode"] == "example":  # the example's MERFISH slice cut in three: a project of three slices
        import numpy as np, h5py
        ex = os.path.join(REPO, "examples", "cadinu_merfish")
        h5 = os.path.join(home, "a.h5ad")
        shutil.copy(os.path.join(ex, "cadinu_merfish_D0_m3a_1_slice_2.h5ad"), h5)
        with h5py.File(h5, "r+") as h:
            x = h["obs"]["x"][:]
            g = h["obs"].create_group("third")
            g.attrs.update({"encoding-type": "categorical", "encoding-version": "0.2.0", "ordered": False})
            g["codes"] = np.digitize(x, np.quantile(x, [1 / 3, 2 / 3])).astype(np.int8)
            g.create_dataset("categories", data=np.array(["a", "b", "c"], dtype=object), dtype=h5py.string_dtype())
        importer.import_project("example", "h5ad", [h5], sections=["a", "b", "c"], section_column="third",
                                progress=lambda *x: None)
        job["project"] = next(f[:-5] for f in os.listdir(projects.PROJECTS) if f.endswith(".json"))
    from starlette.testclient import TestClient
    c = TestClient(webapp.build_app(8897), base_url="http://127.0.0.1:8897")
    logging.disable(logging.INFO)  # (httpx: one line per request otherwise)
    samples = projects.load(job["project"])["samples"] if job.get("project") else [job["sample"]]
    n_cells = 0
    for s in samples:
        try:
            n_cells += int(importer._meta(s).get("n_cells") or 0)
        except Exception:
            pass
    info = {"stagent": __version__, "platform": platform.platform(), "machine": platform.machine(),
            "cpus": os.cpu_count(), "python": platform.python_version(), "MallocLargeCache": os.environ.get("MallocLargeCache"),
            "mode": job["mode"], "slices": len(samples), "cells": n_cells, "runs": job["runs"]}
    print(f"STAnnotator {info['stagent']} on {info['platform']} ({info['machine']}, {info['cpus']} CPUs); "
          f"MallocLargeCache={info['MallocLargeCache']}; {info['slices']} slice(s), {n_cells:,} cells", flush=True)
    time.sleep(1)
    note("app started")

    def wait(jid):
        t0 = time.time()
        while True:
            st = c.get(f"/api/job/{jid}").json()
            if st.get("done"):
                if st.get("error"):
                    raise SystemExit(f"the annotation failed: {st['error']}")
                break
            time.sleep(1)
        r = jobs.RUNS.get(jid)
        while r is not None and r.thread is not None and r.thread.is_alive():
            time.sleep(0.2)
        time.sleep(3)  # (the app hands memory back as the run's thread ends)
        return round(time.time() - t0)

    # what the app's caches still hold (arrays, tables, by module): the rest is libraries, compiled code and the
    # allocator's free memory (numpy arrays are not in gc.get_objects: walked from the modules)
    import numpy as np, scipy.sparse as sp, pandas as pd

    def size(o, seen, depth=0):
        if id(o) in seen or depth > 6:
            return 0
        seen.add(id(o))
        if isinstance(o, np.ndarray):
            return o.nbytes
        if sp.issparse(o):
            return sum(getattr(o, k).nbytes for k in ("data", "indices", "indptr", "row", "col") if hasattr(o, k))
        if isinstance(o, pd.DataFrame):
            return int(o.memory_usage(deep=False).sum())
        if isinstance(o, pd.Series):
            return o.nbytes
        if isinstance(o, dict):
            return sum(size(v, seen, depth + 1) for v in list(o.values()))
        if isinstance(o, (list, tuple, set)):
            return sum(size(v, seen, depth + 1) for v in list(o))
        if hasattr(o, "__dict__") and type(o).__module__.startswith("stagent"):
            return size(vars(o), seen, depth + 1)
        return 0
    def held_now():
        gc.collect()
        seen, held = set(), {}
        for name, mod in list(sys.modules.items()):
            if name.startswith("stagent"):
                for k, v in list(vars(mod).items()):
                    if not isinstance(v, type) and not (callable(v) and not hasattr(v, "values")):
                        n = size(v, seen)
                        if n > 5e6:
                            held[f"{name}.{k}"] = round(n / 2 ** 20)
        return held

    def say_held(tag, held):
        info[f"held_by_the_app_mb_{tag}"] = held
        print(f"  held by the app's caches {tag.replace('_', ' ')}: {sum(held.values())} MB " +
              ", ".join(f"{k} {v} MB" for k, v in held.items()), flush=True)

    for i in range(1, job["runs"] + 1):
        if job.get("project"):
            jid = c.post(f"/api/project/{job['project']}/annotate", json={"markers_text": job["markers_text"]}).json()["job"]
        else:
            jid = c.post("/api/annotate", json={"sample_id": job["sample"], "method": "markers",
                                                "markers_text": job["markers_text"]}).json()["session_id"]
        secs = wait(jid)
        note(f"after annotation {i} ({secs} s)", with_peak=True)
        # the page opens the new annotation of its slice (as the app does when the run ends)
        from stagent import joint
        sid = joint.latest_sessions(job["project"])[samples[0]] if job.get("project") else jid
        c.post("/api/viewer/state", json={"sample": samples[0], "session": sid})
        review_app._session(sid).counts  # (the page reads them: colors by gene, hover)
        time.sleep(1)
        note(f"  its annotation open in the page")
        # the Refine window that opens after annotating: its statistics (a request, not a run)
        rf = c.post(f"/api/s/{sid}/refine/start", json={}).json()
        time.sleep(3)
        note("  after Refine's statistics" + (f" ({rf['error']})" if "error" in rf else ""))
    say_held("before_Refresh", held_now())
    c.post("/api/refresh", json={"sample": samples[0]})
    time.sleep(2)
    note("after Refresh")
    say_held("after_Refresh", held_now())
    mem = [r["memory_mb"] for r in rows if r["step"].startswith("after annotation")]
    if len(mem) >= 3:
        per = (mem[-1] - mem[1]) / (len(mem) - 2)
        info["growth_per_run_after_the_second_mb"] = round(per)
        print(f"  growth per run after the second: {per:+.0f} MB " +
              ("(about level: memory loaded once, reused)" if per < 150 else "(grows with every run: please send this)"))
    out = a.out or os.path.join(os.getcwd(), f"annotation_memory_{platform.system().lower()}_{time.strftime('%Y%m%d-%H%M%S')}.json")
    json.dump({"info": info, "steps": rows}, open(out, "w", encoding="utf-8"), indent=1)
    print(f"saved: {out}")


if __name__ == "__main__":
    args = parse()
    child(args) if args.child else parent(args)
