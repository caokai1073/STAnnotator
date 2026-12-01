"""After an analysis run the app gives its memory back, as Refresh did: the cached cell tables keep their labels but
let their matrices go (X, E), the annotations they hold that are not open let their counts go (webapp._slim_caches,
a jobs idle hook). A dot plot then reads only its genes (Cells.cols: the same values as X's columns, to the bit);
another run makes X again. Runs in a temporary data folder (a project of three slices)."""
import json, os, shutil, tempfile, time
from stagent.osutil import mac_malloc_restart
mac_malloc_restart()  # (macOS: run as the app runs, with MallocLargeCache=0, else freed memory stays in the process)
import numpy as np, scipy.sparse as sp
EX = os.path.join(os.path.dirname(__file__), "..", "examples", "cadinu_merfish")
home = tempfile.mkdtemp(prefix="stagent_slim_")
os.environ["STAGENT_HOME"] = home
os.environ["STAGENT_SETTINGS_DIR"] = os.path.join(home, "cfg")
import h5py
from stagent import importer, joint, projects, config, model


def rss():  # (the app's memory as the system counts it: macOS's footprint, Activity Monitor's Memory; Linux's RSS)
    from stagent.osutil import memory_mb
    m = memory_mb()
    return m["footprint"] if m["reusable"] is None else f"{m['footprint']} (resident {m['resident']}, of it reusable {m['reusable']})"


try:
    h5 = os.path.join(home, "a.h5ad")
    shutil.copy(os.path.join(EX, "cadinu_merfish_D0_m3a_1_slice_2.h5ad"), h5)
    with h5py.File(h5, "r+") as h:
        x = h["obs"]["x"][:]
        g = h["obs"].create_group("third")
        g.attrs.update({"encoding-type": "categorical", "encoding-version": "0.2.0", "ordered": False})
        g["codes"] = np.digitize(x, np.quantile(x, [1 / 3, 2 / 3])).astype(np.int8)
        g.create_dataset("categories", data=np.array(["a", "b", "c"], dtype=object), dtype=h5py.string_dtype())
    importer.import_project("demo", "h5ad", [h5], sections=["a", "b", "c"], section_column="third", progress=lambda *a: None)
    joint.annotate("demo", open(os.path.join(EX, "mouse_colon_merfish_markers.txt")).read())
    latest = joint.latest_sessions("demo")
    from starlette.testclient import TestClient
    from stagent import webapp, review_app
    c = TestClient(webapp.build_app(8799), base_url="http://127.0.0.1:8799")
    pid = projects.project_of(next(iter(latest)))
    sid = latest[projects.load(pid)["samples"][0]]
    body = {"session": sid, "scope": "project"}

    def run(req):
        j = c.post("/api/analysis/run", json={**body, **req}).json()
        for _ in range(900):
            st = c.get(f"/api/job/{j['job']}").json()
            if st.get("done"):
                assert not st.get("error"), st["error"]
                break
            time.sleep(0.2)
        for _ in range(50):  # (the idle hook runs as the run's thread ends, just after done)
            if all(t._X is None for t in webapp._cell_tables.values()):
                break
            time.sleep(0.1)
        return st["result"]
    review_app._sessions.clear(); review_app._session(sid)
    c.post("/api/viewer/state", json={"sample": projects.load(pid)["samples"][0], "session": sid})  # (the page's)
    config.release_memory(); r0 = rss()
    run({"kind": "de", "by": "cell type", "group": "__all__"})
    tables = list(webapp._cell_tables.values())
    assert tables and all(t._X is None and t._E is None for t in tables), [(t._X is None, t._E is None) for t in tables]
    others = [s for t in tables for s in t.sessions if s.id != sid]
    assert len(others) == 2 and all(s._counts is None for s in others), "annotations not open kept their counts"
    assert review_app._session(sid)._counts is not None, "the open annotation lost its counts"
    print(f"after a DE run of all slices: memory {r0} -> {rss()} MB; the cell table holds no matrix, "
          f"{len(others)} annotation(s) not open hold no counts")
    # Refine's statistics (a request, not a run): the marker step's results and the detection columns it read go
    # when it ends, from the open annotation too (saved in files); the counts it shows stay
    rf = c.post(f"/api/s/{sid}/refine/start", json={}).json()
    assert "round" in rf, rf
    so = review_app._session(sid)
    for _ in range(50):
        if not any(k in so.__dict__ for k in ("_mres", "_det_cols")):
            break
        time.sleep(0.1)
    assert not any(k in so.__dict__ for k in ("_mres", "_det_cols", "_det_X")), [k for k in ("_mres", "_det_cols", "_det_X") if k in so.__dict__]
    assert so._counts is not None
    print(f"after Refine's statistics: memory {rss()} MB; the marker step's results and detection columns let go")
    # the dot plot: only its genes, the same values as X's columns
    t = tables[0]
    idx = list(range(0, len(t.genes), max(1, len(t.genes) // 40)))[:40]
    part = t.cols(idx)
    full = model.lognorm(sp.vstack([s.counts for s in t.sessions]).tocsr()).tocsr()[:, idx]
    assert (part != full).nnz == 0 and part.dtype == full.dtype, "cols differs from X's columns"
    d = c.post("/api/analysis/dots", json={**body, "by": "cell type", "genes": [t.genes[i] for i in idx[:6]]}).json()
    assert "error" not in d, d
    assert t._X is None, "the dot plot made the whole X"
    # another run makes X again and ends slim
    r = run({"kind": "markers", "by": "cell type"})
    assert r["groups"] and all(x._X is None for x in webapp._cell_tables.values())
    print("dot plot from the genes' columns (same values to the bit); a second run works and ends slim")
    print("ok")
finally:
    shutil.rmtree(home, ignore_errors=True)
