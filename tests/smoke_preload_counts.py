"""The annotation the page shows gets its counts read in the background (webapp._preload_shown), with the tops of
the genes' color scales of its project's slices: the first gene colors at once. Showing another annotation lets the
counts of the one before go (when no run is going) and reads its own. Coloring by a gene then reads no counts file.
Runs in a temporary data folder (a project of three slices)."""
import json, os, shutil, tempfile, time
import numpy as np
EX = os.path.join(os.path.dirname(__file__), "..", "examples", "cadinu_merfish")
home = tempfile.mkdtemp(prefix="stagent_preload_")
os.environ["STAGENT_HOME"] = home
os.environ["STAGENT_SETTINGS_DIR"] = os.path.join(home, "cfg")
import h5py
from stagent import importer, joint, projects, config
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
    pid = projects.project_of(next(iter(latest)))
    ids = projects.load(pid)["samples"]
    for x in ids:  # (none computed yet: the preload computes them)
        (config.SAMPLES / x / "gene_tops.json").unlink(missing_ok=True)
    from starlette.testclient import TestClient
    from stagent import webapp, review_app, session as sess
    c = TestClient(webapp.build_app(8799), base_url="http://127.0.0.1:8799")
    sa, sb = latest[ids[0]], latest[ids[1]]

    def show(sample, sid):
        c.post("/api/viewer/state", json={"sample": sample, "session": sid})
        for _ in range(200):  # (the preload runs in the background)
            time.sleep(0.05)
            if not webapp._preload_lock.locked() and review_app._sessions.get(sid) is not None and \
                    review_app._sessions[sid]._counts is not None:
                break
        while webapp._preload_lock.locked():
            time.sleep(0.05)

    show(ids[0], sa)
    a = review_app._session(sa)
    assert a._counts is not None, "the counts of the annotation shown were not read"
    assert all((config.SAMPLES / x / "gene_tops.json").exists() for x in ids), "the scales' tops were not computed"
    print("shown: its counts read in the background, the scales' tops of the 3 slices computed")
    # another annotation shown: the one before lets its counts go, its own are read
    show(ids[1], sb)
    b = review_app._session(sb)
    assert b._counts is not None and a._counts is None, (b._counts is not None, a._counts is not None)
    print("another shown: its counts read, those of the one before let go")
    # a new version of the annotation shown (a correction, a Refine round) reports the same annotation: nothing let go
    a.counts  # (another annotation holding counts, e.g. the agent's)
    c.post("/api/viewer/state", json={"sample": ids[1], "session": sb, "version": 2})
    time.sleep(0.5)
    while webapp._preload_lock.locked():
        time.sleep(0.05)
    assert a._counts is not None and b._counts is not None, "a new version of the same annotation let counts go"
    print("a new version of the annotation shown: nothing let go, nothing read")
    # a slice above GENE_TOPS_ONE_PASS: its scale tops not computed in the background (its whole counts not read)
    (config.SAMPLES / ids[2] / "gene_tops.json").unlink()
    old = webapp.GENE_TOPS_ONE_PASS
    webapp.GENE_TOPS_ONE_PASS = 1000
    try:
        webapp._gene_tops.clear()
        show(ids[0], sa)
        assert not (config.SAMPLES / ids[2] / "gene_tops.json").exists(), "a large slice's tops computed in the background"
    finally:
        webapp.GENE_TOPS_ONE_PASS = old
    show(ids[1], sb)
    print("a large slice of the project: not read in the background")
    # coloring by a gene reads no counts file now
    reads = []
    orig = sess.sp.load_npz
    sess.sp.load_npz = lambda *x, **k: (reads.append(x), orig(*x, **k))[1]
    try:
        for gname in b.panel[:3]:
            r = c.get(f"/api/s/{sb}/colors.bin", params={"version": 1, "mode": f"gene:{gname}"})
            assert r.status_code == 200, r.text
    finally:
        sess.sp.load_npz = orig
    assert not reads, f"coloring by a gene read {len(reads)} counts file(s)"
    print("coloring by 3 genes read no counts file")
    print("ok")
finally:
    shutil.rmtree(home, ignore_errors=True)
