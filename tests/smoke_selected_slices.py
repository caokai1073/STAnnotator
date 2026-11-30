"""Selected slices (Compare, Signal, Trajectory → Cells): some of a project's slices pooled as All slices are. The
options, a DE comparison, the communication analysis and a spatial trajectory on two of three slices use only their
cells, and their results name the slices; the request kept as the Last result holds them; Ask Claude passes them as
the scope; the agent's tools take a list of slices as the scope; a slice outside the project is refused.
Runs in a temporary data folder."""
import json, os, shutil, tempfile, time
import numpy as np
EX = os.path.join(os.path.dirname(__file__), "..", "examples", "cadinu_merfish")
home = tempfile.mkdtemp(prefix="stagent_slices_")
os.environ["STAGENT_HOME"] = home
os.environ["STAGENT_SETTINGS_DIR"] = os.path.join(home, "cfg")
import h5py
from stagent import importer, joint, projects, config
try:
    h5 = os.path.join(home, "a.h5ad")
    shutil.copy(os.path.join(EX, "cadinu_merfish_D0_m3a_1_slice_2.h5ad"), h5)
    with h5py.File(h5, "r+") as h:  # three slices: thirds of the tissue
        x = h["obs"]["x"][:]
        g = h["obs"].create_group("third")
        g.attrs.update({"encoding-type": "categorical", "encoding-version": "0.2.0", "ordered": False})
        g["codes"] = np.digitize(x, np.quantile(x, [1 / 3, 2 / 3])).astype(np.int8)
        g.create_dataset("categories", data=np.array(["a", "b", "c"], dtype=object), dtype=h5py.string_dtype())
    importer.import_project("demo", "h5ad", [h5], sections=["a", "b", "c"], section_column="third", progress=lambda *a: None)
    joint.annotate("demo", open(os.path.join(EX, "mouse_colon_merfish_markers.txt")).read())
    latest = joint.latest_sessions("demo")
    from starlette.testclient import TestClient
    from stagent import webapp
    from stagent.session import Session
    c = TestClient(webapp.build_app(8799), base_url="http://127.0.0.1:8799")
    pid = projects.project_of(next(iter(latest)))
    ids = projects.load(pid)["samples"]
    two = ids[:2]
    n = {x: len(Session(latest[x]).cells) for x in ids}
    sid = latest[ids[0]]
    body = {"session": sid, "scope": "project", "slices": two}

    def run(url, req):
        j = c.post(url, json={**body, **req}).json()
        assert "job" in j, (url, j)
        for _ in range(900):
            st = c.get(f"/api/job/{j['job']}").json()
            if st.get("done"):
                assert not st.get("error"), st["error"]
                return st["result"]
            time.sleep(0.2)
        raise AssertionError("the run did not end")
    o = c.post("/api/analysis/options", json=body).json()
    assert o["n_slices"] == 2 and o["n_cells"] == n[two[0]] + n[two[1]], (o["n_slices"], o["n_cells"], n)
    assert set(o["groupings"]["slice"]) == {"a", "b"}, o["groupings"]["slice"]
    oa = c.post("/api/analysis/options", json={**body, "slices": None}).json()
    assert oa["n_slices"] == 3 and oa["n_cells"] == sum(n.values()), oa["n_cells"]
    r = run("/api/analysis/run", {"kind": "de", "by": "slice", "group": "a", "reference": "rest"})
    assert r["slices"] == ["a", "b"] and r["slice_ids"] == two, r.get("slices")
    kept = c.get(f"/api/s/{sid}/results").json()["de"]
    assert kept["request"]["slices"] == two and kept["request"]["scope"] == "project", kept["request"]
    rc = run("/api/communication/run", {"kind": "run", "by": "cell type"})
    assert rc["slices"] == ["a", "b"], rc.get("slices")
    types = list(Session(sid).types)
    rt = run("/api/trajectory/run", {"method": "spatial", "by": "cell type", "start": {"by": "cell type", "values": [types[0]]}})
    assert rt["slices"] == ["a", "b"], rt.get("slices")
    print(f"options, DE, communication, trajectory on slices a and b: {o['n_cells']} of {sum(n.values())} cells")
    # Ask Claude: the slices as the scope of the agent's tool
    a = c.post("/api/claude/analysis", json={"session": sid, "request": kept["request"]}).json()
    assert json.dumps(two) in a["message"], a["message"][:300]
    # the agent's tools: a list of slices (names or sample ids) as the scope; another name is refused
    from stagent import mcp_server
    mcp_server._active["session"] = Session(sid)
    g2 = json.loads(mcp_server.analysis_groupings(scope=["a", "b"]))
    assert g2["n_cells"] == o["n_cells"] and set(g2["groupings"]["slice"]) == {"a", "b"}, g2["n_cells"]
    g3 = json.loads(mcp_server.analysis_groupings(scope=[ids[2]]))
    assert g3["n_cells"] == n[ids[2]], g3["n_cells"]
    try:
        mcp_server.analysis_groupings(scope=["a", "zz"])
        raise AssertionError("an unknown slice was accepted")
    except ValueError as e:
        assert "zz" in str(e), e
    json.loads(mcp_server.de_genes(by="slice", group="a", scope=["a", "b"]))
    kept2 = c.get(f"/api/s/{sid}/results").json()["de"]
    assert kept2["request"]["scope"] == "project" and kept2["request"]["slices"] == two and kept2["result"]["slices"] == ["a", "b"], kept2["request"]
    # the agent's trajectory on some slices is pooled (the notebook replays it so, not on one slice)
    json.loads(mcp_server.trajectory(method="spatial", start={"by": "cell type", "values": [types[0]]}, scope=["a", "b"]))
    tj = json.load(open(Session(sid).dir / "trajectory" / "spatial.json"))
    assert tj["pooled"] is True, tj.get("pooled")
    print("agent tools: slices as the scope; kept as the page's Last result; a trajectory on them is pooled")
    print("ok")
finally:
    shutil.rmtree(home, ignore_errors=True)
