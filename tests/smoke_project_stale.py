"""A project listing a slice whose sample folder is gone (a report of 0.2.64: Delete all left the project files, the
next import of the same folder joined the old project and its removed slice; the analyses of all slices then failed
with "unknown sample"). Readers skip such a slice, writers keep the stored list (a slice being replaced has no folder
for a moment), and Delete all removes the projects too."""
import json, os, shutil, tempfile
home = tempfile.mkdtemp()
os.environ["STAGENT_HOME"] = home; os.environ["STAGENT_SETTINGS_DIR"] = home + "/cfg"; os.environ["STAGENT_DESKTOP"] = "1"
import pandas as pd
from stagent import config, projects, joint, analysis, session

for sid in ("p_old", "p_a", "p_b"):
    (config.SAMPLES / sid).mkdir(parents=True)
    json.dump({"sample_id": sid, "n_cells": 10}, open(config.SAMPLES / sid / "meta.json", "w"))
projects.save("p", "p", [("p_old", "old", {}), ("p_a", "a", {}), ("p_b", "b", {})])
shutil.rmtree(config.SAMPLES / "p_old")  # its folder gone, the project file still lists it

assert projects.load("p")["samples"] == ["p_a", "p_b"]
assert projects.load("p", raw=True)["samples"] == ["p_old", "p_a", "p_b"]
assert [x["sample_id"] for x in projects.groupings("p")["slices"]] == ["p_a", "p_b"]

# the writers keep the stored list (and its order)
projects.rename("p_a", "a2")
projects.set_groupings("p", {"condition": {"p_a": "UC", "p_b": "ctrl"}})
projects.set_region_groups("p_a", {"zone": {"mucosa_1": "mucosa"}})
projects.rename_projects({"p": "Project P"})
assert projects.load("p", raw=True)["samples"] == ["p_old", "p_a", "p_b"]

# the analyses of all slices: the gone slice is neither in the annotations nor read for its name
fake = pd.DataFrame({"session_id": ["s_a", "s_b"], "sample_id": ["p_a", "p_b"], "method": ["markers", "markers"],
                     "created_at": ["1", "2"]})
session.list_sessions = lambda *a, **k: fake
assert joint.latest_sessions("p") == {"p_a": "s_a", "p_b": "s_b"}


class Reached(Exception):
    pass


def get(sid):
    raise Reached(sid)


try:
    analysis.cells(pid="p", get_session=get)
    raise SystemExit("cells did not ask for the annotations")
except Reached:
    pass  # (0.2.64: FileNotFoundError on the gone slice's meta.json)
fake = fake.iloc[:1]  # p_b not annotated: refused by its name, not by the gone slice
try:
    analysis.cells(pid="p", get_session=get)
    raise SystemExit("accepted a slice without annotation")
except ValueError as e:
    assert "p_b" in str(e) and "p_old" not in str(e), e

# removing a slice and putting it back keeps its place in the stored list
from stagent import samplestore
info = samplestore.remove("p_a")
assert projects.load("p", raw=True)["samples"] == ["p_old", "p_b"]
samplestore.restore(info)
assert projects.load("p", raw=True)["samples"] == ["p_old", "p_a", "p_b"]

# Delete all removes the projects: importing the same folder again starts a new project
from starlette.testclient import TestClient
from stagent import webapp
c = TestClient(webapp.build_app(8799), base_url="http://127.0.0.1:8799")
(projects.PROJECTS / "p").mkdir(exist_ok=True)  # joint results
r = c.post("/api/samples/clear").json()
assert r["deleted_samples"] == 2, r
assert not projects.PROJECTS.exists() or not any(projects.PROJECTS.iterdir()), list(projects.PROJECTS.iterdir())
(config.SAMPLES / "p_a").mkdir(parents=True)
json.dump({"sample_id": "p_a", "n_cells": 10}, open(config.SAMPLES / "p_a" / "meta.json", "w"))
projects.save("p", "p", [("p_a", "a", {})])
assert projects.load("p", raw=True)["samples"] == ["p_a"]
# nothing left at all: a project file alone is still deleted
shutil.rmtree(config.SAMPLES / "p_a")
assert c.post("/api/samples/clear").status_code == 200 and not any(projects.PROJECTS.iterdir())
print("ok")
