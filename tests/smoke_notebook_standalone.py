"""The exported analysis notebook runs without this app: its code cells, run with the package `stagent` made
unimportable (as on a computer without STAnnotator), replay the annotation and give the same labels. 0.2.66's first
notebooks failed there: carried modules imported stagent.jobs, which only an installed app has. Leiden runs in this
process there (worker processes cannot import the notebook's own package: they failed, then it ran here). Runs in a temporary
data folder (the example sample)."""
import json, os, shutil, subprocess, sys, tempfile
EX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", "cadinu_merfish")
home = tempfile.mkdtemp(prefix="stagent_nbalone_")
os.environ["STAGENT_HOME"] = home
os.environ["STAGENT_SETTINGS_DIR"] = os.path.join(home, "cfg")
from stagent import importer, notebook
from stagent.session import Session
try:
    importer.import_sample("s1", os.path.join(EX, "cadinu_merfish_D0_m3a_1_slice_2.h5ad"), progress=lambda *a: None)
    s = Session.create("s1", "none", method="markers",
                       markers_text=open(os.path.join(EX, "mouse_colon_merfish_markers.txt")).read())
    s.base(progress=lambda *a: None)
    s.result()
    nb = json.load(open(notebook.build(s, None), encoding="utf-8"))
    run = os.path.join(home, "elsewhere")  # (a folder of its own: nothing of the app's next to it)
    os.makedirs(run)
    code = ['import sys; sys.modules["stagent"] = None   # no STAnnotator on this computer',
            'import matplotlib; matplotlib.use("Agg")', "display = print"]
    for c in nb["cells"]:
        if c["cell_type"] == "code":  # (%pip lines left out: the packages are here)
            code.append("\n".join(l for l in "".join(c["source"]).splitlines() if not l.lstrip().startswith(("%", "!"))))
            if "SOURCES = json.loads" in code[-1]:  # (Leiden as on a large sample: worker processes cannot import the
                code.append("sa.markers.LEIDEN_PARALLEL_MIN = 0")  # notebook's sa package, so it must not try them)
    with open(os.path.join(run, "nb.py"), "w", encoding="utf-8") as f:
        f.write("\n\n".join(code))
    env = {k: v for k, v in os.environ.items() if k not in ("STAGENT_HOME", "STAGENT_SETTINGS_DIR", "PYTHONPATH")}
    # (run as Jupyter runs cells: no main script file, so worker processes would be allowed)
    r = subprocess.run([sys.executable, "-c", "exec(compile(open('nb.py', encoding='utf-8').read(), 'nb.py', 'exec'))"],
                       cwd=run, env=env, capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, (r.stdout[-2000:], r.stderr[-3000:])
    assert "labels identical to the original" in r.stdout, r.stdout[-2000:]
    assert "worker processes failed" not in r.stdout + r.stderr, "the notebook tried Leiden worker processes"
    print("the notebook runs without the app (stagent unimportable) and gives the same labels")
    print("ok")
finally:
    shutil.rmtree(home, ignore_errors=True)
