"""The local registration's middle pass: a piece of tissue (800 x 600 um) moved 40 um as a whole, beyond the fine
windows' search (25 um) and too small for the coarse windows (600 um, mixed with the tissue around it), is read by
the middle pass and its cells put back toward their nuclei (its centre within a few um; the smooth field
brings the cells at its cut edges part of the way); the cells around it stay. The correction keeps it ("mid"),
the notebook's replay moves the cells the same way. Synthetic DAPI (nuclei drawn at the cells' places), the MERFISH
example's cells spread evenly. Runs in a temporary data folder."""
import json, os, shutil, tempfile
import numpy as np
EX = os.path.join(os.path.dirname(__file__), "..", "examples", "cadinu_merfish")
home = tempfile.mkdtemp(prefix="stagent_mid_")
os.environ["STAGENT_HOME"] = home
os.environ["STAGENT_SETTINGS_DIR"] = os.path.join(home, "cfg")
import pandas as pd, tifffile
from stagent import importer, config, regcheck
try:
    importer.import_sample("s1", os.path.join(EX, "cadinu_merfish_D0_m3a_1_slice_2.h5ad"), progress=lambda *a: None)
    cf, mf = config.SAMPLES / "s1" / "cells.parquet", config.SAMPLES / "s1" / "meta.json"
    cells = pd.read_parquet(cf)
    # the cells spread evenly over a square (about 150 per 200 um window): no tissue structure that would fit at zero
    # shift as well as at the true one (crypts, lumen), so the fine windows of the piece read nothing they trust
    side = 200 * np.sqrt(len(cells) / 150)
    rng = np.random.default_rng(0)
    cells["x"], cells["y"] = 150 + rng.uniform(0, side, len(cells)), 150 + rng.uniform(0, side, len(cells))
    x, y = cells.x.to_numpy(), cells.y.to_numpy()
    W, H = int(x.max()) + 150, int(y.max()) + 150   # 1 um per pixel
    img = np.zeros((H, W), np.uint8)
    yy, xx = np.mgrid[-3:4, -3:4]
    disk = xx ** 2 + yy ** 2 <= 9
    vals = np.random.default_rng(1).integers(150, 250, len(x)).astype(np.uint8)
    px, py = np.round(x).astype(int), np.round(y).astype(int)
    for dy, dx in zip(*np.nonzero(disk)):
        img[(py + dy - 3).clip(0, H - 1), (px + dx - 3).clip(0, W - 1)] = vals
    path = os.path.join(home, "dapi.ome.tif")
    with tifffile.TiffWriter(path) as t:
        t.write(img, tile=(256, 256), subifds=3, compression="zlib", metadata={"axes": "YX"})
        for k in (2, 4, 8):
            t.write(img[::k, ::k], tile=(256, 256), subfiletype=1, compression="zlib")
    truth = np.c_[x, y].astype(float)
    # the piece: 800 x 600 um in the middle of the tissue, astride the coarse windows' grid (600 um: none mostly
    # inside it), its cells 40 um off
    x0, y0 = x.min(), y.min()
    gx, gy = x0 + 600 * round((np.median(x) - x0) / 600) - 300, y0 + 600 * round((np.median(y) - y0) / 600) - 300
    PW, PH = 800, 600
    piece = (x >= gx) & (x < gx + PW) & (y >= gy) & (y < gy + PH)
    assert piece.sum() > 1500, piece.sum()
    shift = np.array([-36.0, -18.0])  # (the cells moved; the nuclei sit 40 um the other way)
    cells.loc[piece, "x"] += shift[0]; cells.loc[piece, "y"] += shift[1]
    cells["px"], cells["py"] = cells.x, cells.y
    cells.to_parquet(cf)
    m = json.load(open(mf))
    m.update(he_path=path, image_kind="DAPI", he_um_per_px=1.0, placement_affine=[[1, 0, 0], [0, 1, 0]], registration_by="file")
    json.dump(m, open(mf, "w"))
    w = regcheck.windows("s1")
    print("coarse large shifts:", int(regcheck._large(w)[1].sum()))
    fix = regcheck.correction("s1", w)
    assert fix.get("mid") and fix["mid_windows"], {k: fix.get(k) for k in ("mid_windows", "false_windows")}
    p = cells[["px", "py"]].to_numpy()
    fx = {k: fix[k] for k in regcheck.FIX_KEYS if k in fix}
    q = p + regcheck.displacement(p, fx)
    err = np.hypot(*(q - truth).T)
    before = np.hypot(*(p - truth).T)
    print(f"middle pass: {len(fix['mid_windows'])} windows; piece {before[piece].mean():.1f} -> median {np.median(err[piece]):.1f} um "
          f"(p90 {np.percentile(err[piece], 90):.1f}); elsewhere median {np.median(err[~piece]):.2f}, p99 {np.percentile(err[~piece], 99):.1f}")
    core = piece & (np.abs(x - gx - PW / 2) < 200) & (np.abs(y - gy - PH / 2) < 100)   # (the centre: away from the piece's cut edges)
    print("piece error quartiles", np.round(np.percentile(err[piece], [10, 25, 50, 75, 90]), 1), "centre median", round(float(np.median(err[core])), 1), "p90", round(float(np.percentile(err[core], 90)), 1))
    # (a smooth field: the cells near the piece's cut edges, pulled by the windows around read at zero, come back part of
    # the way; its centre all the way but for what the fine windows straddling the cut read)
    assert np.median(err[piece]) < 10 and np.median(err[core]) < 6 and np.median(err[~piece]) < 1.5, \
        (np.median(err[piece]), np.median(err[core]), np.median(err[~piece]))
    # the check reports it as a large shift (the local registration offered), the notebook replays the same moves
    from stagent import session as sess
    s = sess.Session(sess.placeholder("s1") or sess.Session.create("s1", "none", method="none").id)
    info = regcheck.summary(s)
    assert info["large_shift"] and info["correction"]["middle_pass_windows"] and any(x.get("middle_pass") for x in info["areas"]), info["areas"][:3]
    from stagent import notebook
    src = open(notebook.__file__, encoding="utf-8").read()
    i0 = src.index("def field(p, C, S, sig")
    i1 = src.index("pxy = xy @ A_IMPORT")
    code = src[i0:i1].replace("{{", "{").replace("}}", "}")  # (the notebook's code cell is an f-string)
    ns = {"np": np}
    exec(code, ns)
    q2 = p + ns["displacement"](p, json.loads(json.dumps(fx)))
    assert np.abs(q2 - q).max() < 1e-6, np.abs(q2 - q).max()
    importer.apply_registration_fix("s1", fx)
    after = regcheck.windows("s1")
    a, *_, noise, D = regcheck._analyse(after)
    print("after the correction: windows off", int(((np.hypot(*D.T) >= regcheck.OFF_UM) & ~noise).sum()), "of", int((~noise).sum()))
    # Align again, then Undo: the corrected placement back as it was, every cell where the correction put it (a tester:
    # Undo placed the cells by the earlier affine only, 2 -> 11 um, still called "+ local correction")
    m = json.load(open(mf))
    m["registration_local"] = {"key": regcheck._key("s1", importer.image_of("s1")), "time": "2026-11-30 10:00"}
    json.dump(m, open(mf, "w"))
    done = pd.read_parquet(cf)
    keep = {k: m.get(k) for k in ("registration_by", "registration_fixes", "placement_affine", "placement_affine_import")}
    importer.place_cells("s1", [[1.01, 0, 3], [0, 1.01, -2]], path, "DAPI", by="auto", progress=lambda *a: None)
    assert "px_import" not in pd.read_parquet(cf) and not json.load(open(mf)).get("registration_fixes")
    kf = config.SAMPLES / "s1" / importer.PREVIOUS_CELLS   # (a cell a filter brought back since: not kept, replayed)
    k = pd.read_parquet(kf); gone = k.cell_id.iloc[:50].astype(str).tolist(); k.iloc[50:].to_parquet(kf)
    importer.undo_placement("s1")
    back, m2 = pd.read_parquet(cf), json.load(open(mf))
    assert {k: m2.get(k) for k in keep} == keep, {k: (m2.get(k), keep[k]) for k in keep if m2.get(k) != keep[k]}
    assert m2["registration_local"]["key"] == regcheck._key("s1", importer.image_of("s1")) and not kf.exists()
    assert (back.cell_id == done.cell_id).all()
    d = np.hypot(back.px - done.px, back.py - done.py).to_numpy()
    rep = back.cell_id.astype(str).isin(gone).to_numpy()
    assert d[~rep].max() == 0 and d[rep].max() < 1e-6, (d[~rep].max(), d[rep].max())
    assert np.array_equal(back.px_import.to_numpy(), done.px_import.to_numpy())
    print(f"Align again then Undo: the local registration back ({(~rep).sum():,} cells as kept, {rep.sum()} replayed)")
    print("ok")
finally:
    shutil.rmtree(home, ignore_errors=True)
