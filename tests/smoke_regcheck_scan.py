"""The registration check's windows read a row of windows at once, in several threads (each its own file handle):
the same offsets as one window at a time with the shared image. Slide.read_row gives the same pixels as read() for
an RGB (H&E) and a 16-bit fluorescence image, edges included. Synthetic pyramidal images; runs in a temporary folder."""
import os, shutil, tempfile
import numpy as np, tifffile
from stagent import regcheck, render

d = tempfile.mkdtemp(prefix="stagent_scan_")
try:
    rng = np.random.default_rng(0)
    # an H&E-like image: pale background, dark round nuclei; the cells sit 3 um off them
    H, W = 2600, 3400
    img = np.full((H, W, 3), 235, np.uint8)
    yy, xx = rng.uniform(20, H - 20, 9000), rng.uniform(20, W - 20, 9000)
    for y, x in zip(yy.astype(int), xx.astype(int)):
        img[y - 3:y + 4, x - 3:x + 4] = (70, 40, 120)
    f = os.path.join(d, "he.tif")
    with tifffile.TiffWriter(f, bigtiff=True) as t:
        t.write(img, tile=(256, 256), subifds=2, photometric="rgb", compression="zlib")
        t.write(img[::2, ::2], tile=(256, 256), subfiletype=1, photometric="rgb", compression="zlib")
        t.write(img[::4, ::4], tile=(256, 256), subfiletype=1, photometric="rgb", compression="zlib")
    sl = render.Slide(f)
    px, py = xx + 3, yy - 2   # (image pixels; 1 um per pixel below)
    for coarse, win_um in ((False, regcheck.WINDOW_UM), (True, regcheck.COARSE_WINDOW_UM)):
        grid = {"origin_px": [float(px.min()), float(py.min())], "tile_px": win_um, "um_per_px": 1.0,
                "nx": int((px.max() - px.min()) // win_um) + 1}
        new = regcheck._scan(sl, "H&E", px, py, grid, coarse=coarse)
        # the windows one at a time, as before (the same steps through the shared image)
        (x0, y0), tile, nx = grid["origin_px"], grid["tile_px"], grid["nx"]
        step = regcheck.COARSE_STEP_UM if coarse else 1
        Wn, R = int(win_um / step), int((regcheck.COARSE_SEARCH_UM if coarse else regcheck.SEARCH_UM) / step)
        least = regcheck.MIN_CELLS * (regcheck.COARSE_WINDOW_UM / regcheck.WINDOW_UM) ** 2 / 4 if coarse else regcheck.MIN_CELLS
        tj, ti = ((px - x0) // tile).astype(int), ((py - y0) // tile).astype(int)
        old = []
        for k in sorted(set((ti * nx + tj).tolist()), key=lambda k: list(dict.fromkeys((ti * nx + tj).tolist())).index(k)):
            rows = np.where(ti * nx + tj == k)[0]
            i, j = divmod(int(k), nx)
            cx, cy = x0 + (j + 0.5) * tile, y0 + (i + 0.5) * tile
            if len(rows) < least or cx - tile / 2 < 0 or cy - tile / 2 < 0 or cx + tile / 2 > sl.W0 or cy + tile / 2 > sl.H0:
                continue
            w = regcheck.xcorr(sl, "H&E", cx, cy, tile / 2, Wn, R, px[rows], py[rows])
            dy, dx = np.unravel_index(np.argmax(w), w.shape)
            old.append([i, j, int(dx - R) * step, int(dy - R) * step, round(float(w.max()), 3)])
        assert len(new) == len(old) > 3, (len(new), len(old))
        assert sorted([r[0], r[1], r[4], r[5], r[6]] for r in new) == sorted(old), "offsets differ"
        print(f"{'coarse' if coarse else 'fine'} pass: {len(new)} windows, the same offsets as one window at a time")
    # read_row == read: RGB and a 16-bit fluorescence image, a window past the edge
    g = (rng.random((1500, 2100)) * 4000).astype(np.uint16)
    f2 = os.path.join(d, "dapi.tif")
    with tifffile.TiffWriter(f2, bigtiff=True) as t:
        t.write(g, tile=(256, 256), subifds=1, compression="zlib", metadata={"axes": "YX"})
        t.write(g[::2, ::2], tile=(256, 256), subfiletype=1, compression="zlib")
    for s in (sl, render.Slide(f2)):
        tw = s.twin()
        for side, out in ((290.0, 200), (611.0, 300)):
            boxes = [(x, 400.3, x + side, 400.3 + side) for x in np.arange(3.7, s.W0 - side, side)] + \
                    [(s.W0 - side / 2, 400.3, s.W0 + side / 2, 400.3 + side)]
            a = [np.asarray(s.read(*b, out, out)) for b in boxes]
            b = [np.asarray(x) for x in tw.read_row(boxes, out, out)]
            assert all(np.array_equal(p, q) for p, q in zip(a, b)), (s.rgb, side)
        tw.close()
    print("Slide.read_row: the same pixels as read() (RGB and 16-bit fluorescence, edges included)")
    print("ok")
finally:
    shutil.rmtree(d, ignore_errors=True)
