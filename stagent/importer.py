"""Import one sample (tissue section) into the data folder, from either source:

  h5ad    stagent import --name 147328 --h5ad a.h5ad [b.h5ad ...] --he slide.ome.tif --registration reg.csv
                               [--section-column donor_id --section 147328] [--region-column histopathology]
  Xenium  stagent import-xenium --name ln1 --xenium /path/to/output-XETG... [--he he.ome.tif --registration
                               he_imagealignment.csv]   (or --xenium cells.parquet cell_feature_matrix.h5 ...)
  CosMx / MERSCOPE (MERFISH): the flat files of a slide or region (import_flat, below; no instrument image).

h5ad: AnnData files with raw counts (layer "counts", X, or raw.X when X is normalized) and cell coordinates in micrometers (obs
  x_centroid/y_centroid, x/y, or obsm["spatial"]). Several files (e.g. one per lineage) are merged; cell type
  annotations in them are ignored. An R file (.rds, .rda / .RData) with a Seurat or SpatialExperiment object is read
  without R (rds.py) and stands in for an h5ad: it is converted once into converted/ of the data folder.
Xenium: the output folder of the Xenium instrument / Xenium Ranger, or only the files read from it (xenium_sources):
  cells.parquet or cells.csv.gz, and cell_feature_matrix.h5 or cell_feature_matrix/ (only "Gene Expression" features
  are kept); optional experiment.xenium (pixel size) and morphology_focus/ch0000_dapi.ome.tif (DAPI image). The background image is
  the H&E when given (with its Xenium Explorer alignment file), otherwise the DAPI morphology image of the folder,
  otherwise none.
H&E: pyramidal TIFF / OME-TIFF.
registration: either an affine CSV with columns a11,a12,a21,a22,tx,ty mapping cell (x, y) in um to H&E level-0 pixels
  (px = a11*x + a12*y + tx, py = a21*x + a22*y + ty; with several rows, the row whose other columns contain the
  section value is used), or a Xenium Explorer alignment matrix (3x3 CSV mapping H&E pixels to Xenium morphology
  pixels of --xenium-px-um), or the cell positions the app exports (Export > Cell positions: cell_id, x_um, y_um, px,
  py): every cell of the file goes where it was, local corrections and moved pieces included (the affine that fits
  them best places the cells it does not list).
Output: $STAGENT_HOME/samples/<name>/ with cells.parquet, counts.npz, genes.txt and meta.json.

The cells, the image and the registration can come one at a time: a sample needs only its cells; set_image and
set_registration add the others later (in any order), and place_cells puts the cells on the image with an affine
found otherwise (e.g. by align.py). Until an image is registered the cells are shown on a blank background (or the
Xenium DAPI image) and the image waits in meta["image_pending"]. Moving the cells to a new placement moves the
outlines drawn on the old one with them (regions, proposed areas).
"""
import hashlib, json, os, re, shutil, time
from pathlib import Path
import h5py, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial import cKDTree
from . import config, csrutil, osutil, stereoseq, visium
from .osutil import dump_json

COORD_COLUMNS = [("x_centroid", "y_centroid"), ("x", "y"), ("center_x", "center_y"), ("x_location", "y_location")]
DEPTH_MARKERS, DEPTH_MIN_COUNTS, DEPTH_MIN_FRAC, DEPTH_K, DEPTH_CORE = ("EPCAM", "KRT8"), 3, 0.05, 30, 0.3
BLANK = np.array([[2.0, 0, 0], [0, 2.0, 0]])  # placement without an image: 0.5 um per pixel of a blank background
MIN_INSIDE = 0.9  # share of cells that must fall inside the image for a registration to be accepted


# ---------------- R files (Seurat, SpatialExperiment) as h5ad ----------------
R_SUFFIXES = (".rds", ".rda", ".rdata")


def as_h5ad(path, progress=None):
    """An R file as an h5ad in the data folder's converted/ (made once per version of the file, older conversions of
    the same file removed); any other path unchanged."""
    p = Path(path).expanduser()
    if p.suffix.lower() not in R_SUFFIXES:
        return str(path)
    stat = p.stat()
    who = hashlib.sha1(str(p.resolve()).encode()).hexdigest()[:8]
    ver = hashlib.sha1(f"{stat.st_mtime_ns}|{stat.st_size}".encode()).hexdigest()[:8]
    d = config.HOME / "converted"
    out = d / f"{re.sub(r'[^A-Za-z0-9_.-]+', '_', p.stem)}_{who}_{ver}.h5ad"
    with _CONVERTING:  # the Import dialog's check and the import itself may convert the same file at once
        if out.exists():
            return str(out)
        from . import rds
        (progress or (lambda m: None))(f"reading the R file {p.name}")
        tab = rds.table(p)
        d.mkdir(parents=True, exist_ok=True)
        for old in d.glob(f"*_{who}_*.h5ad"):
            try:
                old.unlink()
            except OSError:  # (Windows: open elsewhere)
                pass
        tmp = out.with_name(f"{out.stem}.{os.getpid()}.part")
        write_h5ad(tmp, tab["cell_id"], tab["genes"], tab["X"], tab["obs"], tab["xy"])
        os.replace(tmp, out)
    return str(out)


_CONVERTING = __import__("threading").Lock()


def _write_column(g, name, values):
    v = pd.Series(values)
    if pd.api.types.is_bool_dtype(v) or pd.api.types.is_numeric_dtype(v):
        g.create_dataset(name, data=v.to_numpy(dtype=bool if pd.api.types.is_bool_dtype(v) else None))
        g[name].attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})
        return
    v = v.astype(object).where(v.notna(), None)
    cats = sorted({str(x) for x in v if x is not None})
    pos = {c: i for i, c in enumerate(cats)}
    c = g.create_group(name)
    c.attrs.update({"encoding-type": "categorical", "encoding-version": "0.2.0", "ordered": False})
    c.create_dataset("codes", data=np.array([pos[str(x)] if x is not None else -1 for x in v], np.int32))
    c.create_dataset("categories", data=np.array(cats, dtype=object), dtype=h5py.string_dtype())


def _write_frame(g, index, df):
    g.attrs.update({"encoding-type": "dataframe", "encoding-version": "0.2.0", "_index": "_index"})
    g.attrs.create("column-order", np.array([str(c) for c in df.columns], dtype=object), dtype=h5py.string_dtype())
    g.create_dataset("_index", data=np.array([str(x) for x in index], dtype=object), dtype=h5py.string_dtype())
    for c in df.columns:
        _write_column(g, str(c), df[c].to_numpy())


def write_h5ad(path, cell_ids, genes, X, obs, xy=None):
    """A minimal AnnData file: counts in X (CSR), obs with the cell metadata, var with the genes, obsm["spatial"]."""
    X = sp.csr_matrix(X, dtype=np.float32)
    with h5py.File(path, "w") as h:
        h.attrs.update({"encoding-type": "anndata", "encoding-version": "0.1.0"})
        g = h.create_group("X")
        g.attrs.update({"encoding-type": "csr_matrix", "encoding-version": "0.1.0", "shape": X.shape})
        for k in ("data", "indices", "indptr"):
            g.create_dataset(k, data=getattr(X, k), compression="gzip", compression_opts=4)
        _write_frame(h.create_group("obs"), cell_ids, obs.reset_index(drop=True))
        _write_frame(h.create_group("var"), genes, pd.DataFrame(index=range(len(genes))))
        m = h.create_group("obsm")
        if xy is not None:
            m.create_dataset("spatial", data=np.asarray(xy, float))


# ---------------- reading AnnData (h5ad) with h5py: only the selected rows are loaded ----------------
def _strings(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a], dtype=object)


def _read_column(g):
    """An obs/var column: plain dataset, categorical group (codes + categories), or nullable group (values + mask,
    written by recent anndata for strings, integers and booleans)."""
    if isinstance(g, h5py.Group):
        if "codes" in g:
            cats = _strings(g["categories"][:]) if g["categories"].dtype.kind in "SOU" else g["categories"][:]
            codes = g["codes"][:]
            out = np.empty(len(codes), dtype=object)
            out[codes >= 0] = np.asarray(cats, dtype=object)[codes[codes >= 0]]
            return out
        v = g["values"][:]
        out = (_strings(v) if v.dtype.kind in "SOU" else v).astype(object)
        if "mask" in g:
            out[g["mask"][:].astype(bool)] = None
        return out
    v = g[:]
    return _strings(v) if v.dtype.kind in "SOU" else v


def _index(g):
    key = g.attrs.get("_index", "_index")
    return np.array([str(v) for v in _read_column(g[key])], dtype=object)


def _rows_csr(g, rows, n_cols):
    """Rows of a CSR group, read as contiguous runs."""
    indptr = g["indptr"][:]
    runs = np.split(rows, np.where(np.diff(rows) != 1)[0] + 1) if len(rows) else []
    data, ind, ptr = [], [], [0]
    for r in runs:
        a, b = indptr[r[0]], indptr[r[-1] + 1]
        data.append(g["data"][a:b]); ind.append(g["indices"][a:b])
        ptr.extend((indptr[r[0] + 1:r[-1] + 2] - a + ptr[-1]).tolist())
    m = sp.csr_matrix((np.concatenate(data) if data else [], np.concatenate(ind) if ind else [], ptr),
                      shape=(len(rows), n_cols))
    return m


def _rows_matrix(h, path, rows, n_cols):
    g = h[path]
    if isinstance(g, h5py.Group):
        enc = g.attrs.get("encoding-type", "")
        if "csc" in str(enc):
            full = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"]))
            return full.tocsr()[rows]
        return _rows_csr(g, rows, n_cols)
    return sp.csr_matrix(g[np.sort(rows)] if len(rows) else np.zeros((0, n_cols)))


def _is_counts(h, path):
    """Whether the matrix at path holds whole numbers (raw counts), from a sample of its values."""
    g = h[path]
    v = g["data"][:20000] if isinstance(g, h5py.Group) else np.asarray(g[:min(200, g.shape[0])]).ravel()
    v = v[v != 0]
    return not len(v) or bool(np.allclose(v, np.round(v)))


def _counts_source(h, counts_layer=None):
    """(matrix path, var group) of the raw counts: the named layer, layers["counts"], X, or raw.X (scanpy keeps the
    counts there when X is normalized)."""
    if counts_layer:
        return f"layers/{counts_layer}", "var"
    if "layers" in h and "counts" in h["layers"]:
        return "layers/counts", "var"
    if not _is_counts(h, "X") and "raw" in h and "X" in h["raw"] and _is_counts(h, "raw/X"):
        return "raw/X", "raw/var"
    return "X", "var"


def read_h5ad(path, section_column=None, section=None, x_column=None, y_column=None, counts_layer=None,
              region_column=None):
    shown, path = path, as_h5ad(path)
    with h5py.File(path, "r") as h:
        names = _index(h["obs"])
        mpath, vgroup = _counts_source(h, counts_layer)
        genes = _index(h[vgroup])
        rows = np.arange(len(names))
        if section_column:
            if section_column not in h["obs"]:
                raise ValueError(f"{path}: obs has no column {section_column!r}")
            col = _read_column(h["obs"][section_column])
            rows = np.where(np.array([str(v) for v in col]) == str(section))[0]
        if x_column and y_column:
            xy = np.c_[_read_column(h["obs"][x_column])[rows], _read_column(h["obs"][y_column])[rows]].astype(float)
        else:
            pair = next(((a, b) for a, b in COORD_COLUMNS if a in h["obs"] and b in h["obs"]), None)
            if pair:
                xy = np.c_[_read_column(h["obs"][pair[0]])[rows], _read_column(h["obs"][pair[1]])[rows]].astype(float)
            elif "obsm" in h and "spatial" in h["obsm"]:
                xy = h["obsm"]["spatial"][:][rows, :2].astype(float)
            else:
                raise ValueError(f"{shown}: no cell coordinates found (h5ad: obs x/y or obsm['spatial']; Seurat: an "
                                 "FOV with centroids or meta.data x/y; SpatialExperiment: spatialCoords); pass "
                                 "--x-column / --y-column")
        X = _rows_matrix(h, mpath, rows, len(genes)).astype(np.float32)
        regions = _read_column(h["obs"][region_column])[rows] if region_column else None
    if X.nnz and not np.allclose(X.data[:10000], np.round(X.data[:10000])):
        raise ValueError(f"{shown}: the matrix is not raw counts; pass --counts-layer with the layer holding counts")
    return {"cell_id": names[rows], "xy": xy, "X": sp.csr_matrix(X), "genes": list(genes), "regions": regions}


def inspect_h5ad(paths, max_values=60):
    """For the import dialog: cells per file, coordinates found, raw-count layer, and obs columns that could name
    the section or a region annotation (few distinct values) with their values."""
    files, cols = [], {}
    for shown in paths:
        p = as_h5ad(shown)
        with h5py.File(p, "r") as h:
            obs = h["obs"]
            n = len(_index(obs))
            pair = next(([a, b] for a, b in COORD_COLUMNS if a in obs and b in obs), None)
            files.append({"path": str(shown), "n_cells": int(n),
                          "coordinates": pair or ("obsm['spatial']" if "obsm" in h and "spatial" in h["obsm"] else None),
                          "counts_layer": _counts_source(h)[0].replace("layers/", ""),
                          "n_genes": int(len(_index(h[_counts_source(h)[1]])))})
            for c in obs.keys():
                if c in ("_index", obs.attrs.get("_index")) or c.startswith("__"):
                    continue
                g = obs[c]
                if isinstance(g, h5py.Group) and "categories" in g:  # categorical: its categories are enough
                    cat = g["categories"]
                    vals = [str(v) for v in (_strings(cat[:]) if cat.dtype.kind in "SOU" else cat[:])]
                elif isinstance(g, h5py.Group) or g.dtype.kind in "SOUiu":  # strings or integer ids
                    vals = sorted({str(v) for v in _read_column(g)})
                else:
                    continue
                if 1 <= len(vals) <= max_values:  # a single value can still pick the registration row
                    cols.setdefault(c, set()).update(vals)
    return {"files": files, "n_cells": sum(f["n_cells"] for f in files),
            "columns": {c: sorted(v) for c, v in sorted(cols.items())}}


# ---------------- registration ----------------
def _rows_matching(df, value):
    return df[df.astype(str).apply(lambda col: col == str(value)).any(axis=1)]


POSITIONS_FILE = "align/registration_positions.parquet"  # a registration file of cell positions, kept in the sample
POSITION_COLUMNS = ("cell_id", "x_um", "y_um", "px", "py")


def read_positions(path):
    """The cells of an exported cell positions file (cell_id, x_um, y_um, px, py), or None for another kind of file."""
    try:
        with open(path, "rb") as fh:
            first = fh.readline(4096).decode("utf-8-sig", errors="replace").strip().lower()
    except OSError:
        return None
    if not set(POSITION_COLUMNS) <= {c.strip().strip('"') for c in first.split(",")}:
        return None
    df = pd.read_csv(path, dtype={"cell_id": str}, encoding="utf-8-sig")
    df.columns = [str(c).strip().lower() for c in df.columns]
    df = df[list(POSITION_COLUMNS)].dropna()
    if len(df) < 3:
        raise ValueError("the cell positions file holds fewer than 3 cells")
    return df


def positions_affine(df):
    """The affine (cell um -> image pixels) that fits the positions best (least squares)."""
    U = np.c_[df.x_um.to_numpy(float), df.y_um.to_numpy(float), np.ones(len(df))]
    sol = np.linalg.lstsq(U, df[["px", "py"]].to_numpy(float), rcond=None)[0]  # 3 x 2
    return sol.T


def load_registration(path, section=None, xenium_px_um=0.2125, candidates=(), progress=None):
    """Return a 2x3 affine mapping cell (x, y) in um to H&E level-0 pixels. An affine CSV with one row per section
    needs the section; without one, a candidate value (e.g. the h5ad's donor id) that matches exactly one row is used.
    A cell positions file gives the affine that fits its cells best (keep_positions then puts its cells in place)."""
    pos = read_positions(path)
    if pos is not None:
        if progress:
            progress(f"registration: cell positions of {len(pos):,} cells")
        return positions_affine(pos)
    raw = Path(path).read_bytes()
    try:  # UTF-8 (Excel's "CSV UTF-8" starts with a BOM); not the Windows code page, which garbles the header
        text = raw.decode("utf-8-sig").strip()
    except UnicodeDecodeError:
        import locale
        text = raw.decode(locale.getpreferredencoding(False), errors="replace").strip()
    first = text.splitlines()[0].lower()
    if "a11" in first:
        import io
        df = pd.read_csv(io.StringIO(text))
        df.columns = [str(c).strip().lower() if str(c).strip().lower() in ("a11", "a12", "a21", "a22", "tx", "ty")
                      else c for c in df.columns]  # A11 or a11
        if len(df) > 1:
            if section is None:
                found = {str(v): _rows_matching(df, v) for v in candidates}
                found = {v: h for v, h in found.items() if len(h) == 1}
                if len({h.index[0] for h in found.values()}) == 1 and len(found) > 1:  # several values, one row
                    found = dict([next(iter(found.items()))])
                if len(found) != 1:
                    raise ValueError(f"the registration file has {len(df)} rows (one per section): choose the section "
                                     "(Import dialog: Section column and value; command line: --section-column and "
                                     "--section)")
                section = next(iter(found))
                if progress:
                    progress(f"registration: using the row of section {section}")
            hit = _rows_matching(df, section)
            if len(hit) != 1:
                raise ValueError(f"no single registration row matches section {section!r}")
            df = hit
        r = df.iloc[0]
        return np.array([[r.a11, r.a12, r.tx], [r.a21, r.a22, r.ty]], float)
    import io
    M = np.loadtxt(io.StringIO(text), delimiter="," if "," in first else None)
    if M.shape != (3, 3):
        raise ValueError("registration must be an a11..ty CSV or a 3x3 matrix")
    inv = np.linalg.inv(M)  # Xenium Explorer: H&E px -> morphology px; invert, and convert um to morphology px
    S = np.diag([1 / xenium_px_um, 1 / xenium_px_um, 1.0])
    return (inv @ S)[:2]


def _he_size(path):
    from .render import slide
    s = slide(str(path))
    return s.W0, s.H0


# ---------------- depth (distance to the epithelium) ----------------
def epithelial_depth(X, genes, xy):
    up = {g.upper(): i for i, g in enumerate(genes)}
    idx = [up[g] for g in DEPTH_MARKERS if g in up]
    if not idx:
        return np.full(len(xy), np.nan)
    out = np.full(len(xy), np.nan)
    ok = np.isfinite(np.asarray(xy, float)).all(1) if len(xy) else np.zeros(0, bool)
    if ok.sum() < 2:  # no neighbors to look at (0 or 1 placed cell)
        return out
    tot = np.asarray(X.sum(1)).ravel()[ok]
    c = np.asarray(X[:, idx].sum(1)).ravel()[ok]
    pts = np.asarray(xy, float)[ok]
    pos = (c >= DEPTH_MIN_COUNTS) & (c / np.maximum(tot, 1) >= DEPTH_MIN_FRAC)
    _, nn = cKDTree(pts).query(pts, k=min(DEPTH_K + 1, len(pts)))
    core = pos[nn[:, 1:]].mean(1) >= DEPTH_CORE
    if not core.any():
        return out
    out[ok] = cKDTree(pts[core]).query(pts)[0]
    return out


# ---------------- import ----------------
# characters; a session id adds 21 and file systems allow 255 per path component; Windows also limits a whole path to
# 260 characters unless long paths are switched on, and a sample's files sit a few folders below the data folder
MAX_NAME = 100 if os.name == "nt" else 200
WIN_RESERVED = {"CON", "PRN", "AUX", "NUL", *(f"COM{i}" for i in range(1, 10)), *(f"LPT{i}" for i in range(1, 10))}


def _check_name(name, overwrite):
    name = str(name).strip()
    if not name or any(ch in name for ch in "/\\ "):
        raise ValueError("the sample name must be a short id without spaces or slashes")
    # names that a Windows folder cannot have (a data folder may move between computers): <>:"|?* and control
    # characters, a trailing dot, and the reserved device names
    if any(ch in name for ch in '<>:"|?*') or any(ord(ch) < 32 for ch in name) or name.endswith(".") \
            or name.split(".")[0].upper() in WIN_RESERVED:
        raise ValueError(f"{name!r} cannot be a folder name on Windows: use letters, digits, '-', '_' or '.' "
                         '(not < > : " | ? *, not CON, NUL, COM1 ...)')
    if len(name) > MAX_NAME:
        raise ValueError(f"the sample name {name[:40]}... is {len(name)} characters long: at most {MAX_NAME}")
    if (config.SAMPLES / name).exists() and not overwrite:
        raise ValueError(f"a sample named {name!r} already exists: choose another name, tick 'Replace the existing "
                         "sample' in the Import dialog (the agent: replace=True), or remove that sample first (Data tab: "
                         "Remove, next to Rename)")
    return name


def _write_bundle(name, ids, xy, X, genes, image, A, regions, description, source, progress, image_kind,
                  registration=None, image_pending=None, pending_kind="H&E", by=None, own_image=False):
    """Map cells onto the background image, check the registration, estimate depth and write the bundle.
    registration: the affine of a registration file (kept even before there is an image to use it on). by: what
    placed the cells (registration_by). own_image: the image is a copy made for this sample (moved into its folder)."""
    out = config.SAMPLES / name
    xy = np.asarray(xy, float)
    if not len(xy):
        raise ValueError("no cells to import")
    ok = np.isfinite(xy).all(1)
    if not ok.all():  # cells without a position cannot be placed or have neighbors: left out, with their counts
        if not ok.any():
            raise ValueError("no cell has a position (the coordinates are empty or not numbers)")
        progress(f"  {int((~ok).sum()):,} cells without a position (NaN) left out")
        ids, xy, X = np.asarray(ids)[ok], xy[ok], sp.csr_matrix(X)[np.where(ok)[0]]
        if regions is not None:
            regions = np.asarray(regions)[ok]
    pxy = xy @ A[:, :2].T + A[:, 2]
    if image:
        W, H = _he_size(image)
        inside = ((pxy[:, 0] >= 0) & (pxy[:, 0] < W) & (pxy[:, 1] >= 0) & (pxy[:, 1] < H)).mean()
        if inside < MIN_INSIDE:
            raise ValueError(f"only {inside:.0%} of the cells fall inside the image ({W} x {H} px): check the "
                             "registration file, the section, and that coordinates are in micrometers")
        progress(f"registration: {inside:.1%} of cells inside the image")
    um_per_px = float(1 / np.sqrt(abs(np.linalg.det(A[:, :2]))))
    progress(f"image: {um_per_px:.3f} um/px ({image_kind})")
    progress("estimating distance to the epithelium")
    depth = epithelial_depth(X, genes, xy)
    cells = pd.DataFrame({"cell": np.arange(len(ids)), "cell_id": ids, "x": xy[:, 0], "y": xy[:, 1],
                          "px": pxy[:, 0], "py": pxy[:, 1], "depth_um": depth,
                          "total_counts": np.asarray(X.sum(1)).ravel().astype(np.int64)})
    has_regions = False
    if regions is not None:
        cells["pathologist_region"] = np.asarray(regions).astype(str)
        has_regions = bool((~cells.pathologist_region.isin(["", "nan", "None", "Unlabelled", "unknown"])).any())
    # written into importing/<name> and moved into place once complete: a failed import leaves nothing behind, and an
    # overwrite replaces the earlier sample (its data, and the caches computed from it) as a whole
    tmp = config.HOME / "importing" / name
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    try:
        if own_image:  # a unique name: the viewer keeps images open by path
            dst = f"image_{time.strftime('%Y%m%d-%H%M%S')}.ome.tif"
            shutil.move(str(image or image_pending), str(tmp / dst))
            if image:
                image = out / dst
            else:  # an image waiting for its alignment
                image_pending = out / dst
        _write_files(tmp, out, name, cells, X, genes, image, A, description, source, image_kind, um_per_px, has_regions,
                     registration, image_pending, pending_kind, by)
        if out.exists():
            from .render import forget
            forget(out)  # the viewer may have the old sample's image open (Windows cannot delete an open file)
            shutil.rmtree(out)
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(tmp), str(out))
    finally:
        if tmp.exists():
            shutil.rmtree(tmp, ignore_errors=True)
    if (source or {}).get("registration"):  # a cell positions file: its cells where it puts them
        keep_positions(name, source["registration"], progress)
    if (source or {}).get("kind") in ("cosmx", "xenium"):  # protein / IF stains per cell, kept for the annotations
        try:
            from . import protein
            st = protein.ensure(name)
            if st is not None:
                progress(f"  stains per cell: {', '.join(st.columns[1:])}")
        except Exception as e:
            progress(f"  stains not read: {e}")
    progress(f"imported sample {name} into {out}")
    return json.load(open(out / "meta.json"))


def _write_files(d, out, name, cells, X, genes, image, A, description, source, image_kind, um_per_px, has_regions,
                 registration, image_pending, pending_kind, by=None):
    """The files of a sample bundle, in d (meta.json names out, where the bundle goes)."""
    _write_cells(d, cells)
    osutil.save_counts(d / "counts.npz", X)   # (the fastest zip compression: seconds, not tens of seconds)
    config.write_genes(d / "genes.txt", genes)
    from .qcfilter import save_numbers
    save_numbers(d, X, genes)  # (the filter dialog opens without reading the counts again)
    meta = {"sample_id": name, "description": description, "n_cells": int(len(cells)), "n_genes": len(genes),
            "he_path": str(Path(image).resolve()) if image else None, "he_um_per_px": um_per_px,
            "image_kind": image_kind, "bundle_dir": str(out), "has_pathologist_regions": has_regions,
            "created_at": time.strftime("%Y-%m-%dT%H:%M:%S"), "source": source, "placement_affine": A.tolist(),
            "registration_affine": None if registration is None else np.asarray(registration).tolist(),
            "registration_by": by or ("file" if registration is not None else None),
            "image_pending": str(Path(image_pending).resolve()) if image_pending else None,
            "image_pending_kind": pending_kind}
    dump_json(meta, d / "meta.json", indent=1)


def import_sample(name, h5ad, he=None, registration=None, section_column=None, section=None, x_column=None, y_column=None,
                  counts_layer=None, region_column=None, xenium_px_um=0.2125, description="", overwrite=False,
                  progress=print, he_kind="H&E", registration_section=None):
    name = _check_name(name, overwrite)
    h5ad = [h5ad] if isinstance(h5ad, (str, Path)) else list(h5ad)
    parts = []
    for p in h5ad:
        progress(f"reading {p}")
        as_h5ad(p, progress)
        parts.append(read_h5ad(p, section_column, section, x_column, y_column, counts_layer, region_column))
        if not len(parts[-1]["cell_id"]):
            progress(f"  no cells of section {section!r} in {p}")
    parts = [q for q in parts if len(q["cell_id"])]
    if not parts:
        raise ValueError("no cells selected; check the section column and value")
    genes = parts[0]["genes"]
    for q in parts[1:]:  # align gene order across files
        if q["genes"] != genes:
            pos = {g: i for i, g in enumerate(q["genes"])}
            missing = [g for g in genes if g not in pos]
            if missing:
                raise ValueError(f"h5ad files have different panels (missing {missing[:5]}...)")
            q["X"] = q["X"][:, [pos[g] for g in genes]]
    X = sp.vstack([q["X"] for q in parts]).tocsr()
    xy = np.vstack([q["xy"] for q in parts])
    ids = np.concatenate([q["cell_id"] for q in parts])
    if len(set(ids)) != len(ids):
        raise ValueError("cell ids are not unique across the h5ad files")
    progress(f"{len(ids):,} cells, {len(genes)} genes")
    candidates = ()
    if section is None:  # values that are the same for every cell (e.g. the donor id) can pick the registration row
        candidates = [v[0] for v in inspect_h5ad(h5ad)["columns"].values() if len(v) == 1]
    R = load_registration(registration, registration_section or section, xenium_px_um, candidates, progress) if registration else None
    regions = np.concatenate([q["regions"] for q in parts]) if region_column else None
    if he and R is None:
        progress("  the image waits for a registration (a registration file, or Align with Claude)")
    image, A, kind = (he, R, he_kind) if he and R is not None else (None, BLANK, "none")
    return _write_bundle(name, ids, xy, X, genes, image, A, regions, description,
                         {"kind": "h5ad", "h5ad": [str(Path(p).resolve()) for p in h5ad], "section_column": section_column,
                          "section": section, "registration": str(Path(registration).resolve()) if registration else None,
                          "region_column": region_column, "candidates": [str(c) for c in candidates],
                          # how the files were read (the notebook reads them the same way)
                          "x_column": x_column, "y_column": y_column, "counts_layer": counts_layer}, progress, kind,
                         registration=R, image_pending=he if he and R is None else None, pending_kind=he_kind)


def remove_samples(names):
    """Delete the sample folders of names (an import that failed half way)."""
    for n in names:
        d = config.SAMPLES / n
        if n and d.exists():
            shutil.rmtree(d, ignore_errors=True)


# ---------------- Xenium output (the folder, or only the files an import reads) ----------------
MORPHOLOGY = ["morphology_focus/ch0000_dapi.ome.tif", "morphology_focus/morphology_focus_0000.ome.tif",
              "morphology_focus.ome.tif", "morphology_mip.ome.tif",  # the DAPI image (first in experiment.xenium)
              "morphology_2d/ch0000_dapi.ome.tif"]  # (Atera)
# what an import reads, by the end of the file name (a prefix such as GSM1234_ is allowed): the cells and the counts
# are needed; experiment.xenium (the pixel size) and the DAPI image (the background when there is no H&E) are optional.
# 10x Atera (Atera Onboard Analysis 1.0+) is read as a Xenium output: its cell_feature_matrix.zarr.zip (AnnData zarr
# in a zip: raw counts, obs centroid_column / centroid_row in um, the barcode as cell id) holds the cells and the
# counts; experiment.spatial (pixel size) and morphology_2d/ch0000_dapi.ome.tif as Xenium's.
XENIUM_FILES = {"cells": ("cells.parquet", "cells.csv.gz"), "matrix": ("cell_feature_matrix.h5",),
                "atera": ("cell_feature_matrix.zarr.zip",),
                "matrix.mtx.gz": ("matrix.mtx.gz",), "barcodes.tsv.gz": ("barcodes.tsv.gz",),
                "features.tsv.gz": ("features.tsv.gz",), "experiment": ("experiment.xenium", "experiment.spatial"),
                "morphology": ("ch0000_dapi.ome.tif", "morphology_focus.ome.tif", "morphology_mip.ome.tif")}
XENIUM_NEEDED = ("cells.parquet (or cells.csv.gz) and cell_feature_matrix.h5 (or its matrix.mtx.gz, barcodes.tsv.gz, "
                 "features.tsv.gz); for Atera cell_feature_matrix.zarr.zip")


def _xenium_role(name):
    """(role, prefix) of a file of a Xenium output, or None."""
    low = name.lower()
    if low.endswith("csc_cell_feature_matrix.zarr.zip"):  # (Atera's copy by gene, not read)
        return None
    for role, ends in XENIUM_FILES.items():
        for e in ends:
            if low.endswith(e):
                return role, name[:len(name) - len(e)].rstrip("_-. ")
    return None


def xenium_sources(entries):
    """Slices of Xenium output from folders and / or files: [{"key", "folder", "files": {role: path}}]. A folder is
    one slice when it holds the standard files (cell_feature_matrix/ and morphology_focus/ too); otherwise, like a
    list of files, its files are grouped by folder and name prefix (GSM1_cells.parquet, GSM1_cell_feature_matrix.h5,
    GSM2_... are two slices). Slices without cells or counts are an error."""
    entries = [entries] if isinstance(entries, (str, Path, dict)) else list(entries)
    out, loose = [], {}
    for e in entries:
        if isinstance(e, dict) and "fields" in e:  # one slice, its files given by what they are
            out.append(_slice_from_fields(e["fields"]))
            continue
        if isinstance(e, dict):
            out.append(e)
            continue
        p = Path(e).expanduser()
        if p.is_dir():
            files = {}
            for role, ends in XENIUM_FILES.items():
                hit = next((p / x for x in ends if (p / x).exists()), None)
                if hit:
                    files[role] = str(hit)
            if (p / "cell_feature_matrix").is_dir() and "matrix" not in files:
                files["mtx_dir"] = str(p / "cell_feature_matrix")
            if (p / "cell_feature_matrix.zarr").is_dir() and "atera" not in files:  # (an Atera bundle unzipped)
                files["atera"] = str(p / "cell_feature_matrix.zarr")
            m = _folder_morphology(p, files.get("experiment"))
            if m:
                files["morphology"] = str(m)
            if "cells" in files or "atera" in files:
                out.append({"key": p.name, "folder": str(p), "files": files})
                continue
            children = [c for c in sorted(p.iterdir()) if c.is_file()]
        elif p.is_file():
            children = [p]
        else:
            raise ValueError(f"{p}: no such file or folder")
        for c in children:
            r = _xenium_role(c.name)
            if r:
                loose.setdefault((str(c.parent), r[1]), {})[r[0]] = str(c)
    for (folder, prefix), files in loose.items():
        out.append({"key": prefix or Path(folder).name, "folder": folder, "files": files})
    if not out:
        raise ValueError(f"no Xenium files found: an import needs {XENIUM_NEEDED}")
    for s in out:
        f = s["files"]
        if all(k in f for k in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")) and "matrix" not in f:
            f["mtx"] = [f["matrix.mtx.gz"], f["barcodes.tsv.gz"], f["features.tsv.gz"]]
        lacks = [w for w, ok in (("cells.parquet or cells.csv.gz", "cells" in f or "atera" in f),
                                 ("cell_feature_matrix.h5", any(k in f for k in ("matrix", "mtx", "mtx_dir", "atera"))))
                 if not ok]
        if lacks:
            raise ValueError(f"{s['key']}: missing {' and '.join(lacks)} (an import needs {XENIUM_NEEDED})")
    keys = [s["key"] for s in out]
    if len(set(keys)) < len(keys):  # the same prefix in two folders: name them by folder too
        for s in out:
            s["key"] = f"{Path(s['folder']).name}_{s['key']}" if s["key"] != Path(s["folder"]).name else s["key"]
        # still the same (two folders of one name, e.g. two Xenium Ranger outs/): by the folder above, then numbered
        if len({s["key"] for s in out}) < len(out):
            for s in out:
                s["key"] = f"{Path(s['folder']).parent.name}_{s['key']}"
            seen = {}
            for s in out:
                k = s["key"]
                seen[k] = seen.get(k, 0) + 1
                if seen[k] > 1:
                    s["key"] = f"{k}_{seen[k]}"
    return out


def _folder_morphology(folder, experiment=None):
    """The DAPI morphology image of a Xenium / Atera output folder: the one experiment.xenium names (Xenium Ranger 2+:
    morphology_focus/morphology_focus_0000.ome.tif), else the usual names (MORPHOLOGY); None."""
    folder = Path(folder)
    named = []
    if experiment:
        try:
            f = (json.load(open(experiment)).get("images") or {}).get("morphology_focus_filepath")
            named = [f] if f else []
        except (OSError, ValueError):
            pass
    return next((folder / x for x in named + MORPHOLOGY if (folder / x).exists()), None)


def _slice_from_fields(fields):
    """One slice from the import dialog's fields: {"cells": path, "counts": [h5] or [mtx, barcodes, features],
    "experiment": path, "morphology": path} (the last two optional). The files may have any names."""
    one = lambda k: (fields.get(k) or [None])[0] if isinstance(fields.get(k), list) else fields.get(k)
    cells = one("cells")
    counts = [str(Path(p).expanduser()) for p in (fields.get("counts") or [])]
    atera = [Path(p).expanduser() for p in ([cells] if cells else []) + counts if _is_atera(p)]
    if atera:  # Atera: cell_feature_matrix.zarr.zip holds the cells and the counts (in either field)
        files = {"atera": str(atera[0])}
        for k in ("experiment", "morphology"):
            if one(k):
                files[k] = str(Path(one(k)).expanduser())
        for p in files.values():
            if not Path(p).exists():
                raise ValueError(f"{p}: no such file")
        r = _xenium_role(atera[0].name)
        return {"key": r[1] if r and r[1] else atera[0].parent.name, "folder": str(atera[0].parent), "files": files}
    if not cells:
        raise ValueError("choose the cells file (cells.parquet or cells.csv.gz; for Atera cell_feature_matrix.zarr.zip)")
    files = {"cells": str(Path(cells).expanduser())}
    low = Path(cells).name.lower()
    if not low.endswith((".parquet", ".csv", ".csv.gz")):  # e.g. cells.zarr.zip (the outlines): pandas only said
        # "Multiple files found in ZIP file"
        what = " holds the cell outlines, not the cell table" if ".zarr" in low else " is not a cell table"
        raise ValueError(f"{Path(cells).name}{what}: choose cells.parquet or cells.csv.gz of the Xenium output")
    counts = [str(Path(p).expanduser()) for p in (fields.get("counts") or [])]
    if len(counts) == 1:
        files["matrix"] = counts[0]
    elif len(counts) == 3:
        for p in counts:
            r = _xenium_role(Path(p).name)
            if not r or r[0] not in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"):
                raise ValueError(f"{Path(p).name}: with three count files they are matrix.mtx.gz, barcodes.tsv.gz and features.tsv.gz")
            files[r[0]] = p
    else:
        raise ValueError("choose the counts: cell_feature_matrix.h5, or matrix.mtx.gz, barcodes.tsv.gz and features.tsv.gz")
    for k in ("experiment", "morphology"):
        if one(k):
            files[k] = str(Path(one(k)).expanduser())
    folder = Path(cells).expanduser().parent  # not chosen: those of the cells' Xenium output folder, as a folder's import
    if "experiment" not in files and (folder / "experiment.xenium").is_file():
        files["experiment"] = str(folder / "experiment.xenium")
    if "morphology" not in files:
        m = _folder_morphology(folder, files.get("experiment"))
        if m:
            files["morphology"] = str(m)
    for p in [v for k, v in files.items()]:
        if not Path(p).is_file():
            raise ValueError(f"{p}: no such file")
    r = _xenium_role(Path(cells).name)
    key = r[1] if r and r[1] else Path(cells).name.split(".")[0]  # GSM1_cells.parquet: GSM1; cells.parquet: cells
    return {"key": key, "folder": str(Path(cells).expanduser().parent), "files": files}


def _source(src):
    """One slice's files (a folder or a slice of xenium_sources)."""
    if isinstance(src, dict):
        return src
    s = xenium_sources(list(src) if isinstance(src, (list, tuple)) else [src])
    if len(s) != 1:
        raise ValueError(f"{src} holds {len(s)} slices: import them as a project")
    return s[0]


def _is_atera(p):
    """An Atera cell_feature_matrix.zarr.zip (or the folder it unzips to)."""
    n = Path(str(p).rstrip("/\\")).name.lower()
    return n.endswith(("cell_feature_matrix.zarr.zip", "cell_feature_matrix.zarr")) and not n.startswith("csc_")


def _atera_group(path):
    """(zarr group, store to close) of an Atera cell_feature_matrix.zarr(.zip)."""
    import zarr
    store = zarr.storage.ZipStore(path, read_only=True) if str(path).lower().endswith(".zip") else \
        zarr.storage.LocalStore(path, read_only=True)
    try:
        return zarr.open_group(store, mode="r"), store
    except Exception:
        store.close()
        raise


def _atera_read(path, counts=True, keep_types=None, block=20000):
    """An Atera AnnData-zarr matrix: (obs DataFrame indexed by barcode, var DataFrame (only the features of
    keep_types, e.g. ("Gene Expression",), when given) or None, X float32 CSR cells x those features or None). X is
    read in blocks of rows and only its kept columns stay: a whole-transcriptome slide (400,000 cells, 600 million
    entries, int64 indices) took 13 GB read in one piece, the kept matrix alone is under 5 GB."""
    from anndata.io import read_elem
    g, store = _atera_group(path)
    try:
        obs = read_elem(g["obs"])
        if not counts:
            return obs, None, None
        var = read_elem(g["var"])
        keep = (np.flatnonzero(np.isin(var["feature_type"].astype(str).to_numpy(), list(keep_types)))
                if keep_types and "feature_type" in var.columns else np.arange(len(var)))
        gx = g["X"]
        if gx.attrs.get("encoding-type") != "csr_matrix":  # (dense or CSC: read whole)
            X = csrutil.columns_f32(sp.csr_matrix(read_elem(gx)), keep)
        else:
            n_rows, n_cols = (int(v) for v in gx.attrs["shape"])
            indptr = np.asarray(gx["indptr"][:], np.int64)
            data, ind, nnz = [], [], []
            for a in range(0, n_rows, block):
                b = min(a + block, n_rows)
                lo, hi = int(indptr[a]), int(indptr[b])
                m = sp.csr_matrix((gx["data"][lo:hi], gx["indices"][lo:hi], indptr[a:b + 1] - lo), shape=(b - a, n_cols))
                m = m[:, keep].astype(np.float32).tocsr()
                data.append(m.data); ind.append(m.indices.astype(np.int32)); nnz.append(np.diff(m.indptr))
            X = csrutil.stack_rows(data, ind, nnz, len(keep))
    finally:
        store.close()
    return obs, var.iloc[keep], X


def _atera_obs_columns(obs):
    for x, y in (("centroid_column", "centroid_row"), ("x_centroid", "y_centroid")):
        if x in obs.columns and y in obs.columns:
            return x, y
    raise ValueError("the Atera matrix has no cell centroids (obs centroid_column / centroid_row)")


def _xenium_cells(src):
    files = _source(src)["files"]
    if "atera" in files and "cells" not in files:
        obs = _atera_read(files["atera"], counts=False)[0]
        x, y = _atera_obs_columns(obs)
        return pd.DataFrame({"cell_id": [str(b) for b in obs.index], "x_centroid": obs[x].to_numpy(float),
                             "y_centroid": obs[y].to_numpy(float)})
    f = files["cells"]
    if f.endswith(".parquet"):
        c = pd.read_parquet(f, columns=["cell_id", "x_centroid", "y_centroid"])
    else:
        c = read_csv(f, usecols=["cell_id", "x_centroid", "y_centroid"])
    c["cell_id"] = [x.decode() if isinstance(x, bytes) else str(x) for x in c.cell_id]
    return c


def _xenium_matrix(src):
    """(barcodes, genes, cells x genes CSR) with only "Gene Expression" features."""
    f = _source(src)["files"]
    if "atera" in f and not any(k in f for k in ("matrix", "mtx", "mtx_dir")):
        obs, var, X = _atera_read(f["atera"], keep_types=("Gene Expression",))
        if not len(var):
            raise ValueError("the matrix has no 'Gene Expression' features")
        names = (var["feature_name"] if "feature_name" in var.columns else var.index).astype(str).to_numpy()
        return np.array([str(b) for b in obs.index], dtype=object), [str(g) for g in names], X
    elif "matrix" in f:
        with h5py.File(f["matrix"], "r") as h:
            m = h["matrix"]
            n_feat, n_cells = (int(v) for v in m["shape"][:])
            X = sp.csr_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=(n_cells, n_feat))
            bc = _strings(m["barcodes"][:])
            names, ftype = _strings(m["features/name"][:]), _strings(m["features/feature_type"][:])
    else:
        import scipy.io
        names3 = ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")
        mtx, barcodes, features = (f["mtx"] if "mtx" in f else [str(Path(f["mtx_dir"]) / x) for x in names3]
                                   if "mtx_dir" in f else [f[x] for x in names3])
        X = sp.csr_matrix(scipy.io.mmread(mtx).T)
        bc = pd.read_csv(barcodes, header=None)[0].astype(str).to_numpy()
        ft = pd.read_csv(features, header=None, sep="\t")
        names, ftype = ft[1].astype(str).to_numpy(), ft[2].astype(str).to_numpy()
    keep = np.where(ftype == "Gene Expression")[0]
    if not len(keep):
        raise ValueError("the matrix has no 'Gene Expression' features")
    return bc, [str(g) for g in names[keep]], csrutil.columns_f32(X, keep)


def inspect_xenium(src):
    """What an import would use: counts, panel size, pixel size and the morphology image found."""
    s = _source(src)
    f = s["files"]
    info = {"folder": s["folder"], "key": s["key"], "files": {k: v for k, v in f.items() if k != "mtx"},
            "pixel_size_um": 0.2125, "morphology": f.get("morphology")}
    if "experiment" in f:
        e = json.load(open(f["experiment"], encoding="utf-8"))
        info["pixel_size_um"] = float(e.get("pixel_size", 0.2125))
        info.update({k: e[k] for k in ("panel_name", "panel_num_targets_predesigned", "region_name", "run_name")
                     if k in e})
        p = e.get("panel_wta") or e.get("panel") or {}  # (Atera's experiment.spatial)
        if isinstance(p, dict) and p.get("panel_name") and "panel_name" not in info:
            info["panel_name"] = p["panel_name"]
    if "atera" in f:
        info["platform"] = "Atera"
    if "atera" in f and "cells" not in f:
        g, store = _atera_group(f["atera"])
        try:
            shape = g["X"].attrs.get("shape") or getattr(g["X"], "shape", None)  # (sparse: a group with its shape)
            info["n_cells"] = int(shape[0])
        finally:
            store.close()
    elif f["cells"].endswith(".parquet"):
        import pyarrow.parquet as pq
        info["n_cells"] = int(pq.ParquetFile(f["cells"]).metadata.num_rows)
    else:
        info["n_cells"] = int(len(_xenium_cells(s)))
    return info


def inspect_xenium_many(entries):
    """For the import dialog: every slice found in the folders and files given."""
    sl = [inspect_xenium(s) for s in xenium_sources(entries)]
    return {"slices": sl, "n_cells": sum(x["n_cells"] for x in sl)}


def import_xenium(name, xenium_dir, he=None, registration=None, description="", overwrite=False, progress=print,
                  he_kind="H&E", registration_section=None):
    name = _check_name(name, overwrite)
    src = _source(xenium_dir)
    info = inspect_xenium(src)
    progress(f"reading {src['key']}")
    cells = _xenium_cells(src)
    bc, genes, X = _xenium_matrix(src)
    pos = pd.Series(np.arange(len(bc)), index=bc)
    missing = ~cells.cell_id.isin(pos.index)
    if missing.any():
        progress(f"  {int(missing.sum()):,} cells have no counts and are left out")
        cells = cells[~missing]
    rows = pos[cells.cell_id].to_numpy()
    if not (len(rows) == X.shape[0] and (rows == np.arange(len(rows))).all()):  # (Atera: same order, no copy)
        X = X[rows]
    xy = cells[["x_centroid", "y_centroid"]].to_numpy(float)
    progress(f"{len(cells):,} cells, {len(genes)} genes")
    ps = info["pixel_size_um"]
    R = load_registration(registration, registration_section, ps) if registration else None
    if he and R is not None:
        A, image, kind = R, he, he_kind
    elif info["morphology"]:
        A, image, kind = np.array([[1 / ps, 0, 0], [0, 1 / ps, 0]]), info["morphology"], "DAPI"
    else:
        progress("  no morphology image: until the H&E is aligned the cells are shown on a blank background" if he else
                 "  no H&E and no morphology image: the viewer shows the cells on a blank background")
        A, image, kind = BLANK, None, "none"
    if he and R is None:
        progress("  the H&E waits for its alignment (a registration file, or Align with Claude)")
    meta = _write_bundle(name, cells.cell_id.to_numpy(), xy, X, genes, image, A, None, description,
                         {"kind": "xenium", "folder": src["folder"], "registration": str(Path(registration).resolve())
                          if registration else None, **{k: v for k, v in info.items() if k != "folder"}},
                         progress, kind, registration=R, image_pending=he if he and R is None else None)
    if kind == "DAPI":  # the cells on the DAPI by their coordinates: the page checks once that it is theirs
        mark_check(name)
        meta["check_pending"] = "instrument"
    return meta


# ---------------- Visium HD / Visium (Space Ranger output): bins instead of cells (visium.py) ----------------
def inspect_visium(path, segmentation=None):
    return visium.inspect(path, segmentation)


def import_visium(name, path, he=None, description="", overwrite=False, progress=print, segmentation=None, unit="auto"):
    """A Space Ranger output (outs/, binned_outputs/ or one square_XXum folder) as a sample (visium.py). unit
    "cells" (the default when there are cell outlines: Space Ranger 4's segmented_outputs/cell_segmentations.geojson,
    found by itself, or `segmentation`, a GeoJSON of outlines in full-resolution pixels): the 2 um bins split between
    the cells by area; "bins": 2 um bins pooled into 8 um, 8 um or larger bins (and Visium spots) as they are. he:
    the full-resolution image Space Ranger was given (no registration needed: the bins are in its pixels); without it
    the output's tissue_hires_image.png. A non-pyramidal image is copied into the sample folder as a pyramid."""
    name = _check_name(name, overwrite)
    found = visium.folders(path)
    seg = str(Path(segmentation).expanduser().resolve()) if segmentation else visium.find_segmentation(path)
    if unit == "cells" and not seg:
        raise ValueError("no cell outlines: give a segmentation (GeoJSON), or import bins")
    has_fine = any(fs and fs <= 4 for _, fs in found)
    if unit == "cells" and not has_fine:
        raise ValueError("cells from outlines need the 2 um bins (binned_outputs/square_002um)")
    cells = unit != "bins" and seg is not None and has_fine
    if seg and not has_fine and unit == "auto":
        progress("cell outlines found, but not the 2 um bins they are built from: bins are the unit")
    if cells:
        d, s = visium.fine_bins(found)
        progress(f"cells from the outlines {seg}, built from {d}")
        ids, pxy, genes, X, cinfo = visium.read_cells(d, s, seg, progress)
        bin_um, mpp = visium.scale(d, s)
    else:
        d, s = visium.choose(found)
        if unit == "auto":
            progress("no cell outlines found (segmented_outputs/cell_segmentations.geojson): bins are the unit")
        progress(f"reading {d}")
        ids, pxy, genes, X, bin_um, mpp = visium.read(d, s, progress)
        cinfo = None
    xy = pxy * mpp  # um
    sf = visium._scalefactors(d)
    if he:
        img_src, A = str(Path(he).expanduser().resolve()), np.array([[1 / mpp, 0, 0], [0, 1 / mpp, 0]])
        img_upp = mpp
    else:
        img_src = str((Path(d) / "spatial" / "tissue_hires_image.png").resolve())
        if not Path(img_src).exists():
            raise ValueError(f"no tissue_hires_image.png in {Path(d) / 'spatial'}: give the full-resolution H&E")
        f = float(sf["tissue_hires_scalef"])
        A, img_upp = np.array([[f / mpp, 0, 0], [0, f / mpp, 0]]), mpp / f
        progress("H&E: the output's tissue_hires_image.png (give the full-resolution image for more detail)")
    stage = config.HOME / "importing" / f".{name}.image.ome.tif"
    stage.parent.mkdir(parents=True, exist_ok=True)
    try:
        image = visium.pyramid(img_src, stage, img_upp, progress)
        own = image == str(stage)
        what = ("cells" if cells else "spots" if s is None else
                f"bins of {bin_um:g} um" + (f" (pooled from {s:g} um)" if s and bin_um != s else ""))
        progress(f"{len(ids):,} {what}, {len(genes):,} genes")
        src = {"kind": "visium_hd" if s is not None else "visium", "folder": str(Path(d).resolve()),
               "unit": "cells" if cells else "bins", "bin_um": None if cells else bin_um,
               "source_bin_um": s if s is not None else visium.SPOT_UM, "um_per_fullres_px": mpp, "image_source": img_src}
        if cells:
            src |= {"segmentation": seg, "cells_from_bins": cinfo}
        return _write_bundle(name, ids, xy, X, genes, image, A, None, description, src,
                             progress, "H&E", by="Space Ranger", own_image=own)
    finally:
        stage.unlink(missing_ok=True)
        from .render import _slides
        _slides.pop(str(stage), None)  # read for its size under this name, which a later import reuses


# ---------------- Stereo-seq (STOmics SAW output): cells from cell bins, else 8 um bins (stereoseq.py) ----------------
def inspect_stereoseq(path):
    return stereoseq.inspect(path)


def import_stereoseq(name, path, image=None, description="", overwrite=False, progress=print, unit="auto"):
    """A Stereo-seq SAW output (its folder, or files) as a sample (stereoseq.py): unit "cells" (the default when there
    is a cell-bin GEF or a GEM with CellID) or "bins" (the DNBs of a GEM pooled into 8 um bins). image: the registered
    image (default: the <SN>_HE_regist.tif / ssDNA _regist.tif found; its pixels are the DNBs, so no registration);
    without one the cells are shown on a blank background. A non-pyramidal image is copied into the sample folder."""
    name = _check_name(name, overwrite)
    f = stereoseq.find(path)
    has_cells = bool(f["cellbin_gef"] or f["cell_gem"])
    if unit == "cells" and not has_cells:
        raise ValueError("no cell bins (a .cellbin.gef, or a GEM with a CellID column): import bins")
    cells = unit != "bins" and has_cells
    if cells and f["cellbin_gef"]:
        progress(f"reading {f['cellbin_gef']}")
        ids, dnb, genes, X = stereoseq.read_cellbin_gef(f["cellbin_gef"], progress)
        src_file = f["cellbin_gef"]
    else:
        g = f["cell_gem"] if cells else f["gem"] or f["cell_gem"]
        if not g:
            raise ValueError("bins need a GEM of the DNBs (<SN>.tissue.gem.gz)")
        progress(f"reading {g}")
        ids, dnb, genes, X = stereoseq.read_gem(g, cells, progress)
        src_file = g
    ok = np.asarray(X.sum(1)).ravel() > 0
    ids, dnb, X = ids[ok], dnb[ok], X[ok]
    xy = dnb * stereoseq.DNB_UM
    img = str(Path(image).expanduser().resolve()) if image else f["image"]
    registered = bool(image) or f["image_registered"]  # given, or SAW's _regist.tif: in the DNBs' coordinates
    src = {"kind": "stereoseq", "file": str(Path(src_file).resolve()), "unit": "cells" if cells else "bins",
           "bin_um": None if cells else stereoseq.BIN_UM, "dnb_um": stereoseq.DNB_UM, "image_source": img,
           "image_registered": registered}
    what = "cells" if cells else f"bins of {stereoseq.BIN_UM} um"
    if not img:
        progress(f"{len(ids):,} {what}, {len(genes):,} genes; no registered image: a blank background")
        return _write_bundle(name, ids, xy, X, genes, None, BLANK, None, description, src, progress, "none",
                             by="Stereo-seq (SAW)")
    kind = stereoseq._image_kind(img)
    A = np.array([[1 / stereoseq.DNB_UM, 0, 0], [0, 1 / stereoseq.DNB_UM, 0]])  # um -> DNB = image pixels
    stage = config.HOME / "importing" / f".{name}.image.ome.tif"
    stage.parent.mkdir(parents=True, exist_ok=True)
    try:
        progress(f"image: {img} ({kind}; " + ("its pixels are the DNBs)" if registered else
                 "not SAW's registered image: it waits for Align with Claude, the cells on a blank background meanwhile)"))
        shown = visium.pyramid(img, stage, stereoseq.DNB_UM, progress)
        progress(f"{len(ids):,} {what}, {len(genes):,} genes")
        if not registered:
            return _write_bundle(name, ids, xy, X, genes, None, BLANK, None, description, src, progress, "none",
                                 image_pending=shown, pending_kind=kind, own_image=shown == str(stage))
        return _write_bundle(name, ids, xy, X, genes, shown, A, None, description, src, progress, kind,
                             by="Stereo-seq (SAW)", own_image=shown == str(stage))
    finally:
        stage.unlink(missing_ok=True)
        from .render import _slides
        _slides.pop(str(stage), None)


# ---------------- CosMx and MERSCOPE (MERFISH) output: the cells and their counts, without the instrument's images ----
# CosMx (AtoMx flat files): <slide>_exprMat_file.csv (fov, cell_ID, one column per gene) and <slide>_metadata_file.csv
#   (fov, cell_ID, CenterX_global_px, CenterY_global_px; pixels of COSMX_PX_UM, or x_slide_mm / y_slide_mm); a cell is
#   fov_cellID, cell_ID 0 (transcripts outside cells) is left out.
# MERSCOPE: cell_by_gene.csv (cell id, one column per gene) and cell_metadata.csv (cell id, center_x, center_y in um).
# Control probes (NegPrb, Negative, SystemControl, FalseCode, Blank) are left out. The cells are shown on a blank
# background, or on an H&E given with a registration file (affine CSV from cell um to H&E pixels) or aligned by Claude.
COSMX_PX_UM = 0.12028
FLAT_FILES = {"cosmx": {"counts": ("exprmat_file.csv", "exprmat_file.csv.gz"), "cells": ("metadata_file.csv", "metadata_file.csv.gz")},
              "merfish": {"counts": ("cell_by_gene.csv", "cell_by_gene.csv.gz"), "cells": ("cell_metadata.csv", "cell_metadata.csv.gz")}}
FLAT_NEEDED = {"cosmx": "the expression matrix (*_exprMat_file.csv) and the cell metadata (*_metadata_file.csv)",
               "merfish": "cell_by_gene.csv and cell_metadata.csv"}
FLAT_NAMES = {"cosmx": "CosMx", "merfish": "MERSCOPE"}
CONTROLS = re.compile(r"^(negprb|negative|negcontrol|systemcontrol|falsecode|blank)", re.I)
COSMX_IDS = ("fov", "cell_id", "cell", "slide", "slide_id", "tissue")


def _flat_role(kind, name):
    low = name.lower()
    for role, ends in FLAT_FILES[kind].items():
        for e in ends:
            if low.endswith(e):
                return role, name[:len(name) - len(e)].rstrip("_-. ")
    return None


def flat_sources(kind, entries):
    """Slices of CosMx or MERSCOPE output from folders and / or files: [{"key", "folder", "files": {counts, cells}}],
    files grouped by folder and name prefix (a CosMx slide's files share its name); a folder without the files is
    searched one level down (one slice per subfolder)."""
    entries = [entries] if isinstance(entries, (str, Path)) else list(entries)
    groups = {}

    def add(f):
        r = _flat_role(kind, f.name)
        if r:
            groups.setdefault((str(f.parent), r[1]), {})[r[0]] = str(f)
    fielded = []
    for e in entries:
        if isinstance(e, dict) and "fields" in e:  # one slice, its files given by what they are (the import dialog)
            f = {k: str(Path(e["fields"][k]).expanduser()) for k in ("counts", "cells") if e["fields"].get(k)}
            for v in f.values():
                if not Path(v).is_file():
                    raise ValueError(f"{v}: no such file")
            r = _flat_role(kind, Path(f.get("counts", "")).name)
            key = r[1] if r and r[1] else Path(f.get("counts", "x")).name.split(".")[0]  # the file's name, not its folder
            fielded.append({"key": key, "folder": str(Path(f.get("counts", ".")).parent), "files": f})
            continue
        p = Path(e).expanduser()
        if p.is_dir():
            files = [c for c in sorted(p.iterdir()) if c.is_file()]
            if not any(_flat_role(kind, c.name) for c in files):
                files = [c for d in sorted(p.iterdir()) if d.is_dir() for c in sorted(d.iterdir()) if c.is_file()]
            for c in files:
                add(c)
        elif p.is_file():
            add(p)
        else:
            raise ValueError(f"{p}: no such file or folder")
    out = fielded + [{"key": prefix or Path(folder).name, "folder": folder, "files": f} for (folder, prefix), f in groups.items()]
    if not out:
        raise ValueError(f"no {FLAT_NAMES[kind]} files found: an import needs {FLAT_NEEDED[kind]}")
    for x in out:
        lacks = [w for w in ("counts", "cells") if w not in x["files"]]
        if lacks:
            raise ValueError(f"{x['key']}: missing the {' and the '.join({'counts': 'counts', 'cells': 'cell metadata'}[w] for w in lacks)} "
                             f"file (an import needs {FLAT_NEEDED[kind]})")
    keys = [x["key"] for x in out]
    if len(set(keys)) < len(keys):
        for x in out:
            x["key"] = f"{Path(x['folder']).name}_{x['key']}"
    return out


def _flat_source(kind, src):
    if isinstance(src, dict):
        return src
    s = flat_sources(kind, src)
    if len(s) != 1:
        raise ValueError(f"{src} holds {len(s)} slices: import them as a project")
    return s[0]


def _cosmx_id(df):
    cols = {c.lower(): c for c in df.columns}
    if "fov" in cols and "cell_id" in cols:
        return df[cols["fov"]].astype(str) + "_" + df[cols["cell_id"]].astype(str), df[cols["cell_id"]].astype(int) != 0
    raise ValueError("a CosMx file needs the columns fov and cell_ID")


def _compression(path):
    """The compression of a file read from its first bytes (None: plain text)."""
    try:
        with open(path, "rb") as fh:
            magic = fh.read(4)
    except (OSError, TypeError):
        magic = b""
    return ("gzip" if magic[:2] == b"\x1f\x8b" else "zip" if magic[:4] == b"PK\x03\x04" else "bz2" if magic[:3] == b"BZh"
            else "zstd" if magic[:4] == b"\x28\xb5\x2f\xfd" else "xz" if magic[:4] == b"\xfd7zX" else None)


def read_csv(path, **kw):
    """pandas.read_csv with the compression read from the file's first bytes, not only from its name: AtoMx (and
    copies of it) can hand out gzip files named .csv, which pandas would read as text (\"'utf-8' codec can't decode
    byte 0x8b\")."""
    comp = _compression(path)
    return pd.read_csv(path, compression=comp, **kw) if comp else pd.read_csv(path, **kw)


def _flat_counts(kind, path, progress=print):
    """(cell ids, genes, cells x genes CSR) of a counts file, read in chunks (a CosMx 6K matrix is large): by pyarrow
    on all cores (_flat_counts_arrow), or by pandas when pyarrow cannot give the very same result for the file."""
    head = read_csv(path, nrows=0).columns.tolist()
    if kind == "cosmx":
        ids_cols = [c for c in head if c.lower() in COSMX_IDS]
    else:
        ids_cols = [head[0]]
    genes = [c for c in head if c not in ids_cols and not CONTROLS.match(str(c))]
    n_ctrl = len(head) - len(ids_cols) - len(genes)
    if not genes:
        raise ValueError(f"{Path(path).name}: no gene columns")
    # rows per chunk: about 60 million values (a 6K panel: ~10,000 rows; parsing a chunk takes several times its size)
    rows = int(min(20000, max(500, 6e7 // max(len(head), 1))))
    out, said = None, []
    for gene_type in ("int32", "float64"):  # counts as integers; a file of decimals ("1.0") read as float64
        try:
            out = _flat_counts_arrow(kind, path, head, ids_cols, genes, gene_type, rows, progress, said)
            break
        except _NotFast:
            break
        except Exception as e:  # pyarrow missing, or failing on this file (its error is the pandas reader's to give)
            if "conversion error to int32" not in str(e):
                break
    if out is None:
        if said:
            progress("  reading again (the slower reader)")
        out = _flat_counts_pandas(kind, path, ids_cols, genes, rows, progress)
    if n_ctrl:
        progress(f"  {n_ctrl} control probes left out")
    return out


class _NotFast(Exception):
    """The file is read by pandas: pyarrow could read it differently (ids pandas parses to floats, odd headers)."""


_INT_RE = r"^(0|-?[1-9][0-9]*)$"


def _plain_ints(a):
    """Raise _NotFast unless every string of the arrow array is written as pandas writes the integer it parses it to
    (no leading zeros, signs or spaces), and none is in the uint64-only range [2**63, 2**64) (or a 19-digit negative):
    pandas parses a file in pieces and a column of int64 and uint64 pieces becomes float64 ("9.2e+18"). Then the
    pandas ids of these strings are the strings themselves."""
    import pyarrow.compute as pc
    if not len(a):
        return
    if not pc.all(pc.match_substring_regex(a, _INT_RE)).as_py():
        raise _NotFast()
    n = pc.utf8_length(a)
    big = pc.or_(pc.and_(pc.equal(n, 19), pc.greater_equal(a, "9223372036854775808")),
                 pc.and_(pc.equal(n, 20), pc.less_equal(a, "18446744073709551615")))
    if pc.any(big).as_py():
        raise _NotFast()


def _byte_stream(path):
    """(read(n) -> a pyarrow buffer, close()) of the decompressed bytes of a file: gzip, bz2 and zstd by pyarrow,
    zip and xz by pandas' own handle (the same member of a zip as pandas.read_csv)."""
    import pyarrow as pa
    comp = _compression(path)
    if comp is None:
        f = pa.OSFile(str(path), "rb")
        return f.read_buffer, f.close
    if comp in ("gzip", "bz2", "zstd") and pa.Codec.is_available(comp):
        f = pa.CompressedInputStream(pa.OSFile(str(path), "rb"), comp)
        return f.read_buffer, f.close
    from pandas.io.common import get_handle
    h = get_handle(str(path), "rb", compression=comp, is_text=False)
    return (lambda n: pa.py_buffer(h.handle.read(n))), h.close


def _last_newline(b):
    """The position of the last line end in a pyarrow buffer, or -1."""
    a = np.frombuffer(b, np.uint8) if b.size else np.zeros(0, np.uint8)
    w = 1 << 16
    while True:
        lo = max(0, len(a) - w)
        hit = np.flatnonzero(a[lo:] == 10)
        if len(hit):
            return lo + int(hit[-1])
        if not lo:
            return -1
        w *= 16


ARROW_CHUNK = 16 << 20  # bytes of text parsed by one thread at a time (a 6K panel: ~1,300 cells)


def _flat_counts_arrow(kind, path, head, ids_cols, genes, gene_type, rows, progress, said):
    """_flat_counts by pyarrow: the text cut in chunks at line ends, each parsed and made a sparse block by a thread
    (no dense cells x genes array beyond a chunk's), the blocks kept in file order. The same ids, matrix and dtype
    as the pandas reader, or _NotFast / a pyarrow error (then pandas reads the file)."""
    import pyarrow as pa, pyarrow.csv as pcsv, pyarrow.compute as pc
    from collections import deque
    from concurrent.futures import ThreadPoolExecutor
    if kind == "cosmx":
        low = {c.lower(): c for c in ids_cols}  # the last of a name, as in _cosmx_id
        if "fov" not in low or "cell_id" not in low:
            raise _NotFast()  # (pandas gives the error)
        id_use = [low["fov"], low["cell_id"]]
    else:
        id_use = [ids_cols[0]]
    G = len(genes)
    read, close = _byte_stream(path)
    workers = max(1, pa.cpu_count())
    ex = ThreadPoolExecutor(workers)
    ahead = ThreadPoolExecutor(1)  # the next text read (and decompressed) while this one is cut and handed out
    blocks = None
    try:
        parts = []  # text not parsed yet: the header line, then the start of a line cut by a read
        got = 0
        while True:  # the header line: the same names as pandas reads
            b = read(ARROW_CHUNK)
            parts.append(b)
            got += b.size
            if not b.size or _last_newline(b) >= 0:
                break
            if got > 4 * ARROW_CHUNK or (np.frombuffer(b, np.uint8) == 13).any():
                raise _NotFast()  # no "\n" in sight: lines ended by "\r" alone (old Mac files) or a huge header
        buf = pa.py_buffer(b"".join(parts))
        a = np.frombuffer(buf, np.uint8) if buf.size else np.zeros(0, np.uint8)
        k = int(np.argmax(a == 10)) if (a == 10).any() else buf.size - 1
        del a
        line = buf.slice(0, k + 1)
        line = line if line.size and line[-1] == 10 else pa.py_buffer(line.to_pybytes() + b"\n")  # (a file of a header)
        names = pcsv.read_csv(pa.BufferReader(line), read_options=pcsv.ReadOptions(use_threads=False)).column_names
        parts, size = [buf.slice(k + 1)], buf.size - k - 1
        del buf
        if len(names) != len(head) or any(a != b and not (a == "" and b == f"Unnamed: {i}")
                                          for i, (a, b) in enumerate(zip(names, head))):
            raise _NotFast()  # repeated names (pandas renames them "x.1"), a header over two lines, ...
        types = {g: getattr(pa, gene_type)() for g in genes}
        types.update({c: pa.string() for c in id_use})
        conv = pcsv.ConvertOptions(column_types=types, include_columns=id_use + genes)

        def work(chunk):
            chunk = pa.py_buffer(b"".join(chunk)) if len(chunk) > 1 else chunk[0]  # (a cut line and the rest)
            t = pcsv.read_csv(pa.BufferReader(chunk), convert_options=conv, read_options=pcsv.ReadOptions(
                column_names=head, use_threads=False, block_size=chunk.size + 1024)).combine_chunks()
            del chunk
            if not t.num_rows:
                return None
            if kind == "cosmx":
                fov, cell = t.column(id_use[0]), t.column(id_use[1])
                _plain_ints(fov); _plain_ints(cell)
                ok = pc.not_equal(cell, "0")
                cid = pc.binary_join_element_wise(fov, cell, "_").filter(ok)
                ok = ok.to_numpy(zero_copy_only=False)
            else:
                cid, ok = t.column(id_use[0]), None
                _plain_ints(cid)
            ids = np.asarray(cid.to_numpy(zero_copy_only=False), dtype=str)
            # genes x cells, a gene's counts in a row (the columns as parsed, copied once); raises on empty values
            T = np.asarray(t.select(genes).to_batches()[0].to_tensor(row_major=False)).T
            del t
            if T.dtype != np.int32:
                T = T.astype(np.float32)  # pandas' float32 of the parsed double
            R = T.shape[1]
            nz = T != 0
            per_gene = np.count_nonzero(nz, axis=1)
            at = np.flatnonzero(nz)
            del nz
            indptr = np.zeros(G + 1, np.int64)
            np.cumsum(per_gene, out=indptr[1:])
            cells = (at - np.repeat(np.arange(G, dtype=np.int64) * R, per_gene)).astype(np.int32)
            m = sp.csc_matrix((T.ravel()[at].astype(np.float32), cells, indptr), shape=(R, G)).tocsr()
            if ok is not None and not ok.all():
                m = m[ok]
            return ids, m

        ids, n, last = [], 0, 0
        blocks = csrutil.RowBlocks(G, config.HOME / "importing")  # on disk until the matrix is complete
        pending = deque()

        def collect():
            nonlocal n, last
            r = pending.popleft().result()
            if r is None:
                return
            blocks.add(r[1])
            ids.append(r[0])
            n += len(r[0])
            if n - last >= rows:
                progress(f"  read {n:,} cells")
                said.append(n)
                last = n

        eof, nxt = False, ahead.submit(read, ARROW_CHUNK)
        while not eof:
            b = nxt.result()
            eof = not b.size
            if not eof:
                nxt = ahead.submit(read, ARROW_CHUNK)
            if eof:
                chunk, parts = parts, []
                if not size:
                    break
            else:
                k = _last_newline(b)
                if k < 0:
                    parts.append(b)
                    size += b.size
                    if size > 16 * ARROW_CHUNK:
                        raise _NotFast()  # no line ends (a file of \r only)
                    continue
                chunk, parts = parts + [b.slice(0, k + 1)], [b.slice(k + 1)]
                size = parts[0].size
            del b
            pending.append(ex.submit(work, chunk))
            del chunk
            while len(pending) >= workers:  # memory: a chunk per thread at most
                collect()
        while pending:
            collect()
        if n != last:
            progress(f"  read {n:,} cells")
        pa.default_memory_pool().release_unused()  # (the parsing's memory back before the matrix is read in)
        X = blocks.matrix()
    finally:
        ex.shutdown(wait=True, cancel_futures=True)
        ahead.shutdown(wait=True, cancel_futures=True)
        if blocks is not None:
            blocks.close()
        close()
    return np.concatenate(ids) if ids else np.zeros(0, str), [str(g) for g in genes], X


def _flat_counts_pandas(kind, path, ids_cols, genes, rows, progress):
    """_flat_counts by pandas (the reader of files pyarrow cannot read the same way)."""
    ids, n = [], 0
    blocks = csrutil.RowBlocks(len(genes), config.HOME / "importing")  # on disk until the matrix is complete
    try:
        for ch in read_csv(path, usecols=ids_cols + genes, chunksize=rows, dtype={g: np.float32 for g in genes}):
            if kind == "cosmx":
                cid, ok = _cosmx_id(ch)
                ok = ok.to_numpy()
                cid, A = cid[ok], ch[genes].to_numpy(np.float32)[ok]
            else:
                cid, A = ch[ids_cols[0]].astype(str), ch[genes].to_numpy(np.float32)
            del ch
            blocks.add(sp.csr_matrix(A))
            del A
            ids.append(cid.to_numpy(str))
            n += len(cid)
            progress(f"  read {n:,} cells")
        X = blocks.matrix()
    finally:
        blocks.close()
    return np.concatenate(ids) if ids else np.zeros(0, str), [str(g) for g in genes], X


def flat_cells_counts(kind, files, progress=print):
    """(cell ids, x / y in um, genes, cells x genes CSR) of a CosMx or MERSCOPE slice, in the order of its cell
    metadata file, the cells without counts left out."""
    ids, genes, X = _flat_counts(kind, files["counts"], progress)
    cid, xy = _flat_cells(kind, files["cells"])
    pos = pd.Series(np.arange(len(ids)), index=ids)
    if pos.index.has_duplicates:
        raise ValueError("cell ids repeat in the counts file")
    have = pd.Index(cid).isin(pos.index)
    if not have.all():
        progress(f"  {int((~have).sum()):,} cells of the metadata have no counts and are left out")
    cid, xy = cid[have], xy[have]
    if not len(cid):
        raise ValueError("no cell of the metadata file is in the counts file: are they of the same slide?")
    rows = pos[cid].to_numpy()
    if not (len(rows) == X.shape[0] and (rows == np.arange(len(rows))).all()):  # the files list the cells in one
        X = X[rows]                                                              # order (usual): no copy of the matrix
    return cid, xy, genes, X


def _flat_cells(kind, path):
    """(cell ids, x / y in um) of a cell metadata file."""
    head = read_csv(path, nrows=0).columns.tolist()
    low = {c.lower(): c for c in head}
    if kind == "cosmx":
        use = [low[c] for c in ("fov", "cell_id") if c in low]
        if "centerx_global_px" in low and "centery_global_px" in low:
            xy_cols, scale = [low["centerx_global_px"], low["centery_global_px"]], COSMX_PX_UM
        elif "x_slide_mm" in low and "y_slide_mm" in low:
            xy_cols, scale = [low["x_slide_mm"], low["y_slide_mm"]], 1000.0
        else:
            raise ValueError(f"{Path(path).name}: no cell positions (CenterX_global_px / CenterY_global_px or x_slide_mm / y_slide_mm)")
        c = read_csv(path, usecols=use + xy_cols)
        cid, ok = _cosmx_id(c)
        c, cid = c[ok.to_numpy()], cid[ok.to_numpy()]
    else:
        if "center_x" not in low or "center_y" not in low:
            raise ValueError(f"{Path(path).name}: no cell positions (center_x, center_y)")
        xy_cols, scale = [low["center_x"], low["center_y"]], 1.0
        c = read_csv(path, usecols=[head[0]] + xy_cols)
        cid = c[head[0]].astype(str)
    return cid.to_numpy(str), c[xy_cols].to_numpy(float) * scale


def inspect_flat(kind, src):
    s = _flat_source(kind, src)
    head = read_csv(s["files"]["counts"], nrows=0).columns.tolist()
    ids_cols = [c for c in head if c.lower() in COSMX_IDS] if kind == "cosmx" else head[:1]
    genes = [c for c in head if c not in ids_cols and not CONTROLS.match(str(c))]
    meta = read_csv(s["files"]["cells"], nrows=0).columns.str.lower().tolist()
    n_cells = sum(len(ch) for ch in read_csv(s["files"]["cells"], usecols=[0], chunksize=500000))
    return {"folder": s["folder"], "key": s["key"], "files": s["files"], "n_cells": int(n_cells), "n_genes": len(genes),
            "n_controls": len(head) - len(ids_cols) - len(genes),
            "positions": ("pixels x %.5f um" % COSMX_PX_UM if "centerx_global_px" in meta else "mm" if "x_slide_mm" in meta
                          else "none found") if kind == "cosmx" else ("um" if "center_x" in meta else "none found")}


def inspect_flat_many(kind, entries):
    sl = [inspect_flat(kind, s) for s in flat_sources(kind, entries)]
    return {"slices": sl, "n_cells": sum(x["n_cells"] for x in sl)}


def import_flat(kind, name, src, he=None, registration=None, description="", overwrite=False, progress=print,
                he_kind="H&E", registration_section=None):
    """Import one CosMx slide or MERSCOPE region (see above)."""
    name = _check_name(name, overwrite)
    s = _flat_source(kind, src)
    progress(f"reading {s['key']} ({FLAT_NAMES[kind]})")
    cid, xy, genes, X = flat_cells_counts(kind, s["files"], progress)
    progress(f"{len(cid):,} cells, {len(genes)} genes")
    R = load_registration(registration, registration_section, progress=progress) if registration else None
    if he and R is None:
        progress("  the image waits for a registration (a registration file, or Align with Claude)")
    image, A, img_kind = (he, R, he_kind) if he and R is not None else (None, BLANK, "none")
    return _write_bundle(name, cid, xy, X, genes, image, A, None, description,
                         {"kind": kind, "folder": s["folder"], "files": s["files"],
                          "registration": str(Path(registration).resolve()) if registration else None,
                          "pixel_size_um": COSMX_PX_UM if kind == "cosmx" else None},
                         progress, img_kind, registration=R, image_pending=he if he and R is None else None,
                         pending_kind=he_kind)


# ---------------- H&E only ----------------
IMAGE_ONLY_SUFFIXES = (".tif", ".tiff", ".btf", ".svs", ".ndpi", ".png", ".jpg", ".jpeg")
NOMINAL_UM_PER_PX = 0.5  # stands in when the image does not say its pixel size (shown as "unknown")


def image_pixel_size(path):
    """um per level-0 pixel stored in the image (OME-TIFF, Aperio SVS "MPP", or the TIFF resolution tags in cm or
    inches), or None."""
    from .align import image_um_per_px
    upp = image_um_per_px(path)
    if upp:
        return upp
    try:
        import tifffile
        with tifffile.TiffFile(path) as t:
            p = t.pages[0]
            m = re.search(r"MPP\s*=\s*([0-9.eE+-]+)", p.description or "")
            if m and 0.01 < float(m.group(1)) < 100:
                return float(m.group(1))
            tags = p.tags
            if "XResolution" in tags and "ResolutionUnit" in tags:
                num, den = tags["XResolution"].value
                unit = int(tags["ResolutionUnit"].value)
                per = {2: 25400.0, 3: 10000.0}.get(unit)  # um per inch, per cm
                if per and num and den:
                    upp = per / (num / den)
                    if 0.05 < upp < 50:
                        return upp
    except Exception:
        pass
    return None


def import_image(name, image, um_per_px=None, description="", overwrite=False, progress=print, image_kind="H&E"):
    """A sample of an image only (H&E, or a DAPI / fluorescence image), no cells: regions are drawn on it (e.g. by a
    pathologist before the expression data exist), exported as GeoJSON and given to a later import of the data on the
    same image. um_per_px: the pixel size; read from the image when not given, else unknown (a nominal
    NOMINAL_UM_PER_PX is used and the app shows no micrometers). A non-pyramidal image is copied into the sample
    folder as a pyramid."""
    name = _check_name(name, overwrite)
    src = Path(str(image)).expanduser()
    if not src.exists():
        raise ValueError(f"no file {src}")
    if not src.name.lower().endswith(IMAGE_ONLY_SUFFIXES):
        raise ValueError(f"{src.name}: the image must be a TIFF / OME-TIFF, SVS, NDPI, PNG or JPEG file "
                         "(convert other whole-slide formats, e.g. MRXS or CZI, to OME-TIFF first)")
    upp = float(um_per_px) if um_per_px not in (None, "", 0) else image_pixel_size(src)
    known = bool(upp)
    progress(f"image: {src.name}, " + (f"{upp:.4f} um per pixel" if known else "pixel size unknown"))
    shown, own = str(src.resolve()), False
    try:
        from .render import Slide
        lv = Slide(shown).levels
        flat = len(lv) == 1 and max(lv[0][:2]) > 4096
    except Exception:
        lv, flat = None, True  # PNG / JPEG, or a TIFF the viewer cannot tile
    if flat:
        stage = config.HOME / "importing" / f"{name}_image.ome.tif"
        stage.parent.mkdir(parents=True, exist_ok=True)
        progress("making an image pyramid for the viewer")
        shown = str(visium.pyramid(str(src), stage, upp, progress))
        own = shown != str(src.resolve())
    A = np.array([[1 / (upp or NOMINAL_UM_PER_PX), 0, 0], [0, 1 / (upp or NOMINAL_UM_PER_PX), 0]])
    out = config.SAMPLES / name
    tmp = config.HOME / "importing" / name
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    try:
        if own:
            dst = f"image_{time.strftime('%Y%m%d-%H%M%S')}.ome.tif"
            shutil.move(shown, str(tmp / dst))
            shown = str(out / dst)
        cells = pd.DataFrame({"cell": np.zeros(0, np.int64), "cell_id": np.zeros(0, dtype=object),
                              "x": np.zeros(0), "y": np.zeros(0), "px": np.zeros(0), "py": np.zeros(0),
                              "depth_um": np.zeros(0), "total_counts": np.zeros(0, np.int64)})
        _write_files(tmp, out, name, cells, sp.csr_matrix((0, 0), dtype=np.float32), [], shown, A, description,
                     {"kind": "image", "image": str(src.resolve())}, image_kind, upp or NOMINAL_UM_PER_PX, False,
                     None, None, image_kind)
        m = json.load(open(tmp / "meta.json"))
        m.update(image_only=True, um_per_px_known=known)
        dump_json(m, tmp / "meta.json", indent=1)
        if out.exists():
            from .render import forget
            forget(out)
            shutil.rmtree(out)
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(tmp), str(out))
    finally:
        if tmp.exists():
            shutil.rmtree(tmp, ignore_errors=True)
    progress(f"imported the image as sample {name}: draw and name regions on it")
    return json.load(open(out / "meta.json"))


def image_sample_regions(sample_id, image=None):
    """GeoJSON text of the regions drawn on a sample of an image only (its latest version), to give them to the
    import of the data on the same image; image: that import's image, checked to be the same size."""
    from . import regions
    from .session import Session, placeholder
    m = _meta(sample_id)
    if not m.get("image_only"):
        raise ValueError(f"{sample_id} is not a sample of an image only")
    ph = placeholder(sample_id)
    if not ph:
        raise ValueError(f"no regions drawn on {sample_id} yet")
    s = Session(ph)
    if image:
        a, b = _he_size(m["he_path"]), _he_size(image)
        if tuple(a) != tuple(b):
            raise ValueError(f"the regions of {sample_id} were drawn on an image of {a[0]} x {a[1]} px, this image is "
                             f"{b[0]} x {b[1]} px: they need the same image (the same scan)")
    text, info = regions.to_geojson(s.state()["regions"], s.region_colors(), _he_size(m["he_path"]))
    return text, info


def image_only(meta_or_id):
    """Whether a sample is an image without cells (import_image)."""
    m = _meta(meta_or_id) if isinstance(meta_or_id, str) else meta_or_id
    return bool(m.get("image_only"))


def _write_cells(d, cells):
    """cells.parquet written at once (a temporary file renamed): the app and the agent's process read it while the
    other moves the cells (Session reads it, then notes its time), so half a file or an old read with the new time is
    never seen."""
    osutil.replace_atomic(d / "cells.parquet", lambda tmp: cells.to_parquet(tmp))


def apply_registration_fix(sample_id, correction):
    """Move every cell onto its nucleus on the image: p + A (p - origin) + b in H&E level-0 pixels, the correction
    that insights.registration fitted, plus its "local" field if it has one (regcheck.correction: the local shifts of
    tissue stretched or torn). The positions as imported are kept (px_import, py_import) for
    undo_registration_fix. Regions keep their cells (they store cell ids); only the cells' place on the image moves."""
    from .regcheck import displacement
    d = config.SAMPLES / sample_id
    cells = pd.read_parquet(d / "cells.parquet")
    fresh = "px_import" not in cells  # no correction in effect: this one starts from the placement shown now
    if fresh:
        cells["px_import"], cells["py_import"] = cells.px.to_numpy(), cells.py.to_numpy()
    A, b, o = np.asarray(correction["A"], float), np.asarray(correction["b"], float), np.asarray(correction["origin"], float)
    old = placement(sample_id)
    p = cells[["px", "py"]].to_numpy()
    q = p + displacement(p, correction)
    cells["px"], cells["py"] = q[:, 0], q[:, 1]
    _write_cells(d, cells)
    meta = json.load(open(d / "meta.json"))
    M = np.eye(2) + A  # the corrected placement is again an affine of the cell um (exported as the registration; a local field is not part of it)
    if fresh or not meta.get("placement_affine_import"):  # (a left-over one from before a new registration is stale)
        meta["placement_affine_import"] = old.tolist()
    meta["placement_affine"] = np.c_[M @ old[:, :2], M @ old[:, 2] - A @ o + b].tolist()
    by = " + local correction" if correction.get("local") else " + nuclei correction"
    if by not in (meta.get("registration_by") or ""):
        meta["registration_by"] = (meta.get("registration_by") or "file") + by
    meta.setdefault("registration_fixes", []).append({"correction_px": correction,
                                                      "time": time.strftime("%Y-%m-%dT%H:%M:%S")})
    dump_json(meta, d / "meta.json", indent=1)
    return {"moved_um_median": round(float(np.median(np.hypot(*(q - p).T)) * meta.get("he_um_per_px", 1)), 1),
            "moved_um_max": round(float(np.hypot(*(q - p).T).max() * meta.get("he_um_per_px", 1)), 1)}


def move_piece(sample_id, piece):
    """Move the cells of one torn piece of tissue as piecefit.fit fitted it: q = M (p - center) + center + t (H&E
    level-0 pixels). Kept in registration_fixes (undo_piece_move takes the last one back; undo_registration_fix all)."""
    d = config.SAMPLES / sample_id
    cells = pd.read_parquet(d / "cells.parquet")
    fresh = "px_import" not in cells
    if fresh:
        cells["px_import"], cells["py_import"] = cells.px.to_numpy(), cells.py.to_numpy()
    sel = np.isin(cells.cell.to_numpy(), piece["cells"])
    M, c, t = np.asarray(piece["M"], float), np.asarray(piece["center_px"], float), np.asarray(piece["t_px"], float)
    p = cells.loc[sel, ["px", "py"]].to_numpy()
    q = (p - c) @ M.T + c + t
    cells.loc[sel, "px"], cells.loc[sel, "py"] = q[:, 0], q[:, 1]
    _write_cells(d, cells)
    meta = json.load(open(d / "meta.json"))
    if fresh:  # the placement shown now is where the corrections start (placement_affine)
        meta.pop("placement_affine_import", None)
    if " + piece moves" not in (meta.get("registration_by") or ""):
        meta["registration_by"] = (meta.get("registration_by") or "file") + " + piece moves"
    keep = {k: piece[k] for k in ("id", "region", "n_cells", "angle_deg", "mirrored", "shift_um", "M", "center_px", "t_px")}
    keep["cell_ids"] = cells.cell_id.to_numpy()[sel].tolist()  # by id: row numbers change when a QC filter is applied
    meta.setdefault("registration_fixes", []).append({"piece": keep, "time": time.strftime("%Y-%m-%dT%H:%M:%S")})
    dump_json(meta, d / "meta.json", indent=1)
    mv = np.hypot(*(q - p).T) * meta.get("he_um_per_px", 1)
    return {"moved_cells": int(sel.sum()), "moved_um_median": round(float(np.median(mv)), 1),
            "moved_um_max": round(float(mv.max()), 1)}


def last_piece_move(sample_id):
    fixes = _meta(sample_id).get("registration_fixes") or []
    if not fixes or "piece" not in fixes[-1]:
        raise ValueError("the last registration change of this sample is not a piece move: nothing to undo here "
                         "(undo correction in Review > Registration goes back to the registration as imported)")
    return fixes[-1]["piece"]


def undo_piece_move(sample_id):
    """Put the cells of the last piece moved back (the inverse of its move)."""
    p = last_piece_move(sample_id)
    d = config.SAMPLES / sample_id
    cells = pd.read_parquet(d / "cells.parquet")
    sel = np.zeros(len(cells), bool)
    sel[piece_rows(p, cells.cell_id.to_numpy())] = True
    M, c, t = np.asarray(p["M"], float), np.asarray(p["center_px"], float), np.asarray(p["t_px"], float)
    q = (cells.loc[sel, ["px", "py"]].to_numpy() - c - t) @ np.linalg.inv(M).T + c
    cells.loc[sel, "px"], cells.loc[sel, "py"] = q[:, 0], q[:, 1]
    _write_cells(d, cells)
    meta = json.load(open(d / "meta.json"))
    meta["registration_fixes"].pop()
    if not any("piece" in f for f in meta["registration_fixes"]):
        meta["registration_by"] = (meta.get("registration_by") or "file").replace(" + piece moves", "")
    if not meta["registration_fixes"]:
        meta.pop("registration_fixes")
    dump_json(meta, d / "meta.json", indent=1)
    return {"moved_back": int(sel.sum()), "region": p["region"]}


def piece_rows(piece, cell_ids):
    """The rows of a moved piece's cells in a cell table: by cell id (moves stored before v0.2.43: by row number)."""
    if piece.get("cell_ids") is not None:
        return np.flatnonzero(np.isin(np.asarray(cell_ids).astype(str), np.asarray(piece["cell_ids"]).astype(str)))
    rows = np.asarray(piece.get("cells", []), int)
    return rows[(rows >= 0) & (rows < len(cell_ids))]


def replay_placement(meta, xy, cell_ids):
    """The cells' positions on the image (level-0 pixels) as imported (the placement before any correction) and now:
    the corrections of registration_fixes applied in order to the cells at xy (um), e.g. cells a QC filter brings
    back. Returns (as imported, now)."""
    from .regcheck import displacement
    A0 = np.asarray(meta.get("placement_affine_import") or meta["placement_affine"], float)
    first = xy @ A0[:, :2].T + A0[:, 2]
    p = first.copy()
    for f in meta.get("registration_fixes") or []:
        if "correction_px" in f:
            p = p + displacement(p, f["correction_px"])
        elif "positions" in f:  # a cell positions file: its cells where it put them
            pos = _positions_of(meta.get("sample_id"))
            if pos is not None:
                at = pd.Index(pos.cell_id.astype(str)).get_indexer(np.asarray(cell_ids).astype(str))
                hit = at >= 0
                p[hit] = pos[["px", "py"]].to_numpy(float)[at[hit]]
        else:
            pc = f["piece"]
            rows = piece_rows(pc, cell_ids)
            M, c, t = np.asarray(pc["M"], float), np.asarray(pc["center_px"], float), np.asarray(pc["t_px"], float)
            p[rows] = (p[rows] - c) @ M.T + c + t
    return first, p


def undo_registration_fix(sample_id):
    """Put the cells back where the import placed them (undoing corrections and piece moves)."""
    d = config.SAMPLES / sample_id
    cells = pd.read_parquet(d / "cells.parquet")
    if "px_import" not in cells:
        raise ValueError("the registration of this sample was never corrected")
    cells["px"], cells["py"] = cells.px_import.to_numpy(), cells.py_import.to_numpy()
    _write_cells(d, cells.drop(columns=["px_import", "py_import"]))
    meta = json.load(open(d / "meta.json"))
    meta.pop("registration_fixes", None)
    _drop_positions(meta, sample_id)  # undone: adding the image again does not put it back
    if meta.get("placement_affine_import"):
        meta["placement_affine"] = meta.pop("placement_affine_import")
    meta["registration_by"] = (meta.get("registration_by") or "file").replace(" + nuclei correction", "").replace(
        " + local correction", "").replace(" + piece moves", "").replace(" + cell positions", "")
    dump_json(meta, d / "meta.json", indent=1)
    return {"ok": True}


def _drop_positions(meta, sample_id):
    """The registration is no longer the cell positions file: forget it in meta and remove the sample's copy (adding
    the image again would put its cells back, and a saved annotation would carry it)."""
    meta.pop("registration_positions", None)
    (config.SAMPLES / str(sample_id) / POSITIONS_FILE).unlink(missing_ok=True)


def _positions_of(sample_id):
    f = config.SAMPLES / str(sample_id) / POSITIONS_FILE
    try:
        return pd.read_parquet(f) if sample_id and f.exists() else None
    except (OSError, ValueError):
        return None


def keep_positions(sample_id, path, progress=print):
    """When the registration file `path` is an exported cell positions file: keep its positions in the sample and,
    with the cells on an image, put the cells it lists where it says (apply_positions). Nothing for other files."""
    pos = read_positions(path)
    if pos is None:
        return None
    d = config.SAMPLES / sample_id
    (d / POSITIONS_FILE).parent.mkdir(parents=True, exist_ok=True)
    pos[["cell_id", "px", "py"]].astype({"cell_id": str}).to_parquet(d / POSITIONS_FILE)
    m = _meta(sample_id)
    m["registration_positions"] = {"file": str(Path(path).expanduser().resolve()), "n_cells": int(len(pos))}
    dump_json(m, d / "meta.json", indent=1)
    placed = m.get("he_path") and m.get("registration_affine") and m.get("placement_affine") and np.allclose(
        m["placement_affine"], m["registration_affine"])  # (the cells on the image with this file, not e.g. on DAPI)
    if placed:
        return apply_positions(sample_id, progress)
    progress("registration: the cell positions are used once the image is added")
    return None


def apply_positions(sample_id, progress=print):
    """Put the cells listed in the sample's cell positions file where it says (the others stay on its best affine):
    a correction of the placement (registration_fixes), like a local registration, so Undo correction and a filter
    replay it."""
    pos = _positions_of(sample_id)
    if pos is None:
        return None
    d = config.SAMPLES / sample_id
    cells = pd.read_parquet(d / "cells.parquet")
    at = pd.Index(pos.cell_id.astype(str)).get_indexer(cells.cell_id.astype(str))
    hit = at >= 0
    if not hit.any():
        progress("registration: no cell of the positions file is in this sample (cell ids differ): the best affine is used")
        return {"matched": 0}
    p = cells[["px", "py"]].to_numpy(float)
    q = p.copy()
    q[hit] = pos[["px", "py"]].to_numpy(float)[at[hit]]
    m = _meta(sample_id)
    mv = np.hypot(*(q - p).T) * m.get("he_um_per_px", 1)
    out = {"matched": int(hit.sum()), "of": int(len(cells)), "moved_um_median": round(float(np.median(mv[hit])), 2),
           "moved_um_max": round(float(mv.max()), 2)}
    progress(f"registration: {hit.sum():,} of {len(cells):,} cells placed as in the positions file "
             f"(off the best affine by {out['moved_um_median']} um median, {out['moved_um_max']} um at most)")
    if float(mv.max()) < 1e-3:  # the file is one affine: nothing beyond it
        return out
    if "px_import" not in cells:
        cells["px_import"], cells["py_import"] = p[:, 0], p[:, 1]
        m["placement_affine_import"] = placement(sample_id).tolist()
    cells["px"], cells["py"] = q[:, 0], q[:, 1]
    _write_cells(d, cells)
    if " + cell positions" not in (m.get("registration_by") or ""):
        m["registration_by"] = (m.get("registration_by") or "file") + " + cell positions"
    m.setdefault("registration_fixes", []).append({"positions": {"file": POSITIONS_FILE, "n_cells": int(hit.sum())},
                                                   "time": time.strftime("%Y-%m-%dT%H:%M:%S")})
    dump_json(m, d / "meta.json", indent=1)
    return out


# ---------------- adding the image and the registration later ----------------
def on_image(meta):
    """True when the cells sit on the sample's H&E (or other image) in its pixels: outlines drawn on that image
    (QuPath) then fall on the right cells."""
    return bool(meta.get("he_path")) and meta.get("image_kind") not in (None, "none") and not meta.get("image_pending")


def attach_regions(sample_id, path=None, text=None, source=None):
    """Keep a GeoJSON of outlines drawn on the sample's H&E (e.g. QuPath annotations, or the regions of a sample of
    the image only) with the sample: every new annotation of it starts with these regions. path: the file, or text
    with source (what it came from). Returns the cells each region holds, or None when the H&E still waits for its
    alignment (the file is kept and used once the cells are on the image)."""
    from . import regions
    if text is None:
        text = regions.read_geojson(path)
        source = str(Path(path).expanduser().resolve())
        name = Path(path).name
    else:
        name = source or "the regions"
    pieces, skipped = regions.parse_geojson(text)
    m = _meta(sample_id)
    if not on_image(m):
        (config.SAMPLES / sample_id / "regions.geojson").write_text(text, encoding="utf-8")
        m["regions_geojson"] = {"source": source, "regions": None, "skipped": skipped}
        dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
        return None
    c = pd.read_parquet(config.SAMPLES / sample_id / "cells.parquet", columns=["px", "py"])
    px, py = c.px.to_numpy(), c.py.to_numpy()
    per = {}
    for p in pieces:
        rows = regions.cells_in_polygon(px, py, p["outer"])
        for h in p["holes"]:
            rows = np.setdiff1d(rows, regions.cells_in_polygon(px, py, h))
        per[p["name"]] = per.get(p["name"], 0) + len(rows)
    if not any(per.values()):
        raise ValueError(f"{name}: no outline holds any cell of {sample_id}: was it drawn on this sample's "
                         "H&E (full-resolution pixels), and is the H&E registered?")
    (config.SAMPLES / sample_id / "regions.geojson").write_text(text, encoding="utf-8")
    m = _meta(sample_id)
    m["regions_geojson"] = {"source": source, "regions": per, "skipped": skipped}
    dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
    return per


def shown_image(meta):
    """The image the sample shows, or None. (A sample unloaded with the Unload H&E of 0.2.58 and earlier shows its
    image again: image_unloaded is ignored.)"""
    return meta.get("he_path")


def image_of(sample_id):
    """The image a sample shows now, read from its meta.json (None: no image)."""
    return shown_image(_meta(sample_id))


def _meta(sample_id):
    return json.load(open(config.SAMPLES / sample_id / "meta.json"))


def placement(sample_id):
    """The affine that currently maps cell (x, y) um to the shown image's level-0 pixels (fitted from the cells for
    samples imported before it was stored)."""
    m = _meta(sample_id)
    if m.get("placement_affine"):
        return np.asarray(m["placement_affine"], float)
    c = pd.read_parquet(config.SAMPLES / sample_id / "cells.parquet", columns=["x", "y", "px", "py"])
    X = np.c_[c.x, c.y, np.ones(len(c))]
    return np.linalg.lstsq(X, c[["px", "py"]].to_numpy(), rcond=None)[0].T


def _move_outlines(sample_id, M):
    """Apply the 2x3 map M (old pixels -> new pixels) to every outline stored in pixels for this sample: drawn
    regions in every version of every session, proposed areas and compartments."""
    def mv(poly):
        P = np.asarray(poly, float)
        return (P @ M[:, :2].T + M[:, 2]).tolist() if len(P) else poly
    for d in config.SESSIONS.iterdir() if config.SESSIONS.exists() else []:
        sj = d / "session.json"
        if not sj.exists() or json.load(open(sj)).get("sample_id") != sample_id:
            continue
        for v in (d / "versions").glob("v*.json"):
            st = json.load(open(v))
            ops = st.get("regions", {}).get("ops", [])
            if any(o.get("polygon") for o in ops):
                for o in ops:
                    if o.get("polygon"):
                        o["polygon"] = mv(o["polygon"])
                dump_json(st, v, indent=1)
        f = d / "advice.json"
        if f.exists():
            a = json.load(open(f))
            for c in a.get("compartments", {}).values():
                c["polygons_px"] = [mv(p) for p in c["polygons_px"]]
            for it in a.get("items", []):
                if it.get("action") and it["action"].get("polygons_px"):
                    it["action"]["polygons_px"] = [mv(p) for p in it["action"]["polygons_px"]]
            dump_json(a, f, indent=1)
        f = d / "area_suggestions.json"
        if f.exists():
            a = json.load(open(f))
            for it in a:
                if it.get("outline_px"):
                    it["outline_px"] = mv(it["outline_px"])
            dump_json(a, f, indent=1)


def place_cells(sample_id, A, image, image_kind="H&E", by="file", progress=print, keep_positions=False):
    """Put the cells on `image` with the affine A (cell um -> image level-0 pixels): new pixel positions, outlines
    moved along, the previous placement kept for undo_placement. Refuses an A that puts fewer than MIN_INSIDE of
    the cells inside the image. A new placement replaces a registration by a cell positions file (its copy goes,
    _drop_positions) unless keep_positions: set_image, which puts them back on the new image."""
    d = config.SAMPLES / sample_id
    A = np.asarray(A, float)
    cells = pd.read_parquet(d / "cells.parquet")
    xy = cells[["x", "y"]].to_numpy()
    pxy = xy @ A[:, :2].T + A[:, 2]
    if image:
        W, H = _he_size(image)
        inside = ((pxy[:, 0] >= 0) & (pxy[:, 0] < W) & (pxy[:, 1] >= 0) & (pxy[:, 1] < H)).mean()
        if inside < MIN_INSIDE:
            raise ValueError(f"only {inside:.0%} of the cells fall inside the image ({W} x {H} px) with this "
                             "registration: check the file, the section and that coordinates are in micrometers")
        progress(f"registration: {inside:.1%} of cells inside the image")
    m = _meta(sample_id)
    old = placement(sample_id)
    _keep_shown_image(m, old, image)
    M = np.c_[A[:, :2] @ np.linalg.inv(old[:, :2]), A[:, 2] - A[:, :2] @ np.linalg.inv(old[:, :2]) @ old[:, 2]]
    _move_outlines(sample_id, M)
    _keep_previous(m, sample_id, cells, old)
    cells["px"], cells["py"] = pxy[:, 0], pxy[:, 1]
    _write_cells(d, cells.drop(columns=[c for c in ("px_import", "py_import") if c in cells]))
    m.pop("registration_fixes", None)
    m.pop("placement_affine_import", None)  # belonged to the corrections of the placement replaced here
    if not keep_positions:
        _drop_positions(m, sample_id)
    m.pop("check_pending", None)  # (the cells placed anew: a check pending for the former image no longer applies)
    m.update(placement_affine=A.tolist(), he_path=str(Path(image).resolve()) if image else None,
             image_kind=image_kind if image else "none", he_um_per_px=float(1 / np.sqrt(abs(np.linalg.det(A[:, :2])))),
             registration_by=by)
    if image and m.get("image_pending") and Path(m["image_pending"]).resolve() == Path(image).resolve():
        m["image_pending"] = None
    dump_json(m, d / "meta.json", indent=1)
    return {"placed_on": image, "by": by, "um_per_px": round(m["he_um_per_px"], 4)}


# ---------------- the sample's images: the one the cells are placed on, and others shown in its place ----------------
# One image is the sample's frame (he_path, placement_affine: the cells, regions and corrections live in its pixels).
# The others (meta["images"]: added with their own registration, or the frame before an alignment replaced it; and
# the instrument's morphology images of a Xenium / Atera output, found by themselves) each keep the affine from the
# cells' um to their own pixels; the viewer shows any of them in the frame's place (webapp: warped tiles).
_CHANNELS = {}


def _channel_name(path):
    """A morphology image's name: from its file (ch0001_atp1a1_cd45_e-cadherin -> ATP1A1 / CD45 / E-CADHERIN), or the
    OME channel name of Xenium Ranger's morphology_focus_000N.ome.tif."""
    p = Path(path)
    if p in _CHANNELS:
        return _CHANNELS[p]
    stem = re.sub(r"\.ome$", "", p.stem)
    mt = re.match(r"ch\d{4}_(.+)$", stem)
    name = " / ".join(t.upper() for t in mt.group(1).split("_")) if mt else None
    if not name:
        try:
            import tifffile
            with tifffile.TiffFile(p) as t:
                found = re.findall(r'<Channel[^>]*?Name="([^"]+)"', t.ome_metadata or "")
            num = re.search(r"_(\d{4})$", stem)
            if found and len(found) > 1 and num and int(num.group(1)) < len(found):  # (every file listing all channels)
                found = [found[int(num.group(1))]]
            name = " / ".join(dict.fromkeys(found)) if found else None
        except Exception:
            name = None
    name = name or stem
    _CHANNELS[p] = name
    return name


def _instrument_affine(m, path):
    """Cell um -> pixels of path when it is one of the morphology images of the Xenium / Atera output the sample came
    from (its folder, as _instrument_images lists them), else None."""
    src = m.get("source") or {}
    ps, folder = src.get("pixel_size_um"), src.get("folder")
    if src.get("kind") != "xenium" or not ps or not folder:
        return None
    p, f = Path(path).resolve(), Path(folder).resolve()
    if not (p.parent == f or p.parent.parent == f or p.parent == f / "morphology_focus" or p.parent == f / "morphology_2d"):
        return None
    if not re.match(r"(ch\d{4}_.+|morphology_focus_\d{4}|morphology_focus|morphology_mip)\.ome\.tif$", p.name):
        return None
    return np.array([[1 / float(ps), 0.0, 0.0], [0.0, 1 / float(ps), 0.0]])


def _instrument_images(m):
    """The morphology images of the Xenium / Atera output the sample came from (the DAPI and the other stains: boundary,
    interior RNA and protein), in the instrument's pixels: cell um / pixel size."""
    src = m.get("source") or {}
    morph, ps = src.get("morphology"), src.get("pixel_size_um")
    if src.get("kind") != "xenium" or not morph or not ps:
        return []
    folder = Path(morph).parent
    try:
        files = sorted(f for f in folder.iterdir()
                       if re.match(r"(ch\d{4}_.+|morphology_focus_\d{4}|morphology_focus|morphology_mip)\.ome\.tif$", f.name))
    except OSError:
        return []
    if Path(morph) not in files and Path(morph).is_file():
        files.insert(0, Path(morph))
    A = [[1 / float(ps), 0.0, 0.0], [0.0, 1 / float(ps), 0.0]]
    out = []
    for f in files:
        name = _channel_name(f)
        dapi = "dapi" in name.lower() or f == Path(morph)
        out.append({"id": "inst:" + f.name, "name": "DAPI" if dapi and "dapi" in name.lower() else name,
                    "kind": "DAPI" if dapi else "IF", "path": str(f), "affine": A, "source": "instrument"})
    return out


def _image_id(path):
    """An added image's id, from its file (never reused for another file: the viewer's tiles are kept by it)."""
    return "img-" + hashlib.sha1(str(Path(path).resolve()).encode()).hexdigest()[:10]


def _image_label(kind, path):
    return kind if kind in ("H&E", "DAPI") else _channel_name(path) if path else kind


def images(sample_id, meta=None):
    """The sample's images, the frame first: [{id, name, kind, path, affine (cell um -> its pixels), frame, source}].
    An image waiting for its alignment is not among them."""
    m = meta or _meta(sample_id)
    res = lambda p: str(Path(p).resolve()) if p else None
    seen = {res(m.get("image_pending"))} - {None}
    out = []
    if m.get("he_path") and m.get("image_kind") not in (None, "none"):
        out.append({"id": "main", "name": _image_label(m["image_kind"], m["he_path"]), "kind": m["image_kind"],
                    "path": m["he_path"], "affine": placement(sample_id).tolist(), "frame": True, "source": "frame"})
        seen.add(res(m["he_path"]))
    for x in list(m.get("images") or []) + _instrument_images(m):
        r = res(x.get("path"))
        if r in seen or not x.get("affine"):
            continue
        seen.add(r)
        out.append({**x, "frame": False})
    out = _by_channel(out)
    hidden = set(m.get("images_hidden") or [])  # (discarded images the app finds by itself, or channels of a file)
    out = [x for x in out if x["frame"] or x["id"] not in hidden]
    by_path = {res(x["path"]): x for x in out}
    for x in out:  # an image in the same pixels as another follows it (that one realigned, or the frame moved)
        ref = by_path.get(x.get("same_as"))
        if ref is not None and ref is not x and not ref.get("same_as"):
            x["affine"] = ref["affine"]
    for x in out:  # its placement's fingerprint: tiles of another placement are other tiles (the viewer's cache)
        x["rev"] = hashlib.sha1(json.dumps(np.round(np.asarray(x["affine"], float), 6).tolist()).encode()).hexdigest()[:8]
    names = {}
    for x in out:
        names.setdefault(x["name"], []).append(x)
    for same in names.values():  # two images called alike (two DAPI of one output folder): told apart by their file,
        if len(same) > 1:        # its folder too when the files are called alike (two runs' morphology_focus_0000),
            tags = [Path(x["path"]).name for x in same]  # else numbered
            if len(set(tags)) < len(tags):
                tags = [f"{Path(x['path']).parent.name}/{Path(x['path']).name}" for x in same]
            if len(set(tags)) < len(tags):
                tags = [f"{t}, {i + 1}" for i, t in enumerate(tags)]
            for x, t in zip(same, tags):
                x["name"] = f"{x['name']} ({t})"
    return out


def _by_channel(ims):
    """A fluorescence file of several channels (an OME-TIFF of DAPI and stains) as one image per channel, named after
    its channels: the first keeps the file's entry (the frame stays the frame), the others are "<id>#c<k>"."""
    from . import render
    out = []
    for x in ims:
        names = render.channel_names(x["path"]) if x.get("path") else None
        if not names:
            out.append(x)
            continue
        for k, nm in enumerate(names):
            y = {**x, "channel": k, "name": nm}
            if k:
                y.update(id=f"{x['id']}#c{k}", frame=False)
            out.append(y)
    return out


def _keep_shown_image(m, old, new_image):
    """Before the cells move onto another image: the one shown so far stays among the sample's images (with the
    affine that placed the cells on it), unless the instrument's own images list it already."""
    cur = m.get("he_path")
    if not cur or m.get("image_kind") in (None, "none") or (new_image and Path(cur).resolve() == Path(new_image).resolve()):
        return
    keep = [x for x in (m.get("images") or []) if Path(x["path"]).resolve() != Path(cur).resolve()]
    if new_image:  # the new frame is no longer one of the others
        keep = [x for x in keep if Path(x["path"]).resolve() != Path(new_image).resolve()]
    if not any(Path(x["path"]).resolve() == Path(cur).resolve() for x in _instrument_images(m)):
        keep.append({"id": _image_id(cur), "name": _image_label(m["image_kind"], cur), "kind": m["image_kind"], "path": cur,
                     "affine": np.asarray(old, float).tolist(), "source": "shown before"})
    m["images"] = keep


def add_image(sample_id, path, kind="IF", registration=None, same_as=None, name=None, section=None):
    """Another image of the sample, shown in the frame's place: its affine from a registration file (as for the H&E:
    an affine CSV, a Xenium Explorer matrix, cell positions) or the same pixels as another image of the sample
    (same_as: its id, e.g. an IF stain exported in the DAPI's pixels)."""
    path = str(Path(path).expanduser().resolve())
    _he_size(path)  # readable?
    m = _meta(sample_id)
    ref = None
    if same_as:
        ref = next((x for x in images(sample_id, m) if x["id"] == same_as), None)
        if ref is None:
            raise ValueError(f"no image {same_as} in this sample")
        A = ref["affine"]
    elif registration:
        src = m.get("source") or {}
        A = load_registration(Path(registration).expanduser(), section or src.get("section"),
                              float(src.get("pixel_size_um") or 0.2125), src.get("candidates") or (),
                              lambda *a: None).tolist()
    elif instrument_grid(sample_id, path, m) is not None:  # in the instrument's pixels (its images' size)
        A = instrument_grid(sample_id, path, m).tolist()
    else:
        raise ValueError("give a registration file, or the image whose pixels it shares")
    W, H = _he_size(path)
    xy = pd.read_parquet(config.SAMPLES / sample_id / "cells.parquet", columns=["x", "y"]).to_numpy()
    pxy = xy @ np.asarray(A)[:, :2].T + np.asarray(A)[:, 2]
    inside = ((pxy[:, 0] >= 0) & (pxy[:, 0] < W) & (pxy[:, 1] >= 0) & (pxy[:, 1] < H)).mean()
    if inside < MIN_INSIDE:
        raise ValueError(f"only {inside:.0%} of the cells fall inside this image ({W} x {H} px) with that registration")
    keep = [x for x in (m.get("images") or []) if Path(x["path"]).resolve() != Path(path).resolve()]
    if m.get("images_hidden"):  # (discarded before: shown again, its channels too)
        m["images_hidden"] = [h for h in m["images_hidden"] if h.split("#c")[0] != _image_id(path)]
    keep.append({"id": _image_id(path), "name": name or _image_label(kind, path), "kind": kind, "path": path,
                 "affine": np.asarray(A, float).tolist(), "source": "added",
                 **({"same_as": str(Path(ref["path"]).resolve())} if ref else {})})  # (follows that image: images())
    m["images"] = keep
    dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
    note_image_size(sample_id, path, (W, H))
    return {"added": _image_id(path), "inside": round(float(inside), 3)}


_SIZES_LOCK = __import__("threading").Lock()


def image_sizes(sample_id, meta=None):
    """{resolved path: [width, height]} of the sample's image files (image_sizes.json; meta's image_sizes of 0.2.63
    builds before it had a file of its own)."""
    out = dict((meta or _meta(sample_id)).get("image_sizes") or {})
    try:
        out.update(json.load(open(config.SAMPLES / sample_id / "image_sizes.json", encoding="utf-8")))
    except (OSError, ValueError):
        pass
    return out


def note_image_size(sample_id, path, size):
    """Record an image file's pixel width and height (image_sizes.json, by its resolved path: a file of its own, as the
    viewer writes it from its threads): Locate… takes a file at a new place only when it has them."""
    try:
        k, wh = str(Path(path).resolve()), [int(size[0]), int(size[1])]
        f = config.SAMPLES / sample_id / "image_sizes.json"
        with _SIZES_LOCK:
            try:
                d = json.load(open(f, encoding="utf-8"))
            except (OSError, ValueError):
                d = {}
            if d.get(k) != wh:
                d[k] = wh
                dump_json(d, f, indent=1)
    except (OSError, ValueError, TypeError):
        pass


def relink_image(sample_id, old_path, new_path, unknown_size_ok=False):
    """The same image at a new place (moved, renamed, or copied back from elsewhere): every reference of the sample to
    old_path points to new_path, the placement and the images' ids kept. Checked: the new file reads as an image, its
    pixel size (when both are known) matches, and the cells fall on it with the current placement."""
    m = _meta(sample_id)
    new = str(Path(new_path).expanduser().resolve())
    old = str(old_path)
    res = lambda p: str(Path(p).resolve()) if p else None
    entry = next((x for x in images(sample_id, m) if res(x["path"]) == res(old)), None)
    if entry is None and res(m.get("image_pending")) != res(old):
        raise ValueError(f"{old} is not an image of this sample")
    if res(old) == new:
        raise ValueError("that is the same file: put it back at this place, or choose it where it is now")
    W, H = _he_size(new)  # readable?
    # a file only moved keeps its pixel size: another slide, even of the same scanner and pixel size, does not
    known = image_sizes(sample_id, m).get(res(old))
    if entry is None:  # an image waiting for its alignment: placed anew by it, whatever its size
        known, unknown_size_ok = None, True
    if known and [W, H] != [int(known[0]), int(known[1])]:
        raise ValueError(f"this image is {W} x {H} pixels, the one it replaces {known[0]} x {known[1]}: it is not the "
                         "same image (another one: Add it)")
    if not known and not unknown_size_ok:
        raise ValueError(f"SIZE_UNKNOWN: the size of the image it replaces was not recorded, so the app cannot tell "
                         f"whether this file ({W} x {H} pixels) is the same image")
    if entry is not None:
        A = np.asarray(entry["affine"], float)
        xy = pd.read_parquet(config.SAMPLES / sample_id / "cells.parquet", columns=["x", "y"]).to_numpy()
        pxy = xy @ A[:, :2].T + A[:, 2]
        inside = float(((pxy[:, 0] >= 0) & (pxy[:, 0] < W) & (pxy[:, 1] >= 0) & (pxy[:, 1] < H)).mean())
        if inside < MIN_INSIDE:
            raise ValueError(f"only {inside:.0%} of the cells fall on this image ({W} x {H} px) where the old one was: "
                             "it is not the same image (to use another image, Add it)")
        if entry.get("frame") and m.get("he_um_per_px"):
            upp = image_pixel_size(new)
            if upp and abs(upp / float(m["he_um_per_px"]) - 1) > 0.05:  # (he_um_per_px may be fitted from a registration)
                raise ValueError(f"this image has {upp:.4g} um per pixel, the old one {float(m['he_um_per_px']):.4g}: "
                                 "it is not the same image (to use another image, Add it)")
    else:
        inside = None
    # every record of the sample that names the old file names the new one: meta.json (the image, the added images,
    # the registration check's key), regcheck.json (the windows of the check: read from the image again for a local
    # registration), the alignment's files; ids are not paths, so hidden channels and tiles follow
    olds = {json.dumps(x)[1:-1] for x in {old, res(old)} if x}
    new_j = json.dumps(new)[1:-1]

    def swapped(text):
        for o in olds:
            text = text.replace(f'"{o}"', f'"{new_j}"').replace(f':{o}"', f':{new_j}"')  # (whole values; a key's end)
        return text
    sd = config.SAMPLES / sample_id
    m = _meta(sample_id)
    history = m.pop("image_relinks", [])  # (earlier relinks keep what they say)
    meta_new = json.loads(swapped(json.dumps(m)))
    if meta_new == m:
        raise ValueError("this image comes with the instrument's output: it is found again with the output's folder, "
                         "not one by one")
    writes = []  # every change worked out first, then written: a refusal leaves nothing half done
    for f in sorted(sd.rglob("*.json")):
        if f.name == "meta.json" and f.parent == sd:
            continue
        try:
            if f.stat().st_size > 64 << 20:
                continue
            text = f.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        t2 = swapped(text)
        if t2 != text:
            json.loads(t2)  # (still JSON)
            writes.append((f, t2))
    for f, t2 in writes:
        tmp = f.with_suffix(".relink")
        tmp.write_text(t2, encoding="utf-8")
        os.replace(tmp, f)
    meta_new["image_relinks"] = history + [{"from": old, "to": new, "time": time.strftime("%Y-%m-%d %H:%M"),
                                            "files": ["meta.json"] + [str(f.relative_to(sd)) for f, _ in writes]}]
    dump_json(meta_new, sd / "meta.json", indent=1)
    note_image_size(sample_id, new, (W, H))
    return {"relinked": new, "inside": None if inside is None else round(inside, 3)}


def cancel_pending(sample_id):
    """Forget the image waiting for its alignment (the file stays where it is): the cells stay where they are, on the
    image they are placed on (or on none); the alignment candidates found for it go too."""
    m = _meta(sample_id)
    pend = m.get("image_pending")
    if not pend:
        raise ValueError("no image is waiting for its alignment")
    m["image_pending"] = None
    m.pop("image_pending_kind", None)
    dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
    cf = config.SAMPLES / sample_id / "align" / "candidates.json"
    try:
        if Path(json.load(open(cf, encoding="utf-8")).get("image", "")).resolve() == Path(pend).resolve():
            cf.unlink()
    except (OSError, ValueError):
        pass
    return {"discarded": pend}


def same_size_image(sample_id, path):
    """The sample's image the file at path has the size of (in pixels: its width and height at full resolution), the
    frame first, or None; and the file's size. An image of the same size is in all likelihood in the same pixels
    (another channel or stain of the same scan)."""
    W, H = _he_size(path)
    target = str(Path(path).expanduser().resolve())
    for x in images(sample_id):
        if "#c" in x["id"] or str(Path(x["path"]).resolve()) == target:
            continue
        try:
            if _he_size(x["path"]) == (W, H):
                return x, (W, H)
        except Exception:
            continue
    return None, (W, H)


def remove_images(sample_id, ids, progress=print):
    """Take images out of the sample (Steps → Image → Discard); their files stay where they are. An added image (or
    one shown before) all of whose channels go is dropped from the list; the instrument's images and single channels
    of a file are hidden (adding the file again shows them). The image the cells are placed on ("main"): the cells
    move onto the first image left, by its own registration (its channel 0 when it has several), else onto no image
    (a blank background); the image they leave is not kept as "shown before"."""
    m = _meta(sample_id)
    ims = images(sample_id, m)
    by_id = {x["id"]: x for x in ims}
    ids = list(dict.fromkeys(str(i) for i in ids))
    bad = [i for i in ids if i not in by_id]
    if bad:
        raise ValueError(f"no image {', '.join(bad)} in this sample")
    if not ids:
        raise ValueError("choose the images to discard")
    gone = set(ids)
    out = {"discarded": [by_id[i]["name"] for i in ids], "cells_moved_to": None}
    if "main" in gone:
        left = [x for x in ims if x["id"] not in gone and not x["id"].startswith("main#c")]
        nxt = next((x for x in left if "#c" not in x["id"]), None) or (left[0] if left else None)
        old = m.get("he_path")
        if nxt is not None:
            place_cells(sample_id, nxt["affine"], nxt["path"], nxt["kind"] if nxt["kind"] in ("H&E", "DAPI") else "IF",
                        by="file", progress=progress)
            out["cells_moved_to"] = nxt["name"]
        else:  # no image left: the cells stay where they are (their pixels, outlines and regions too) on a blank
            m = _meta(sample_id)  # background, so the viewer has nothing to read again; Undo puts the image back
            _keep_previous(m, sample_id, pd.read_parquet(config.SAMPLES / sample_id / "cells.parquet"), placement(sample_id))
            m.update(he_path=None, image_kind="none")
            dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
        m = _meta(sample_id)
        if old:  # (not kept among the others)
            m["images"] = [x for x in (m.get("images") or []) if Path(x["path"]).resolve() != Path(old).resolve()]
    hidden = set(m.get("images_hidden") or [])
    if "main" in gone:  # (the channels of the image left are not those of the new one)
        hidden = {h for h in hidden if not h.startswith("main#c")}
        old = by_id["main"]["path"]  # the instrument's image the cells left: found by itself again, so hidden
        hidden |= {x["id"] for x in _instrument_images(m) if Path(x["path"]).resolve() == Path(old).resolve()}
    added = {x["id"]: x for x in (m.get("images") or [])}
    for i in ids:
        if i == "main" or (i.startswith("main#c") and "main" in gone):
            continue
        base = i.split("#c")[0]
        family = [x["id"] for x in ims if x["id"].split("#c")[0] == base]
        if base in added and all(f in gone for f in family):
            m["images"] = [x for x in (m.get("images") or []) if x["id"] != base]
            hidden = {h for h in hidden if h.split("#c")[0] != base}  # (its channels hidden before too)
        else:
            hidden.add(i)
    # a file discarded that is also one of the instrument's images (added by hand as well, e.g. a Xenium stain in the
    # DAPI's pixels): its instrument copy, found by itself, is hidden too, or it would come back
    files = {str(Path(by_id[i]["path"]).resolve()) for i in ids if "#c" not in i}
    hidden |= {x["id"] for x in _instrument_images(m) if str(Path(x["path"]).resolve()) in files}
    m["images_hidden"] = sorted(hidden)
    dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
    return out


def remove_image(sample_id, image_id):
    """Forget an added image (or one shown before); the instrument's images and the frame stay."""
    m = _meta(sample_id)
    image_id = str(image_id).split("#c")[0]  # (a channel of an added file: the file)
    keep = [x for x in (m.get("images") or []) if x["id"] != image_id]
    if len(keep) == len(m.get("images") or []):
        raise ValueError(f"{image_id} is not an image added to this sample")
    m["images"] = keep
    dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
    return {"removed": image_id}


def _check_of_placement(m, sample_id):
    """The alignment check of the placement in place, to keep for Undo: made on these cells (its key is the cells'
    file's now), or Align automatically's on this image with corrections since (registration_by "auto + ..."); else
    None (an older placement's, e.g. before a registration file: Undo must not bring it back for another one)."""
    from . import regcheck
    ac = m.get("alignment_check")
    if not ac:
        return None
    img = image_of(sample_id)
    key = str(ac.get("key") or "")
    if img and (key == regcheck._key(sample_id, img) or
                (str(m.get("registration_by") or "").startswith("auto") and key.endswith(f":{img}"))):
        return ac
    return None


PREVIOUS_CELLS = "align/placement_previous.parquet"  # the cells' positions of a corrected placement replaced, for Undo
PREVIOUS_POSITIONS = "align/placement_previous_positions.parquet"  # (its cell positions file's copy)
FIX_META = ("registration_fixes", "placement_affine_import", "registration_local", "registration_positions")


def _keep_previous(m, sample_id, cells, old):
    """Keep the placement in place (meta's placement_previous) before the cells move: its affine, image and check, and
    when it was corrected (a local registration, piece moves, a cell positions file: no affine) every cell's position
    and the corrections, which undo_placement puts back as they were."""
    d = config.SAMPLES / sample_id
    m["placement_previous"] = {k: m.get(k) for k in ("placement_affine", "he_path", "image_kind", "he_um_per_px",
                                                     "image_pending", "registration_affine", "registration_by")}
    m["placement_previous"]["alignment_check"] = _check_of_placement(m, sample_id)  # (Undo: its check comes back too)
    m["placement_previous"]["placement_affine"] = np.asarray(old, float).tolist()
    (d / PREVIOUS_CELLS).unlink(missing_ok=True)
    (d / PREVIOUS_POSITIONS).unlink(missing_ok=True)
    if "px_import" in cells and m.get("registration_fixes"):
        (d / PREVIOUS_CELLS).parent.mkdir(parents=True, exist_ok=True)
        osutil.replace_atomic(d / PREVIOUS_CELLS, lambda tmp: cells[["cell_id", "px", "py", "px_import", "py_import"]]
                              .to_parquet(tmp))
        if (d / POSITIONS_FILE).exists():
            shutil.copy2(d / POSITIONS_FILE, d / PREVIOUS_POSITIONS)
        fix = {k: m[k] for k in FIX_META if k in m}
        if "registration_local" in fix:  # (made on these cells: Undo gives it the key of the cells put back)
            fix["registration_local_current"] = (fix["registration_local"] or {}).get("key") == _check_key(sample_id)
        m["placement_previous"]["corrected"] = fix


def _check_key(sample_id):
    from . import regcheck
    img = image_of(sample_id)
    return regcheck._key(sample_id, img) if img else None


def _put_back_corrected(sample_id, fix, kept, positions):
    """The cells where the corrected placement had them (undo_placement): their positions kept (kept), by cell id; a
    cell not kept (brought back by a filter since) placed by replaying the corrections; its cell positions file's copy
    (positions: its bytes) back. Returns meta's keys to set."""
    d = config.SAMPLES / sample_id
    cells = pd.read_parquet(d / "cells.parquet")
    if positions is not None:
        (d / POSITIONS_FILE).parent.mkdir(parents=True, exist_ok=True)
        osutil.replace_atomic(d / POSITIONS_FILE, lambda tmp: Path(tmp).write_bytes(positions))
    at = pd.Index(kept.cell_id.astype(str)).get_indexer(cells.cell_id.astype(str))
    hit = at >= 0
    meta = dict(_meta(sample_id), **{k: fix[k] for k in FIX_META if k in fix}, sample_id=sample_id)
    first, now = (None, None)
    if not hit.all():
        first, now = replay_placement(meta, cells[["x", "y"]].to_numpy(float), cells.cell_id.to_numpy())
    for col, src in (("px", 0), ("py", 1), ("px_import", 0), ("py_import", 1)):
        v = np.empty(len(cells))
        v[hit] = kept[col].to_numpy(float)[at[hit]]
        if not hit.all():
            v[~hit] = (now if col in ("px", "py") else first)[~hit, src]
        cells[col] = v
    _write_cells(d, cells)
    return {k: fix[k] for k in FIX_META if k in fix}


def undo_placement(sample_id):
    """Back to the placement before the last place_cells (a corrected one with its corrections: every cell where it
    was)."""
    m = _meta(sample_id)
    prev = m.get("placement_previous")
    if not prev:
        raise ValueError("there is no earlier placement to go back to")
    d = config.SAMPLES / sample_id
    fix = prev.get("corrected") if (d / PREVIOUS_CELLS).exists() else None
    if fix:  # (read first: place_cells keeps the placement it replaces in their place)
        kept = pd.read_parquet(d / PREVIOUS_CELLS)
        positions = (d / PREVIOUS_POSITIONS).read_bytes() if (d / PREVIOUS_POSITIONS).exists() else None
    r = place_cells(sample_id, prev["placement_affine"], prev.get("he_path"), prev.get("image_kind") or "H&E",
                    by=prev.get("registration_by") or "file", progress=lambda *a: None)
    m = _meta(sample_id)
    if fix:
        m.update(_put_back_corrected(sample_id, fix, kept, positions))
        if fix.get("registration_local_current") and m.get("registration_local"):  # (its key: the cells' file's now)
            m["registration_local"] = dict(m["registration_local"], key=_check_key(sample_id))
        else:
            m.pop("registration_local", None)
    (d / PREVIOUS_CELLS).unlink(missing_ok=True)
    (d / PREVIOUS_POSITIONS).unlink(missing_ok=True)
    m.update(image_pending=prev.get("image_pending"), registration_affine=prev.get("registration_affine"),
             placement_previous=None)
    if "alignment_check" in prev:  # the check of the placement put back (an earlier Align automatically's, say), not
        ac = prev["alignment_check"]  # the undone alignment's: same cells, same image, so it holds for the new file
        if ac:
            from . import regcheck
            m["alignment_check"] = dict(ac, key=regcheck._key(sample_id, image_of(sample_id)))
        else:
            m.pop("alignment_check", None)
    dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
    return r


def kind_of_image(path, kind="H&E"):
    """The kind an image file is: an H&E (RGB) as asked; a fluorescence file (not RGB) is not an H&E, whatever was
    chosen: "DAPI" when its first channel is a DAPI (or it has one channel), else "IF"."""
    from . import render
    try:
        if render.slide(str(path)).rgb:
            return kind
    except Exception:
        return kind
    if kind not in ("H&E", None, ""):
        return kind
    names = render.channel_names(str(path)) or []
    return "DAPI" if not names or len(names) == 1 or "dapi" in names[0].lower() else "IF"


def instrument_grid(sample_id, path, m=None):
    """Cell um -> pixels of path when the file has the size of the instrument's morphology images (Xenium / Atera: the
    DAPI's width and height, recorded or read) and, when its file says, their pixel size: it is in the instrument's
    pixels (another export of the same scan, e.g. a multi-channel file made from them), wherever it is. Else None.
    The registration check that follows (mark_check) tells a wrong guess."""
    m = m or _meta(sample_id)
    src = m.get("source") or {}
    ps = src.get("pixel_size_um")
    if src.get("kind") != "xenium" or not ps:
        return None
    inst = [str(Path(x["path"]).resolve()) for x in _instrument_images(m)]
    sizes = image_sizes(sample_id, m)
    dims = {tuple(sizes[p]) for p in inst if p in sizes}
    if not dims:
        for p in inst[:1]:
            try:
                dims.add(tuple(_he_size(p)))
            except Exception:
                pass
    try:
        if tuple(_he_size(path)) not in dims:
            return None
        upp = image_pixel_size(path)
    except Exception:
        return None
    if upp and abs(upp / float(ps) - 1) > 0.02:
        return None
    return np.array([[1 / float(ps), 0.0, 0.0], [0.0, 1 / float(ps), 0.0]])


def mark_check(sample_id, why="instrument"):
    """The cells were put on an image without measuring it (the instrument's own DAPI / stain, by their coordinates):
    the page runs the registration check (cells against nuclei) once, as for a registration file; a DAPI of another
    run, given or copied into the output folder, then shows as far off its nuclei."""
    mf = config.SAMPLES / sample_id / "meta.json"
    m = _meta(sample_id)
    m["check_pending"] = why
    dump_json(m, mf, indent=1)


def set_image(sample_id, path, kind="H&E", progress=print, reuse_registration=True):
    """Add (or replace) the sample's image. With a registration already known the cells move onto it at once (the
    same image again, e.g. moved); otherwise, or with reuse_registration=False (another image: the app's Image window,
    whose registration file or alignment comes next), it waits (image_pending) for set_registration or an alignment."""
    path = str(Path(path).expanduser().resolve())
    _he_size(path)  # readable?
    kind = kind_of_image(path, kind)  # (a fluorescence file chosen as an H&E: its nuclei are read as a DAPI's)
    m = _meta(sample_id)
    inst = _instrument_affine(m, path)
    if inst is None:  # the size of the instrument's images (e.g. a multi-channel file made from them): its pixels
        inst = instrument_grid(sample_id, path, m)
    if inst is not None:  # the instrument's own DAPI / stain: in its pixels, no registration or alignment to wait for
        r = place_cells(sample_id, inst, path, kind if kind != "H&E" else "DAPI", by="file", progress=progress)
        m = _meta(sample_id)
        if not (m.get("source") or {}).get("morphology"):  # (imported without it: its other stains listed from now on)
            m["source"]["morphology"] = path
            dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
        if kind == "DAPI" or "dapi" in Path(path).name.lower() or Path(path).name.startswith("morphology_focus") \
                or "dapi" in ((__import__("stagent.render", fromlist=["x"]).channel_names(path) or [""])[0]).lower():
            mark_check(sample_id)  # (checked once that it is these cells' image; on nuclei, so the DAPI only)
        return r
    if m.get("registration_affine") and reuse_registration:
        r = place_cells(sample_id, m["registration_affine"], path, kind, by=m.get("registration_by") or "file",
                        progress=progress, keep_positions=True)
        if m.get("registration_positions"):  # the registration was a cell positions file: its cells where it puts them
            apply_positions(sample_id, progress)
        return r
    m["image_pending"] = path
    m["image_pending_kind"] = kind
    dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
    return {"pending": path}


def set_registration(sample_id, path, section=None, progress=print):
    """Add the registration file; with an image (pending or shown) the cells move onto it at once."""
    m = _meta(sample_id)
    before = {k: m.get(k) for k in ("registration_affine", "registration_by")}
    src = m.get("source") or {}
    R = load_registration(Path(path).expanduser(), section if section else src.get("section"),
                          float(src.get("pixel_size_um") or 0.2125), src.get("candidates") or (), progress)
    m["registration_affine"], m["registration_by"] = R.tolist(), "file"
    _drop_positions(m, sample_id)  # (keep_positions sets it again for a cell positions file)
    src["registration"] = str(Path(path).expanduser().resolve())
    m["source"] = src
    dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
    image = m.get("image_pending") or (m.get("he_path") if m.get("image_kind") == "H&E" else None)
    if not image:
        keep_positions(sample_id, path, progress)  # a cell positions file: kept until the image comes
        return {"stored": True, "note": "import the image to see the cells on it"}
    r = place_cells(sample_id, R, image, m.get("image_pending_kind") or "H&E", by="file", progress=progress)
    m = _meta(sample_id)  # undo goes back to before this file, registration included
    m["placement_previous"].update(before)
    dump_json(m, config.SAMPLES / sample_id / "meta.json", indent=1)
    keep_positions(sample_id, path, progress)
    return r


# ---------------- several slices at once (a project) ----------------
def section_metadata(paths, section_column, value, max_values=60):
    """obs columns of h5ad file(s) that hold one value within a section (condition, day, mouse, ...): {column: value}.
    Several files (one per lineage, or one per section) are read together: only the cells of the section count."""
    seen = {}
    for path in [paths] if isinstance(paths, (str, Path)) else paths:
        with h5py.File(as_h5ad(path), "r") as h:
            obs = h["obs"]
            if section_column not in obs:
                continue
            rows = np.array([str(v) for v in _read_column(obs[section_column])]) == str(value)
            if not rows.any():
                continue
            for c in obs.keys():
                if c in ("_index", obs.attrs.get("_index"), section_column) or c.startswith("__"):
                    continue
                g = obs[c]
                categorical = isinstance(g, h5py.Group) and "categories" in g
                if not categorical and not (isinstance(g, h5py.Dataset) and g.dtype.kind in "SOU"):
                    continue
                if categorical and len(g["categories"]) > max_values:
                    continue
                seen.setdefault(c, set()).update(str(v) for v in np.asarray(_read_column(g), dtype=object)[rows])
    return {c: v.pop() for c, v in seen.items() if len(v) == 1}


def _image_table(path):
    """{section: image path} from a two-column table (CSV or TSV: section, image)."""
    sep = "\t" if str(path).lower().endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(path, sep=sep, dtype=str, header=None).dropna()
    if df.iloc[0, 0].lower() in ("section", "sample", "slice", "donor_id"):  # a header line
        df = df.iloc[1:]
    return {str(a).strip(): str(b).strip() for a, b in zip(df.iloc[:, 0], df.iloc[:, 1])}


def _slice_images(he, keys):
    """{slice key: image path}: one image for all slices, one image per slice in the order of the slices, or a table
    (CSV / TSV: section, image)."""
    if not he:
        return {}
    files = [he] if isinstance(he, (str, Path)) else [str(p) for p in he if str(p).strip()]
    if len(files) == 1 and str(files[0]).lower().endswith((".csv", ".tsv", ".txt")):
        table = _image_table(files[0])
        return {k: table.get(k) for k in keys}
    if len(files) == 1:
        return {k: str(files[0]) for k in keys}
    if len(files) != len(keys):
        raise ValueError(f"{len(files)} images for {len(keys)} slices: give one image for all slices, or one per slice "
                         "in the order of the slices")
    return dict(zip(keys, files))


def _slice_registrations(registration, keys):
    """{slice key: (registration file, row)}: one file for all slices (its row of the slice: the row naming it, or its
    only row), or one file per slice in the order of the slices."""
    if not registration:
        return {}
    files = [registration] if isinstance(registration, (str, Path)) else [str(p) for p in registration if str(p).strip()]
    if len(files) == 1:
        return {k: (str(files[0]), k) for k in keys}
    if len(files) != len(keys):
        raise ValueError(f"{len(files)} registration files for {len(keys)} slices: give one file for all slices (one row "
                         "per slice), or one per slice in the order of the slices")
    return {k: (f, None) for k, f in zip(keys, files)}


def import_project(project, kind, sources, sections=None, section_column=None, he=None, registration=None,
                   he_kind="H&E", region_column=None, description="", overwrite=False, progress=print):
    """Several slices as one project, one sample per slice. kind "h5ad": sources = h5ad file(s) holding the slices,
    sections = the values of section_column to import. kind "xenium", "cosmx" or "merfish": sources = output folders
    or files, one slice per folder / name prefix.
    he: one image for all, one image per slice in the order of the slices, or a table (CSV/TSV: section or folder
    name, image path). registration: one file for all slices (one row per slice, matched by its name) or one file per
    slice in the order of the slices. Images without a registration wait for an alignment."""
    from . import projects
    project = _check_name(project, True)
    items = ([str(s) for s in sections] if kind == "h5ad" else flat_sources(kind, sources) if kind in FLAT_FILES
             else xenium_sources(sources))
    keys = [item if kind == "h5ad" else item["key"] for item in items]
    # checked before importing anything, so a wrong number of files or a clash of names stops the import early
    images = _slice_images(he, keys)
    regs = _slice_registrations(registration, keys)
    names = [projects.slice_name(project, key) for key in keys]
    for key, name in zip(keys, names):
        if names.count(name) > 1:
            raise ValueError(f"two slices would get the sample name {name!r} ({key!r} and another): rename the "
                             "sections or folders so that they differ")
        _check_name(name, overwrite)
    done = []
    try:
        for i, (item, key, name) in enumerate(zip(items, keys, names)):
            image = images.get(key)
            reg, reg_row = regs.get(key, (None, None))
            progress(f"slice {i + 1} of {len(items)}: {key}")
            say = lambda m: progress(f"  {m}")
            if kind == "h5ad":
                import_sample(name, sources, image, reg, section_column, item, region_column=region_column,
                              description=description, overwrite=overwrite, progress=say, he_kind=he_kind,
                              registration_section=reg_row)
                meta = section_metadata(sources, section_column, item) if section_column else {}
            elif kind in FLAT_FILES:
                import_flat(kind, name, item, he=image, registration=reg, description=description,
                            overwrite=overwrite, progress=say, he_kind=he_kind, registration_section=reg_row)
                meta = {}
            else:
                import_xenium(name, item, he=image, registration=reg, description=description, overwrite=overwrite,
                              progress=say, he_kind=he_kind, registration_section=reg_row)
                meta = {}
            done.append((name, key, meta))
    except BaseException:  # the slices imported so far go too: the import can be run again as it was
        remove_samples([n for n, _, _ in done])
        raise
    try:  # the slices' genes in one order (CosMx and Xenium exports can list them in another)
        for sid, like in projects.panel_plan(project, [n for n, _, _ in done]).items():
            progress(f"{sid}: the genes in the order of {like}")
            projects.reorder_genes(sid, like)
    except ValueError as e:
        raise ValueError(f"{e} (the slices were imported as samples of their own)") from None
    p = projects.save(project, project, done)
    progress(f"project {project}: {len(done)} slices")
    return p
