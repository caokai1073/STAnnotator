"""Main web app: pick a sample, annotate it, view the result on the H&E, and talk to the agent.

Run:  python -m stagent.webapp [--port 8765]
Then open http://localhost:8765 (forward the port from the server first).

Everything runs on this server. The chat box calls the locally installed Claude Code CLI in print mode with
the logged-in account (no API key); its only tools are this app's MCP tools, served at /mcp by this same
process, so the agent and the viewer share one session object. The conflict review page is at /review.
"""
import argparse, asyncio, colorsys, contextlib, hashlib, io, json, math, os, platform, re, shutil, sys, threading, time, uuid
from collections import OrderedDict
from pathlib import Path
import numpy as np, pandas as pd
from PIL import Image, ImageDraw
from scipy.spatial import cKDTree
from starlette.applications import Starlette
from starlette.requests import Request
from starlette.responses import FileResponse, JSONResponse, Response, StreamingResponse
from starlette.routing import Mount, Route
from starlette.staticfiles import StaticFiles
from . import config, vocab, mcp_server, review_app, render
from .review_app import attachment
mcp_server.SAME_PROCESS = True  # its tools served at /mcp run on this event loop: they cannot wait for a review
from . import markers, markerqc, plausibility, claudelink, claudereview, importer, advice, niches, embedding
from . import communication, jobs, projects, regcheck, visium, osutil, align
from .session import Session, knn_mode, list_samples, list_sessions, panel_genes, filtered_genes, NOT_ANNOTATED
from .osutil import dump_json

STATIC = Path(__file__).parent / "static"
TILE, MARGIN_PX, CELL_RADIUS_UM = 512, 400, 3.45  # dot radius: about a cell's radius
CHAT_MCP = config.CHAT_MCP
JOBS: dict = {}
_views: dict = {}


def _json(obj, status=200):
    return review_app._json(obj, status)


_FREED = threading.Event()  # something big was let go: the idle check hands the memory back to the system


class LRU(OrderedDict):
    """A cache of the last n results (and, with max_bytes, of at most that many bytes of bytes values). Tile requests
    (threadpool), imports and the agent's replacements (their own threads) use one at once: changes and sweeps hold
    its lock (an OrderedDict changed while another thread loops over it raises)."""
    def __init__(self, n, max_bytes=None):
        super().__init__(); self.n = n; self.max_bytes = max_bytes; self.nbytes = 0; self.lock = threading.Lock()

    @staticmethod
    def _size(v):
        return len(v) if isinstance(v, (bytes, bytearray)) else 0

    epoch = 0  # raised by drop() and clear(): a value computed before them is not put back afterwards

    def get_or(self, key, fn):
        with self.lock:
            if key in self:
                self.move_to_end(key)
                return self[key]
            epoch = self.epoch
        v = fn()
        with self.lock:
            if self.epoch != epoch:  # dropped while it was computed: it may be stale; given once, not kept
                return v
            if key in self:
                self.nbytes -= self._size(self[key])
            self[key] = v
            self.nbytes += self._size(v)
            while len(self) > 1 and (len(self) > self.n or (self.max_bytes and self.nbytes > self.max_bytes)):
                _, old = self.popitem(last=False)
                self.nbytes -= self._size(old)
                _FREED.set()
        return v

    def drop(self, pred):
        """Remove the entries whose key pred(key) is true."""
        with self.lock:
            self.epoch += 1
            for k in [k for k in self if pred(k)]:
                self.nbytes -= self._size(self[k])
                del self[k]
                _FREED.set()

    def clear(self):
        with self.lock:
            self.epoch += 1
            super().clear()
            self.nbytes = 0
            _FREED.set()


# image tiles and cell overlays: at most 3,000 each and 200 MB each (an H&E viewed at many places would otherwise keep
# several hundred MB until Refresh)
_tiles, _overlays, _colors = LRU(3000, 200 << 20), LRU(3000, 200 << 20), LRU(40)


def _idle_release(every=120):
    """Every `every` s: when something big was let go (tiles, an annotation, a finished run) and no run is going, the
    memory is handed back to the system (as Refresh does), so the app does not stay as large as at its peak."""
    while True:
        time.sleep(every)
        if not _FREED.is_set() or any(not j.get("done") for j in list(JOBS.values())):
            continue
        _FREED.clear()
        try:
            config.release_memory()
        except Exception:
            pass


# ---------------- H&E pyramid and sample geometry ----------------



def offers_locate(meta):
    """Whether Steps → Image offers Locate… for the sample's image (the step shows it: not an H&E-only sample, not
    Visium / Stereo-seq, not the instrument's own DAPI shown without an H&E)."""
    src = (meta.get("source") or {}).get("kind", "")
    return bool(meta.get("he_path")) and not meta.get("image_only") and not src.startswith("visium") and src != "stereoseq" \
        and not (meta.get("image_kind") not in ("H&E", None, "none") and not meta.get("registration_by"))


def image_error_text(path, e, where="main"):
    """where: "locate" (the image the cells are on, Steps → Image offers Locate…), "main" (it does not), "layer" (an
    added image)."""
    """What to tell the user when the sample's image cannot be opened: e an OSError (moved, no permission, locked) or
    any other failure to read it (a file still being copied or synced, a damaged file, not an image the app reads)."""
    import errno
    from .render import IncompleteImage
    if isinstance(e, IncompleteImage):
        return (f"The image {path} is incomplete: {e}. It is probably still being copied or synced. The cells are "
                "shown without it; click Refresh when the copy has finished.")
    if not isinstance(e, OSError):
        return (f"The image {path} cannot be read as an image ({e}): it may still be copying or "
                "syncing, be damaged, or not be a TIFF / OME-TIFF. The cells are shown without it; click Refresh once "
                "the file is complete, or import the image again (Import > Image of this sample).")
    if isinstance(e, FileNotFoundError):
        return (f"The image {path} is no longer there (moved, renamed or deleted): the cells are shown without it. "
                + {"locate": "Put it back, or find it where it is now: Steps > Image > Locate….",
                   "layer": "Put it back, or Discard it (Steps > Image > Discard) and Add it again from its new place."
                   }.get(where, "Put it back, or import the image again from its new place."))
    if e.errno in (errno.EPERM, errno.EACCES) and sys.platform == "darwin":
        return (f"macOS does not let STAnnotator read the image {path}. Allow it in System Settings > Privacy & "
                "Security > Files and Folders > STAnnotator (the folder it is in, e.g. Downloads), or Full Disk "
                "Access, then click Refresh. Until then the cells are shown without the image.")
    return f"The image {path} cannot be read ({e.strerror or e}): the cells are shown without it."


class SampleView:
    """Virtual image = the sample's bounding box on its H&E slide (the slide holds two sections)."""

    def __init__(self, sample_id):
        meta = json.load(open(config.SAMPLES / sample_id / "meta.json"))
        self.sample_id = sample_id
        self.um_per_px = float(meta.get("he_um_per_px", config.HE_UM_PER_PX))
        self.image_kind = meta.get("image_kind", "H&E")
        self.image_error = None
        self.he_path = meta.get("he_path")
        try:
            self.slide = render.slide(meta.get("he_path"))
        except Exception as e:  # the image cannot be read (missing, no permission, locked, cut short, not a TIFF): the
            # cells on a blank background, and why (he_info says it)
            self.slide, self.image_kind, self.image_error = render.BlankSlide(), "none", image_error_text(
                meta.get("he_path"), e, "locate" if offers_locate(meta) else "main")
        else:  # its pixel size recorded (Locate… compares it), for images imported before it was
            if meta.get("he_path") and str(Path(meta["he_path"]).resolve()) not in importer.image_sizes(sample_id, meta):
                importer.note_image_size(sample_id, meta["he_path"], (self.slide.W0, self.slide.H0))
        cells = pd.read_parquet(config.SAMPLES / sample_id / "cells.parquet", columns=["px", "py"])
        px, py = cells.px.to_numpy(), cells.py.to_numpy()
        self.px, self.py = px, py
        lo = -math.inf if type(self.slide) is render.BlankSlide else 0  # a blank background has no edge at 0
        if not len(px):  # an image only (no cells): all of it
            self.ox, self.oy, x1, y1 = 0, 0, self.slide.W0, self.slide.H0
        else:
            self.ox, self.oy = int(max(lo, math.floor(px.min()) - MARGIN_PX)), int(max(lo, math.floor(py.min()) - MARGIN_PX))
            x1, y1 = min(self.slide.W0, int(px.max()) + MARGIN_PX), min(self.slide.H0, int(py.max()) + MARGIN_PX)
        self.W, self.H = x1 - self.ox, y1 - self.oy
        self.max_level = int(math.ceil(math.log2(max(self.W, self.H))))
        self.order = np.argsort(px)
        self.sx = px[self.order]
        self.tree = cKDTree(np.c_[px, py])

    def layer(self, image_id, rev=None):
        """Another image of the sample shown in the frame's place: (its Slide, T: frame pixels -> its pixels, its
        placement's rev), or None. Kept per (image, rev): another placement of the same file is looked up again."""
        if not hasattr(self, "_layers"):
            self._layers = {}
        key = (image_id, rev)
        if key not in self._layers:
            x = next((x for x in importer.images(self.sample_id) if x["id"] == image_id and not x["frame"]), None)
            if x is None:
                return None
            F = importer.placement(self.sample_id)  # cell um -> frame pixels
            A = np.asarray(x["affine"], float)       # cell um -> this image's pixels
            Fi = np.linalg.inv(F[:, :2])
            L = A[:, :2] @ Fi
            sl = render.slide(x["path"], x.get("channel"))
            self._layers[key] = (sl, np.c_[L, A[:, 2] - L @ F[:, 2]], x["rev"])
            importer.note_image_size(self.sample_id, x["path"], (sl.W0, sl.H0))  # (Locate… compares it)
        return self._layers[key]

    def forget_layers(self):
        self._layers, self.layer_errors = {}, {}

    def tile_box(self, L, tx, ty):
        s = 2.0 ** (L - self.max_level)
        lw, lh = int(math.ceil(self.W * s)), int(math.ceil(self.H * s))
        w, h = min(TILE, lw - tx * TILE), min(TILE, lh - ty * TILE)
        if w <= 0 or h <= 0:
            raise ValueError("tile out of range")
        x0, y0 = self.ox + tx * TILE / s, self.oy + ty * TILE / s
        return x0, y0, x0 + w / s, y0 + h / s, w, h, s

    def cells_in(self, x0, y0, x1, y1, pad):
        i0, i1 = np.searchsorted(self.sx, [x0 - pad, x1 + pad])
        idx = self.order[i0:i1]
        return idx[(self.py[idx] >= y0 - pad) & (self.py[idx] <= y1 + pad)]


MAX_VIEWS = 4  # samples whose geometry (cell positions, search tree) stays in memory


def _drop_view(sample_id):
    _views.pop(sample_id, None)
    for cache in (_tiles, _overlays):
        cache.drop(lambda k: k[0] == sample_id or (len(k) > 8 and k[8] == sample_id))


def view(sample_id) -> SampleView:
    """The sample's viewer geometry, rebuilt (with its image and dot tiles) when the cell positions change on disk;
    only the last MAX_VIEWS samples are kept."""
    rev = (config.SAMPLES / sample_id / "cells.parquet").stat().st_mtime
    if sample_id not in _views or _views[sample_id].rev != rev:
        if sample_id in _views:
            _drop_view(sample_id)
        _views[sample_id] = SampleView(sample_id)
        _views[sample_id].rev = rev
        for old in [k for k in _views if k != sample_id][:max(0, len(_views) - MAX_VIEWS)]:
            _drop_view(old)
    _views[sample_id] = _views.pop(sample_id)  # most recently used last
    return _views[sample_id]


# ---------------- colors ----------------
LINEAGE_HUES = {"epi": (0.02, 0.15), "fib": (0.20, 0.36), "stroma": (0.42, 0.50), "lymph": (0.56, 0.72), "myeloid": (0.78, 0.95)}
LINEAGE_RGB = {"epi": (235, 130, 20), "fib": (60, 165, 60), "stroma": (40, 160, 170), "lymph": (50, 100, 220), "myeloid": (210, 60, 170)}
MODES = ("type", "lineage", "region", "changed", "conflicts", "plausibility", "confidence", "cluster")
PLAUS_RGB = {plausibility.LIKELY: (230, 30, 30), plausibility.CHECK: (255, 170, 0)}
GRAY = (160, 160, 160)


def lineage_hues(s: Session):
    """Hue range per lineage: fixed for the reference taxonomy, evenly spread for a user's marker tree."""
    if s.scheme["kind"] == "reference":
        return dict(LINEAGE_HUES)
    lins = [l for l in s.lineages if l not in (*markers.NO_TYPE, NOT_ANNOTATED)]  # these stay gray
    step = 1.0 / max(len(lins), 1)
    return {l: (i * step + 0.1 * step, i * step + 0.8 * step) for i, l in enumerate(lins)}


def lineage_rgb(s: Session):
    if s.scheme["kind"] == "reference":
        return dict(LINEAGE_RGB)
    return {l: tuple(int(255 * c) for c in colorsys.hls_to_rgb((h0 + h1) / 2, 0.48, 0.75)) for l, (h0, h1) in lineage_hues(s).items()}


def lineage_label(s: Session, lin):
    return vocab.LINEAGE_GROUPS.get(lin, lin) if s.scheme["kind"] == "reference" else lin


def type_palette(s: Session):
    pal = {t: GRAY for t in s.types}
    for lin, (h0, h1) in lineage_hues(s).items():
        members = [t for t in s.types if s.lineage_of_type.get(t) == lin]
        for i, t in enumerate(members):
            h = h0 + (h1 - h0) * i / max(len(members) - 1, 1)
            l = (0.42, 0.58, 0.70)[i % 3]
            pal[t] = tuple(int(255 * c) for c in colorsys.hls_to_rgb(h, l, 0.80))
    return pal


def region_rgb(s: Session, version):
    names = s.region_names(version) + ["unknown"]
    hexes = render.region_colors(names, s.region_colors())
    return {n: (GRAY if n == "unknown" else tuple(int(hexes[n][i:i + 2], 16) for i in (1, 3, 5))) for n in names}


def cluster_ids(s: Session, version):
    if s.scheme["kind"] != "markers":
        return None, []
    names, inv = np.unique(s.marker_result(s.state(version))["cluster_of"].astype(str), return_inverse=True)
    return inv, list(names)


def cluster_rgb(i):
    return tuple(int(255 * c) for c in colorsys.hls_to_rgb((i * 0.618034) % 1.0, (0.45, 0.62)[i % 2], 0.75))


def colors_for(s: Session, version, mode, only):
    def make():
        r = s.result(version)
        n = len(s.cells)
        out = np.zeros((n, 4), np.uint8)
        if mode == "type":
            pal = type_palette(s)
            lut = np.array([pal[t] for t in s.types], np.uint8)
            out[:, :3], out[:, 3] = lut[r["pred"]], 230
        elif mode == "lineage":
            rgbs = lineage_rgb(s)
            lut = np.array([rgbs.get(s.lineage_of_type.get(t), GRAY) for t in s.types], np.uint8)
            out[:, :3], out[:, 3] = lut[r["pred"]], 230
        elif mode == "cluster":
            inv, names = cluster_ids(s, version)
            if inv is not None:
                out[:, :3] = np.array([cluster_rgb(i) for i in range(len(names))], np.uint8)[inv]
                out[:, 3] = 225
        elif mode == "region":
            rgbs = region_rgb(s, version)
            out[:, :3] = np.array([rgbs.get(x, GRAY) for x in r["region"]], np.uint8)
            out[:, 3] = 200
            out[r["region"] == "unknown", 3] = 70
        elif mode.startswith("lr:"):
            b, table = lr_bins(s, mode), lr_table(mode)
            out[:, :3] = np.array([x[2] for x in table], np.uint8)[b]
            out[:, 3] = np.array([x[3] for x in table], np.uint8)[b]
        elif mode.startswith("gene:"):
            out[:] = gene_rgba(*gene_values(s, mode))
        elif mode.startswith("program:"):
            out[:] = gene_rgba(*program_values(s, mode))
        elif mode == "leiden":
            lab = embedding.leiden(s.sample_id)
            if lab is not None:
                out[:, :3] = np.array([cluster_rgb(i) for i in range(int(lab.max()) + 1)], np.uint8)[lab]
                out[:, 3] = 225
        elif mode.startswith("trajectory"):  # "trajectory:<method>": that method's last run
            from . import trajectory
            meta, t, _ = trajectory.last(s, trajectory.mode_method(mode))
            out[:] = trajectory.NONE_RGB + (40,)
            if t is not None:
                b = trajectory.bin_of(t)
                on = b >= 0
                out[on, :3] = np.array([c for _, c in trajectory.TRAJ_BINS], np.uint8)[b[on]]
                out[on, 3] = 240
        elif mode == "niche":
            meta, lab = niches.current(s)
            if lab is not None:
                pal = niche_rgb(s)
                out[:, :3] = np.array(pal, np.uint8)[lab]
                out[:, 3] = 225
        elif mode == "changed":  # compared with the first annotation of the session
            out[:] = (170, 170, 170, 60)
            ch = r["pred"] != s.result(s.versions()[0])["pred"]
            out[ch] = (255, 0, 190, 245)
            out[r["locked_rows"]] = (0, 200, 255, 255)
        elif mode == "conflicts":
            out[:] = (170, 170, 170, 60)
            cf = r["conflicts"]
            if len(cf):
                rows = cf.row.to_numpy(dtype=int)
                out[rows] = np.where((cf.status == "kept").to_numpy()[:, None], [[230, 30, 30, 250]], [[255, 150, 0, 250]])
        elif mode == "plausibility":
            out[:] = (170, 170, 170, 50)
            stt = plausibility.check(s, version)["status"]
            for k, c in PLAUS_RGB.items():
                out[stt == k] = c + (250,)
        elif mode == "confidence":
            c = np.clip((r["conf"] - 0.3) / 0.7, 0, 1)
            out[:, 0] = (255 * np.clip(2 - 2 * c, 0, 1)).astype(np.uint8)
            out[:, 1] = (220 * np.clip(2 * c, 0, 1)).astype(np.uint8)
            out[:, 3] = 220
        if only:  # show only the cells whose legend entry is selected
            out[~np.isin(cell_keys(s, version, mode), list(only)), 3] = 0
        return out
    return _colors.get_or((s.id, version, mode_key(s, mode), tuple(only)), make)


def mode_key(s, mode):
    """Cache key of a color mode; niche colors change with every niche run."""
    if mode.startswith("gene:") and "~" not in mode:  # its top comes from the project's slices (re-filtered: a new top)
        return f"{mode}~{project_top(s.sample_id, _gene_parse(mode)[0])[0]}"
    if mode.startswith("program:"):  # a new run, or a new top from the project's slices: new colors
        from . import programs
        key, top = _scale_parse(mode)
        return f"{mode}:{programs.saved(s).get(key, {}).get('run_id')}" + ("" if top else f"~{programs.project_top(s, key)[0]}")
    if mode.startswith("trajectory"):
        from . import trajectory
        return f"traj:{(trajectory.last(s, trajectory.mode_method(mode))[0] or {}).get('run_id')}"
    if mode == "leiden":
        return f"leiden:{(embedding.current(s.sample_id) or {}).get('run_id')}"
    return f"niche:{(niches.current(s)[0] or {}).get('run_id')}" if mode == "niche" else mode


GENE_NONE = (200, 200, 200, 35)  # not detected: faint, drawn under the others
GENE_RAMP = ((254, 217, 118), (253, 141, 60), (227, 26, 28), (128, 0, 38))  # low to high (yellow, orange, red, wine)
GENE_LUT = np.stack([np.interp(np.linspace(0, 1, 256), np.linspace(0, 1, len(GENE_RAMP)), [c[k] for c in GENE_RAMP])
                     for k in range(3)], 1).round().astype(np.uint8)
GENE_UNIT = "ln(1 + transcripts per 100)"
_gene_cache = LRU(8)
_gene_tops: dict = {}  # (sample, counts file) -> {GENE: the top of its scale on that sample}, see slice_tops
_gene_tops_locks: dict = {}  # sample -> its lock (the map's colors and legend, the overview's tiles ask at once)
_LOCK_OF_LOCKS = threading.Lock()
GENE_TOPS_FILE, GENE_TOPS_V = "gene_tops.json", 1
GENE_TOPS_ONE_PASS = 150_000_000  # stored counts up to which every gene's top is computed in one pass


def _scale_parse(mode):
    """Color mode "gene:<name>" / "program:<key>" (the scale's top: the project's, see gene_values and
    programs.project_top) or "...~<top>" (a given top: the overview of all samples puts every sample on one scale)."""
    g, _, top = mode.split(":", 1)[1].partition("~")
    return g, (float(top) if top else None)


_gene_parse = _scale_parse


def _counts_key(sample_id):
    return (config.SAMPLES / sample_id / "counts.npz").stat().st_mtime_ns


def gene_norm_of(sample_id, gene, session=None):
    """A gene's normalized expression per cell of a sample, as in the analyses (model.lognorm: ln(1 + transcripts per
    100 of the cell's transcripts)); 0 where not detected. None when the gene is not in its panel. session: the
    annotation shown, whose counts are read through it so that it keeps them (shared_counts alone lets them go as soon
    as no annotation holds them: every new gene read the whole counts file again, about a second on 190,000 cells)."""
    from .session import panel_genes, shared_counts
    panel = panel_genes(sample_id)
    i = {x.upper(): k for k, x in enumerate(panel)}.get(gene.upper())
    if i is None:
        return None

    def make():
        X = session.counts if session is not None else shared_counts(config.SAMPLES / sample_id)
        tot = np.asarray(X.sum(1), np.float32).ravel()
        tot[tot == 0] = 1
        c = np.asarray(X[:, i].todense(), np.float32).ravel()
        return np.log1p(c * (np.float32(100.0) / tot))
    return _gene_cache.get_or((sample_id, panel[i], _counts_key(sample_id)), make)


def gene_norm(s, gene):
    v = gene_norm_of(s.sample_id, gene, s)
    if v is None:
        raise ValueError(f"{gene} is not in this sample's gene panel")
    return v


def gene_top(v):
    """The top of a gene's color scale on a slice: the 99th percentile of the cells it is detected in."""
    pos = v[v > 0]
    return round(float(np.quantile(pos, 0.99)), 3) if len(pos) else 0.0


def _all_gene_tops(X):
    """gene_top of every gene of counts X at once (the same values as gene_norm_of: per cell factors 100 / its
    transcripts, log1p; the 99th percentile of each gene's values above 0)."""
    tot = np.asarray(X.sum(1), np.float32).ravel()
    tot[tot == 0] = 1
    vals = np.log1p(X.data.astype(np.float32) * np.repeat(np.float32(100.0) / tot, np.diff(X.indptr)))
    order = np.argsort(X.indices, kind="stable")
    ends = np.cumsum(np.bincount(X.indices, minlength=X.shape[1]))
    out, a = [], 0
    for b in ends:
        v = vals[order[a:b]]
        out.append(gene_top(v))
        a = b
    return out


def _stored_counts(sample_id):
    """The number of stored counts of a sample's counts.npz, from its archive's directory (the matrix is not read): the
    size of its data array over 4 bytes (float32 counts; an over-estimate for wider types). 0 when unknown."""
    import zipfile
    try:
        with zipfile.ZipFile(config.SAMPLES / sample_id / "counts.npz") as z:
            return max(0, z.getinfo("data.npy").file_size - 128) // 4
    except (OSError, KeyError, zipfile.BadZipFile):
        return 0


def slice_tops(sample_id, gene=None):
    """{GENE: top} of a sample's panel genes (gene_top of each), kept in memory and on disk next to its counts
    (gene_tops.json, by the counts file's time: a new import or filter computes them again). Up to
    GENE_TOPS_ONE_PASS stored counts every gene at once, the first time (a project's other slices are then read
    once, not once per gene); above, gene by gene as asked. A missing gene of the panel is computed (gene)."""
    from .session import panel_genes, shared_counts
    from .osutil import dump_json
    ck = _counts_key(sample_id)
    with _LOCK_OF_LOCKS:
        lock = _gene_tops_locks.setdefault(sample_id, threading.Lock())
    with lock:
        tops = _gene_tops.get((sample_id, ck))
        f = config.SAMPLES / sample_id / GENE_TOPS_FILE
        if tops is None:
            try:
                d = json.load(open(f, encoding="utf-8"))
                tops = d["tops"] if d.get("counts_mtime") == ck and d.get("v") == GENE_TOPS_V else None
            except (OSError, ValueError, KeyError):
                tops = None
        if tops is None:
            tops = {}
            if _stored_counts(sample_id) <= GENE_TOPS_ONE_PASS:  # (above: no need to read the whole matrix here)
                X = shared_counts(config.SAMPLES / sample_id)
                if X.nnz <= GENE_TOPS_ONE_PASS:
                    tops = {g.upper(): t for g, t in zip(panel_genes(sample_id), _all_gene_tops(X))}
            changed = True
        else:
            changed = False
        g = gene.upper() if gene else None
        if g and g not in tops:
            v = gene_norm_of(sample_id, gene)
            if v is not None:
                tops[g] = gene_top(v)
                changed = True
        _gene_tops[(sample_id, ck)] = tops
        if changed:
            try:
                dump_json({"v": GENE_TOPS_V, "counts_mtime": ck, "tops": tops}, f)
            except OSError:  # (a folder not writable: kept in memory only)
                pass
        return tops


def slice_top(sample_id, gene):
    """gene_top of a sample; None: not in its panel."""
    return slice_tops(sample_id, gene).get(gene.upper())


def project_top(sample_id, gene):
    """The top of a gene's scale on a sample of a project: the highest of its slices' own tops, so a color means the
    same value on every slice (the map and the overview); a sample alone: its own."""
    pid = projects.project_of(sample_id)
    ids = [sample_id]
    if pid:
        ids += [x for x in projects.load(pid)["samples"] if x != sample_id and (config.SAMPLES / x / "counts.npz").exists()]
    tops = [t for t in (slice_top(x, gene) for x in ids) if t is not None]  # (slices whose panel has the gene)
    return (max(tops) if any(tops) else 1.0), max(1, len(tops))


def gene_values(s, mode):
    """(values, top) of color mode "gene:<name>[~<top>]"."""
    g, top = _gene_parse(mode)
    v = gene_norm(s, g)
    return v, (top if top and top > 0 else project_top(s.sample_id, g)[0])


def gene_rgba(v, top):
    """Continuous colors: not detected faint gray; detected from yellow (low) to wine (at the top and above), more
    opaque with the value."""
    out = np.empty((len(v), 4), np.uint8)
    out[:] = GENE_NONE
    on = v > 0
    t = np.clip(v[on] / top, 0, 1)
    out[on, :3] = GENE_LUT[(t * 255).round().astype(int)]
    out[on, 3] = (215 + 40 * t).round().astype(np.uint8)
    return out


def program_values(s, mode):
    """(scores, top) of color mode "program:<key>[~<top>]": continuous like a gene, the scores above background (> 0)
    from yellow to wine, at or below it faint gray."""
    from . import programs
    key, top = _scale_parse(mode)
    return programs.values(s, key), (top if top and top > 0 else programs.project_top(s, key)[0])


def scale_of(s, mode):
    """The legend's color bar of a gene or program mode."""
    from . import programs
    if mode.startswith("program:"):
        v, top = program_values(s, mode)
        key, given = _scale_parse(mode)
        return {"kind": "program", "top": top, "n_slices": 1 if given else programs.project_top(s, key)[1], "slice_top": programs.top(v),
                "max": round(float(v.max()), 4) if len(v) else 0.0, "ramp": [list(c) for c in GENE_RAMP], "unit": programs.UNIT}
    return gene_scale(s, mode)


def gene_scale(s, mode):
    """The legend's color bar of a gene mode: its top (with how many slices it comes from), the slice's own top and
    largest value, the ramp."""
    v, top = gene_values(s, mode)
    g, given = _gene_parse(mode)
    n = 1 if given else project_top(s.sample_id, g)[1]
    return {"kind": "gene", "top": top, "n_slices": n, "slice_top": gene_top(v), "max": round(float(v.max()), 3) if len(v) else 0.0,
            "ramp": [list(c) for c in GENE_RAMP], "unit": GENE_UNIT}


_lr_cache = LRU(6)


def lr_table(mode):
    """The bins of a color mode "lr:<ligand>~<receptor>~<both|receiver|sender>": the cells' roles (both), or the
    percentiles of one side."""
    return communication.ROLE_BINS if mode.endswith("~both") else communication.BINS


def lr_bins(s, mode):
    """Bin (index into lr_table(mode)) of every cell."""
    lig, rec, side = (mode.split(":", 1)[1].split("~") + ["both"])[:3]

    def make():
        a = communication.activity(s, lig, rec, side)
        return communication.role_bins(*a) if side == "both" else communication.bins(a)
    return _lr_cache.get_or((s.sample_id, s._cells_mtime, mode), make)


def niche_rgb(s):
    meta, _ = niches.current(s)
    return [tuple(int(h[i:i + 2], 16) for i in (1, 3, 5)) for h in
            (render.DISTINCT * 3)[:meta["n_niches"]]] if meta else []


def cell_keys(s: Session, version, mode):
    """Legend key of every cell for a color mode (the keys legend_for returns)."""
    r = s.result(version)
    n = len(s.cells)
    if mode == "type":
        return np.array(s.types, dtype=object)[r["pred"]]
    if mode == "lineage":
        return np.array([s.lineage_of_type.get(t, t) for t in s.types], dtype=object)[r["pred"]]
    if mode == "region":
        return r["region"].astype(object)
    if mode == "changed":
        k = np.full(n, "same", dtype=object)
        k[r["pred"] != s.result(s.versions()[0])["pred"]] = "changed"
        k[r["locked_rows"]] = "hand"
        return k
    if mode == "conflicts":
        k = np.full(n, "none", dtype=object)
        cf = r["conflicts"]
        if len(cf):
            k[cf.row.to_numpy(dtype=int)] = np.where((cf.status == "kept").to_numpy(), "kept", "overridden")
        return k
    if mode == "plausibility":
        k = plausibility.check(s, version)["status"].copy()
        k[k == ""] = "ok"
        return k
    if mode.startswith("gene:"):
        return np.where(gene_values(s, mode)[0] > 0, "detected", "not detected").astype(object)
    if mode.startswith("program:"):
        return np.where(program_values(s, mode)[0] > 0, "above background", "at or below background").astype(object)
    if mode.startswith("lr:"):
        return np.array([x[0] for x in lr_table(mode)], dtype=object)[lr_bins(s, mode)]
    if mode == "leiden":
        lab = embedding.leiden(s.sample_id)
        return np.array([f"L{i + 1}" for i in lab], dtype=object) if lab is not None else np.full(n, "", dtype=object)
    if mode == "niche":
        meta, lab = niches.current(s)
        return np.array([f"N{i + 1}" for i in range(meta["n_niches"])], dtype=object)[lab] if meta else np.full(n, "", dtype=object)
    if mode == "confidence":
        return np.where(r["conf"] < 0.5, "low", np.where(r["conf"] < 0.8, "mid", "high")).astype(object)
    if mode.startswith("trajectory"):
        from . import trajectory
        t = trajectory.last(s, trajectory.mode_method(mode))[1]
        if t is None:
            return np.full(n, trajectory.NONE_KEY, dtype=object)
        b = trajectory.bin_of(t)
        return np.where(b >= 0, np.array([k for k, _ in trajectory.TRAJ_BINS], dtype=object)[np.maximum(b, 0)],
                        trajectory.NONE_KEY).astype(object)
    if mode == "cluster":
        inv, names = cluster_ids(s, version)
        return np.array(names, dtype=object)[inv] if inv is not None else np.full(n, "", dtype=object)
    raise ValueError(f"unknown mode {mode}")


def legend_for(s: Session, version, mode):
    r = s.result(version)
    lin_of = s.lineage_of_type
    counts = np.bincount(r["pred"], minlength=len(s.types))
    order = list(lineage_hues(s)) + list(markers.NO_TYPE)
    if mode == "type":
        pal = type_palette(s)
        items = [{"key": t, "label": t, "color": pal[t], "count": int(counts[i]), "group": lineage_label(s, lin_of.get(t, t))}
                 for i, t in enumerate(s.types)]
        return sorted(items, key=lambda x: (order.index(lin_of.get(x["key"], markers.UNASSIGNED)) if lin_of.get(x["key"]) in order else 99, -x["count"]))
    if mode == "lineage":
        return [{"key": k, "label": lineage_label(s, k), "color": c,
                 "count": int(sum(counts[i] for i, t in enumerate(s.types) if lin_of.get(t) == k))} for k, c in lineage_rgb(s).items()]
    if mode == "cluster":
        inv, names = cluster_ids(s, version)
        if inv is None:
            return []
        rec = {x["id"]: x for x in s.clusters(version)}
        n = np.bincount(inv, minlength=len(names))
        return sorted([{"key": c, "label": f"{c} → {rec.get(c, {}).get('assigned') or 'unassigned'}", "color": cluster_rgb(i),
                        "count": int(n[i])} for i, c in enumerate(names)], key=lambda x: -x["count"])
    if mode == "region":
        vc = dict(zip(*np.unique(r["region"].astype(str), return_counts=True)))
        return [{"key": k, "label": k.replace("_", " ") if k != "unknown" else "no region", "color": c, "count": int(vc.get(k, 0))}
                for k, c in region_rgb(s, version).items()]
    if mode == "leiden":
        lab = embedding.leiden(s.sample_id)
        if lab is None:
            return []
        n = np.bincount(lab)
        return sorted([{"key": f"L{i + 1}", "label": f"L{i + 1}", "color": cluster_rgb(i), "count": int(n[i])}
                       for i in range(len(n))], key=lambda x: -x["count"])
    if mode.startswith("lr:"):
        table = lr_table(mode)
        n = np.bincount(lr_bins(s, mode), minlength=len(table))
        return [{"key": k, "label": lab, "color": c, "count": int(n[i])} for i, (k, lab, c, _) in enumerate(table)][::-1]
    if mode.startswith("gene:"):
        n = int((gene_values(s, mode)[0] > 0).sum())
        return [{"key": "detected", "label": "detected", "color": GENE_RAMP[2], "count": n},
                {"key": "not detected", "label": "not detected", "color": GENE_NONE[:3], "count": len(s.cells) - n}]
    if mode.startswith("program:"):
        n = int((program_values(s, mode)[0] > 0).sum())
        return [{"key": "above background", "label": "above background", "color": GENE_RAMP[2], "count": n},
                {"key": "at or below background", "label": "at or below background", "color": GENE_NONE[:3], "count": len(s.cells) - n}]
    if mode.startswith("trajectory"):
        from . import trajectory
        meta, t, _ = trajectory.last(s, trajectory.mode_method(mode))
        if t is None:
            return []
        b = trajectory.bin_of(t)
        n = np.bincount(b[b >= 0], minlength=10)
        labs = trajectory.legend(meta)
        return [{"key": k, "label": labs[i], "color": c, "count": int(n[i])} for i, (k, c) in enumerate(trajectory.TRAJ_BINS)] + \
               [{"key": trajectory.NONE_KEY, "label": "not on the trajectory", "color": trajectory.NONE_RGB, "count": int((b < 0).sum())}]
    if mode == "niche":
        meta, lab = niches.current(s)
        if meta is None:
            return []
        n = np.bincount(lab, minlength=meta["n_niches"])
        names, pal = niches.niche_names(s), niche_rgb(s)
        return [{"key": f"N{i + 1}", "label": names[i] if names[i] == f"N{i + 1}" else f"N{i + 1} · {names[i]}",
                 "color": pal[i], "count": int(n[i])} for i in range(meta["n_niches"])]
    if mode == "changed":
        ch = r["pred"] != s.result(s.versions()[0])["pred"]
        ch[r["locked_rows"]] = False
        ch = int(ch.sum())
        return [{"key": "hand", "label": "labeled by you", "color": (0, 200, 255), "count": int(len(r["locked_rows"]))},
                {"key": "changed", "label": "changed since first annotation", "color": (255, 0, 190), "count": ch},
                {"key": "same", "label": "unchanged", "color": (170, 170, 170), "count": len(s.cells) - ch - int(len(r["locked_rows"]))}]
    if mode == "conflicts":
        cf = r["conflicts"]
        kept = int((cf.status == "kept").sum()) if len(cf) else 0
        return [{"key": "kept", "label": "conflict, expression kept", "color": (230, 30, 30), "count": kept},
                {"key": "overridden", "label": "conflict, prior won", "color": (255, 150, 0), "count": len(cf) - kept},
                {"key": "none", "label": "no conflict", "color": (170, 170, 170), "count": len(s.cells) - len(cf)}]
    if mode == "plausibility":
        stt = plausibility.check(s, version)["status"]
        n = {k: int((stt == k).sum()) for k in PLAUS_RGB}
        names = {plausibility.LIKELY: "out of place, model unsure", plausibility.CHECK: "out of place, model confident"}
        return [{"key": k, "label": names[k], "color": c, "count": n[k]} for k, c in PLAUS_RGB.items()] + \
               [{"key": "ok", "label": "fits its surroundings or not checked", "color": (170, 170, 170),
                 "count": len(s.cells) - sum(n.values())}]
    return [{"key": "low", "label": "low confidence", "color": (255, 0, 0), "count": int((r["conf"] < 0.5).sum())},
            {"key": "mid", "label": "medium", "color": (255, 220, 0), "count": int(((r["conf"] >= 0.5) & (r["conf"] < 0.8)).sum())},
            {"key": "high", "label": "high", "color": (0, 220, 0), "count": int((r["conf"] >= 0.8).sum())}]


# ---------------- tiles ----------------
def _no_sample(sample):
    """A 404 for a sample that is not there (removed meanwhile: a page still open asks for it), else None."""
    if "/" in sample or ".." in sample or not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample}"}, 404)
    return None


def he_tile(req: Request):
    sid, L = req.path_params["sample"], int(req.path_params["level"])
    if (gone := _no_sample(sid)) is not None:
        return gone
    tx, ty = (int(v) for v in req.path_params["xy"].split(".")[0].split("_"))
    v = view(sid)
    try:
        x0, y0, x1, y1, w, h, _ = v.tile_box(L, tx, ty)
    except ValueError:
        return Response(status_code=404)

    img, irev = req.query_params.get("img") or "main", req.query_params.get("iv")

    def blank():
        b = io.BytesIO()
        Image.new("RGB", (w, h), v.slide.fill).save(b, "JPEG", quality=85)
        return Response(b.getvalue(), media_type="image/jpeg", headers=NO_CACHE)

    def failed(e):  # a tile that cannot be read: an error (no picture), so the page learns of it at once and says
        # why (he_info: image_error, image_errors per other image); not kept anywhere
        if img == "main":
            if v.image_error is None:
                v.image_error = image_error_text(v.he_path, e, "locate" if offers_locate(importer._meta(sid)) else "main")
        else:
            v.layer_errors = getattr(v, "layer_errors", {})
            v.layer_errors.setdefault(img, image_error_text(next((x["path"] for x in importer.images(sid) if x["id"] == img), img), e, "layer"))
        return Response(b"", status_code=503, headers=NO_CACHE)
    lay = None
    if img != "main":  # another image of the sample (the frame's own tile under its address would stay in the
        try:           # browser's cache)
            lay = v.layer(img, irev)
        except Exception as e:
            print(f"image {img} of {sid}: {type(e).__name__}: {e}", flush=True)
            return failed(e)
        if lay is None:  # (no longer one of the sample's images)
            return blank()

    disp = _display_settings(req.query_params)  # (a fluorescence image's range and gamma chosen in the viewer)

    def make():
        buf = io.BytesIO()
        (render.read_warped(lay[0], lay[1], x0, y0, x1, y1, w, h, disp) if lay else v.slide.read(x0, y0, x1, y1, w, h, disp)
         ).save(buf, "JPEG", quality=85)
        return buf.getvalue()
    try:
        data = _tiles.get_or((sid, L, tx, ty, (img, lay[2]) if lay else "main", disp), make)
    except Exception as e:  # the image's pixels cannot be read here (damaged): a blank tile, not kept; for the
        # frame image he_info says why from now on (the app's Refresh reads the file again)
        print(f"he tile {sid} {img} {L} {tx}_{ty}: {type(e).__name__}: {e}", flush=True)
        return failed(e)
    return Response(data, media_type="image/jpeg", headers={"Cache-Control": "max-age=86400"})


def _display_settings(q):
    """(low, high, gamma) from a tile's query (lo, hi, g), or None (the image's own range)."""
    if "lo" not in q and "hi" not in q and "g" not in q:
        return None
    try:
        lo, hi, g = float(q.get("lo", "nan")), float(q.get("hi", "nan")), float(q.get("g", 1))
    except ValueError:
        return None
    if not (math.isfinite(lo) and math.isfinite(hi) and hi > lo and 0.05 <= g <= 20):
        return None
    return (round(lo, 4), round(hi, 4), round(g, 4))


def api_image_stats(req: Request):
    """The display settings' bounds of one of the sample's images (img: its id, default the frame): RGB or not, a
    fluorescence image's own range (auto), its values' extent and its type's largest value."""
    sid, img = req.path_params["sample"], req.query_params.get("img") or "main"
    v = view(sid)
    try:
        sl = v.slide if img == "main" else (v.layer(img, req.query_params.get("iv")) or (None,))[0]
        if sl is None:
            return _json({"error": f"no image {img}"}, 404)
        return _json(sl.stats())
    except Exception as e:
        return _json({"error": f"{type(e).__name__}: {e}"}, 400)


def overlay_tile(req: Request):
    p = req.path_params
    s = review_app._session(p["sid"])
    version, mode, L = int(p["version"]), p["mode"], int(p["level"])
    tx, ty = (int(v) for v in p["xy"].split(".")[0].split("_"))
    only = tuple(sorted(filter(None, req.query_params.get("only", "").split("|"))))
    size = round(float(np.clip(float(req.query_params.get("size", 1.0)), 0.2, 3.0)), 2)  # dot size factor
    v = view(s.sample_id)

    def make():
        x0, y0, x1, y1, w, h, sc = v.tile_box(L, tx, ty)
        col = colors_for(s, version, mode, only)
        # take cells a little beyond the tile so dots on its border are drawn whole
        rad = CELL_RADIUS_UM / v.um_per_px  # in level-0 image pixels
        idx = v.cells_in(x0, y0, x1, y1, pad=max(rad * size, 2.0 * size / sc) + 2)
        idx = idx[col[idx, 3] > 0]
        idx = idx[np.argsort(col[idx, 3], kind="stable")]  # faint cells (e.g. a gene not detected) under the others
        u, w_ = (v.px[idx] - x0) * sc, (v.py[idx] - y0) * sc
        r = rad * sc * size
        if only or mode in ("conflicts", "changed", "plausibility"):  # few cells shown: keep them findable when zoomed out
            r = max(r, 2.0 * size)
        if r < 1.6:  # zoomed out: one pixel (or 2x2) per cell
            arr = np.zeros((h, w, 4), np.uint8)
            iu, iv = np.floor(u).astype(int), np.floor(w_).astype(int)
            for du in ((0,) if r < 1.1 else (0, 1)):
                for dv in ((0,) if r < 1.1 else (0, 1)):
                    m = (iu + du >= 0) & (iu + du < w) & (iv + dv >= 0) & (iv + dv < h)
                    arr[iv[m] + dv, iu[m] + du] = col[idx[m]]
            img = Image.fromarray(arr, "RGBA")
        else:
            img = Image.new("RGBA", (w, h), (0, 0, 0, 0))
            d = ImageDraw.Draw(img)
            edge = r >= 3.5
            for x, y, c in zip(u, w_, col[idx]):
                d.ellipse([x - r, y - r, x + r, y + r], fill=tuple(int(k) for k in c),
                          outline=(255, 255, 255, 160) if edge else None)
        buf = io.BytesIO()
        img.save(buf, "PNG", compress_level=1)
        return buf.getvalue()
    try:
        data = _overlays.get_or((s.id, version, mode_key(s, mode), only, size, L, tx, ty, s.sample_id, v.rev), make)
    except ValueError:
        return Response(status_code=404)
    return Response(data, media_type="image/png", headers={"Cache-Control": "max-age=86400"})


# ---------------- cells for the page's WebGL layer ----------------
def api_cells_bin(req):
    """Cell centers in viewer image coordinates, float32 x, y pairs (drawn by the page with WebGL)."""
    v = view(req.path_params["sample"])
    data = np.c_[v.px - v.ox, v.py - v.oy].astype(np.float32).tobytes()
    return Response(data, media_type="application/octet-stream",
                    headers={"X-Cells": str(len(v.px)), "X-Radius-Px": f"{CELL_RADIUS_UM / v.um_per_px:.4f}", **NO_CACHE})


def api_colors_bin(req):
    """RGBA per cell (uint8) for a version, color mode and legend filter, in the order of cells.bin."""
    s = review_app._session(req.path_params["sid"])
    q = req.query_params
    only = tuple(sorted(filter(None, q.get("only", "").split("|"))))
    try:
        v, mode = int(q["version"]), q.get("mode", "type")
        if only and q.get("rest") == "gray":  # the overview: the other cells light gray instead of hidden
            col = colors_for(s, v, mode, ()).copy()
            col[~np.isin(cell_keys(s, v, mode), list(only))] = REST_GRAY
        else:
            col = colors_for(s, v, mode, only)
    except (KeyError, ValueError) as e:
        return _json({"error": str(e)}, 400)
    data = np.ascontiguousarray(col).tobytes()
    if len(data) > 64_000 and "gzip" in req.headers.get("accept-encoding", ""):  # a few dozen colors: 4x smaller in
        import gzip                                                             # a few ms (a server over SSH)
        return Response(gzip.compress(data, compresslevel=1), media_type="application/octet-stream",
                        headers={"Content-Encoding": "gzip", "Vary": "Accept-Encoding"})
    return Response(data, media_type="application/octet-stream")


REST_GRAY = (205, 205, 205, 150)


# ---------------- API ----------------
NO_CACHE = {"Cache-Control": "no-cache, no-store, must-revalidate"}  # a refresh must load the current page


async def index(req):
    return FileResponse(STATIC / "app.html", headers=NO_CACHE)


async def review_page(req):
    return FileResponse(STATIC / "review.html", headers=NO_CACHE)


def desktop_mode():
    return os.environ.get("STAGENT_DESKTOP") == "1"


def api_config(req):
    """The built-in chat box (Claude Code's or Codex's command line, the agent chosen on this computer) is only for the
    server viewer; the desktop app connects to the user's own agent instead."""
    return _json({"chat": not desktop_mode() and claudelink.agent_path() is not None, "desktop": desktop_mode(),
                  "agent": claudelink.agent(), "agent_name": claudelink.agent_name(),
                  "home": str(config.HOME), "platform": sys.platform, "build": config.build(),
                  "version": __import__("stagent").__version__,
                  "remote": os.environ.get("STAGENT_REMOTE") == "1", "host": platform.node()})


FS_KINDS = {"h5ad": (".h5ad", ".rds", ".rda", ".rdata"),
            "xenium": (".parquet", ".csv.gz", ".h5", ".xenium", ".mtx.gz", ".tsv.gz", ".ome.tif", ".zarr.zip", ".spatial"),
            "xcells": (".parquet", ".csv.gz", ".zarr.zip"), "xcounts": (".h5", ".mtx.gz", ".tsv.gz", ".zarr.zip"),
            "xexp": (".xenium", ".spatial"),
            "ximage": (".ome.tif", ".tif", ".tiff"), "image": (".tif", ".tiff", ".btf"), "csv": (".csv", ".tsv", ".txt"),
            "markers": (".csv", ".tsv", ".txt"), "flat": (".csv", ".csv.gz"), "geojson": (".geojson", ".json"),
            "heonly": importer.IMAGE_ONLY_SUFFIXES}


def api_fs_list(req):
    """Folders and files on the computer that runs this server, to choose inputs in the app when it works on a
    remote server (the app's own file dialogs show the user's computer)."""
    if not desktop_mode():
        return _json({"error": "only in the app"}, 403)
    q = req.query_params
    p = Path(q.get("path") or "~").expanduser()
    if p.is_file():
        p = p.parent
    if not p.is_dir():
        return _json({"error": f"no folder {p}"}, 404)
    kind, dirs, files = q.get("kind", ""), [], []
    exts = FS_KINDS.get(kind)
    try:
        entries = sorted(os.scandir(p), key=lambda e: e.name.lower())
    except OSError as e:
        return _json({"error": f"cannot read {p}: {e.strerror}"}, 403)
    for e in entries[:5000]:
        if e.name.startswith("."):
            continue
        try:
            if e.is_dir():
                dirs.append(e.name)
            elif kind != "folder" and (exts is None or e.name.lower().endswith(exts)):
                files.append({"name": e.name, "size": e.stat().st_size})
        except OSError:
            continue
    return _json({"path": str(p), "parent": str(p.parent) if p.parent != p else None, "dirs": dirs, "files": files,
                  "home": str(Path.home())})


# ---------------- viewer <-> agent, Claude connection ----------------
async def api_viewer_state(req: Request):
    """The page reports what it shows; the agent's use_viewer_session reads it. The annotation shown gets its counts
    read in the background (_preload_shown)."""
    b = await req.json()
    before = claudelink.viewer_state().get("session")
    claudelink.write_viewer_state(sample=b.get("sample"), session=b.get("session"), version=b.get("version"))
    sid = str(b["session"]) if b.get("session") else None
    held = review_app._sessions.get(sid) if sid else None
    if sid and (sid != before or held is None or held._counts is None):  # (a new version of the same: nothing to do)
        threading.Thread(target=_preload_shown, args=(sid, sid != before), daemon=True).start()
    return _json({"ok": True})


_preload_lock = threading.Lock()


def _preload_shown(sid, switched=True):
    """The annotation the page shows, ready for coloring by a gene: the counts of the annotations no longer shown let
    go (when no run is going: a run of all slices reads every slice's), its own read, and the tops of the genes'
    color scales computed for the slices of its project that have none yet (gene_tops.json, kept). One at a time; a
    page that has shown another annotation since skips it."""
    with _preload_lock:
        if claudelink.viewer_state().get("session") != sid:
            return
        try:
            with _cell_tables.lock:
                tables = list(_cell_tables.values())
            held = [x for c in tables for x in getattr(c, "sessions", ())] + list(review_app._sessions.values())
            if switched and any(getattr(x, "id", None) != sid and getattr(x, "_counts", None) is not None for x in held):
                jobs.release_when_idle()  # (_slim_caches: every annotation but the one shown lets its counts go)
            s = review_app._session(sid)
            if s.meta.get("image_only") or not (config.SAMPLES / s.sample_id / "counts.npz").exists():
                return
            s.counts
            pid = projects.project_of(s.sample_id)
            ids = [s.sample_id] + ([x for x in projects.load(pid)["samples"] if x != s.sample_id] if pid else [])
            for x in ids:  # (a slice above GENE_TOPS_ONE_PASS: its tops gene by gene when asked, not its whole counts now)
                if (config.SAMPLES / x / "counts.npz").exists() and (x == s.sample_id or _stored_counts(x) <= GENE_TOPS_ONE_PASS):
                    slice_tops(x)
        except Exception as e:  # (a background convenience: coloring by a gene reads them itself otherwise)
            print(f"preload of {sid}: {e}")


def api_viewer_request(req):
    """A session the agent asked the viewer to show (open_viewer)."""
    return _json(claudelink.viewer_request())


def api_claude_status(req):
    return _json(claudelink.status())


def api_agent_activity(req):
    """What the agent's tools say it is doing now (e.g. aligning a sample), for the page's status line."""
    return _json(claudelink.activity())


async def api_claude_model(req: Request):
    """{model, agent}: the agent (claude: Claude Code, codex: Codex) the app opens on this computer and its chat box
    uses, and Claude Code's model: fable, opus, sonnet, haiku (each the latest of its family), or "" for its own
    default (Codex: the model of the user's own Codex settings)."""
    try:
        b = await req.json()
        if not isinstance(b, dict):
            raise ValueError("send {\"model\": ...}")
        return _json(claudelink.set_model(b.get("model"), b.get("agent")))
    except ValueError as e:   # (a JSON error is a ValueError too)
        return _json({"error": str(e)}, 400)


REVIEW_REQUEST = ("Check the review candidates of version {v} (I clicked Review: Annotation): look at every "
                  "candidate area on the H&E with show_area and judge every marker check, then record each verdict "
                  "with record_review, keeping only real annotation problems.")
PRIORS_READ = ("tissue_priors(organ) (the tissue's priors: the user's version when they removed or added priors, "
               "whose added priors without a rule you write first with set_prior_rule; else the app's "
               "literature priors; organ: sample_context's organ, "
               "and when it gives none but the cell types make the tissue clear, that organ, said so; else no priors, "
               "said so)")
SCOPE_REQUEST = {
    "annotation": ("review the cell types of version {v}: gather sample_context, " + PRIORS_READ + ", type_confusion, "
                   "type_structure, review_markers, qc_overview, spatial_profile and check_registration; check where "
                   "the cell types lie against the priors' rules (e.g. epithelial cells outside the mucosa or deep in "
                   "the muscle), weigh each rule's exceptions (disease, the site) and name the rule (e.g. COL-01) in "
                   "the advice it supports; advice in the categories taxonomy, context, qc"),
    "organization": ("review the spatial organization of version {v}: gather sample_context, " + PRIORS_READ + ", "
                     "show_tissue_overview, preview_compartment, "
                     "spatial_profile, list_regions and composition(rows='region'), and check_registration_map (the cells "
                     "on their nuclei over all the tissue, crypts, vessels and similar structures first: look at its "
                     "close-ups); compare the drawn regions with the priors' Compartments to draw (one missing, an "
                     "outline that does not match how the compartment looks on the H&E, a name other than the one the "
                     "rules use: a region rule applies only to a region of its name) and the region make-up with the "
                     "priors' rules (name the rule); advice in the categories compartments (outlines checked on the H&E), organization, and "
                     "registration (only when areas really sit off their nuclei: the local correction; when "
                     "check_registration_map advises a new alignment, that instead)"),
    "embedding": ("review the PCA + UMAP and its Leiden clusters: gather embedding_facts and show_embedding (by cell "
                  "type, leiden and, with several slices, slice); advice in the categories clusters, integration, "
                  "parameters"),
    "niches": ("review the niches: gather niche_summary, show_niches, group_markers(by='niche'), "
               "composition(rows='niche', cols='region') and niche_context; advice in the categories niches and "
               "parameters"),
    "compare": ("review the comparisons I ran in the Compare tab: recent_analyses(section='compare'), then rerun "
                "them in full (de_genes, group_markers, composition); advice in the categories findings, design, next"),
    "signaling": ("review the cell-cell communication I ran in the Signaling tab: recent_analyses(section='signaling'), "
                  "then cell_communication / compare_communication and show_communication for the striking pairs; "
                  "advice in the categories interactions, design, next"),
}
REGISTRATION_ONLY = ("the cells on the H&E before annotation (version {v} of the sample's placeholder: no cell types "
                     "yet, so no compartments or neighbors): check_registration_map (the cells on their nuclei over "
                     "all the tissue: look at its close-ups) and list_regions; advice only in the category "
                     "registration: the local correction where areas really sit off their nuclei (a new alignment instead when "
                     "check_registration_map advises one), and for a torn or "
                     "folded piece of tissue the user outlined as a region, fit_piece (propose move_piece only when it "
                     "fits)")
SCOPE_LEAD = "I clicked Review: {label}. Review only this part: {what}. "
SCOPE_CHECK = ("Draft your advice with draft_advice(scope='{scope}'), then check every draft as a skeptical reviewer "
               "(rerun the tool that would confirm or refute it, look at the figure, weigh other explanations) and "
               "record check_advice: keep only what holds up, with the evidence; drop the rest with the reason.")
REVIEW_END = " Do not change the annotation or the analyses. Then sum up in three lines."
REPORT_REQUEST = ("Write the annotation report of version {v} (I clicked Report): gather annotation_facts, "
                  "session_summary, sample_context, list_advice, check_plausibility and review_markers, and save it "
                  "with write_report. Do not change the annotation.")


REFINE_REQUEST = ("I am refining the annotation {sid} with you in the Refine window, round {n} (each round after "
                  "Accept is a new annotation: answer this one even if an earlier request looked the same). {user}Call refine_report(session_id='{sid}') first. {organ} Review the "
                  "whole annotation, not only the cells the marker step could not type: gather sample_context, "
                  "tissue_priors(organ), type_confusion, type_structure, review_markers and spatial_profile. {image}Judge whether the cell types, their numbers and "
                  "where they lie fit the organ and its priors (name the rule): compare the report's where_types_lie and "
                  "rule_conflicts with the priors and list what goes against them in prior_findings (my data are often "
                  "diseased: a finding may be real biology; do not raise again those I marked real biology), and which types have weak or unspecific "
                  "markers, are missing, too many or should be merged or split. Then call propose_refinement once: edits "
                  "of the marker list, each with its reason, evidence and problem (a short title of the problem it fixes, the "
                  "same for all the edits of one problem; an edit I may not want, such as a split into subtypes, optional with its "
                  "question; new types named by their markers, not by the layer they lie in, and given markers detected in most of their cells and rarely in the other cells of their parent (check the shares, e.g. with type_structure, and give them in the evidence; not checked: optional); only genes of the panel; check the edited list "
                  "with check_marker_list first), and questions for me where only I can decide. Answer only with "
                  "propose_refinement(session_id='{sid}', ...): the Refine window shows nothing else (not propose_marker_list, not "
                  "save_marker_list); many changes to a type's markers can be one set_markers edit. If it reports a "
                  "problem with an edit, fix that edit and call it again. Do not change the annotation yourself. My own words in the conversation come first: follow them before your own view "
                  "and the priors.")
REFINE_REPLY = ("In the Refine window (annotation {sid}, round {n}) I wrote: \"{text}\". My words come first. Read "
                "refine_report(session_id='{sid}') again and answer with propose_refinement(session_id='{sid}', ...): the edits revised as I asked, or the same "
                "edits with your answer in its summary.")


def _refine_image_line(s):
    """The Refine request's line on the tissue image: look at it before proposing (there is one)."""
    if not importer.image_of(s.sample_id):
        return "There is no tissue image for this sample: judge from the numbers and say so. "
    return ("Look at the tissue image before proposing: show_tissue_overview once, then show_area (or show_he) for "
            "the areas your edits and prior_findings are about (where types lie against the priors, types you would "
            "split, merge or remove), and say in the summary what it showed. ")


def _refine_organ_line(st, guess):
    if st.get("organ"):
        return f"The organ: {st['organ']}, confirmed by me."
    if guess.get("organ"):
        return (f"The organ: {guess['organ']}, inferred by the app ({'; '.join(guess.get('evidence') or [])}); check it "
                "against the cell types, and ask me in questions if it looks like another one.")
    return ("The organ is not known: infer it from the cell types and their expression, use that organ's priors if "
            "you are confident and say so, and ask me in questions.")


def api_refine(req):
    """The Refine rounds of an annotation, with the organs the priors cover."""
    from . import iterate, hetissue
    s = review_app._session(req.path_params["sid"])
    st = iterate.load(s)
    covered = [o for o in hetissue.default_priors()["organs"] if not o.startswith("General")]
    aw = iterate.awaiting(s)
    asked = (st["rounds"][-1].get("asked_t") if st.get("rounds") else None) if aw else None
    return _json(st | {"organs": covered + [o for o in hetissue.user_organs() if o not in covered], "awaiting": aw,
                       "waited_s": round(time.time() - float(asked)) if asked else None})


async def api_refine_ask(req: Request):
    """{organ, message}: ask the agent to review the current round and propose (the organ confirmed by the user, and
    the user's words, which come first)."""
    from . import iterate, hetissue
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        await asyncio.to_thread(_agent_online)  # (offline: nothing recorded as asked, the words stay in the box)
        st, rd = iterate.current(s)
        busy = _agent_busy(b, f"refine:{s.id}", f"reviewing round {rd['n']} of this annotation (Refine)",
                           lambda t: iterate.awaiting(s), cancel=True)
        if busy is not None:
            return busy
        organ = (b.get("organ") or "").strip()
        if organ:
            iterate.set_organ(s, organ)  # (under the refine file's lock: not over a proposal written meanwhile)
            hetissue._remember_organ(s.sample_id, organ)
        msg = (b.get("message") or "").strip()
        if msg:
            rd = iterate.add_message(s, "user", msg)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    user = f"I wrote: \"{msg}\" (this comes first). " if msg else ""
    iterate.mark_asked(s, _chosen_agent(b))
    return _json({"round": rd} | _ask_claude(s, REFINE_REQUEST.format(
        sid=s.id, n=rd["n"], user=user, organ=_refine_organ_line(iterate.load(s), rd["report"]["organ"]),
        image=_refine_image_line(s))))


async def api_refine_start(req: Request):
    """{organ, message, ask, from}: a new round on the annotation's latest version (from: the annotation of the
    round before, whose rounds this one continues); with ask the agent is asked to review and propose."""
    from . import iterate, hetissue
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    from . import report
    noted = False
    try:
        if b.get("from") and b["from"] != s.id:
            if not (config.SESSIONS / str(b["from"]) / "session.json").is_file():  # (deleted since)
                raise ValueError(f"the annotation whose rounds this one continues ({b['from']}) no longer exists")
            iterate.carry(review_app._session(b["from"]), s)
        organ = (b.get("organ") or "").strip() or None
        if organ:
            hetissue._remember_organ(s.sample_id, organ)
        st = await asyncio.to_thread(iterate.start_round, s, organ)
        asyncio.get_running_loop().run_in_executor(None, jobs.release_when_idle)  # (its statistics' arrays go, as after a run)
        rd = st["rounds"][-1]
        report.log_analysis("annotate", "refine", {"organ": organ, "round": rd.get("n"), "ask": bool(b.get("ask")),
                                                   "message": b.get("message")}, session=s.id, sample=s.sample_id)
        noted = True
        if (b.get("message") or "").strip():
            rd = iterate.add_message(s, "user", b["message"].strip())
        out = {"round": rd}
        if b.get("ask"):
            try:
                await asyncio.to_thread(_agent_online)
            except claudelink.Offline as e:  # (the round is made; the agent is asked later)
                return _json(out | {"offline": str(e)})
            busy = _agent_busy(b, f"refine:{s.id}", f"reviewing round {rd['n']} of this annotation (Refine)",
                               lambda t: iterate.awaiting(s), cancel=True)
            if busy is not None:
                return busy
            user = (f"I wrote: \"{b['message'].strip()}\" (this comes first). " if (b.get("message") or "").strip() else "")
            iterate.mark_asked(s, _chosen_agent(b))
            out |= _ask_claude(s, REFINE_REQUEST.format(sid=s.id, n=rd["n"], user=user,
                                                        organ=_refine_organ_line(iterate.load(s), rd["report"]["organ"]),
                                                        image=_refine_image_line(s)))
        return _json(out)
    except ValueError as e:
        if not noted:  # (the round could not start)
            report.log_analysis("annotate", "refine", {"organ": b.get("organ"), "ask": bool(b.get("ask")),
                                                       "message": b.get("message")}, outcome="rejected", error=str(e),
                                session=s.id, sample=s.sample_id)
        return _json({"error": str(e)}, 400)


async def api_refine_message(req: Request):
    """{text}: the user's words to the agent in the Refine window (they come first); the agent revises its proposal."""
    from . import iterate
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    text = (b.get("text") or "").strip()
    if not text:
        return _json({"error": "write something first"}, 400)
    try:
        await asyncio.to_thread(_agent_online)
        busy = _agent_busy(b, f"refine:{s.id}", f"reviewing round {iterate.current(s)[1]['n']} of this annotation (Refine)",
                           lambda t: iterate.awaiting(s), cancel=True)
        if busy is not None:
            return busy
        rd = iterate.add_message(s, "user", text)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    iterate.mark_asked(s, _chosen_agent(b))
    return _json({"round": rd} | _ask_claude(s, REFINE_REPLY.format(sid=s.id, n=rd["n"], text=text.replace('"', "'"))))


async def api_refine_decide(req: Request):
    """{decision: accepted (with edits) | dismissed | stopped}. accepted returns the marker list of the next round,
    which the app annotates (carrying regions, priors and corrections)."""
    from . import iterate
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        if b.get("decision") == "accepted":
            out = iterate.accept(s, b.get("edits") or [], b.get("proposal_time"))
            # the next round is annotated as this one was (only the accepted edits change)
            # an annotation of all slices together is annotated again with all slices together
            return _json(out | {"knn": s.knn_mode(), "spillover": bool(s.scheme.get("spillover")),
                                "joint": bool((s.scheme or {}).get("joint"))})
        return _json({"round": iterate.decide(s, b.get("decision"))})
    except ValueError as e:
        return _json({"error": str(e)}, 400)


async def api_refine_cancel(req: Request):
    """Cancel in the waiting window: the agent's review of the current round is cancelled (iterate.cancel) and the
    agent stopped: the desktop app on this computer ends the agent it opened (its window closes); the server viewer's
    chat ends the agent's run for this annotation. Working on a server, the agent runs on the user's computer: the
    page has the app there end it (agent_here: false)."""
    from . import iterate
    s = review_app._session(req.path_params["sid"])
    try:
        rd = iterate.cancel(s)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    here = os.environ.get("STAGENT_REMOTE") != "1"
    asked = rd.get("asked_agent") or claudelink.agent()  # (the agent this round was asked of: only that one ends)
    ended = []
    if desktop_mode() and here:
        try:
            ended = await asyncio.to_thread(claudelink.close_claude_code, 3.0, [asked])  # (seconds on macOS: off the loop)
        except Exception as e:  # (the round is cancelled all the same: a late proposal is refused)
            print(f"could not end the agent: {e}", flush=True)
    for p in list(_AGENT_PROCS.get(s.id, ())):  # the chat box's run (server viewer)
        try:
            p.terminate()
            ended.append(p.pid)
        except ProcessLookupError:
            pass
    return _json({"cancelled": True, "round": rd["n"], "agent_here": here, "agent": asked, "ended": len(ended)})


async def api_refine_finding(req: Request):
    """{key, verdict: biology | mislabel | null}: the user's verdict on a finding of the agent against the priors."""
    from . import iterate
    s = review_app._session(req.path_params["sid"])
    try:
        b = await req.json()
    except ValueError:
        b = None
    if not isinstance(b, dict) or not isinstance(b.get("key"), str) or b.get("verdict") not in (*iterate.VERDICTS, None):
        return _json({"error": "send {key, verdict: biology, mislabel or null}"}, 400)
    try:
        return _json({"prior_verdicts": iterate.set_verdict(s, b["key"], b.get("verdict"))})
    except ValueError as e:
        return _json({"error": str(e)}, 400)


def api_refine_finding_fig(req):
    """?key=: a small map of where the cells of a finding against the priors lie (the round's annotation): the
    finding's cells red, the rest of its type blue, the other cells grey. 404 when the finding names no cell type."""
    from . import iterate, render
    s = review_app._session(req.path_params["sid"])
    key = req.query_params.get("key") or ""
    try:
        st, rd = iterate.current(s)
        f = next((x for x in ((rd.get("proposal") or {}).get("findings") or []) if x["key"] == key), None)
        if f is None:
            return _json({"error": "no such finding in this round"}, 404)
        # (the round's annotation version; a round of another annotation: this one's latest, named in the file)
        ver = rd.get("version") if rd.get("session") == s.id else s.state()["version"]
        large = req.query_params.get("size") == "large"  # (the map opened on its own: more pixels, smaller dots)
        out = s.dir / "figures" / (f"finding_v{ver}_{hashlib.sha1(json.dumps(f, sort_keys=True).encode()).hexdigest()[:12]}"
                                   f"{'_large' if large else ''}.png")
        if not out.exists():
            rows, of_type, title = iterate.finding_cells(s, f, ver)
            if rows is None:
                return _json({"error": "the finding names no cell type of the annotation"}, 404)
            out.parent.mkdir(parents=True, exist_ok=True)
            # (drawn at a temporary name: a request meanwhile, or a failed drawing, never finds half a picture)
            osutil.replace_atomic(out, lambda t: render.finding_map(
                s.cells.x.to_numpy(), s.cells.y.to_numpy(), rows, of_type, t, title,
                **({"width_in": 10.0, "dpi": 120, "max_n": 400000} if large else {})))
    except (ValueError, KeyError) as e:
        return _json({"error": str(e)}, 404)
    return FileResponse(out, media_type="image/png", headers={"Cache-Control": "no-cache"})


def _agent_online():
    """Before a request is recorded as sent to the agent: raise claudelink.Offline when Claude Code on this computer
    cannot reach the internet (the server viewer's chat and a remote viewer, whose Claude Code runs on the user's
    computer, are not checked here)."""
    if desktop_mode() and os.environ.get("STAGENT_REMOTE") != "1":
        claudelink.check_online()


def _agent_still_open(agent):
    """Whether the agent asked may still be at work: False only when the desktop app opened its window and that window
    is gone (Windows console, macOS Terminal tab): the agent gave up or was closed and holds nothing back. Else True
    (the app cannot tell: an agent the user runs in a terminal or on another computer)."""
    if desktop_mode() and os.environ.get("STAGENT_REMOTE") != "1":
        return claudelink.agent_alive(agent) is not False
    return True


def _chosen_agent(b):
    """The agent the page asks with (it knows it on a server, where the agent runs on the user's computer), else this
    computer's."""
    return b.get("agent") if b.get("agent") in claudelink.AGENTS else claudelink.agent()


def _agent_busy(b, key, label, running, start=True, cancel=False):
    """Before asking the agent (the one chosen: b["agent"] from the page, which knows it on a server, else this
    computer's) to do task key: a 409 when the other agent was asked the same and is still at it (b["force"]: ask
    anyway, e.g. the other stopped); else None, and with start the task is noted for this agent (start=False: only
    checked, noted later with claudelink.task_start when the agent is really asked). cancel: the app can Cancel it."""
    agent = _chosen_agent(b)
    if not b.get("force"):
        t = claudelink.task_busy(key, agent, lambda t: _agent_still_open(t["agent"]) and running(t))
        if t is not None:
            mins = max(1, round((time.time() - float(t["time"])) / 60))
            other = claudelink.AGENTS.get(t["agent"], t["agent"])
            return _json({"error": f"{other} is still {t['label']} (asked {mins} min ago). Wait until it is done"
                                   + (", or Cancel it first" if cancel else "") +
                                   ": two agents doing the same would make conflicting changes.",
                          "agent_busy": {"agent": t["agent"], "name": other, "label": t["label"], "minutes": mins,
                                         "asking": claudelink.AGENTS[agent], "cancel": cancel}}, 409)
    if start:
        claudelink.task_start(key, agent, label)
    return None


def _align_running(sample):
    """An agent asked to align sample is still at it: no alignment proposed for it since it was asked."""
    from . import proposals

    def running(t):
        if any(r.get("tool") == "apply_alignment" and r.get("sample_id") == sample and
               float(r.get("created") or 0) >= float(t["time"]) for r in proposals.all(limit=200)):
            return False
        # (it may keep the placement and propose nothing, e.g. Align again: done when its alignment tools have been
        # quiet for ALIGN_QUIET_S)
        act = claudelink.activity()
        last = float(act.get("time") or 0) if act.get("kind") == "align" and act.get("sample") == sample else 0
        return time.time() - max(last, float(t["time"])) < ALIGN_QUIET_S
    return running


ALIGN_QUIET_S = 10 * 60


def _ask_claude(s, text):
    """Send a request to the user's Claude Code (desktop app) or hand it to the server viewer's chat box."""
    if not desktop_mode():
        return {"message": text}
    return {"claude_code": claudelink.open_claude_code(s.sample_id, s.id, text, send_if_open=True)}


def review_scopes(s):
    """The parts of the analysis the agent can review, whether each has something to review, and its status."""
    from . import analysis, joint
    emb = embedding.current(s.sample_id)
    pid = (emb or {}).get("project")
    n_comp, n_sig = len(analysis.recent(s, "compare")), len(analysis.recent(s, "signaling"))
    avail = {"annotation": None, "organization": None,
             "embedding": None if emb else "run PCA + UMAP first (Embed tab)",
             "niches": None if niches.current(s)[0] else "run the niches first (Niches tab)",
             "compare": None if n_comp else "run a comparison first (Compare tab)",
             "signaling": None if n_sig else "run the cell-cell communication first (Signaling tab)"}
    if s.scheme["kind"] == "none":  # not annotated yet: only the cells on the H&E can be reviewed
        avail = {k: "annotate the sample first" for k in avail} | {"organization": None if not visium.is_bins(s.meta) else
                                                                   "annotate the sample first (Space Ranger placed its bins)"}
    what = {"annotation": "cell types and markers: the computed review candidates, types to merge, split or add, "
                          "sample context, technical problems",
            "organization": "the cells on their nuclei on the H&E (the registration), and torn pieces of tissue you "
                            "outlined (not annotated yet: no cell types)" if s.scheme["kind"] == "none" else
                            "compartments on the H&E (proposed as regions), gradients and neighbors, the cells on "
                            "their nuclei in all areas (crypts, vessels)",
            "embedding": "Leiden clusters against the cell types" + (", slices mixing (joint embedding)" if pid else "")
                         + ", parameters",
            "niches": "what each niche is, names, k and number of niches",
            "compare": f"the {n_comp} comparison(s) you ran: findings, caveats, next analyses",
            "signaling": f"the {n_sig} communication analysis(es) you ran: interactions, caveats, next analyses"}
    return [{"scope": k, "label": v["label"], "categories": v["categories"], "what": what[k], "unavailable": avail[k],
             "status": advice.status(s, k)} for k, v in advice.SCOPES.items()]


async def api_claude_review(req: Request):
    """Review of one part of the analysis (scope). Annotation: the candidates the agent has not judged yet and,
    when the labels changed since its last advice, advice on the cell types. Other scopes: always asked."""
    b = await req.json()
    s = review_app._session(b["session"])
    scope = b.get("scope", "annotation")
    if scope not in advice.SCOPES:
        return _json({"error": f"unknown scope {scope!r}"}, 400)
    v = s.state()["version"]
    label = advice.SCOPES[scope]["label"]
    rkey = f"review:{s.id}:{scope}"
    rlabel = ("reviewing this annotation (Review)" if scope == "annotation" else
              f"reviewing the {label.lower()} of this annotation (Review)")
    busy = _agent_busy(b, rkey, rlabel, lambda t: advice.status(s, scope)["preparing"], start=False)
    if busy is not None:
        return busy
    parts = []
    if scope == "annotation":
        st = claudereview.status(s)
        want_advice = b.get("advice", True) and not advice.status(s, scope)["current"]
        if not st["unchecked"] and not want_advice:
            return _json({"needed": False, **st, "advice": advice.status(s, scope)})
        _agent_online()  # (offline: nothing recorded as asked)
        if st["unchecked"]:
            claudereview.request(s)
            parts.append(REVIEW_REQUEST.format(v=v))
        if want_advice:
            advice.request(s, scope)
            parts.append(f"Then {SCOPE_REQUEST[scope].format(v=v)}. {SCOPE_CHECK.format(scope=scope)}" if parts else
                         SCOPE_LEAD.format(label=label, what=SCOPE_REQUEST[scope].format(v=v)) + SCOPE_CHECK.format(scope=scope))
    else:
        if s.scheme["kind"] == "none" and scope != "organization":
            return _json({"error": "annotate the sample first"}, 400)
        _agent_online()
        advice.request(s, scope)
        what = (REGISTRATION_ONLY if s.scheme["kind"] == "none" else SCOPE_REQUEST[scope]).format(v=v)
        parts.append(SCOPE_LEAD.format(label=label, what=what) + SCOPE_CHECK.format(scope=scope))
        if scope == "organization" and importer.image_of(s.sample_id):  # the registration map, ready when the agent asks
            def scan(sample_id=s.sample_id):
                try:
                    regcheck.windows(sample_id)
                except Exception as e:
                    print(f"registration map of {sample_id}: {e}")
            threading.Thread(target=scan, daemon=True).start()
    text = " ".join(parts) + REVIEW_END
    claudelink.task_start(rkey, _chosen_agent(b), rlabel)  # (asked now: not on the paths above that ask nothing)
    return _json({"needed": True, **_ask_claude(s, text), **claudereview.status(s), "advice": advice.status(s, scope)})


NICHE_K_REQUEST = ("Choose the neighborhood size k for the niche analysis of version {v} (I clicked 'Claude picks "
                   "k'): look at niche_context (cell density, the distance k neighbors cover and the lineages per "
                   "region) and the tissue, choose k per region (or radius_um) so each neighborhood spans the tissue "
                   "scale that matters there (with no regions drawn: radius_um adapts to density, or one k; you may "
                   "offer region outlines with propose_region for a later run), run_niches with it ({n} niches, "
                   "identity {identity}), then look at "
                   "niche_summary, name the niches with name_niches and explain your choice of k in two lines.")


NICHE_K_PROJECT_REQUEST = ("Choose the neighborhood size k for the niches of all slices of this project together "
                           "(I clicked 'Agent chooses' with 'All slices together'; version {v} of this slice): look "
                           "at niche_context(all_slices=True) (each slice's cell density, the distance k neighbors "
                           "cover and the lineages per region; NMF niches need no annotation) and the tissue, choose one k that suits every slice (one k for all slices "
                           "here), run_project_niches with it ({n} niches, identity {identity}), then look at "
                           "niche_summary, name the niches with name_niches (the names go to every slice) and "
                           "explain your choice of k in two lines.")


async def api_claude_niches(req: Request):
    b = await req.json()
    s = review_app._session(b["session"])
    ask = NICHE_K_PROJECT_REQUEST if b.get("project") else NICHE_K_REQUEST  # (All slices together)
    return _json(_ask_claude(s, ask.format(v=s.state()["version"], n=int(b.get("n_niches", 8)),
                                           identity=b.get("identity", "nmf"))))


async def api_niches_run(req: Request):
    """Run the niche analysis in the background; progress under /api/job/niche:<session>."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    job = f"niche:{s.id}"
    if job in JOBS and not JOBS[job]["done"]:  # (a second Run would mark the running one failed)
        return _json({"error": "the niches of this annotation are still being computed", "job": job, "kind": "niches"}, 409)
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None, "kind": "niches",
                 "sample": s.sample_id, "session": s.id, "started": time.time()}

    def work():
        try:
            niches.run(s, k=int(b.get("k", 15)), n_niches=int(b.get("n_niches", 8)), identity=b.get("identity", "nmf"),
                       n_programs=int(b.get("n_programs", 20)),
                       progress=lambda f, m: JOBS[job].update(progress=round(f, 3), stage=m))
            JOBS[job].update(progress=1.0, stage="done", done=True)
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}", done=True)
    return await _spawn(job, work, {"section": "niches", "kind": "niches", "request": b, "session": s.id,
                                    "sample": s.sample_id}) or _json({"job": job})


async def api_embedding_run(req: Request):
    """PCA, UMAP and Leiden of a sample in the background; progress under /api/job/embed:<sample>."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    job = f"embed:{s.sample_id}"
    if job in JOBS and not JOBS[job]["done"]:
        return _json({"error": "already running", "job": job, "kind": "embed"}, 409)
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None, "kind": "embed",
                 "sample": s.sample_id, "started": time.time()}

    def work():
        try:
            embedding.run(s, n_pcs=int(b.get("n_pcs", 30)), n_neighbors=int(b.get("n_neighbors", 15)),
                          min_dist=float(b.get("min_dist", 0.3)), resolution=float(b.get("resolution", 1.0)),
                          progress=lambda f, m: JOBS[job].update(progress=round(f, 3), stage=m))
            JOBS[job].update(progress=1.0, stage="done", done=True)
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}", done=True)
    return await _spawn(job, work, {"section": "embed", "kind": "embed", "request": b, "session": s.id,
                                    "sample": s.sample_id}) or _json({"job": job})


def api_embedding(req):
    return _json({"embedding": embedding.current(req.path_params["sample"])})


def api_embedding_bin(req):
    """Embedding coordinates (float32 x, y pairs in cell order)."""
    try:
        Y = embedding.coords(req.path_params["sample"], req.query_params.get("kind", "umap"))
    except (ValueError, OSError) as e:
        return _json({"error": str(e)}, 404)
    return Response(np.ascontiguousarray(Y, np.float32).tobytes(), media_type="application/octet-stream", headers=NO_CACHE)


def api_niches(req):
    s = review_app._session(req.path_params["sid"])
    return _json({"summary": niches.summary(s)})


async def api_claude_report(req: Request):
    b = await req.json()
    s = review_app._session(b["session"])
    return _json(_ask_claude(s, REPORT_REQUEST.format(v=s.state()["version"])))


# ---------------- high-level advice and report ----------------
def api_advice(req):
    """Claude's high-level advice (outlines in viewer image coordinates), its status, and the report's date."""
    s = review_app._session(req.path_params["sid"])
    v = view(s.sample_id)
    out = []
    for x in advice.items(s):
        if x["status"] == "draft":  # the agent has not checked it yet
            continue
        a = dict(x["action"] or {})
        if "polygons_px" in a:
            a["outlines"] = [_viewer_poly(v, p) for p in a.pop("polygons_px")]
        if a.get("areas"):  # local registration: the areas off their nuclei
            a["outlines"] = [_viewer_poly(v, r["polygon_px"]) for r in a["areas"]]
            a["labels"] = [r["id"] for r in a.pop("areas")]
        a.pop("correction_px", None)
        out.append(x | {"action": a or None})
    rep = advice.report(s)
    return _json({"items": out, "categories": advice.CATEGORIES, "status": advice.status(s), "scopes": review_scopes(s), "signature": advice.signature(s),
                  "report": rep and {k: rep[k] for k in ("version", "time") if k in rep},
                  "registration_fixed": bool(s.meta.get("registration_fixes"))})


def _reload_sample(sample_id):
    """Drop cached sessions and views of a sample whose cell positions changed (view() and _session() also notice
    it by themselves, from the file's modification time)."""
    view(sample_id)
    for sid in [k for k, x in review_app._sessions.items() if x.sample_id == sample_id]:
        review_app._sessions.pop(sid, None)
    if mcp_server._active.get("session") is not None and mcp_server._active["session"].sample_id == sample_id:
        mcp_server._active["session"] = Session(mcp_server._active["session"].id)


_CHECK_HEAD = {"fine": ("Cells on their nuclei", "#2d6a45"), "local": ("Some areas sit off their nuclei", "#9a5200"),
               "global": ("The whole tissue is slightly off its nuclei", "#9a5200"),
               "global and local": ("The tissue is off its nuclei, more in some areas", "#9a5200")}


def _sample_label(sample):
    try:
        m = json.load(open(config.SAMPLES / sample / "meta.json", encoding="utf-8"))
        return m.get("project_section") or m.get("name") or sample
    except (OSError, ValueError):
        return sample


def api_registration_figure(req):
    """A figure of the registration check or of the local registration (samples/<s>/align/placement_*.jpg)."""
    sample, name = req.path_params["sample"], req.query_params.get("f", "")
    if "/" in sample or ".." in sample or not re.fullmatch(r"placement_\d+\.jpg", name):
        return _json({"error": "no such figure"}, 404)
    f = config.SAMPLES / sample / "align" / name
    return FileResponse(f, media_type="image/jpeg") if f.exists() else _json({"error": "no such figure"}, 404)


async def api_registration_local_undo(req: Request):
    """Put the cells back where they were before the last local registration (Undo in its result window), while
    nothing else has moved them since."""
    sample = req.path_params["sample"]
    if "/" in sample or ".." in sample or not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample}"}, 404)
    if _busy(sample):
        return _json({"error": "the sample is busy: try again when it ends"}, 409)
    sd = config.SAMPLES / sample
    keep = sd / "align" / "before_local"
    rl = json.load(open(sd / "meta.json", encoding="utf-8")).get("registration_local") or {}
    if not (keep / "cells.parquet").exists() or rl.get("key") != regcheck._key(sample, importer.image_of(sample)):
        return _json({"error": "the cells have moved since that correction: it can no longer be undone here"}, 409)
    osutil.replace_atomic(sd / "cells.parquet", lambda tmp: shutil.copy2(keep / "cells.parquet", tmp))
    # only the placement's keys come back: a rename (or anything else) made meanwhile stays
    saved, m = json.load(open(keep / "meta.json", encoding="utf-8")), json.load(open(sd / "meta.json", encoding="utf-8"))
    for k in ("placement_affine", "placement_affine_import", "registration_by", "registration_fixes", "registration_local"):
        if k in saved:
            m[k] = saved[k]
        else:
            m.pop(k, None)
    dump_json(m, sd / "meta.json", indent=1)
    if (keep / "regcheck.json").exists():  # the cells are back where they were checked: the check is valid again
        osutil.replace_atomic(regcheck._file(sample), lambda tmp: shutil.copy2(keep / "regcheck.json", tmp))
    shutil.rmtree(keep, ignore_errors=True)
    _reload_sample(sample)
    return _json({"ok": True})


async def api_align_auto(req: Request):
    """Align the sample's cells to its image without the agent (Align automatically): align.auto, the best of the
    search's candidates by the whole-tissue check, applied (Undo puts the cells back). A run under
    /api/job/autoalign:<sample>; its result: applied (or the reason), the candidate, ambiguous (another orientation fits
    almost as well: the page suggests Align with Agent), the check's verdict."""
    sample = req.path_params["sample"]
    if "/" in sample or ".." in sample or not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample}"}, 404)
    if _busy(sample):
        return _json({"error": "the sample is busy (an import, filter, annotation or correction is running): try again when it ends"}, 409)
    job = f"autoalign:{sample}"
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None, "kind": "autoalign",
                 "sample": sample, "started": time.time()}

    def work():
        try:
            r = align.auto(sample, progress=lambda f, m: JOBS[job].update(progress=round(f, 3), stage=m))
            if r["applied"]:
                _reload_sample(sample)
            JOBS[job].update(progress=1.0, stage="done", done=True,
                             result={k: r.get(k) for k in ("applied", "reason", "candidate", "orientation", "ambiguous")}
                             | {"verdict": (r.get("check") or {}).get("verdict"),
                                "median_um": (r.get("check") or {}).get("median_um"),
                                "tried": len(r["candidates"])})
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}" if not isinstance(e, ValueError) else str(e), done=True)
    return await _spawn(job, work, {"section": "registration", "kind": "auto_align", "request": {}, "sample": sample}) \
        or _json({"job": job})


async def api_registration_quick(req: Request):
    """The quick check of the image the cells are on (seconds; after an instrument image is put under them): regcheck.quick,
    kept in meta quick_check (Steps shows it); the pending check is then asked."""
    sample = req.path_params["sample"]
    if "/" in sample or ".." in sample or not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample}"}, 404)
    try:
        r = await asyncio.to_thread(regcheck.quick, sample)
    except (ValueError, OSError) as e:
        return _json({"error": str(e)}, 400)
    try:
        mf = config.SAMPLES / sample / "meta.json"
        mm = json.load(open(mf, encoding="utf-8"))
        mm.pop("check_pending", None)
        mm["quick_check"] = {**r, "key": regcheck._key(sample, importer.image_of(sample)), "time": time.strftime("%Y-%m-%dT%H:%M:%S")}
        dump_json(mm, mf, indent=1)
    except (OSError, ValueError):
        pass
    return _json(r)


async def api_registration_check(req: Request):
    """Check the registration now, without the agent (Steps > H&E > Check): the cells against the nuclei in
    windows over the whole tissue (regcheck.summary; the windows of the alignment's check are reused). A run under
    /api/job/regcheck:<sample>; its result: the verdict, the areas off their nuclei and how far."""
    sample = req.path_params["sample"]
    try:
        b = await req.json()
    except ValueError:  # (no body)
        b = {}
    if "/" in sample or ".." in sample or not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample}"}, 404)
    s = _open_session((b or {}).get("session") if isinstance(b, dict) else None)
    if s is None or s.sample_id != sample:
        return _json({"error": "open the sample first"}, 400)
    if _busy(sample):
        return _json({"error": "the sample is busy (an import, filter, annotation or correction is running): try again when it ends"}, 409)
    job = f"regcheck:{sample}"
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None, "kind": "regcheck", "sample": sample,
                 "started": time.time()}
    try:  # the check the page runs by itself after an instrument image: asked once (run now)
        mf = config.SAMPLES / sample / "meta.json"
        mm = json.load(open(mf, encoding="utf-8"))
        if mm.pop("check_pending", None):
            dump_json(mm, mf, indent=1)
    except (OSError, ValueError):
        pass

    def work():
        try:
            r = regcheck.summary(s, progress=lambda f, m: JOBS[job].update(progress=round(0.9 * f, 3), stage=m))
            if r.get("error"):
                raise ValueError(r["error"])
            try:  # the step shows this check from now on (it reuses the alignment's windows: their file is not newer)
                mf = config.SAMPLES / sample / "meta.json"
                mm = json.load(open(mf, encoding="utf-8"))
                mm["registration_checked"] = {"key": regcheck._key(sample, importer.image_of(sample)),
                                              "time": time.strftime("%Y-%m-%dT%H:%M:%S"), "verdict": r["verdict"],
                                              "median_um": r.get("median_offset_um"),
                                              "new_alignment": bool((r.get("new_alignment") or {}).get("advised")),
                                              # far off over most of the tissue, but Align automatically's own
                                              # placement (aligning again gives the same): the local registration
                                              # (or, done already, the agent / a registration file)
                                              "same_as_automatic": bool((r.get("new_alignment") or {}).get("same_as_automatic")),
                                              "local_done": bool((r.get("new_alignment") or {}).get("local_done")),
                                              "older_automatic": bool((r.get("new_alignment") or {}).get("older_automatic")),
                                              "read_share": (r.get("new_alignment") or {}).get("read_share")}
                dump_json(mm, mf, indent=1)
            except (OSError, ValueError):
                pass
            areas = r.get("areas") or []
            JOBS[job].update(progress=0.95, stage="drawing the figure")
            head, color = _CHECK_HEAD[r["verdict"]]
            if (r.get("new_alignment") or {}).get("advised"):  # far off over most of the tissue: not "on their nuclei"
                head, color = "Cells far off their nuclei over most of the tissue", "#b3261e"
            fig = align.placement_figure(sample, f"{_sample_label(sample)}: {head}", color)
            JOBS[job].update(progress=1.0, stage="done", done=True, result={
                "figure": Path(fig).name,
                "verdict": r["verdict"], "n_areas": r.get("n_areas", 0), "median_offset_um": r.get("median_offset_um"),
                "max_offset_um": max([a.get("max_offset_um") or 0 for a in areas] + [r["affine_part"]["max_offset_um"]]),
                "moves_um_max": r["correction"]["moves_cells_um_max"],
                # how much of the tissue is off: the page offers the local registration on the same rule as the
                # alignment's check (align.LOCAL_SHARE of the windows, or one far off), not on the whole-tissue median,
                # which a shift in one place hardly moves
                "windows_off": r.get("windows_off"), "trusted_windows": r.get("trusted_windows"),
                "windows_off_read": r.get("windows_off_read"), "windows_shifted_far": r.get("windows_shifted_far"),
                "share_off": round(r.get("windows_off", 0) / max(r.get("trusted_windows") or 0, 1), 3),
                "share_in_areas": r.get("share_in_areas"), "large_shift": r.get("large_shift"),
                # unread windows the middle pass moves onto their nuclei (searched further, confirmed once moved)
                "mid_windows": (r.get("correction") or {}).get("middle_pass_windows") or 0,
                "older_automatic": bool((r.get("new_alignment") or {}).get("older_automatic")),
                "local_share": align.LOCAL_SHARE,
                # far off over most of the tissue (a rotation or scale error of the whole alignment): align again
                "new_alignment": bool((r.get("new_alignment") or {}).get("advised")),
                "read_share": (r.get("new_alignment") or {}).get("read_share"),
                "same_as_automatic": bool((r.get("new_alignment") or {}).get("same_as_automatic")),
                "local_done": bool((r.get("new_alignment") or {}).get("local_done")),
                # what the correction leaves, measured again with the cells moved by it
                "after_median_um": r["correction"].get("median_offset_after_um"),
                "after_windows_off": r["correction"].get("windows_off_after")})
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}" if not isinstance(e, ValueError) else str(e), done=True)
    return await _spawn(job, work) or _json({"job": job})


async def api_registration_local(req: Request):
    """Do the local registration now, without a review (the alignment's check found areas off their nuclei and the
    user chose Do local registration): the offsets measured over the whole tissue, the correction checked by measuring
    again (regcheck.correction) and applied, as the Review's "correct locally" does. A run under /api/job/regfix:<sample>."""
    sample = req.path_params["sample"]
    if "/" in sample or ".." in sample or not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample}"}, 404)
    job = f"regfix:{sample}"
    if _busy(sample):
        return _json({"error": "the sample is busy (an import, annotation or correction is running): try again when it ends"}, 409)
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None, "kind": "regfix", "sample": sample,
                 "started": time.time()}

    def work():
        try:
            say = lambda f, m: JOBS[job].update(progress=round(0.7 * f, 3), stage=m)
            w = regcheck.windows(sample, say)
            f = regcheck.correction(sample, w, lambda fr, m: JOBS[job].update(progress=round(0.7 + 0.1 * fr, 3), stage=m))
            fix = {k: f[k] for k in regcheck.FIX_KEYS if k in f}
            sd = config.SAMPLES / sample
            keep = sd / "align" / "before_local"   # the placement before, for Undo in the result window
            keep.mkdir(parents=True, exist_ok=True)
            shutil.copy2(sd / "cells.parquet", keep / "cells.parquet"); shutil.copy2(sd / "meta.json", keep / "meta.json")
            if regcheck._file(sample).exists():  # the check of the placement before (Undo puts it back with the cells)
                shutil.copy2(regcheck._file(sample), keep / "regcheck.json")
            with jobs.critical():  # the cells' file is written whole or not at all
                importer.apply_registration_fix(sample, fix)
                mf = config.SAMPLES / sample / "meta.json"
                m = json.load(open(mf, encoding="utf-8"))
                m["registration_local"] = {"key": regcheck._key(sample, importer.image_of(sample)),
                                           "time": time.strftime("%Y-%m-%d %H:%M"), "moved_um_max": f["moved_um_max"],
                                           "moved_um_median": f["moved_um_median"]}
                dump_json(m, mf, indent=1)
            _reload_sample(sample)
            res = {"moved_um_max": f["moved_um_max"], "moved_um_median": f["moved_um_median"]}
            try:  # measured again where the cells are now, for the user to see before accepting
                say2 = lambda fr, m: JOBS[job].update(progress=round(0.8 + 0.18 * fr, 3), stage=f"measuring again: {m}")
                regcheck.windows(sample, say2)
                st2 = align.window_stats(regcheck.windows(sample))
                fig = align.placement_figure(sample, f"{_sample_label(sample)} after the local registration: median "
                                             f"{st2['median_um']} um", "#2d6a45")
                res |= {"figure": Path(fig).name, "after_median_um": st2["median_um"], "after_share_off": st2["share_off"],
                        "after_read_share": st2.get("read_share"),
                        # large shifts the 600 um windows still find (not in the share of the 200 um windows read)
                        "after_large_shift_windows": st2.get("large_shift_windows"), "after_large_shift_um": st2.get("large_shift_um")}
            except Exception as e:  # (the correction stands; only its figure is missing)
                print(f"local registration of {sample}: no figure ({e})")
            JOBS[job].update(progress=1.0, stage="done", done=True, result=res)
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}", done=True)
    return await _spawn(job, work) or _json({"job": job})


async def api_advice_act(req: Request):
    """The user takes a piece of advice: step region (add the outline as a region), prior_preview / prior (preview
    or add its prior), registration / undo_registration, claude (send its request to Claude Code)."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        x = advice.get(s, b.get("id", ""))
        a = x["action"] or {}
        step = b.get("step")
        if step == "region":
            name = str(b.get("name") or a["name"]).strip()
            from . import regions as regmod
            ver = s.set_region_shape([], name, regmod.normalize_pieces(a["polygons_px"]), author="Claude advice")
            if not a.get("prior"):
                advice.set_status(s, x["id"], "done", f"region {name}")
            return _json({"new_version": ver, "message": s.state(ver)["message"], "prior": bool(a.get("prior"))})
        if step in ("prior_preview", "prior"):
            spec = dict(a["prior"], author="Claude advice (accepted in the viewer)")
            if step == "prior_preview":
                p = s.preview_constraint(spec)
                return _json({k: p[k] for k in ("interpretation", "n_label_changes", "top_transitions")})
            ver = s.add_constraint(spec)
            advice.set_status(s, x["id"], "done", "prior added")
            return _json({"new_version": ver, "message": s.state(ver)["message"]})
        if step == "registration":
            if a.get("mode") == "align":  # the page runs Align automatically itself (/api/sample/<s>/align/auto)
                return _json({"error": "a new alignment runs as Align automatically, not as a correction"}, 400)
            fix = a["correction_px"]
            if a.get("mode") == "local" and a.get("key") != regcheck._key(s.sample_id, importer.image_of(s.sample_id)):
                def fresh():  # the cells moved since the agent's check (e.g. a correction undone): measure again
                    if regcheck.summary(review_app._session(s.id))["verdict"] == "fine":
                        raise ValueError("the cells sit on their nuclei everywhere now: nothing to correct")
                    f = regcheck.correction(s.sample_id)
                    return {k: f[k] for k in regcheck.FIX_KEYS if k in f}
                fix = await asyncio.to_thread(fresh)
            r = importer.apply_registration_fix(s.sample_id, fix)
            advice.set_status(s, x["id"], "done", "registration corrected")
            _reload_sample(s.sample_id)
            return _json(r | {"reload": True})
        if step == "undo_registration":
            r = importer.undo_registration_fix(s.sample_id)
            advice.set_status(s, x["id"], "open")
            _reload_sample(s.sample_id)
            return _json(r | {"reload": True})
        if step == "claude":
            return _json(_ask_claude(s, a["request"]))
        if step == "niche_names":
            names = niches.set_names(s, a["names"])
            advice.set_status(s, x["id"], "done", "niches named")
            return _json({"names": names, "message": "Niches named"})
        if step in ("show", "rerun"):  # done in the page; noted so the agent sees it was used
            advice.set_status(s, x["id"], "done", "shown on the map" if step == "show" else f"settings put in the {a['tab']} tab")
            return _json({"ok": True})
        raise ValueError(f"unknown step {step!r}")
    except (ValueError, KeyError) as e:
        return _json({"error": str(e)}, 400)


async def api_advice_status(req: Request):
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        advice.set_status(s, b.get("id", ""), b.get("status", ""), str(b.get("note") or "")[:200])
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"ok": True})


def api_report(req):
    s = review_app._session(req.path_params["sid"])
    return _json({"report": advice.report(s)})


def api_report_md(req):
    s = review_app._session(req.path_params["sid"])
    rep = advice.report(s)
    if not rep:
        return _json({"error": "no report yet"}, 404)
    return FileResponse(rep["path"], media_type="text/markdown", filename=f"{projects.file_stem(s.sample_id)}_annotation_report.md")


async def api_report_save(req: Request):
    """Write the report to a path the user chose (desktop app: Save dialog)."""
    if not desktop_mode():  # writes to a path of the user's choosing: only the desktop app's own Save dialog
        return _json({"error": "only in the desktop app"}, 403)
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    rep = advice.report(s)
    try:
        if not rep:
            raise ValueError("no report yet")
        shutil.copy(rep["path"], Path(b["path"]).expanduser())
    except (OSError, KeyError, ValueError) as e:
        return _json({"error": str(e)}, 400)
    return _json({"saved": b["path"]})


async def api_claude_code(req: Request):
    b = await req.json()
    return _json(claudelink.open_claude_code(b.get("sample"), b.get("session"), (b.get("request") or "").strip() or None))


# ---------------- import ----------------
async def api_import_inspect(req: Request):
    b = await req.json()
    try:
        if b.get("kind") == "xenium":
            return _json(importer.inspect_xenium_many(b.get("entries") or [b["folder"]]))
        if b.get("kind") == "stereoseq":
            x = importer.inspect_stereoseq(b.get("entries") or [b.get("folder")])
            return _json({"slices": [x | {"n_cells": x.get("n_cells", 0), "key": Path(x["cellbin_gef"] or x["cell_gem"] or x["gem"]).name.split(".")[0]}]})
        if b.get("kind") == "visium":
            x = importer.inspect_visium((b.get("entries") or [b.get("folder")])[0], b.get("segmentation") or None)
            return _json({"slices": [x | {"n_cells": x.get("n_bins", 0)}]})
        if b.get("kind") in importer.FLAT_FILES:
            return _json(importer.inspect_flat_many(b["kind"], b.get("entries") or []))
        paths = [p for p in b.get("h5ad", []) if p]
        if not paths:
            raise ValueError("choose one or more h5ad or RDS files")
        return _json(importer.inspect_h5ad(paths))
    except (ValueError, OSError, KeyError) as e:
        return _json({"error": str(e)}, 400)


def _import_names(name, b, sections, folders):
    """The samples an import from the dialog writes: the sample, or a project's slices (only these are removed when
    it fails: another import or the agent may be writing other samples meanwhile)."""
    names = [name]
    try:
        kind = b.get("kind", "h5ad")
        keys = (sections if kind == "h5ad" else [x["key"] for x in importer.flat_sources(kind, folders)]
                if kind in importer.FLAT_FILES else [x["key"] for x in importer.xenium_sources(folders)] if folders else [])
        if len(keys) > 1:
            names += [projects.slice_name(name, k) for k in keys]
    except Exception:  # the sources themselves were the problem: nothing past the sample's own name was written
        pass
    return names


async def api_import(req: Request):
    """Import a sample in the background; progress under /api/job/import:<name>."""
    b = await req.json()
    name = str(b.get("name", "")).strip()
    job = f"import:{name}"
    if job in JOBS and not JOBS[job]["done"]:  # (a second Import would mark the running one failed)
        return _json({"error": f"{name} is being imported already; wait until it finishes", "job": job}, 409)
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None, "log": []}

    def say(msg):
        JOBS[job]["log"].append(msg)
        JOBS[job].update(stage=msg, progress=min(0.95, JOBS[job]["progress"] + 0.15))

    sections = [s for s in (b.get("sections") or []) if s]
    folders = [f for f in (b.get("folders") or []) if f]  # Xenium: folders and / or files

    def work():
        from . import samplestore
        replaced = None
        if b.get("replace") and (config.SAMPLES / name / "meta.json").exists():  # the old sample to the trash first
            if len(sections) > 1 or len(folders) > 1:
                JOBS[job].update(error="Replace works for one sample, not for several slices at once", done=True)
                return
            if _busy(name, skip=job):
                JOBS[job].update(error="an annotation or analysis of this sample is still running", done=True)
                return
            try:
                with jobs.critical():  # (a stop after it, not between the removal and its put_back)
                    replaced = _remove_sample(name, keep_project=True, why="replaced")

                    def put_back(info=replaced):  # (stopped: after the import's own undo)
                        samplestore.restore(info)
                        _forget_sample(name)
                    jobs.on_stop(put_back)
            except Exception as e:  # (samplestore.remove put back what it had moved)
                JOBS[job].update(error=f"the old {name} could not be moved to the trash, nothing was imported: "
                                       f"{type(e).__name__}: {e}", done=True)
                return
            say(f"the old {name} went to the trash ({len(replaced['sessions'])} annotations with it)")
        had = {d.name for d in config.SAMPLES.iterdir()} if config.SAMPLES.exists() else set()
        had_project = (projects.PROJECTS / f"{name}.json").exists()

        def undo():  # what this import wrote is removed, so it can be run again as it was
            importer.remove_samples([n for n in _import_names(name, b, sections, folders) if n not in had])
            if not had_project and (projects.PROJECTS / f"{name}.json").exists():
                (projects.PROJECTS / f"{name}.json").unlink()
        jobs.on_stop(undo)
        try:
            kind = b.get("kind", "h5ad")
            flat = importer.flat_sources(kind, folders) if kind in importer.FLAT_FILES else None
            n_xenium = len(importer.xenium_sources(folders)) if kind == "xenium" and folders else len(flat or [])
            if kind == "image":  # an H&E (or other image) without cells: regions are drawn on it
                importer.import_image(name, b.get("he") or "", um_per_px=b.get("um_per_px") or None,
                                      description=b.get("description", ""), overwrite=bool(b.get("overwrite")),
                                      progress=say, image_kind=b.get("he_kind") or "H&E")
            elif kind == "stereoseq":  # a SAW output: cells or 8 um bins (stereoseq.py), on its registered image
                importer.import_stereoseq(name, folders or b["folder"], image=b.get("he") or None,
                                          description=b.get("description", ""), overwrite=bool(b.get("overwrite")),
                                          progress=say, unit=b.get("unit") or "auto")
            elif kind == "visium":  # a Space Ranger output: bins (visium.py); its own alignment places them
                importer.import_visium(name, folders[0] if folders else b["folder"], he=b.get("he") or None,
                                       description=b.get("description", ""), overwrite=bool(b.get("overwrite")),
                                       progress=say, segmentation=b.get("segmentation") or None,
                                       unit=b.get("unit") or "auto")
            elif len(sections) > 1 or n_xenium > 1:  # several slices: a project, one sample per slice
                importer.import_project(name, kind, b.get("h5ad") if kind == "h5ad" else folders,
                                        sections=sections, section_column=b.get("section_column") or None,
                                        he=b.get("he") or None, registration=b.get("registration") or None,
                                        he_kind=b.get("he_kind") or "H&E", region_column=b.get("region_column") or None,
                                        description=b.get("description", ""), overwrite=bool(b.get("overwrite")),
                                        progress=say)
            elif flat:
                importer.import_flat(kind, name, flat[0], he=b.get("he") or None, registration=b.get("registration") or None,
                                     description=b.get("description", ""), overwrite=bool(b.get("overwrite")), progress=say,
                                     he_kind=b.get("he_kind") or "H&E", registration_section=b.get("registration_section") or None)
            elif b.get("kind") == "xenium":
                importer.import_xenium(name, importer.xenium_sources(folders)[0] if folders else b["folder"], he=b.get("he") or None, registration=b.get("registration") or None,
                                       description=b.get("description", ""), overwrite=bool(b.get("overwrite")), progress=say,
                                       he_kind=b.get("he_kind") or "H&E", registration_section=b.get("registration_section") or None)
            else:
                importer.import_sample(name, b["h5ad"], b.get("he") or None, b.get("registration") or None, b.get("section_column") or None,
                                       b.get("section") or (sections[0] if sections else None),
                                       region_column=b.get("region_column") or None,
                                       description=b.get("description", ""), overwrite=bool(b.get("overwrite")), progress=say,
                                       he_kind=b.get("he_kind") or "H&E", registration_section=b.get("registration_section") or None)
            geo = [g for g in (b.get("regions_geojson") or []) if g]
            if geo:  # outlines drawn on the H&E (QuPath): one for the sample, or one per slice in their order
                p = projects.load(name) if (projects.PROJECTS / f"{name}.json").exists() and (len(sections) > 1 or n_xenium > 1) else None
                ids = p["samples"] if p else [name]
                if len(geo) != len(ids):
                    raise ValueError(f"{len(geo)} GeoJSON files for {len(ids)} slices: give one per slice, in their order")
                for sid, g in zip(ids, geo):
                    per = importer.attach_regions(sid, g)
                    say(f"regions of {sid}: " + (", ".join(f"{k} ({v} cells)" for k, v in per.items()) if per is not None
                        else "kept until the H&E is aligned (new annotations start with them from then on)"))
            if b.get("regions_from") and kind != "image":  # regions drawn on a sample of the same H&E only
                text, info = importer.image_sample_regions(b["regions_from"], b.get("he") or None)
                for sid in (projects.load(name)["samples"] if (projects.PROJECTS / f"{name}.json").exists()
                            and (len(sections) > 1 or n_xenium > 1) else [name]):
                    try:
                        per = importer.attach_regions(sid, text=text, source=f"sample {b['regions_from']}")
                    except ValueError as e:  # a slice of a shared H&E outside every outline
                        say(f"regions of {sid}: none ({e})")
                        continue
                    say(f"regions of {sid} from {b['regions_from']}: " + (
                        ", ".join(f"{k} ({v} cells)" for k, v in per.items()) if per is not None
                        else "kept until the H&E is aligned (new annotations start with them from then on)"))
            if replaced:
                samplestore.finish_replace(replaced)
                _forget_sample(name)
            JOBS[job].update(progress=1.0, stage="done", done=True)
        except Exception as e:  # shown in the dialog, and kept in the log (a Report bug takes its end)
            import traceback
            print(f"import {name} failed:\n{traceback.format_exc()}", flush=True)
            undo()
            if replaced:  # the old sample comes back as it was
                try:
                    samplestore.restore(replaced)
                    _forget_sample(name)
                except Exception as e2:
                    e = RuntimeError(f"{e}; the old sample could not be put back ({e2}): it is in {replaced['trash']}")
            JOBS[job].update(error=f"{type(e).__name__}: {e}", done=True)
    return await _spawn(job, work) or _json({"job": job})


def _stains_of(sample_id, meta):
    """The stains a sample has: names, [] (none), or None (CosMx / Xenium not looked at yet: read when annotating)."""
    from . import protein
    d = config.SAMPLES / sample_id
    if (d / "protein.parquet").exists():
        try:
            import pyarrow.parquet as pq
            return [c for c in pq.read_schema(d / "protein.parquet").names[1:] if not protein.skipped(c)]
        except Exception:
            return None
    if (d / "protein.none").exists() or (meta.get("source") or {}).get("kind") not in ("cosmx", "xenium"):
        return []
    return None


def api_samples(req):
    t = list_samples()
    ss = list_sessions()
    rows = []
    for r in t.to_dict("records"):
        meta = json.load(open(config.SAMPLES / r["sample_id"] / "meta.json"))
        mine = ss[ss.sample_id == r["sample_id"]] if len(ss) else ss
        rows.append(r | {"bundle_dir": str(config.SAMPLES / r["sample_id"]), "source_dir": meta.get("source_dir"),
                         "he_path": meta.get("he_path"), "image_kind": meta.get("image_kind"),
                         "image_pending": meta.get("image_pending"), "image_pending_kind": meta.get("image_pending_kind"),
                         "registration_by": meta.get("registration_by"),
                         "has_registration": bool(meta.get("registration_affine")),
                         "can_undo_placement": bool(meta.get("placement_previous")),
                         "project": meta.get("project"), "name": meta.get("name"), "metadata": meta.get("metadata") or {},
                         "unit": "bins" if visium.is_bins(meta) and (meta.get("source") or {}).get("unit") != "cells" else "cells",
                         "spaceranger": visium.is_bins(meta),  # placed on a grid by its pipeline: no nuclei registration check
                         "platform": {"visium_hd": "Visium HD", "visium": "Visium", "stereoseq": "Stereo-seq"}.get(
                             (meta.get("source") or {}).get("kind")),
                         "n_genes": meta.get("n_genes"), "stains": _stains_of(r["sample_id"], meta),
                         "image_only": bool(meta.get("image_only")), "um_per_px_known": meta.get("um_per_px_known", True),
                         "filter": {"params": f["params"], "n_cells_removed": f["n_cells_removed"],
                                    "n_genes_removed": len(f["genes_removed"])} if (f := meta.get("filter")) else None,
                         "sessions": mine.sort_values("created_at", ascending=False)[["session_id", "created_at", "n_versions", "method", "loaded", "name"]]
                         .to_dict("records") if len(mine) else []})
    return _json(rows)


async def _project_job(pid, fn, estimate_s=None, kind=None, request=None):
    """Run a project-wide analysis in the background; progress under /api/job/project:<id>. kind (annotate, embed,
    niches): what runs, so a page opened again (a reconnect) can follow it (/api/sample/<s>/running)."""
    job = f"project:{pid}"
    if job in JOBS and not JOBS[job]["done"]:
        return _json({"error": f"an analysis of this project is still running ({JOBS[job].get('kind') or 'analysis'})",
                      "job": job, "kind": JOBS[job].get("kind")}, 409)
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None, "started": time.time(),
                 "estimate_s": estimate_s, "kind": kind, "project": pid}

    def work():
        try:
            fn(lambda f, m: JOBS[job].update(progress=round(f, 3), stage=m))
            JOBS[job].update(progress=1.0, stage="done", done=True)
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}", done=True)
    log = {"section": kind, "kind": kind, "request": request, "project": pid} if kind else None  # (All slices)
    return await _spawn(job, work, log) or _json({"job": job})


async def api_project_annotate(req: Request):
    from . import joint
    pid, b = req.path_params["pid"], await req.json()
    if b.get("markers_text") is not None and not isinstance(b["markers_text"], str):
        return _json({"error": "markers_text must be text"}, 400)
    busy = [x for x in projects.load(pid)["samples"] if _placing(x)]
    if busy:
        return _json({"error": f"a slice is busy (an import, filter, alignment or registration check is running: "
                               f"{', '.join(busy[:4])}): try again when it ends"}, 409)
    return await _project_job(pid, lambda say: joint.annotate(pid, b.get("markers_text", ""), b.get("resolution"),
                                                        bool(b.get("carry")), say, b.get("knn"),
                                                        spillover=bool(b.get("spillover", True))),
                        estimate_s=b.get("estimate_s"), kind="annotate", request=b)


async def api_project_embed(req: Request):
    from . import joint
    pid, b = req.path_params["pid"], await req.json()
    return await _project_job(pid, lambda say: joint.embed(pid, int(b.get("n_pcs", 30)), int(b.get("n_neighbors", 15)),
                                                     float(b.get("min_dist", 0.3)), float(b.get("resolution", 1.0)),
                                                     bool(b.get("harmony", True)), say), kind="embed", request=b)


async def api_project_niches(req: Request):
    from . import joint
    pid, b = req.path_params["pid"], await req.json()
    return await _project_job(pid, lambda say: joint.niches(pid, int(b.get("k", 15)), int(b.get("n_niches", 8)),
                                                      b.get("identity", "nmf"), int(b.get("n_programs", 20)), say,
                                                      sessions=b.get("sessions")), kind="niches", request=b)


# ---------------- differential expression and composition ----------------
ANALYSES = LRU(8)   # recent results, for their CSV


def _used(b, c):
    """The request as run: for an analysis of all slices, every slice's annotation the server used (the page sends
    only the slices opened; the others are their latest annotations), so the records say which cells it was on.
    Set in b itself: the run log of the bug reports (report.log_analysis, noted when the run ends) holds b too."""
    if b.get("scope") == "project" and c.sessions:
        b["sessions"] = {s.sample_id: s.id for s in c.sessions}
    return b


def _slices_of(b):
    """The slices of an analysis of some of a project's slices (Selected slices: {scope: "project", slices: [sample
    ids]}), else None (one slice, or all)."""
    x = b.get("slices") if b.get("scope") == "project" else None
    return [str(v) for v in x] if isinstance(x, list) and x else None


def _with_slices(r, c):
    """A result of some of the project's slices names them (the page: "3 selected slices pooled")."""
    if getattr(c, "only", None):
        sec = (projects.load(c.pid)["slices"] if c.pid else {})  # (as renamed in the project, as the page shows them)
        r["slices"] = [str((sec.get(x) or {}).get("section") or _sample_label(x)) for x in c.only]
        r["slice_ids"] = list(c.only)
    return r


def _keep_result(b, kind, result, table, sessions=()):
    """The last result of each analysis kind, kept with the annotation (analysis.keep_result) and, for an analysis of
    all slices (sessions: its Cells' annotations), with each slice's: Last result works after a reload and there."""
    from . import analysis
    s = review_app._session(b["session"])
    test_id = (result.get("test") or {}).get("id")
    analysis.keep_result([s, *(sessions if b.get("scope") == "project" else ())], kind, b, result, table,
                         b.get("selection"), {test_id: ANALYSES[test_id]} if test_id and test_id in ANALYSES else None)


def _json_default(o):
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def _table(key):
    """A result's full table: in memory, else kept in an annotation's results/ folder."""
    t = ANALYSES.get(key)
    if t is None and re.fullmatch(r"[0-9a-f]{12}", key or "") and config.SESSIONS.exists():
        f = next(config.SESSIONS.glob(f"*/results/{key}.parquet"), None)
        if f is not None:
            t = ANALYSES[key] = pd.read_parquet(f)
            while len(ANALYSES) > ANALYSES.n:
                ANALYSES.popitem(last=False)
    return t


def api_results(req):
    """The last result of each analysis of an annotation, {kind: {request, selection, result}}."""
    s = review_app._session(req.path_params["sid"])
    out = {}
    for f in sorted((s.dir / "results").glob("*.json")) if (s.dir / "results").exists() else []:
        try:
            x = json.load(open(f))
        except ValueError:
            continue
        x["request"]["session"] = s.id
        out[f.stem] = x
    return _json(out)


_cell_tables = LRU(2)  # the last cell tables (dot plots of one result ask for them again and again)


def _slim_caches():
    """No run going: the cached cell tables keep their labels but let their matrices go (X, E: a copy of every
    slice's counts), and every annotation in memory but the one open in the page (viewer.json) lets its counts go
    (a project's run reads every slice's): the app gets back to its size before the run, as Refresh does, without
    losing what the page shows. Every annotation also lets go of what its statistics computed and saved (the marker
    step's results, read again from their files; the marker genes' detection columns): about 2 GB on 790,000 cells
    after Refine's statistics. A later run or dot plot reads them again (seconds)."""
    keep = claudelink.viewer_state().get("session")
    with _cell_tables.lock:
        tables = list(_cell_tables.values())
    held = [s for c in tables for s in getattr(c, "sessions", ())] + list(review_app._sessions.values())
    for c in tables:
        if hasattr(c, "slim"):
            c.slim()
    from . import communication
    with communication._graphs_lock:  # (the neighbor pairs of the slices Signal ran on: found again in a second or two)
        communication._graphs.clear()
    for s in held:
        if getattr(s, "id", None) != keep:
            s._counts = None
        lock = getattr(s, "_lock", None)
        if lock is not None and lock.acquire(blocking=False):  # (not while a request computes with them)
            try:
                for k in ("_mres", "_det_cols"):  # (saved in base/markers_*.npz; columns taken again from the counts)
                    s.__dict__.pop(k, None)
            finally:
                lock.release()


jobs.IDLE_HOOKS.append(_slim_caches)


def _analysis_cells(b):
    """The cell table of an analysis request: {session, version, scope ("slice" or "project"), selection}; the
    selection ({sample_id: rows}) is also kept for the agent's tools."""
    s = review_app._session(b["session"])
    sel = b.get("selection") or None
    claudelink.write_viewer_selection(sel)
    nm = niches.current(s)[0] or {}  # its run and its names (renamed niches keep the run: the agent's name_niches,
    key = (s.id, b.get("version"), b.get("scope"), json.dumps(sel, sort_keys=True) if sel else "",  # the advice's)
           json.dumps(b.get("sessions") or {}, sort_keys=True),
           nm.get("run_id"), json.dumps(nm.get("names") or {}, sort_keys=True),
           (embedding.current(s.sample_id) or {}).get("run_id"), s.versions()[-1],
           _project_key(s, b) if b.get("scope") == "project" else None, json.dumps(_slices_of(b)))
    return _cell_tables.get_or(key, lambda: _make_cells(s, b, sel))


def _project_key(s, b):
    """What a pooled table of all slices depends on besides the open one: every slice's annotation, its latest version,
    its niche run and its PCA / UMAP (another slice relabeled or re-run gives another table)."""
    from . import joint
    pid = projects.project_of(s.sample_id)
    if not pid:
        return None
    out = []
    only = _slices_of(b)
    for sample, sid in sorted(joint.latest_sessions(pid, b.get("sessions")).items()):
        if only is not None and sample not in only:
            continue
        vs = sorted((config.SESSIONS / sid / "versions").glob("v*.json"))
        nm = config.SESSIONS / sid / "niches" / "run.json"
        out.append((sample, sid, vs[-1].name if vs else None, nm.stat().st_mtime if nm.exists() else None,
                    (embedding.current(sample) or {}).get("run_id")))
    return tuple(out)


def _make_cells(s, b, sel):
    from . import analysis
    if b.get("scope") == "project":
        from . import projects
        pid = projects.project_of(s.sample_id)
        if not pid:
            raise ValueError("this sample is not part of a project")
        return analysis.cells(pid=pid, selection=sel, get_session=review_app._session, sessions=b.get("sessions"),
                              only=_slices_of(b))
    v = b.get("version")
    return analysis.cells(s, None if v is None else int(v), selection=(sel or {}).get(s.sample_id) if sel else None)


async def api_analysis_options(req: Request):
    b = await req.json()
    try:
        c = await asyncio.to_thread(_analysis_cells, b)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    reps, rep_default = c.replicates()
    return _json({"groupings": c.options(), "missing": c.missing, "n_cells": len(c.labels),
                  "replicates": reps, "replicate_default": rep_default, "n_slices": len(c.sessions)})


async def api_analysis_run(req: Request):
    """Compare in the background, a run the user can stop: kind "de" (by, group, reference, within), "deseq2" (the
    same and replicate; a project's slices), "markers" (by, within) or "composition" (rows, cols, within); progress
    and result under /api/job/an:<session>."""
    from . import analysis
    b = await req.json()
    job = f"an:{b['session']}"
    if job in JOBS and not JOBS[job]["done"]:
        return _json({"error": "a comparison of this annotation is still running"}, 409)
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None}
    say = lambda f, m: JOBS[job].update(progress=f, stage=m)

    def compute():
        say(0.05, "reading the cells and their labels")
        c = _analysis_cells(b)
        within = {k: v for k, v in (b.get("within") or {}).items() if v not in (None, "", [])}
        say(0.3, {"de": "testing every gene (Wilcoxon)", "deseq2": "DESeq2 on the pseudobulk counts",
                  "markers": "the top genes of every group", "composition": "counting the cells",
                  "spatial": "Moran's I of every gene", "program": "scoring the program"}.get(b["kind"], "computing"))
        if b["kind"] == "de":
            r = analysis.de(c, b["by"], b["group"], b.get("reference") or "rest", within, top=60, full=True)
            table = r.pop("table")
        elif b["kind"] == "deseq2":
            r = analysis.deseq2(c, b["by"], b["group"], b.get("reference") or "rest", within, b.get("replicate") or None,
                                top=60, full=True)
            table = r.pop("table")
        elif b["kind"] == "markers":
            r = analysis.markers(c, b["by"], top=15, within=within)
            table = pd.DataFrame([{"group": g["group"], "n_cells": g["n_cells"], **x} for g in r["groups"] for x in g["genes"]])
        elif b["kind"] == "spatial":
            from . import svg
            r = svg.spatial_genes(c, within, bool(b.get("beyond_types")), top=60, k=int(b.get("k") or svg.K),
                                  progress=lambda f, m: say(0.3 + 0.6 * f, m))
            table = r.pop("table")
        elif b["kind"] == "program":
            from . import programs
            r = programs.run(c, b.get("program") or None, b.get("genes") or None, b.get("by") or "cell type", within)
            table = r.pop("table")
        elif b["kind"] == "composition":
            r = analysis.crosstab(c, b["rows"], b["cols"], within, replicate=b.get("replicate") or None)
            table = pd.DataFrame([{b["rows"]: x["row"], "n_cells": x["n_cells"], **x["shares"]} for x in r["table"]]).fillna(0)
            if r.get("test"):  # its own table (CSV): one row per value of cols
                t = r["test"]
                tt = pd.DataFrame([{b["cols"]: x["value"], "n_cells": x["n_cells"],
                                    **{f"mean_share_{g}": x["mean_share"][g] for g in t["groups"]},
                                    **{k: x[k] for k in ("log2_ratio", "t", "F") if k in x}, "p": x["p"], "fdr": x["fdr"]}
                                   for x in t["values"]])
                t["id"] = uuid.uuid4().hex[:12]
                ANALYSES[t["id"]] = tt
        else:
            raise ValueError("kind must be de, deseq2, markers, composition, spatial or program")
        key = uuid.uuid4().hex[:12]
        ANALYSES[key] = table
        while len(ANALYSES) > ANALYSES.n:
            ANALYSES.popitem(last=False)
        say(0.95, "keeping the result")
        with jobs.critical():  # (the result's files: written whole)
            bb = _used(b, c)
            _with_slices(r, c)
            analysis.log_run(review_app._session(b["session"]), bb, r)
            _keep_result(bb, b["kind"], {**r, "id": key}, table, c.sessions)
        return {**r, "id": key}

    def work():
        try:
            JOBS[job].update(progress=1.0, stage="done", done=True, result=compute())
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}" if not isinstance(e, (ValueError, KeyError)) else str(e).strip("'"),
                             done=True)
    return await _spawn(job, work, {"section": "compare", "kind": b.get("kind"), "request": b, "session": b.get("session")}) or _json({"job": job})


async def api_communication_run(req: Request):
    """Cell-cell communication in the background (kind "run" or "compare"); progress and result under
    /api/job/ccc:<session>."""
    b = await req.json()
    job = f"ccc:{b['session']}"
    if job in JOBS and not JOBS[job]["done"]:
        return _json({"error": "a communication analysis of this annotation is still running"}, 409)
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None}

    def work():
        try:
            c = _analysis_cells(b)
            say = lambda f, m: JOBS[job].update(progress=round(f, 3), stage=m)
            within = {k: v for k, v in (b.get("within") or {}).items() if v not in (None, "", [])}
            kw = dict(by=b.get("by") or "cell type", within=within, resource=b.get("resource") or "all",
                      contact_um=float(b.get("contact_um") or communication.CONTACT_UM),
                      secreted_um=float(b.get("secreted_um") or communication.SECRETED_UM),
                      min_pct=float(b.get("min_pct", 10)) / 100, nonprotein=bool(b.get("nonprotein")))
            if b.get("kind") == "compare":
                r = communication.compare(c, b["split"], top=80, **kw, progress=say)
            else:
                r = communication.run(c, top=80, **kw, progress=say)
            table = r.pop("table")
            key = uuid.uuid4().hex[:12]
            ANALYSES[key] = table
            while len(ANALYSES) > ANALYSES.n:
                ANALYSES.popitem(last=False)
            from . import analysis
            bb = _used(b, c)
            _with_slices(r, c)
            analysis.log_run(review_app._session(b["session"]), bb, r)
            _keep_result(bb, b.get("kind", "run"), {**r, "id": key, "kind": b.get("kind", "run")}, table, c.sessions)
            JOBS[job].update(progress=1.0, stage="done", done=True, result={**r, "id": key, "kind": b.get("kind", "run")})
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}" if not isinstance(e, (ValueError, KeyError)) else str(e).strip("'"),
                             done=True)
    return await _spawn(job, work, {"section": "signaling", "kind": b.get("kind", "run"), "request": b, "session": b.get("session")}) or _json({"job": job})


async def api_coloc_run(req: Request):
    """Spatial co-localization of the groups of a grouping (coloc.run: neighborhood enrichment) in the background:
    {session, version, scope, selection, sessions, by, within, radius_um, n_perm}; progress and result under
    /api/job/coloc:<session>."""
    from . import coloc, analysis
    b = await req.json()
    job = f"coloc:{b['session']}"
    if job in JOBS and not JOBS[job]["done"]:
        return _json({"error": "a co-localization of this annotation is still running"}, 409)
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None}

    def work():
        try:
            say = lambda f, m: JOBS[job].update(progress=round(f, 3), stage=m)
            say(0.02, "reading the cells and their labels")
            c = _analysis_cells(b)
            within = {k: v for k, v in (b.get("within") or {}).items() if v not in (None, "", [])}
            r, table = coloc.run(c, b.get("by") or "cell type", within, float(b.get("radius_um") or coloc.RADIUS_UM),
                                 int(b.get("n_perm") or coloc.N_PERM), progress=say)
            key = uuid.uuid4().hex[:12]
            ANALYSES[key] = table
            while len(ANALYSES) > ANALYSES.n:
                ANALYSES.popitem(last=False)
            with jobs.critical():  # (the result's files: written whole)
                bb = {**_used(b, c), "kind": "coloc"}
                _with_slices(r, c)
                analysis.log_run(review_app._session(b["session"]), bb, r)
                _keep_result(bb, "coloc", {**r, "id": key}, table, c.sessions)
            JOBS[job].update(progress=1.0, stage="done", done=True, result={**r, "id": key})
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}" if not isinstance(e, (ValueError, KeyError)) else str(e).strip("'"),
                             done=True)
    return await _spawn(job, work, {"section": "niches", "kind": "coloc", "request": b, "session": b.get("session")}) or _json({"job": job})


async def api_trajectory_run(req: Request):
    """A trajectory in the background (trajectory.run): {session, version, scope, selection, sessions, method,
    within, start, end, root, alpha, by}; progress and result under /api/job/traj:<session>. Each annotation keeps
    the t of its cells for the map (color "trajectory:<method>", one last run per method)."""
    from . import trajectory
    b = await req.json()
    job = f"traj:{b['session']}"
    if job in JOBS and not JOBS[job]["done"]:
        return _json({"error": "a trajectory of this annotation is still running"}, 409)
    JOBS[job] = {"stage": "starting", "progress": 0.0, "done": False, "error": None}

    def work():
        try:
            c = _analysis_cells(b)
            say = lambda f, m: JOBS[job].update(progress=round(f, 3), stage=m)
            within = {k: v for k, v in (b.get("within") or {}).items() if v not in (None, "", [])}
            r, table, t, raw, masks = trajectory.run(c, b.get("method", "spatial"), within, b.get("start"), b.get("end"),
                                              b.get("root"), float(b.get("alpha", 0.3)), b.get("by") or "cell type",
                                              progress=say)
            key = uuid.uuid4().hex[:12]
            ANALYSES[key] = table
            while len(ANALYSES) > ANALYSES.n:
                ANALYSES.popitem(last=False)
            r |= {"id": key, "kind": "trajectory", "label": trajectory.label(r)}
            i = 0
            for s in c.sessions:  # each annotation keeps its cells' part
                n = len(s.cells)
                trajectory.save(s, t[i:i + n], raw[i:i + n], r, key,
                                {k: v[i:i + n] for k, v in masks.items() if v is not None}, b)
                _colors_forget(s)
                i += n
            from . import analysis
            bb = _used(b, c)
            _with_slices(r, c)
            analysis.log_run(review_app._session(b["session"]), bb | {"kind": "trajectory"}, r)
            _keep_result(bb, f"trajectory_{r['method']}", r, table, c.sessions)  # the last result of each method
            JOBS[job].update(progress=1.0, stage="done", done=True, result=r)
        except Exception as e:
            JOBS[job].update(error=f"{type(e).__name__}: {e}" if not isinstance(e, (ValueError, KeyError)) else str(e).strip("'"),
                             done=True)
    return await _spawn(job, work, {"section": "trajectory", "kind": "trajectory", "request": b, "session": b.get("session")}) or _json({"job": job})


def _colors_forget(s):
    """Drop the cached colors of the trajectory mode of an annotation (a new run)."""
    _colors.drop(lambda k: k[0] == s.id and str(k[2]).startswith("traj"))


ANALYSIS_ASK = {
    "de": ("Interpret the DE genes I found in the app: de_genes(by={by}, group={group}, reference={reference}, "
           "within={within}, scope={scope}). Say in a few lines what sets the group apart, which genes point to which "
           "cell states, programs or neighbors (possibly spillover), how consistent it is across slices, and what to "
           "check next."),
    "markers": ("Interpret the top genes per group I found in the app: group_markers(by={by}, within={within}, "
                "scope={scope}). Say in a few lines what each group seems to be and which groups look alike."),
    "composition": ("Interpret the composition I looked at in the app: composition(rows={rows}, cols={cols}, "
                    "within={within}, scope={scope}). Say in a few lines which differences stand out (enrichment), "
                    "whether they hold in every slice, and what they may mean for the tissue."),
    "run": ("Interpret the cell-cell communication I found in the app: cell_communication(by={by}, within={within}, "
            "scope={scope}, resource={resource}). Say in a few lines which signaling axes and pathways stand out between "
            "which groups, which fit the tissue, which may be artifacts (spillover, broadly expressed genes), and what to "
            "check next (e.g. show_communication on the H&E)."),
    "trajectory": ("Interpret the trajectory I computed in the app: trajectory(method={method}, within={within}, "
                   "start={start}, end={end}, root={root}, alpha={alpha}, by={by}, scope={scope}). Say in a few lines what "
                   "the order of the cells along it shows (rising, falling and transient genes, the composition along "
                   "it), what fits the tissue's known organization or differentiation, what may be an artifact "
                   "(spillover, a root or axis that forces the order, pooled slices), and what to check next."),
    "coloc": ("Interpret the spatial co-localization I found in the app: colocalization(by={by}, within={within}, "
              "scope={scope}, radius_um={radius_um}). Say in a few lines which groups sit together or apart, which fits "
              "the tissue's layers and compartments (and so says little beyond them), which may point to contact or a "
              "shared niche, what may be an artifact (segmentation, spillover, a grouping that follows the layers), and "
              "what to check next (e.g. show_niches, niche_context, cell_communication between a pair)."),
    "compare": ("Interpret the comparison of cell-cell communication I made in the app: compare_communication("
                "split={split}, by={by}, within={within}, scope={scope}, resource={resource}). Say in a few lines which "
                "interactions differ between the groups, how much to trust it (replicate slices), and what it may mean."),
}
ANALYSIS_ASK_END = " Separate what the data show from what general knowledge suggests. Do not change the annotation."


async def api_claude_analysis(req: Request):
    b = await req.json()
    s = review_app._session(b["session"])
    q = b["request"]
    args = {k: json.dumps(q.get(k), ensure_ascii=False) for k in ("by", "group", "reference", "rows", "cols", "scope",
                                                                  "split", "resource", "method", "start", "end",
                                                                  "root", "alpha", "radius_um")}
    if q.get("group") == "__all__":  # every group against the other cells
        args["group"] = '"all"'
    if q.get("scope") == "project" and q.get("slices"):  # Selected slices: the agent's tools take them as the scope
        args["scope"] = json.dumps(list(q["slices"]), ensure_ascii=False)
    args["within"] = json.dumps(q.get("within") or None, ensure_ascii=False)
    return _json(_ask_claude(s, ANALYSIS_ASK[q["kind"]].format(**args) + ANALYSIS_ASK_END))


async def api_analysis_dots(req: Request):
    """Dot plot data of genes over the groups of a grouping: {session, version, scope, selection, by, genes, within,
    first, compare ({group, reference}: only the two sides of a DE comparison)}."""
    from . import analysis
    b = await req.json()

    def work():
        c = _analysis_cells(b)
        within = {k: v for k, v in (b.get("within") or {}).items() if v not in (None, "", [])}
        return analysis.dots(c, b["by"], list(b["genes"])[:200], within, tuple(b.get("first") or ()), compare=b.get("compare"))
    try:
        return _json(await asyncio.to_thread(work))
    except (ValueError, KeyError) as e:
        return _json({"error": str(e).strip("'")}, 400)


def api_analysis_csv(req):
    t = _table(req.path_params["key"])
    if t is None:
        return _json({"error": "this result is gone: run it again"}, 404)
    return Response(t.to_csv(index=False), media_type="text/csv",
                    headers={"Content-Disposition": attachment(req.query_params.get("name", "analysis.csv"))})


def api_communication_bubble(req):
    t = _table(req.path_params["key"])
    if t is None or "significant" not in t:
        return _json({"error": "this result is gone: run it again"}, 404)
    n = max(1, min(60, int(req.query_params.get("n", 20))))
    return _json(communication.bubble(t, n))


FIGURES = LRU(8)  # recent figures as PDF, for their download


async def api_figure_pdf(req: Request):
    """A figure of the page (its SVG) as PDF: written to path (desktop app, the Save dialog's choice), else kept for
    a download from /api/figure/<key>.pdf."""
    from . import svgpdf
    b = await req.json()
    try:
        pdf = svgpdf.to_pdf(b["svg"])
    except Exception as e:
        import traceback
        traceback.print_exc()  # into the viewer's log
        return _json({"error": f"could not make the PDF: {type(e).__name__}: {e}"}, 400)
    if b.get("path"):
        if not desktop_mode():
            return _json({"error": "only in the desktop app"}, 403)
        try:
            Path(b["path"]).expanduser().write_bytes(pdf)
        except OSError as e:
            return _json({"error": str(e)}, 400)
        return _json({"saved": b["path"]})
    key = uuid.uuid4().hex[:12]
    FIGURES[key] = pdf
    while len(FIGURES) > FIGURES.n:
        FIGURES.popitem(last=False)
    return _json({"key": key})


def api_figure_get(req):
    pdf = FIGURES.get(req.path_params["key"])
    if pdf is None:
        return _json({"error": "this figure is gone: save it again"}, 404)
    return Response(pdf, media_type="application/pdf",
                    headers={"Content-Disposition": attachment(req.query_params.get("name", "figure.pdf"))})


async def api_save_text(req: Request):
    """Desktop app: write a text file the page made to the path chosen in the Save dialog."""
    if not desktop_mode():
        return _json({"error": "only in the desktop app"}, 403)
    b = await req.json()
    try:
        Path(b["path"]).expanduser().write_text(b.get("text", ""), encoding="utf-8")
    except (OSError, KeyError) as e:
        return _json({"error": str(e)}, 400)
    return _json({"saved": b["path"]})


def api_projects(req):
    from . import projects
    return _json(projects.list_projects())


def api_he_info(req):
    if (gone := _no_sample(req.path_params["sample"])) is not None:
        return gone
    v = view(req.path_params["sample"])
    m = importer._meta(req.path_params["sample"])
    return _json({"width": v.W, "height": v.H, "tile_size": TILE, "origin": [v.ox, v.oy], "um_per_px": v.um_per_px,
                  "image_kind": v.image_kind, "rev": int(v.rev), "image_error": v.image_error,
                  # (the image under the cells: in its tiles' addresses, so the browser's tiles of another one, e.g. one
                  # discarded while the cells kept their place, are not shown)
                  "image_rev": hashlib.sha1(str(v.he_path or "none").encode()).hexdigest()[:8],
                  "image_only": bool(m.get("image_only")), "um_per_px_known": m.get("um_per_px_known", True),
                  "image_errors": getattr(v, "layer_errors", {}),
                  "images": [{k: x[k] for k in ("id", "name", "kind", "frame", "source", "rev", "path")}
                             | {"key": hashlib.sha1(f"{x['path']}#{x.get('channel', 0)}".encode()).hexdigest()[:12]}  # (its file and channel: the page keeps display settings by it)
                             for x in importer.images(v.sample_id)]
                  if v.image_kind != "none" or m.get("images") or (m.get("source") or {}).get("morphology") else []})


async def api_annotate(req: Request):
    b = await req.json()
    sample, mode = str(b["sample_id"]), b.get("mode", "new")
    bad = [k for k in ("markers_text", "method", "region_source", "carry_from") if b.get(k) is not None and not isinstance(b[k], str)]
    if bad:
        return _json({"error": f"{', '.join(bad)} must be text"}, 400)
    if mode == "new" and b.get("method", "markers") != "none" and _placing(sample):
        # (an alignment, check, filter or another annotation of the sample: two at once once froze the app, OpenBLAS
        # threads waiting on each other)
        from . import report
        why = "the sample is busy (an import, filter, alignment or registration check is running): try again when it ends"
        report.log_analysis("annotate", "annotate", b, outcome="rejected", error=why, sample=sample)
        return _json({"error": why}, 409)
    if mode == "continue" and b.get("session_id"):
        sid = b["session_id"]
    else:
        try:
            sid = Session.create(sample, b.get("region_source", "none"), method=b.get("method", "markers"),
                                 markers_text=b.get("markers_text"), resolution=b.get("resolution"),
                                 carry_from=b.get("carry_from"), reference=b.get("reference"),
                                 existing=b.get("existing"), knn=b.get("knn"), stains=bool(b.get("stains", True)),
                                 spillover=bool(b.get("spillover", True))).id
        except (ValueError, OSError, KeyError) as e:
            if b.get("method", "markers") != "none":
                from . import report
                report.log_analysis("annotate", "annotate", b, outcome="rejected", error=str(e), sample=sample)
            return _json({"error": str(e)}, 400)
    run = jobs.RUNS.get(sid)
    if mode == "continue" and run and run.thread.is_alive() and not run.stop_asked:  # already opening: follow it
        return _json({"session_id": sid})
    s = review_app._session(sid)
    JOBS[sid] = {"stage": "starting", "progress": 0.0, "done": False, "error": None, "started": time.time(),
                 "estimate_s": b.get("estimate_s") if mode == "new" else None,
                 "kind": "annotate" if mode == "new" else "open", "sample": sample, "session": sid}

    unfinished = config.SESSIONS / sid / UNFINISHED
    if mode == "new" and b.get("method", "markers") != "none":  # removed when it completes; one left by an app that
        try:                                                    # ended meanwhile goes at the next start
            unfinished.write_text(str(os.getpid()), encoding="utf-8")
        except OSError:
            pass

    def work():
        from . import timing
        if mode != "continue":  # stopped: the new annotation goes, the one open before stays
            jobs.on_stop(lambda: _drop_session(sid))

        def cb(f, msg):
            JOBS[sid].update(progress=round(0.9 * f, 3), stage=msg)
        try:
            with timing.run(len(s.cells)) if s.scheme["kind"] == "markers" and mode == "new" else \
                    contextlib.nullcontext():
                s.base(progress=cb)
                JOBS[sid].update(progress=0.93, stage="assigning regions, applying priors, finding conflicts")
                s.result()
            view(s.sample_id)
            unfinished.unlink(missing_ok=True)
            JOBS[sid].update(progress=1.0, stage="done", done=True)
        except Exception as e:  # report to the page instead of dying silently
            JOBS[sid].update(error=f"{type(e).__name__}: {e}", done=True)
    log = {"section": "annotate", "kind": "annotate", "request": b, "session": sid, "sample": sample} \
        if mode == "new" and b.get("method", "markers") != "none" else None  # (opening an annotation, or the sample's
    # placeholder made when it opens unannotated or after a filter, is not an analysis)
    return await _spawn(sid, work, log) or _json({"session_id": sid})


UNFINISHED = ".unfinished"  # in an annotation's folder while it is first computed (the pid of the app computing it)


def _drop_unfinished():
    """Annotations an app left half made (it ended, or was ended, while computing them; a stopped run stuck in native
    code ends only with the app): to the trash at the next start, unless the app computing them still runs."""
    if not config.SESSIONS.is_dir():
        return []
    gone = []
    for f in config.SESSIONS.glob(f"*/{UNFINISHED}"):
        try:
            pid = int(f.read_text(encoding="utf-8").strip() or 0)
        except (OSError, ValueError):
            pid = 0
        if pid and pid != os.getpid() and osutil.pid_alive(pid):
            continue
        gone.append(f.parent)
    if gone:
        trash = config.TRASH / f"{time.strftime('%Y%m%d-%H%M%S')}_unfinished_annotations"
        trash.mkdir(parents=True, exist_ok=True)
        _trash_sessions(gone, trash)
        print(f"moved {len(gone)} unfinished annotation(s) to {trash}", flush=True)
    return [d.name for d in gone]


def _drop_session(sid):
    """An annotation whose run was stopped: removed, as if Annotate had not been clicked."""
    review_app._sessions.pop(sid, None)
    shutil.rmtree(config.SESSIONS / sid, ignore_errors=True)


async def _spawn(job, work, log=None):
    """Start a run the user can stop (jobs.spawn; a stopped run of the same job is waited for); None, or a 409.
    log: an analysis of the Analysis tab ({section, kind, request, session, sample, project}), noted when it ends
    (report.log_analysis: its settings, seconds, done / error / stopped)."""
    if log is not None:
        work = _logged(job, work, log)
    try:
        await asyncio.to_thread(jobs.spawn, job, work)
    except RuntimeError as e:
        JOBS[job].update(error=str(e), done=True)
        if log is not None:
            from . import report
            report.log_analysis(outcome="rejected", error=str(e), **log)
        return _json({"error": str(e)}, 409)


def _logged(job, work, log):
    def run():
        t0 = time.time()
        try:
            work()
        finally:
            from . import report
            j, r = JOBS.get(job) or {}, jobs.RUNS.get(job)
            stopped = bool(j.get("stopped") or (r is not None and r.stop_asked))
            outcome = "stopped" if stopped else "error" if j.get("error") or not j.get("done") else "done"
            report.log_analysis(seconds=time.time() - t0, outcome=outcome,
                                error=j.get("error") if outcome == "error" else None, **log)
    return run


async def api_job_stop(req: Request):
    """Stop a run (the app's Stop button): what it made is taken back. {"stopped": false} when it had already ended."""
    job = req.path_params["sid"]
    ok = jobs.stop(job)
    r = jobs.RUNS.get(job)
    if ok and job in JOBS and job.startswith("import:") and r is not None and r.thread is not None:
        # an import is done once its run has taken back what it made (a replaced sample put back): until then the
        # sample stays busy, so a Remove or Reset cannot start on a half-restored sample
        JOBS[job].update(stage="stopping: taking back what it imported", stopped=True)

        def finish():
            r.thread.join()
            JOBS[job].update(done=True, error="stopped", stopped=True)
        threading.Thread(target=finish, daemon=True).start()
    elif ok and job in JOBS:
        JOBS[job].update(done=True, error="stopped", stopped=True)
    return _json({"stopped": ok})


def api_sample_running(req):
    """The analyses of a sample (or of its project) running now, so that a page opened again (a reconnect, a reload)
    follows them instead of offering to start them again: [{job, kind, stage, progress, elapsed_s, estimate_s,
    session, project}]."""
    sample = req.path_params["sample"]
    pid = projects.project_of(sample) if (config.SAMPLES / sample / "meta.json").exists() else None
    out = []
    for k, j in list(JOBS.items()):
        if j.get("done") or not j.get("kind"):
            continue
        if j.get("sample") == sample or (pid and j.get("project") == pid):
            out.append({"job": k, "kind": j["kind"], "stage": j.get("stage"), "progress": j.get("progress"),
                        "elapsed_s": round(time.time() - j["started"], 1) if j.get("started") else None,
                        "estimate_s": j.get("estimate_s"), "session": j.get("session"), "project": j.get("project")})
    return _json({"running": out})


def api_job(req):
    j = JOBS.get(req.path_params["sid"], {"stage": "idle", "progress": 1.0, "done": True, "error": None})
    if j.get("started"):
        j = dict(j, elapsed_s=round(time.time() - j["started"], 1))
    return _json(j)


async def api_estimate(req: Request):
    """How long a marker annotation should take on this computer, with exact and with approximate neighbors:
    {sample_id, markers_text, resolution, project} -> {"n_cells", "n_genes", "slices", "exact", "approx", "device",
    "default_knn": the neighbor search an annotation gets when none is chosen (session.knn_mode)}.
    project: all slices of the sample's project together (the Annotate button with "all slices" ticked)."""
    from . import timing
    b = await req.json()
    sample = str(b.get("sample_id", ""))
    ids = [sample]
    if b.get("project"):
        p = projects.project_of(sample)
        if p:
            ids = [x for x in projects.load(p)["samples"] if (config.SAMPLES / x / "meta.json").exists()]
    metas = [json.load(open(config.SAMPLES / x / "meta.json")) for x in ids if (config.SAMPLES / x / "meta.json").exists()]
    if not metas:
        return _json({"error": f"unknown sample {sample}"}, 404)
    n = int(sum(m.get("n_cells") or 0 for m in metas))
    g = len(panel_genes(ids[0]))
    tree, n_types = None, None
    if (b.get("markers_text") or "").strip():
        parsed = markers.parse(b["markers_text"], panel_genes(ids[0]), filtered_genes(ids[0]))
        if parsed["ok"]:
            tree, n_types = parsed["tree"], len(parsed["leaves"])

    nnz = sum(timing.counts_nnz(config.SAMPLES / x) for x in ids)

    def work():
        out = {k: timing.estimate(n, g, tree, b.get("resolution") or "auto", k, n_types, nnz) for k in ("exact", "approx")}
        return out | {"default_knn": knn_mode(None, n, g, tree, n_types, nnz)}  # (the same every time on this computer)
    est = await asyncio.to_thread(work)
    return _json(dict(est, n_cells=n, n_genes=g, slices=len(ids), device=config.device(),
                      marker_list=tree is not None, **_memory(ids, "annotate")))


def _memory(ids, op):
    """{memory_gb: the estimated peak of op ("annotate", "embed", "niches") on these samples together, ram_gb}."""
    from . import timing
    n = sum(int(json.load(open(config.SAMPLES / x / "meta.json")).get("n_cells") or 0) for x in ids)
    nnz = sum(timing.counts_nnz(config.SAMPLES / x) for x in ids)
    return {"memory_gb": timing.memory_gb(n, nnz, op, config.device(), len(ids)), "ram_gb": timing.total_memory_gb()}


async def api_memory(req: Request):
    """{sample_id, project, op}: the estimated peak memory of op on the sample (or all slices of its project) and this
    computer's memory, for a warning before a large run."""
    b = await req.json()
    sample = str(b.get("sample_id", ""))
    ids = [sample]
    if b.get("project"):
        p = projects.project_of(sample)
        if p:
            ids = [x for x in projects.load(p)["samples"] if (config.SAMPLES / x / "meta.json").exists()]
    ids = [x for x in ids if (config.SAMPLES / x / "meta.json").exists()]
    if not ids:
        return _json({"error": f"unknown sample {sample}"}, 404)
    return _json(await asyncio.to_thread(_memory, ids, b.get("op", "annotate")) | {"slices": len(ids)})


def api_legend(req):
    s = review_app._session(req.path_params["sid"])
    v = int(req.query_params.get("version") or s.versions()[-1])
    mode = req.query_params.get("mode", "type")
    try:
        out = {"version": v, "mode": mode, "items": legend_for(s, v, mode)}
        if mode.startswith(("gene:", "program:")):  # a color bar, not bins
            out["scale"] = scale_of(s, mode)
        return _json(out)
    except (KeyError, ValueError) as e:  # e.g. a gene or signal not in this sample's panel (as colors.bin)
        return _json({"error": str(e)}, 400)


def api_cell_at(req):
    s = review_app._session(req.path_params["sid"])
    q = req.query_params
    v = view(s.sample_id)
    x, y = float(q["x"]) + v.ox, float(q["y"]) + v.oy
    d, row = v.tree.query([x, y])
    if d > max(float(q.get("tol", 12)), 12):
        return _json({"cell": None})
    info = s.cell_info(int(row), int(q["version"]) if q.get("version") else None)
    if q.get("gene"):  # the gene the map is colored by
        i = {x.upper(): k for k, x in enumerate(s.panel)}.get(q["gene"].upper())
        if i is not None:
            info["gene"] = {"name": s.panel[i], "count": int(s.counts[int(row), i]),
                            "norm": round(float(gene_norm(s, s.panel[i])[int(row)]), 3)}
    return _json(info | {"x_img": float(v.px[row] - v.ox), "y_img": float(v.py[row] - v.oy)})


def api_regions(req):
    s = review_app._session(req.path_params["sid"])
    v = view(s.sample_id)
    ver = int(req.query_params["version"]) if req.query_params.get("version") else None
    info = s.regions_info(ver)
    colors = region_rgb(s, ver)
    for p in info["polygons"]:
        p["polygon"] = [[x - v.ox, y - v.oy] for x, y in p["polygon"]]  # viewer image coordinates
        if p.get("holes"):
            p["holes"] = [[[x - v.ox, y - v.oy] for x, y in h] for h in p["holes"]]
        p["color"] = colors.get(p["name"], GRAY)
    for r in info["regions"]:
        r["color"] = colors.get(r["name"], GRAY)
    return _json(info)


def _viewer_poly(v, poly):
    return [[x - v.ox, y - v.oy] for x, y in poly]


def api_plausibility(req):
    """Candidate areas and Claude's area suggestions for one version (outlines in viewer image coordinates)."""
    s = review_app._session(req.path_params["sid"])
    v = view(s.sample_id)
    ver = int(req.query_params["version"]) if req.query_params.get("version") else None
    out = plausibility.summary(s, ver, top=int(req.query_params.get("top", 60)))
    full = {a["id"]: a for a in plausibility.scan(s, ver)["areas"]}
    area_items, check_items = claudereview.items(s, ver)
    verdict = {a["id"]: x for a, x in area_items}
    for a in out["candidate_areas"]:
        a["outline"] = _viewer_poly(v, full[a["id"]]["outline_px"])
        x = verdict.get(a["id"])
        a["claude"] = None if x is None else {"keep": x["keep"], "reason": x["reason"]}
    try:
        flags, unassigned = markerqc.open_checks(s, ver)
        judged = {k["key"]: x for k, x in check_items}
        mk = {"flags": [f | {"key": markerqc.check_key(f), "claude": judged.get(markerqc.check_key(f))} for f in flags],
              "unassigned": unassigned and (unassigned | {"claude": judged.get("unassigned")}),
              "n_solved": len(markerqc.solved(s))}
    except ValueError:  # annotations made without a marker list
        mk = None
    review = claudereview.status(s, ver)
    solved = [{"kind": "area", "index": i, "label": f"{x['lineage']} out of place · tiles {x['tiles']}",
               "by": x.get("by", "user"), "reason": x.get("reason", ""), "time": x["time"]}
              for i, x in enumerate(plausibility.solved_areas(s))]
    solved += [{"kind": "marker", "key": x["key"], "label": "Unassigned cells" if x["key"] == "unassigned"
                else f"{x['node']} · {x['marker']}", "by": x.get("by", "user"), "reason": x.get("reason", ""),
                "time": x["time"]} for x in markerqc.solved(s)] if mk is not None else []
    return _json(out | {"suggestions": _suggestions(s, v), "markers": mk, "proposal": markerqc.proposal(s),
                        "n_areas_solved": len(out["solved_by_user"]), "solved": solved, "review": review,
                        "review_count": len(claudereview.load(s)["areas"]) + len(claudereview.load(s)["markers"])})


def _suggestions(s, v):
    keep = ("id", "title", "reason", "action", "region_name", "tiles", "status", "lineage")
    return [{k: x.get(k) for k in keep} | {"outline": _viewer_poly(v, x["outline_px"])} for x in plausibility.suggestions(s)]


def api_area_suggestions(req):
    """Claude's area suggestions and marker list proposal (polled by the viewer)."""
    s = review_app._session(req.path_params["sid"])
    return _json({"areas": _suggestions(s, view(s.sample_id)), "proposal": markerqc.proposal(s),
                  "solved": [len(plausibility.solved_areas(s)), len(markerqc.solved(s))],
                  "review": len(claudereview.load(s)["areas"]) + len(claudereview.load(s)["markers"]),
                  "advice": advice.signature(s),
                  "report": (advice.report(s) or {}).get("time"),
                  "niche": [(niches.current(s)[0] or {}).get("run_id"), niches.niche_names(s)],
                  "traj": _traj_runs(s), "results": analysis_results_sig(s)})


def analysis_results_sig(s):
    from . import analysis
    try:
        return analysis.results_signature(s)
    except OSError:
        return []


def _traj_runs(s):
    """{method: run_id} of the annotation's last trajectories (a run by the agent becomes a color of the map)."""
    from . import trajectory
    try:
        return {m: x.get("run_id") for m, x in trajectory.all_last(s).items()}
    except (OSError, ValueError):
        return {}


async def api_marker_check_solve(req: Request):
    """The user marks a marker check as solved: it leaves the Review panel and the agent sees it as solved."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        rec = markerqc.solve(s, b.get("key", ""), b.get("version"))
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json(rec)


async def api_area_solve(req: Request):
    """The user marks a candidate area as solved: it leaves the Review panel and the map; the agent sees it."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        rec = plausibility.solve_area(s, b.get("area_id", ""), b.get("version"))
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json(rec)


async def api_reopen(req: Request):
    """Undo a 'solved' mark on an area (index) or a marker check (key)."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        if b.get("kind") == "area":
            plausibility.reopen_area(s, b.get("index", -1))
        else:
            markerqc.reopen(s, b.get("key", ""))
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"ok": True})


async def api_proposal_status(req: Request):
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        markerqc.set_proposal_status(s, b.get("status", ""))
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"ok": True})


async def api_area_adopt(req: Request):
    """Save a suggestion's or a candidate area's outline as region `name` (one new version)."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        if b.get("suggestion_id"):
            sg = next((x for x in plausibility.suggestions(s) if x["id"] == b["suggestion_id"]), None)
            if sg is None:
                raise ValueError(f"no suggestion {b['suggestion_id']}")
            poly = sg["outline_px"]
        else:
            poly = plausibility.area_info(s, b.get("area_id", ""), b.get("version"))["outline_px"]
        ver = s.add_region(b.get("name", ""), poly, author=b.get("author") or "viewer")
        if b.get("suggestion_id"):
            plausibility.set_suggestion_status(s, b["suggestion_id"], "done", region_name=s.state(ver)["regions"]["ops"][-1]["name"])
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"new_version": ver, "message": s.state(ver)["message"]})


async def api_area_dismiss(req: Request):
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        plausibility.set_suggestion_status(s, b.get("suggestion_id", ""), "dismissed")
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"ok": True})


async def api_region_add(req: Request):
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    v = view(s.sample_id)
    try:
        ver = s.add_region(b.get("name", ""), [[x + v.ox, y + v.oy] for x, y in b.get("polygon", [])],
                           author=b.get("author") or "viewer")
    except ValueError as e:  # VocabError is a ValueError
        return _json({"error": str(e)}, 400)
    return _json({"new_version": ver, "message": s.state(ver)["message"]})


async def api_region_shape(req: Request):
    """A shape drawn or edited with the viewer's tools: {ids (the polygons it replaces; [] for a new region), name,
    pieces: [{outer, holes}]} in viewer image coordinates."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    v = view(s.sample_id)
    mv = lambda ring: [[x + v.ox, y + v.oy] for x, y in ring]
    try:
        pieces = [{"outer": mv(p["outer"]), "holes": [mv(h) for h in p.get("holes", [])]} for p in b.get("pieces", [])]
        ver = await asyncio.to_thread(s.set_region_shape, list(b.get("ids") or []), b.get("name", ""), pieces,
                                      b.get("author") or "viewer")
    except (ValueError, KeyError, TypeError) as e:
        return _json({"error": str(e)}, 400)
    return _json({"new_version": ver, "message": s.state(ver)["message"]})


async def api_regions_import(req: Request):
    """Regions from a GeoJSON (QuPath annotations on the H&E): {path} (a file here) or {text, name} (its content)."""
    from . import regions as regmod
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    if not importer.on_image(json.load(open(config.SAMPLES / s.sample_id / "meta.json"))):
        return _json({"error": "the cells are not on the H&E yet: align it first (registration file, or Align with "
                               "Agent); outlines drawn on the H&E then fall on the right cells"}, 400)
    try:
        text = regmod.read_geojson(b["path"]) if b.get("path") else b.get("text") or ""
        pieces, skipped = regmod.parse_geojson(text)
        r = await asyncio.to_thread(s.import_regions, pieces, Path(b.get("path") or b.get("name") or "GeoJSON").name, "viewer")
    except (ValueError, OSError, KeyError) as e:
        return _json({"error": str(e)}, 400)
    return _json(r | {"skipped": skipped})


async def api_region_edit(req: Request):
    """Save the edited outline of one drawn polygon (viewer image coordinates)."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    v = view(s.sample_id)
    try:
        ver = s.edit_region(req.path_params["rid"], [[x + v.ox, y + v.oy] for x, y in b.get("polygon", [])],
                            author=b.get("author") or "viewer")
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"new_version": ver, "message": s.state(ver)["message"]})


def api_genes(req):
    return _json({"genes": panel_genes(req.path_params["sample"])})


async def api_constraint_delete(req: Request):
    """Remove one prior (a new version; Undo brings it back)."""
    s = review_app._session(req.path_params["sid"])
    try:
        ver = s.remove_constraint(req.path_params["cid"], message=f"remove {req.path_params['cid']} (in the app)")
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"new_version": ver, "message": s.state(ver)["message"]})


DATA_JOB = "datafolder"
# copied: the app's own data only (a data folder can be a whole drive, e.g. E:\, with other programs' folders in it).
# Not copied: what is made again when needed (cache, converted files, the agent's workspaces, which name the old
# folder), unfinished imports, logs and the running app's own state (which viewer, which port, which agent).
COPY_ITEMS = ("samples", "sessions", "projects", "marker_lists", "priors", "proposals", "trash",
              "settings.json", "timings.json", "remote.json", "agent_calls.jsonl")


def _folder_items(home):
    return [Path(home) / n for n in COPY_ITEMS if (Path(home) / n).exists()] if Path(home).exists() else []


def _size(p):
    """Bytes under p; files that cannot be read are left out (not a reason to fail)."""
    if p.is_file():
        return p.stat().st_size
    total = 0
    for root, _dirs, files in os.walk(p, onerror=lambda e: None):
        for f in files:
            try:
                total += os.path.getsize(os.path.join(root, f))
            except OSError:
                pass
    return total


async def api_data_folder(req: Request):
    """Change the data folder (used from the next start of the app): {path, copy}. copy: the current data are copied
    there first, in the background (job "datafolder", stoppable; the current folder is left as it is); else the folder
    is used as it is (empty, or the data folder of an earlier installation)."""
    b = await req.json()
    if config.HOME_SOURCE == "environment":
        return _json({"error": "the data folder is set by the STAGENT_HOME environment variable: change it there"}, 400)
    try:
        new = Path(str(b.get("path") or "")).expanduser()
        if not str(b.get("path") or "").strip() or not new.is_absolute():
            raise ValueError("choose a folder (a full path)")
        new = new.resolve()
        cur = config.HOME.resolve()
        if new == cur:
            raise ValueError("this is already the data folder")
        if new.is_relative_to(cur) or cur.is_relative_to(new):
            raise ValueError("the new folder cannot be inside the current data folder, or contain it")
        new.mkdir(parents=True, exist_ok=True)
        probe = new / ".stannotator_write_test"
        probe.write_text("ok", encoding="utf-8")
        probe.unlink()
        has_data = (new / "samples").exists() or (new / "sessions").exists()
        if b.get("copy") and has_data:
            raise ValueError("that folder already holds STAnnotator data: use it as it is, or choose an empty folder")
    except (ValueError, OSError) as e:
        return _json({"error": str(e)}, 400)
    if not b.get("copy"):
        config.write_settings(data_folder=str(new))
        return _json({"data_folder_next": str(new), "has_data": has_data, "restart": True})
    items = _folder_items(cur)
    total = await asyncio.to_thread(lambda: sum(_size(p) for p in items)) or 1  # (off the server's request loop)
    JOBS[DATA_JOB] = {"stage": "copying", "progress": 0.0, "done": False, "error": None}

    def work():
        done = 0
        copied = []
        jobs.on_stop(lambda: [shutil.rmtree(new / p.name, ignore_errors=True) if (new / p.name).is_dir()
                              else (new / p.name).unlink(missing_ok=True) for p in copied])

        def cp(src, dst):
            nonlocal done
            shutil.copy2(src, dst)
            done += Path(src).stat().st_size
            JOBS[DATA_JOB].update(progress=round(min(done / total, 0.99), 3),
                                  stage=f"copying: {done / 1e9:.2f} of {total / 1e9:.2f} GB")
        try:
            for p in items:
                copied.append(p)
                if p.is_dir():
                    shutil.copytree(p, new / p.name, copy_function=cp, dirs_exist_ok=True)
                else:
                    cp(p, new / p.name)
            config.write_settings(data_folder=str(new))
            JOBS[DATA_JOB].update(progress=1.0, stage="done", done=True, data_folder_next=str(new))
        except Exception as e:
            JOBS[DATA_JOB].update(error=f"{type(e).__name__}: {e}", done=True)
    return await _spawn(DATA_JOB, work) or _json({"job": DATA_JOB, "bytes": total})


async def api_open_folder(req: Request):
    """Show the data folder ({"which": "data"}) or the open sample's folder ({"which": "sample", "sample": id}) in the
    file manager of the computer this server runs on (the app's own computer; not offered on a remote server)."""
    b = await req.json()
    target = config.HOME if b.get("which", "data") == "data" else config.SAMPLES / str(b.get("sample", ""))
    if not target.exists():
        return _json({"error": f"{target} does not exist"}, 404)
    try:
        from . import osutil
        osutil.open_folder(target)
    except OSError as e:
        return _json({"error": str(e)}, 400)
    return _json({"opened": str(target)})


def api_diagnostics(req):
    """About / diagnostics: what runs where, whether Claude Code is found and connected, the data folder."""
    return _json(_about())


APP_DIRS = ("samples", "sessions", "trash", "marker_lists", "cache", "converted", "importing", "priors", "projects",
            "proposals", "reference", "annotations")


def _app_files():
    """The files the app keeps in the data folder: its own folders and its files at the top (the data folder may be a
    whole drive, e.g. E:\\, with the user's other files: those are not walked)."""
    h = config.HOME
    for d in [h / n for n in APP_DIRS] + sorted(h.glob("claude_workspace*")):
        if d.is_dir():
            yield from d.rglob("*")
    for f in h.iterdir():
        if f.suffix in (".json", ".jsonl", ".log", ".pid", ".txt") and f.is_file():
            yield f


def _about(sizes=True):
    """sizes: count the data folder's samples and bytes (slow on a large folder; a bug report leaves it out)."""
    import importlib.metadata as md, platform
    def ver(pkg):
        try:
            return md.version(pkg)
        except Exception:
            return None
    n_samples = sum(1 for d in config.SAMPLES.iterdir() if (d / "meta.json").exists()) if config.SAMPLES.exists() else 0
    n_sessions = sum(1 for d in config.SESSIONS.iterdir() if (d / "session.json").exists()) if config.SESSIONS.exists() else 0
    def size_of(f):
        try:
            return f.stat().st_size if f.is_file() else 0
        except OSError:  # removed meanwhile (a cache file, a download put in place)
            return 0
    size = sum(size_of(f) for f in _app_files()) if sizes and config.HOME.exists() else 0
    from . import __version__
    return {"version": __version__, "build": config.build(), "app": "desktop app" if desktop_mode() else "web viewer",
                  "standalone": bool(config.FROZEN), "system": f"{platform.system()} {platform.release()} ({platform.machine()})",
                  "python": platform.python_version(), "data_folder": str(config.HOME),
                  "data_folder_source": config.HOME_SOURCE, "data_folder_next": config.read_settings().get("data_folder"),
                  "n_samples": n_samples, "n_annotations": n_sessions,
                  "data_size_mb": round(size / 2 ** 20) if sizes else None,  # None: not counted (a bug report)
                  "agent": claudelink.agent(), "codex": claudelink.codex_path(shell=claudelink.agent() == "codex"),
                  "claude_code": claudelink.claude_code_path(), "claude_workspace": str(claudelink.workspace()),
                  "claude_connection": claudelink.mcp_seen(),
                  "libraries": {k: ver(k) for k in ("numpy", "scipy", "scikit-learn", "igraph", "pywebview", "mcp")}}


# ---------------- a problem report (report.py): Report bug... in the toolbar ----------------
REPORTS = config.HOME / "cache" / "reports"


def _report_args(q):
    try:
        days = min(max(int(q.get("days", 3)), 1), 90)
    except (TypeError, ValueError):
        days = 3
    sid = q.get("session") or None
    return days, (sid if sid and re.fullmatch(r"[A-Za-z0-9_.-]+", sid) else None)


async def api_bug_contents(req: Request):
    """What a report would hold (counts, sizes) for the dialog."""
    from . import report
    days, sid = _report_args(req.query_params)
    return _json(await asyncio.to_thread(report.contents, days, sid))


async def api_bug_save(req: Request):
    """{days, session, parts, note, path, screenshots}: with a path (desktop app on this computer) the report is
    written there, else kept for a download from /api/bug-report/<key>. screenshots: up to 3 [{name, data (base64)}]."""
    import base64
    import binascii
    from . import report
    b = await req.json()
    days, sid = _report_args(b)
    parts = [p for p in b.get("parts", []) if p in ("conversations", "calls", "analyses", "proposals", "annotation",
                                                   "page_errors", "app_log")]
    errors = b.get("page_errors")
    note = str(b.get("note", ""))[:20000]
    raw = b.get("screenshots") or []
    if not isinstance(raw, list) or len(raw) > report.SHOTS_MAX:
        return _json({"error": f"at most {report.SHOTS_MAX} screenshots"}, 400)
    try:
        shots = [(str(x.get("name", "")), base64.b64decode(str(x.get("data", "")), validate=True)) for x in raw]
        report.screenshots(shots)
    except (AttributeError, binascii.Error, ValueError) as e:
        return _json({"error": f"a screenshot could not be read: {e}"}, 400)
    about = await asyncio.to_thread(_about, False)
    if b.get("path"):
        if not desktop_mode():
            return _json({"error": "only in the desktop app"}, 403)
        dest = Path(b["path"]).expanduser()
        try:
            return _json(await asyncio.to_thread(report.build, dest, about, days, parts, sid, note, errors, shots))
        except Exception as e:
            return _json({"error": f"the report could not be made: {e}"}, 400)
    REPORTS.mkdir(parents=True, exist_ok=True)
    for old in sorted(REPORTS.glob("*.zip"), key=lambda p: p.stat().st_mtime)[:-2]:  # keep the last few
        old.unlink(missing_ok=True)
    key = uuid.uuid4().hex[:12]
    try:
        info = await asyncio.to_thread(report.build, REPORTS / f"{key}.zip", about, days, parts, sid, note, errors,
                                       shots)
    except Exception as e:
        return _json({"error": f"the report could not be made: {e}"}, 400)
    return _json({"key": key, **info})


async def api_bug_upload_url(req: Request):
    """GET: whether an upload link is there (saved by the tester, or built into the app); POST {url}: check it (the
    receiver answers) and keep it."""
    from . import report
    if req.method == "GET":
        return _json(report.link_status())
    b = await req.json()
    try:
        await asyncio.to_thread(report.set_upload_url, b.get("url", ""))
        return _json(report.link_status())
    except (ValueError, OSError) as e:
        return _json({"error": str(e)}, 400)


async def api_bug_upload(req: Request):
    """{key, name, note, from}: send a report made here (/api/bug-report) to the developers' Drive folder."""
    from . import report
    b = await req.json()
    key = str(b.get("key", ""))
    f = REPORTS / f"{key}.zip"
    if not re.fullmatch(r"[0-9a-f]{12}", key) or not f.exists():
        return _json({"error": "this report is gone: make it again"}, 404)
    name = re.sub(r"[^A-Za-z0-9_.-]", "_", str(b.get("name") or f"{key}.zip"))[:120]
    try:
        about = await asyncio.to_thread(_about, False)
        return _json(await asyncio.to_thread(report.upload, f, name, about, str(b.get("note", "")), str(b.get("from", ""))))
    except Exception as e:
        return _json({"error": str(e)}, 400)


def api_bug_get(req):
    key = req.path_params["key"]
    f = REPORTS / f"{key}.zip"
    if not re.fullmatch(r"[0-9a-f]{12}", key) or not f.exists():
        return _json({"error": "this file is gone: save the report again"}, 404)
    return FileResponse(f, media_type="application/zip", filename=req.query_params.get("name", "STAnnotator-report.zip"))


async def api_region_color(req: Request):
    """The user picks a region's color (or null for the automatic one); maps colored by region are redrawn."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        s.set_region_color(str(b.get("name", "")), b.get("color"))
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    for cache in (_overlays, _colors):
        cache.drop(lambda k: k[0] == s.id and k[2] == "region")
    return _json({"ok": True})


async def api_region_rename(req: Request):
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        ver = s.rename_region(b.get("old", ""), b.get("new", ""))
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"new_version": ver})


async def api_region_delete(req: Request):
    s = review_app._session(req.path_params["sid"])
    try:
        ver = s.delete_region(req.path_params["rid"])  # priors that use it keep applying to its cells
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"new_version": ver, "message": s.state(ver)["message"]})


async def api_region_delete_named(req: Request):
    """Delete a whole region (all its polygons and assigned cells) by name."""
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    try:
        ver = s.delete_region_named(str(b.get("name", "")))
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"new_version": ver, "message": s.state(ver)["message"]})


# Claude Code keeps chat transcripts per project directory; only those listed in a session's chat metadata are touched


def _sample_sessions(sample):
    from . import samplestore
    return samplestore.sessions_of(sample)


def _forget_sessions(names):
    """Drop what the viewer keeps in memory of these annotations."""
    for n in names:
        review_app._sessions.pop(n, None)
        JOBS.pop(n, None)
        if mcp_server._active.get("session") is not None and mcp_server._active["session"].id == n:
            mcp_server._active.pop("session")
        for cache in (_overlays, _colors):  # (under their locks: tile requests add to them meanwhile)
            cache.drop(lambda k: k[0] == n)


def _forget_sample(sample):
    """Drop what the viewer keeps in memory of a sample (removed, or replaced by a new import). Runs in worker
    threads (an import, the agent's replacement) while tile requests add to the caches (LRU.drop holds their lock)."""
    _views.pop(sample, None)
    for cache in (_tiles, _overlays):
        cache.drop(lambda k: k[0] == sample or (len(k) > 8 and k[8] == sample))
    _cell_tables.clear()


def _placing(sample):
    """A run that moves or rewrites the sample's cells (import, filter, alignment, registration check or correction):
    an annotation waits for it (an annotation during an alignment froze the app: OpenBLAS threads waiting on each
    other while the neighbor search changed BLAS's thread count). Embed or niches may run beside an annotation."""
    mine = {f"{k}:{sample}" for k in ("import", "filter", "autoalign", "regcheck", "regfix")}
    return any(k in mine and not j["done"] for k, j in list(JOBS.items()))


def _busy(sample, skip=None):
    """An import, annotation or analysis of the sample is running (skip: the asking job itself)."""
    sess = _sample_sessions(sample)
    pid = projects.project_of(sample)
    mine = {x.name for x in sess} | {f"embed:{sample}", f"import:{sample}", f"regfix:{sample}", f"regcheck:{sample}", f"autoalign:{sample}", f"filter:{sample}", f"project:{pid}"}
    return any(k != skip and not j["done"] and (k in mine or k.split(":", 1)[-1] in mine) for k, j in JOBS.items())


def _remove_sample(sample, keep_project=False, why="removed"):
    from . import samplestore
    names = [x.name for x in _sample_sessions(sample)]
    info = samplestore.remove(sample, keep_project=keep_project, why=why)
    _forget_sessions(names)
    _forget_sample(sample)
    return info


async def api_sample_reset(req: Request):
    """Remove every annotation and chat of one sample: its sessions and their Claude Code transcripts are moved to
    work/trash/<time>_<sample>/ (recoverable by hand, invisible to the app and the agent)."""
    sample = req.path_params["sample"]
    try:
        with_embedding = bool((await req.json()).get("embedding"))
    except ValueError:
        with_embedding = False
    sess = _sample_sessions(sample)
    if _busy(sample):  # an annotation, or an analysis of one (niches, signal, trajectory, PCA / UMAP), still running
        return _json({"error": "an annotation or analysis of this sample is still running; wait until it finishes "
                               "(or Stop it)"}, 409)
    emb = config.SAMPLES / sample / "embedding"
    if not sess and not (with_embedding and emb.exists()):
        return _json({"deleted_sessions": 0, "deleted_conversations": 0, "deleted_embedding": False, "trash": None})
    trash = config.TRASH / f"{time.strftime('%Y%m%d-%H%M%S')}_{sample}"
    trash.mkdir(parents=True)
    n_chats = _trash_sessions(sess, trash)
    if with_embedding and emb.exists():  # PCA / UMAP / Leiden of the sample (expression only)
        shutil.move(str(emb), str(trash / "embedding"))
    return _json({"deleted_sessions": len(sess), "deleted_conversations": n_chats,
                  "deleted_embedding": with_embedding and (trash / "embedding").exists(), "trash": str(trash)})


async def api_session_delete(req: Request):
    """Delete one annotation (the x next to the Annotation box): its folder and its Claude Code transcripts go to
    the data folder's trash (<time>_<annotation>_deleted), as Reset does for all of them."""
    sid = req.path_params["sid"]
    d = config.SESSIONS / sid
    if "/" in sid or ".." in sid or not (d / "session.json").exists():
        return _json({"error": f"no annotation {sid}"}, 404)
    if any(not j["done"] and (k == sid or k.split(":", 1)[-1] == sid) for k, j in JOBS.items()):
        return _json({"error": "this annotation, or an analysis of it (niches, signal, trajectory), is still running; "
                               "wait until it finishes (or Stop it)"}, 409)
    trash = config.TRASH / f"{time.strftime('%Y%m%d-%H%M%S')}_{sid}_deleted"
    trash.mkdir(parents=True)
    n_chats = _trash_sessions([d], trash)
    for cache in (_colors, _cell_tables):
        cache.clear()
    return _json({"deleted": sid, "deleted_conversations": n_chats, "trash": str(trash)})


async def api_refresh(req: Request):
    """Refresh (the button after Undo): forget what the server keeps in memory of a sample (its geometry, image and
    dot tiles, the opened image file, its open annotations, colors and cell tables), so all of it is read again from
    disk. The page also asks the browser for fresh tiles (the epoch returned goes into their addresses)."""
    b = await req.json()
    sample = b.get("sample")
    if sample and (config.SAMPLES / sample / "meta.json").exists():
        img = importer.image_of(sample)
        if img:
            render.unload(img)
        _drop_view(sample)
        for sid in [k for k, x in review_app._sessions.items() if x.sample_id == sample]:
            review_app._sessions.pop(sid, None)
        if mcp_server._active.get("session") is not None and mcp_server._active["session"].sample_id == sample:
            mcp_server._active["session"] = Session(mcp_server._active["session"].id)
    for cache in (_colors, _lr_cache, _cell_tables, _gene_cache, _gene_tops):
        cache.clear()
    config.release_memory()
    return _json({"epoch": int(time.time() * 1000)})


async def api_projects_assign(req: Request):
    """{groups: {sample_id: project name, or "" for none}, new: [names of projects added in the app]}: move samples
    between projects (projects.assign). Refused while a slice concerned (moved, or of a project it leaves or joins)
    is being imported, annotated or analyzed. Returns {projects, reordered: the slices whose genes were put in their
    project's order}."""
    try:
        b = await req.json()
    except ValueError:
        b = None
    groups, new = (b.get("groups"), b.get("new", [])) if isinstance(b, dict) else (None, None)
    if not isinstance(groups, dict) or not isinstance(new, list) \
            or not all(v is None or isinstance(v, str) for v in groups.values()) or not all(isinstance(v, str) for v in new):
        return _json({"error": "expected {groups: {sample_id: project name or \"\"}, new: [names]}"}, 400)
    names = {str(v or "").strip() for v in groups.values()}
    concerned = set(groups)
    for p in projects.list_projects():
        if p["name"] in names or p["project_id"] in names or concerned & set(p["samples"]):
            concerned |= set(p["samples"])
    busy = sorted(s for s in concerned if _busy(s))
    if busy:
        return _json({"error": f"{', '.join(busy)}: an import, annotation or analysis is still running; wait until it finishes"}, 409)
    reordered = []
    try:
        r = await asyncio.to_thread(projects.assign, groups, reordered, new or ())  # (a reorder writes counts)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    for sid in reordered:  # its gene columns in the project's order: its views and open annotations read again
        _forget_sample(sid)
        _reload_sample(sid)
    _cell_tables.clear()  # slices are labels of the analyses
    return _json({"projects": r, "reordered": reordered})


async def api_projects_rename(req: Request):
    """{names: {project_id: new name}}: rename projects (projects.rename_projects). Returns {projects}."""
    try:
        b = await req.json()
    except ValueError:
        b = None
    names = b.get("names") if isinstance(b, dict) else None
    if not isinstance(names, dict):
        return _json({"error": "expected {names: {project_id: name}}"}, 400)
    try:
        r = projects.rename_projects(names)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    _cell_tables.clear()  # (project names label the analyses of all slices)
    return _json({"projects": r})


async def api_sample_remove(req: Request):
    """Remove one sample: its folder (cells, counts, image placement, PCA / UMAP), its annotations and their chats are
    moved to trash/<time>_<sample>_removed/ (recoverable by hand); a project keeps its other slices. {keep_project,
    why}: for a replacement (the agent's import with replace). {check: true}: only whether it can be removed now
    (the app checks every slice of a project before removing the first)."""
    sample = req.path_params["sample"]
    try:
        b = await req.json()
    except ValueError:
        b = {}
    b = b if isinstance(b, dict) else {}  # (a body of null or a list: the defaults)
    if not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample!r}"}, 404)
    if _busy(sample):
        return _json({"error": "an import, annotation or analysis of this sample is still running; wait until it finishes"}, 409)
    if b.get("check"):
        return _json({"ok": True})
    try:
        info = _remove_sample(sample, keep_project=bool(b.get("keep_project")),
                              why="replaced" if b.get("keep_project") else "removed")
    except OSError as e:  # (samplestore.remove put back what it had moved)
        return _json({"error": f"the sample could not be moved to the trash, nothing was removed: {e}"}, 500)
    return _json({"removed": sample, "deleted_sessions": len(info["sessions"]), "deleted_conversations": info["n_chats"],
                  "project": info["project"], "trash": info["trash"], "info": info})


async def api_sample_restore(req: Request):
    """Put back a sample removed for a replacement whose import failed: {info} as remove gave it. Only info["trash"]
    is used (a folder of the data folder's trash): what goes where is read from its removed.json."""
    from . import samplestore
    try:
        b = await req.json()
        r = samplestore.restore({"trash": str(b["info"]["trash"])})
    except (OSError, ValueError, KeyError, TypeError) as e:
        return _json({"error": str(e)}, 400)
    _forget_sample(r["restored"])
    return _json(r)


def _trash_sessions(sess, trash):
    """Move sessions and their Claude Code transcripts into trash (None: delete them for good); forget them in
    memory. Returns the number of transcripts moved or deleted."""
    from . import samplestore
    n_chats, _ = samplestore.trash_sessions(sess, trash)
    _forget_sessions([d.name for d in sess])
    return n_chats


async def api_sample_image(req: Request):
    """Add or replace a sample's image; it is shown once there is a registration (file or alignment)."""
    sample = req.path_params["sample"]
    b = await req.json()
    if _busy(sample):
        return _json({"error": "the sample is busy (an alignment, check, filter or annotation is running): try again when it ends"}, 409)
    try:  # fresh: another image (the Image window), placed by its own registration file or alignment next
        r = importer.set_image(sample, b["path"], b.get("kind") or "H&E", progress=lambda *a: None,
                               reuse_registration=not b.get("fresh"))
    except (ValueError, OSError, KeyError) as e:
        return _json({"error": str(e)}, 400)
    _reload_sample(sample)
    return _json(r)


async def api_sample_image_add(req: Request):
    """{path, kind, registration | same_as, name}: another image of the sample, shown in the frame's place (the Image
    selector). Without a registration or same_as the image waits for its alignment (as /image)."""
    sample = req.path_params["sample"]
    b = await req.json()
    if _busy(sample):
        return _json({"error": "the sample is busy (an alignment, check, filter or annotation is running): try again when it ends"}, 409)
    try:
        if not (b.get("registration") or b.get("same_as")):
            r = importer.set_image(sample, b["path"], b.get("kind") or "H&E", progress=lambda *a: None,
                                   reuse_registration=False)
        else:
            r = importer.add_image(sample, b["path"], b.get("kind") or "IF", b.get("registration") or None,
                                   b.get("same_as") or None, b.get("name") or None)
    except (ValueError, OSError, KeyError) as e:
        return _json({"error": str(e)}, 400)
    _reload_sample(sample)
    _forget_image_tiles(sample)
    return _json(r)


async def api_project_groups(req: Request):
    """GET: the project's slices and their groupings (metadata columns); POST {columns: {name: {sample_id: value}}}:
    replace them. Compare lists a grouping whose values differ between slices (Compare by, Replicates)."""
    pid = req.path_params["pid"]
    try:
        if req.method == "GET":
            return _json(projects.groupings(pid))
        b = await req.json()
        r = projects.set_groupings(pid, b.get("columns") or {})
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    _cell_tables.clear()  # (the slices' groupings are columns of the analyses' cell tables)
    return _json(r)


def _region_list(sample, session=None):
    """The regions to group: of the sample's open annotation (session) or latest, or, in a project, of every slice's
    (the open one for this slice): [{name, slices: [section names]}] by name."""
    from . import joint
    pid = projects.project_of(sample)
    if pid:
        p = projects.load(pid)
        chosen = {sample: session} if session else None
        sess = joint.latest_sessions(pid, chosen)
        pairs = [((p["slices"].get(x) or {}).get("section") or x, sess.get(x)) for x in p["samples"]]
    else:
        t = list_sessions()
        mine = t[(t.sample_id == sample) & (t.method != "none")].sort_values("created_at") if len(t) else t
        pairs = [(sample, session or (mine.session_id.iloc[-1] if len(mine) else None))]
    out = {}
    for label, sid in pairs:
        if not sid:
            continue
        try:
            names = review_app._session(sid).region_names()
        except Exception:
            continue
        for n in names:
            out.setdefault(n, []).append(label)
    return [{"name": n, "slices": v} for n, v in sorted(out.items())], bool(pid)


async def api_region_groups(req: Request):
    """GET (?session=the open annotation): the regions (of the sample, or of all its project's slices) and their
    groupings; POST {columns: {name: {region: group}}}: replace them. Compare lists a grouping with 2+ groups."""
    sample = req.path_params["sample"]
    try:
        if req.method == "GET":
            regs, in_project = await asyncio.to_thread(_region_list, sample, req.query_params.get("session"))
            return _json({"regions": regs, "project": in_project, "columns": projects.region_groups(sample)})
        b = await req.json()
        r = projects.set_region_groups(sample, b.get("columns") or {})
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    _cell_tables.clear()  # (the regions' groupings are columns of the analyses' cell tables)
    return _json({"columns": r})


async def api_sample_pending_cancel(req: Request):
    """Discard the image waiting for its alignment (Steps → Image → Discard): the file is left where it is."""
    sample = req.path_params["sample"]
    try:
        if _busy(sample):
            return _json({"error": "the sample is busy: try again when it ends"}, 409)
        r = importer.cancel_pending(sample)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    _reload_sample(sample)
    return _json(r)


def api_sample_image_match(req: Request):
    """{path}: whether that image file has the size of one of the sample's images (the Add dialog then takes it as in
    the same pixels): {size, same_as: id or None, name}."""
    sample, path = req.path_params["sample"], req.query_params.get("path", "")
    try:
        x, size = importer.same_size_image(sample, path)
        kind = importer.kind_of_image(path, "H&E")  # (a fluorescence file: DAPI / IF, not an H&E)
        inst = importer.instrument_grid(sample, path) is not None
    except Exception as e:
        return _json({"error": f"cannot read {path}: {type(e).__name__}: {e}"}, 400)
    return _json({"size": list(size), "same_as": x["id"] if x else None, "name": x["name"] if x else None,
                  "kind": kind, "instrument": inst})


async def api_sample_image_remove(req: Request):
    sample = req.path_params["sample"]
    b = await req.json()
    try:
        if _busy(sample):
            return _json({"error": "the sample is busy: try again when it ends"}, 409)
        before = {x["path"] for x in importer.images(sample)}
        r = importer.remove_images(sample, b["ids"]) if b.get("ids") is not None else importer.remove_image(sample, str(b.get("id")))
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    _drop_view(sample)  # (the image under the cells changed though the cells may not have moved: no new cells file)
    _reload_sample(sample)
    _forget_image_tiles(sample)
    # the images discarded: out of memory too (their open files, stores and tiles), unless another sample shows them
    gone = before - {x["path"] for x in importer.images(sample)}
    if gone:
        still = set()
        for d in config.SAMPLES.iterdir():
            if d.name != sample and (d / "meta.json").exists():
                try:
                    still |= {x["path"] for x in importer.images(d.name)}
                except Exception:
                    pass
        for pth in gone - still:
            render.close(pth)
        _tiles.drop(lambda k: k[0] == sample)
    return _json(r)


async def api_sample_image_relink(req: Request):
    """The same image found at a new place (moved, renamed, copied back): {old, path}. The cells stay placed on it as
    before; its registration check carries over."""
    sample = req.path_params["sample"]
    b = await req.json()
    if _busy(sample):
        return _json({"error": "the sample is busy: try again when it ends"}, 409)
    old = str(b.get("old") or "")
    try:
        r = importer.relink_image(sample, old, str(b.get("path") or ""), bool(b.get("unknown_size_ok")))
    except (ValueError, OSError) as e:
        if str(e).startswith("SIZE_UNKNOWN: "):  # the page asks the user to confirm it is the same file
            return _json({"error": str(e)[len("SIZE_UNKNOWN: "):], "confirm": True}, 409)
        return _json({"error": str(e)}, 400)
    _drop_view(sample)
    _reload_sample(sample)
    _forget_image_tiles(sample)
    render.close(old)
    _tiles.drop(lambda k: k[0] == sample)
    return _json(r)


def _forget_image_tiles(sample):
    """An image added or removed: the view's other images and their tiles are looked up again."""
    if sample in _views:
        _views[sample].forget_layers()
    _tiles.drop(lambda k: k[0] == sample and len(k) > 4 and k[4] != "main")


async def api_sample_registration(req: Request):
    """Add a registration file; with an image the cells move onto it at once."""
    sample = req.path_params["sample"]
    b = await req.json()
    try:
        r = importer.set_registration(sample, b["path"], b.get("section") or None, progress=lambda *a: None)
    except (ValueError, OSError, KeyError) as e:
        return _json({"error": str(e)}, 400)
    _reload_sample(sample)
    return _json(r)


async def api_session_rename(req: Request):
    """{name}: the annotation's name in the app's lists ("" for none)."""
    from .session import rename_session
    b = await req.json()
    try:
        return _json(rename_session(req.path_params["sid"], b.get("name")))
    except ValueError as e:
        return _json({"error": str(e)}, 400)


def _open_session(sid):
    """The annotation sid, or None when there is none of that id (deleted meanwhile, or not a plain id)."""
    sid = str(sid or "")
    if not sid or "/" in sid or "\\" in sid or ".." in sid:
        return None
    try:
        return review_app._session(sid)
    except (OSError, KeyError, ValueError):
        return None


def _priors_view(sample, sid=None, organ=None):
    """The priors the agent uses for a sample: the organ (asked, chosen for the sample, or guessed from the
    annotation), its priors (id, short statement, rules), those the user removed and added, the organs to choose."""
    from types import SimpleNamespace
    from . import hetissue
    if not (config.SAMPLES / sample / "meta.json").exists():
        raise ValueError(f"no sample {sample!r}")
    s = _open_session(sid)
    if s is None:  # (no annotation open, or it was deleted meanwhile, e.g. in another window)
        meta = json.load(open(config.SAMPLES / sample / "meta.json", encoding="utf-8"))
        s = SimpleNamespace(sample_id=sample, meta=meta, types=[], node_names=[])
    g = hetissue.guess_organ(s)
    organ = (organ or "").strip() or g["organ"]
    covered = [o for o in hetissue.default_priors()["organs"] if not o.startswith("General")]
    out = {"organ": organ, "guess": g, "organs": covered + [o for o in hetissue.user_organs() if o not in covered],
           "edited_organs": [o for o in covered if hetissue._user_file(o).exists()]}
    if organ:
        out |= hetissue.organ_priors(organ, hetissue.sample_species(sample))  # (the sample's species: its version)
    return out


PRIOR_RULE_REQUEST = ("I added tissue priors for {organ} in the Prior window, in my own words: {items}. Write the rule "
                      "of each with set_prior_rule(organ='{organ}', prior_id=..., ...) in the constraint language: cell "
                      "types as the marker list names them (get_vocabulary), regions as tissue_priors('{organ}') names "
                      "the compartments to draw (or the regions drawn, list_regions); kind region, depth or "
                      "neighborhood; mode only, exclude or enrich; strength from how firm the statement is. When a "
                      "statement cannot be a rule, give no_rule with the reason. Change nothing else; then say each "
                      "rule in one line.")


def _priors_print(organ):
    """A fingerprint of an organ's priors as the user has them (the app's, less those removed, plus those added with
    their rules): an acceptance holds while it is the same."""
    from . import hetissue
    v = hetissue.organ_priors(organ)
    return hashlib.sha1(json.dumps({k: v[k] for k in ("organ", "priors", "removed", "added")}, sort_keys=True,
                                   default=str).encode()).hexdigest()[:16]


def _priors_accepted(sample):
    try:
        a = json.load(open(config.SAMPLES / sample / "priors_accepted.json", encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return a if isinstance(a, dict) and all(isinstance(a.get(k), str) for k in ("organ", "print", "time")) else None


async def api_sample_priors_accept(req: Request):
    """{organ}: the user checked the sample's tissue priors (the Prior window) and accepts them: the Priors step is
    done while they stay as they are."""
    sample = req.path_params["sample"]
    try:
        b = await req.json()
    except ValueError:
        b = None
    organ = str((b or {}).get("organ") or "").strip() if isinstance(b, dict) else ""
    if not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample!r}"}, 404)
    if not organ:
        return _json({"error": "choose the organ of the tissue first (the Prior window)"}, 400)
    from . import hetissue
    try:  # (the organ's name as the priors give it: "colon" is Colon)
        organ = hetissue.organ_priors(organ)["organ"]
        rec = {"organ": organ, "print": _priors_print(organ), "time": time.strftime("%Y-%m-%dT%H:%M:%S")}
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    dump_json(rec, config.SAMPLES / sample / "priors_accepted.json")
    return _json(rec)


def api_sample_priors(req):
    q = req.query_params
    try:
        return _json(_priors_view(req.path_params["sample"], q.get("session") or None, q.get("organ")))
    except ValueError as e:
        return _json({"error": str(e)}, 400)


async def api_sample_priors_save(req: Request):
    """{organ, removed, added} (or reset: true): the organ of the sample's tissue and the user's changes to its priors.
    New added priors without a rule go to the agent (with the open annotation), which writes them with set_prior_rule;
    the agent's reviews use the changed priors from then on."""
    from . import hetissue
    sample = req.path_params["sample"]
    try:
        b = await req.json()
        if not isinstance(b, dict):
            raise ValueError("send {organ, removed, added}")
        for k in ("removed", "added"):
            if b.get(k) is not None and not isinstance(b[k], list):
                raise ValueError(f"{k} is a list")
        if any(not isinstance(a, (dict, str)) for a in b.get("added") or []):
            raise ValueError('added is a list of priors: {"text"} (or as returned, with their "id")')
        b["added"] = [{"text": a} if isinstance(a, str) else a for a in b.get("added") or []]
        if not (config.SAMPLES / sample / "meta.json").exists():
            raise ValueError(f"no sample {sample!r}")
        organ = str(b.get("organ") or "").strip()
        before = {a["id"] for a in hetissue.organ_priors(organ)["added"]} if organ else set()
        if b.get("ask"):   # ask the agent again for every added prior still without a rule
            before = set()
        r = hetissue.set_priors(organ, [] if b.get("reset") else b.get("removed"), [] if b.get("reset") else b.get("added"))
        hetissue._remember_organ(sample, r["organ"])
        out = _priors_view(sample, b.get("session") or None, r["organ"])
    except (ValueError, TypeError) as e:  # (TypeError: a malformed body, e.g. an id that is a list)
        return _json({"error": str(e)}, 400)
    new = [a for a in r["added"] if a["id"] not in before and not a.get("rule") and not a.get("no_rule")]
    s = _open_session(b.get("session")) if new else None
    if s is not None:
        try:
            _agent_online()
        except claudelink.Offline as e:  # (the priors are saved; their rules are asked for when online)
            return _json(out | {"offline": str(e)})
        items = "; ".join(f"{a['id']}: \"{a['text']}\"" for a in new)
        # at the top level: on a server reached over SSH the page hands {"claude_code": {"remote"...}} to the app,
        # which opens Claude Code on the user's computer
        out |= {"asked": [a["id"] for a in new]} | _ask_claude(s, PRIOR_RULE_REQUEST.format(organ=r["organ"], items=items))
    return _json(out)


async def api_sample_rename(req: Request):
    b = await req.json()
    try:
        r = projects.rename(req.path_params["sample"], b.get("name"), b.get("project_name"))
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    _cell_tables.clear()  # slice names are labels of the analyses
    return _json(r)


# ---------------- an annotation as one file (bundle.py) ----------------
BUNDLES = config.HOME / "cache" / "bundles"


async def api_bundle_save(req: Request):
    """{path}: write the annotation there (desktop app); else keep it for a download from /api/bundle/<key>."""
    from . import bundle
    sid, b = req.path_params["sid"], await req.json()
    if b.get("path"):
        if not desktop_mode():
            return _json({"error": "only in the desktop app"}, 403)
        try:
            info = await asyncio.to_thread(bundle.save, sid, Path(b["path"]).expanduser())
        except (ValueError, OSError) as e:
            return _json({"error": str(e)}, 400)
        return _json({"saved": b["path"], "info": info})
    BUNDLES.mkdir(parents=True, exist_ok=True)
    for old in sorted(BUNDLES.glob("*.stannot"), key=lambda p: p.stat().st_mtime)[:-2]:  # keep the last few
        old.unlink(missing_ok=True)
    key = uuid.uuid4().hex[:12]
    try:
        info = await asyncio.to_thread(bundle.save, sid, BUNDLES / f"{key}.stannot")
    except (ValueError, OSError) as e:
        return _json({"error": str(e)}, 400)
    return _json({"key": key, "info": info})


def api_bundle_get(req):
    key = req.path_params["key"]
    f = BUNDLES / f"{key}.stannot"
    if not re.fullmatch(r"[0-9a-f]{12}", key) or not f.exists():
        return _json({"error": "this file is gone: save it again"}, 404)
    return FileResponse(f, media_type="application/zip", filename=req.query_params.get("name", "annotation.stannot"))


async def api_bundle_load(req: Request):
    """Load a saved annotation: JSON {path} (a file on this computer) or {upload} (a file sent before), or the file
    itself as the request body; ?sample= the sample to try first. When loading would change the sample (filter it as
    saved, which sends its annotations and PCA / UMAP to the trash; put its cells where they were on the image), the
    answer is {"confirm": plan, "upload"/"path"} and nothing changes until the same request comes with confirm: true."""
    from . import bundle
    sample = req.query_params.get("sample") or None
    BUNDLES.mkdir(parents=True, exist_ok=True)
    try:
        if req.headers.get("content-type", "").startswith("application/json"):
            b = await req.json()
            if b.get("upload"):
                if not re.fullmatch(r"[0-9a-f]{12}", b["upload"]) or not (BUNDLES / f"up_{b['upload']}.stannot").exists():
                    return _json({"error": "the file sent is gone: choose it again"}, 400)
                src, up = BUNDLES / f"up_{b['upload']}.stannot", b["upload"]
            else:
                src, up = Path(b["path"]).expanduser(), None
            confirm = bool(b.get("confirm"))
        else:  # the file itself: kept until the user decides
            for old in sorted(BUNDLES.glob("up_*.stannot"), key=lambda p: p.stat().st_mtime)[:-2]:
                old.unlink(missing_ok=True)
            up = uuid.uuid4().hex[:12]
            src = BUNDLES / f"up_{up}.stannot"
            src.write_bytes(await req.body())
            confirm, b = False, {}
        plan = await asyncio.to_thread(bundle.plan, src, sample)
        changes = plan["filter"] == "apply" or plan["registration"] == "apply"
        if changes and not confirm:
            return _json({"confirm": plan, "upload": up, "path": b.get("path")})
        target = plan["target"]
        trash = None
        if plan["filter"] == "apply":  # filtering renumbers the cells: the sample's annotations and PCA / UMAP to the trash
            sess = _sample_sessions(target)
            mine = {d.name for d in sess} | {f"embed:{target}"}
            if any(not j["done"] and (k in mine or k.split(":", 1)[-1] in mine) for k, j in JOBS.items()):
                return _json({"error": "an annotation or analysis of this sample is still running; wait until it finishes"}, 409)
            emb = config.SAMPLES / target / "embedding"
            if sess or emb.exists():
                trash = config.TRASH / f"{time.strftime('%Y%m%d-%H%M%S')}_{target}_load"
                trash.mkdir(parents=True)
                _trash_sessions(sess, trash)
                if emb.exists():
                    shutil.move(str(emb), str(trash / f"embedding_{target}"))
        if changes:
            await asyncio.to_thread(bundle.apply_sample, src, plan)
            _reload_sample(target)
            _cell_tables.clear()
        r = await asyncio.to_thread(bundle.load, src, target)
        if up:
            src.unlink(missing_ok=True)
    except (ValueError, OSError, KeyError, __import__("zipfile").BadZipFile) as e:
        return _json({"error": str(e) if not isinstance(e, __import__("zipfile").BadZipFile) else "this is not a saved annotation (not a zip file)"}, 400)
    if r["embedding_loaded"]:
        _cell_tables.clear()
    return _json(r | {"plan": plan, "trash": str(trash) if trash else None})


# ---------------- the agent's proposed changes (proposals.py): the user accepts or dismisses them ----------------
_apply_lock = threading.Lock()


def api_proposals(req):
    """Proposals waiting for the user or being applied, and those finished in the last minute (their outcome)."""
    from . import proposals
    now = time.time()
    rows = [r for r in proposals.all() if r["status"] in ("open", "applying") or now - r.get("decided", 0) < 60]
    return _json([{k: v for k, v in r.items() if k not in ("args", "result")} for r in rows])


def api_proposal_cells(req):
    """Rows (in the sample's cell order) of the cells a proposal would move, for Show on map in the review window."""
    from . import proposals
    try:
        rec = proposals.get(req.path_params["pid"])
    except ValueError as e:
        return _json({"error": str(e)}, 404)
    moves = (rec.get("args") or {}).get("resolved") or []
    if not moves or not rec.get("session_id"):
        return _json({"error": "this change has no cells to show"}, 400)
    s = review_app._session(rec["session_id"])
    ids = s.cells.cell.to_numpy()
    out = {m["to"]: np.where(np.isin(ids, m["cells"]))[0].tolist() for m in moves}
    return _json({"sample_id": s.sample_id, "session_id": s.id, "rows": out})


def api_proposal_image(req):
    """The figure of a proposal (e.g. a torn piece's fit), shown in the review window."""
    from . import proposals
    try:
        rec = proposals.get(req.path_params["pid"])
    except ValueError as e:
        return _json({"error": str(e)}, 404)
    path = (rec.get("preview") or {}).get("path")
    if not path or not Path(path).is_file() or not Path(path).resolve().is_relative_to(config.HOME.resolve()):
        return _json({"error": "this change has no figure"}, 404)
    return FileResponse(path, headers=NO_CACHE)


def api_region_assigned_cells(req):
    """Rows of the cells an assigned-cells operation (O1, ...) put into its region, to show them on the map."""
    s = review_app._session(req.path_params["sid"])
    op = next((o for o in s.state()["regions"].get("ops", []) if o.get("id") == req.path_params["oid"]
               and o["op"] == "cells_override"), None)
    if op is None:
        return _json({"error": f"no assigned cells {req.path_params['oid']}"}, 404)
    return _json({"rows": np.where(np.isin(s.cells.cell.to_numpy(), op["cells"]))[0].tolist(), "name": op["name"]})


def api_steps(req):
    return _json(steps_of(review_app._session(req.path_params["sid"])))


def api_sample_steps(req):
    """The steps of a sample with no annotation open (e.g. after a reconnect: it waits for one to be chosen)."""
    sample = req.path_params["sample"]
    if sample in ("", ".", "..") or "/" in sample or "\\" in sample or not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample}"}, 404)
    return _json(steps_of(None, sample))


def _priors_step(sample, s=None):
    """The Priors step: the tissue priors of the sample's organ, checked (the Prior window) and accepted by the user;
    to do again when they changed since."""
    try:
        v = _priors_view(sample, s.id if s is not None else None)
    except ValueError:
        v = {"organ": None}
    organ = v.get("organ")
    if not organ:
        return {"key": "priors", "state": "todo", "organ": None,
                "detail": "the organ is not known: choose it in the Prior window, check its priors, then accept"}
    n = len([p for p in v.get("priors", []) if p["id"] not in set(v.get("removed", []))]) + len(v.get("added", []))
    what = f"{organ}: {n} prior(s)" + (" (changed by you)" if v.get("edited") else "")
    acc = _priors_accepted(sample)
    try:
        now = _priors_print(organ)
    except ValueError:
        now = None
    if acc and acc.get("organ") == organ and acc.get("print") == now:
        return {"key": "priors", "state": "done", "organ": organ, "detail": f"{what} · accepted {acc['time'][:10]}"}
    again = acc and acc.get("organ") == organ
    return {"key": "priors", "state": "todo", "organ": organ,
            "detail": f"{what} · {'changed since you accepted them: check' if again else 'check them'}, then accept"}


def _image_unreadable(sample, path):
    """Why the sample's image cannot be shown (a short line for the steps), or None: the view's error (opening it, or a
    tile that could not be read), else opening it now (an image still copying is refused: render.IncompleteImage)."""
    if not path:
        return None
    v = _views.get(sample)
    err = v.image_error if v is not None and v.he_path == path else None
    if err is None:
        try:
            render.slide(path)
        except Exception as e:
            err = image_error_text(path, e)
    if err is None:
        return None
    if " is incomplete" in err:  # (render.IncompleteImage: shorter than its structure)
        return "the image is incomplete (probably still copying or syncing): Refresh when the copy has finished"
    if "no longer there" in err:
        return "the image is no longer there (moved or deleted): Locate it where it is now, or Add another image"
    if "still be copying" in err:  # (it cannot be decoded: damaged, cut short, or not a TIFF)
        return "part of the image cannot be read (damaged, still copying, or not a TIFF): Refresh once the file is " \
               "complete, or import it again"
    return "the image cannot be read: " + err.split(": ", 1)[-1].split(". ")[0][:160]


def steps_of(s, sample=None):
    """Where a sample stands in the usual flow, for the steps list on the map: import, registration (checked at the
    cells' present place?), filter, priors (checked and accepted by the user, before annotating: the agent's review of
    the annotation reads them), annotate, regions, agent review, analyses. Each: state "done" / "todo" /
    "optional" / "skipped" / "not needed" / "blocked", and a short detail. s: the annotation open (None: the
    sample's own steps; those of an annotation wait for one to be opened)."""
    from . import advice, embedding
    sid = s.sample_id if s is not None else sample
    meta = json.load(open(config.SAMPLES / sid / "meta.json"))
    src = (meta.get("source") or {}).get("kind", "")
    image_only = bool(meta.get("image_only"))
    steps = [{"key": "import", "state": "done",
              "detail": "an image without cells" if image_only else f"{meta.get('n_cells') or 0:,} cells · {meta.get('n_genes') or 0:,} genes"}]
    # the H&E step (key "registration"): the image imported, then the cells on it. image: "none" (the page offers
    # Import), "instrument" (the instrument's own DAPI by coordinates: Import an H&E, Add, Discard), "pending" (Align:
    # automatically or with the agent), "placed" (Check)
    img = importer.image_of(sid)
    if image_only:
        reg = {"state": "not needed", "detail": "the image itself"}
    elif src.startswith("visium") or src == "stereoseq":
        reg = {"state": "not needed", "detail": f"placed by {meta.get('registration_by') or 'the instrument software'}"}
    elif not (meta.get("he_path") or meta.get("image_pending")):
        reg = {"state": "optional", "image": "none", "detail": "no image: import one (H&E, DAPI, a stain) to see the tissue"}
    elif meta.get("check_pending") and not meta.get("image_pending") and meta.get("image_kind") != "H&E" \
            and not _image_unreadable(sid, img):
        # placed by the instrument's coordinates: the page checks it once (cells against nuclei), as after a
        # registration file
        reg = {"state": "todo", "image": "placed", "check_pending": meta["check_pending"],
               "detail": "the cells are on the instrument's image by their coordinates: checking that it is theirs"}
    elif not meta.get("image_pending") and meta.get("image_kind") not in ("H&E", None, "none") \
            and not meta.get("registration_by"):  # the instrument's own DAPI, the cells on it by their coordinates
        q = meta.get("quick_check") or {}
        reg = {"state": "optional", "image": "instrument",  # (the page: Add another image, Discard, Check)
               "detail": f"the instrument's {meta.get('image_kind')} is shown (the cells on it by their coordinates)"
                         + (f"; quick check: on its nuclei ({q['n_windows']} windows)" if q.get("key") == regcheck._key(sid, img) and q.get("verdict") == "fine"
                            else "; quick check: off its nuclei, Check" if q.get("key") == regcheck._key(sid, img) and q.get("verdict") == "off" else "")
                         + "; Add an H&E to see the tissue"}
        rc = meta.get("registration_checked") or {}
        if img and rc.get("key") == regcheck._key(sid, img):  # Check (the full check) since
            reg["detail"] += (f" · checked {rc['time'][:10]}: far off its nuclei, align it or choose the right image"
                              if rc.get("new_alignment") else f" · checked {rc['time'][:10]}")
    elif _image_unreadable(sid, img):
        reg = {"state": "blocked", "image": "error", "detail": _image_unreadable(sid, img), "path": img}
    elif meta.get("image_pending") or not importer.on_image(meta):
        reg = {"state": "blocked", "image": "pending",
               "detail": f"the {meta.get('image_pending_kind') or 'H&E'} is not aligned with the cells yet: align it"}
    else:
        checked = None
        try:
            w = json.load(open(regcheck._file(sid)))
            if img and w.get("key") == regcheck._key(sid, img):
                checked = time.strftime("%Y-%m-%d", time.localtime(regcheck._file(sid).stat().st_mtime))
        except (OSError, ValueError):
            pass
        org = advice.status(s, "organization") if s is not None else {"n_runs": 0}
        fixed = " (corrected)" if "local" in (meta.get("registration_by") or "") or "piece" in (meta.get("registration_by") or "") else ""
        ac, rl = meta.get("alignment_check") or {}, meta.get("registration_local") or {}
        rc = meta.get("registration_checked") or {}
        if img and rc.get("key") == regcheck._key(sid, img) and rc.get("time", "") > ac.get("time", "") \
                and not (rl.get("key") == regcheck._key(sid, img) and rl.get("time", "").replace(" ", "T") > rc["time"]):  # Check since
            same, done_local = regcheck.automatic_placement(meta, img)
            read = f" (offsets read on {round(100 * rc['read_share'])}% of it)" if rc.get("read_share") is not None else ""
            if (rc.get("same_as_automatic") or (rc.get("new_alignment") and same)) and (rc.get("local_done") or done_local):
                # far off over much of the tissue after the local registration of Align automatically's placement
                # (a 0.2.63 check advising Align again on it too): Check offers another round where it helps, the agent
                reg = {"state": "todo", "detail": f"checked {rc['time'][:10]}: after the local registration much of the "
                                                  f"tissue still sits far from its nuclei{read}; Check: another round, the "
                                                  "agent or a registration file"}
            elif rc.get("same_as_automatic") or (rc.get("new_alignment") and same):
                # Align automatically's own placement (aligning again gives the same): the local registration first
                reg = {"state": "todo", "advise": "local",
                       "detail": f"checked {rc['time'][:10]}: much of the tissue sits far from its nuclei{read}, as in a "
                                 "distorted or folded section; do the local registration (Check)"}
            elif rc.get("older_automatic") and rc.get("verdict") != "fine":
                # placed by an earlier Align automatically (no size scan then), off in places: aligning again may do
                # better than moving the cells locally
                reg = {"state": "todo", "advise": "align", "reason": "older_automatic",
                       "detail": f"checked {rc['time'][:10]}: the cells sit off their nuclei in places; this image was "
                                 "aligned automatically by an earlier version, which now also fits the pixel size: "
                                 "align it again (Align again), or Check for the local registration"}
            elif rc.get("new_alignment"):  # far off over most of the tissue: not done (the window's Align again closed)
                reg = {"state": "todo", "advise": "align",
                       "detail": f"checked {rc['time'][:10]}: the cells sit far off their nuclei over most of the "
                                 "tissue; align the image again (Align)"}
            else:
                reg = {"state": "done", "detail": f"checked {rc['time'][:10]}" + (f" (median {rc['median_um']} µm)" if rc.get("median_um") is not None else "") + fixed}
        elif img and rl.get("key") == regcheck._key(sid, img):  # Do local registration, right after the alignment
            reg = {"state": "done", "detail": f"corrected locally {rl['time'][:10]} (cells moved up to {rl['moved_um_max']} µm)"}
        elif img and ac.get("key") == regcheck._key(sid, img) and ac.get("verdict") != "fine" \
                and not (org["n_runs"] and org["last_run"]["time"] >= ac.get("time", "")):  # (not reviewed since)
            reg = {"state": "todo", "advise": "local",
                   "detail": "the alignment check found areas off their nuclei: do the local registration"}
        elif img and ac.get("key") == regcheck._key(sid, img) and ac.get("verdict") == "fine":  # accepted: nothing more
            reg = {"state": "done", "detail": f"checked when aligned: the cells sit on their nuclei (median {ac.get('median_um')} µm)"}
        elif checked:
            reg = {"state": "done", "detail": f"checked {checked}{fixed}"}
        elif img and (meta.get("quick_check") or {}).get("key") == regcheck._key(sid, img):
            q = meta["quick_check"]
            reg = ({"state": "optional", "detail": f"quick check: the cells sit on its nuclei ({q['n_windows']} windows, "
                                                   f"median {q['median_um']} µm); Check: the full check"}
                   if q["verdict"] == "fine" else
                   {"state": "todo",  # (the full check decides: it advises aligning again when the cells are far off)
                    "detail": "quick check: the cells sit off this image's nuclei; Check (the full check), or choose "
                              "the right image (Add, Discard)" if q["verdict"] == "off" else
                              "quick check: not clear; Check: the full check"})
        elif org["n_runs"]:
            reg = {"state": "done", "detail": f"reviewed {org['last_run']['time'][:10]}{fixed}"}
        else:
            reg = {"state": "todo", "detail": "not checked: are the cells on their nuclei everywhere?"}
    reg.setdefault("image", "placed" if reg["state"] != "not needed" else None)
    if reg["image"] in ("placed", "pending", "none"):
        try:
            n_img = len(importer.images(sid, meta))
        except Exception:
            n_img = 0
        if n_img > 1:
            reg["detail"] += f" · {n_img} images (Image box on the map)"
    steps.append({"key": "registration", **reg})
    f = meta.get("filter")
    annotated = s is not None and s.scheme.get("kind") not in (None, "none")
    t = list_sessions()
    n_ann = int(((t.sample_id == sid) & (t.method != "none")).sum()) if len(t) else 0
    if s is None and n_ann and steps[-1]["state"] == "todo":  # (the registration) checked from an annotation: open one first
        steps[-1].update(state="blocked", detail="not checked; open an annotation to check it")
    steps.append({"key": "filter", "state": "not needed" if image_only else "done" if f else "skipped" if annotated or n_ann else "todo",
                  "detail": "" if image_only else
                  f"{f['n_cells_removed']:,} cells, {len(f.get('genes_removed') or [])} genes removed" if f else
                  "not filtered (to filter now, filter, then annotate again)" if annotated or n_ann else
                  "not filtered yet (recommended before annotating)"})
    steps.append(_priors_step(sid, s) if not image_only else {"key": "priors", "state": "not needed", "detail": ""})
    steps.append({"key": "annotate", "state": "not needed" if image_only else "done" if annotated else "todo",
                  "detail": "" if image_only else (f"{s.scheme.get('kind')} annotation open" + (f" · {n_ann} in all" if n_ann > 1 else ""))
                  if annotated else (f"{n_ann} annotation(s) here: open one (Data → Annotation), or annotate again" if s is None and n_ann
                                     else "no annotation yet"),
                  **({"open": True} if s is None and n_ann else {})})
    if s is None:  # the rest belongs to an annotation
        for k in ("regions", "review", "analyze"):
            steps.append({"key": k, "state": "blocked", "detail": "open an annotation first" if n_ann else "after annotating"})
        nxt = next((x["key"] for x in steps if x["state"] == "todo"), None)
        return {"sample_id": sid, "steps": steps, "next": nxt}
    st = s.state()
    n_poly = sum(1 for o in st["regions"].get("ops", []) if o.get("op") == "polygon")
    n_pri = len(st.get("constraints", []))
    steps.append({"key": "regions", "state": "done" if n_poly else "optional",
                  "detail": ", ".join(x for x in [f"{n_poly} region outline(s)" if n_poly else "", f"{n_pri} rule(s) on them" if n_pri else ""] if x)
                  or "optional: draw or import tissue regions"})
    if annotated:
        runs = [(sc, advice.status(s, sc)) for sc in advice.SCOPES]
        done = [advice.SCOPES[sc]["label"] for sc, x in runs if x["n_runs"]]
        steps.append({"key": "review", "state": "done" if done else "optional",
                      "detail": ("reviewed: " + ", ".join(done)) if done else "optional: the agent checks the annotation"})
    else:
        steps.append({"key": "review", "state": "blocked" if not image_only else "not needed", "detail": "after annotating"})
    have = []
    if embedding.current(sid):
        have.append("embedding")
    if (s.dir / "niches" / "run.json").exists():
        have.append("niches")
    for f_ in sorted((s.dir / "results").glob("*.json")) if (s.dir / "results").exists() else []:
        have.append({"de": "DE genes", "deseq2": "DESeq2", "markers": "top genes", "composition": "composition",
                     "run": "signaling", "compare": "signaling"}.get(f_.stem, "trajectory" if f_.stem.startswith("trajectory") else f_.stem))
    have = list(dict.fromkeys(have))
    # each analysis of its own (the Analyze step unfolds into them): done when its result is kept
    done_of = {"embed": "embedding" in have, "niches": "niches" in have,
               "compare": any(x in have for x in ("DE genes", "DESeq2", "top genes", "composition")),
               "signal": "signaling" in have, "traj": "trajectory" in have}
    what = {"embed": "PCA, UMAP and Leiden clusters", "niches": "places where cells of similar make-up live together",
            "compare": "DE genes, DESeq2, top genes, composition", "signal": "ligand-receptor signaling between neighbors",
            "traj": "spatial axes and pseudotime"}
    got = {"compare": ", ".join(x for x in have if x in ("DE genes", "DESeq2", "top genes", "composition"))}
    children = [{"key": k, "state": "done" if done_of[k] else "todo" if annotated else "blocked",  # (each one to do)
                 "detail": (got.get(k) or "done") if done_of[k] else what[k] if annotated else "after annotating"}
                for k in ("embed", "niches", "compare", "signal", "traj")]
    n_done = sum(done_of.values())  # a step to do, as filter, priors and annotate: done (green) when every analysis is
    steps.append({"key": "analyze", "state": "done" if n_done == len(done_of) else "todo" if annotated else "blocked",
                  "detail": ", ".join(have) if n_done == len(done_of) else
                  (f"{n_done} of {len(done_of)} done: " + ", ".join(have)) if have and annotated else
                  "embed, niches, compare, signal, trajectory" if annotated else "after annotating",
                  "children": children})
    nxt = next((x["key"] for x in steps if x["state"] == "todo"), None)
    return {"sample_id": sid, "steps": steps, "next": nxt}


async def api_review_mode(req: Request):
    """How the agent's changes are taken: "manual" (the default: each waits for Accept in the review window) or "auto"
    (the app accepts each as it arrives; Undo takes it back). GET reads it, POST {mode} sets it (kept in the settings)."""
    if req.method == "POST":
        mode = (await req.json()).get("mode")
        if mode not in ("manual", "auto"):
            return _json({"error": "mode is manual or auto"}, 400)
        config.write_settings(review_mode=mode)
    return _json({"mode": review_mode()})


async def api_leiden_parallel(req: Request):
    """The switch "Parallel clustering" of this computer (off by default): the Leiden resolutions of a level run at once
    in worker processes. GET reads it, POST {on} sets it (kept in the settings; STAGENT_LEIDEN_PARALLEL overrides)."""
    if req.method == "POST":
        on = (await req.json()).get("on")
        if not isinstance(on, bool):
            return _json({"error": "on is true or false"}, 400)
        config.write_settings(leiden_parallel=on)
    return _json({"on": markers.parallel_on(), "fixed": os.environ.get("STAGENT_LEIDEN_PARALLEL") in ("0", "1")})


def review_mode():
    return "auto" if config.read_settings().get("review_mode") == "auto" else "manual"


async def api_proposal_decide(req: Request):
    """{accept: true}: run the proposal's tool in the background (status applying -> done | failed); else dismiss."""
    from . import proposals
    pid, b = req.path_params["pid"], await req.json()
    try:
        rec = proposals.get(pid)
    except ValueError as e:
        return _json({"error": str(e)}, 404)
    if rec["status"] != "open":
        return _json({"error": f"this change is already {rec['status']}"}, 409)
    if not b.get("accept"):
        return _json(proposals.update(pid, status="dismissed", decided=time.time()))
    rec = proposals.update(pid, status="applying", decided=time.time(), auto=bool(b.get("auto")))
    job = f"proposal:{pid}"  # its progress for the review window's bar (/api/job/proposal:<id>)
    JOBS[job] = {"stage": "waiting for another change to finish" if _apply_lock.locked() else "starting",
                 "progress": None, "done": False, "error": None, "kind": "proposal", "started": time.time()}

    def say(f, m):
        JOBS[job].update(stage=str(m)[:200], **({"progress": round(min(max(float(f), 0.0), 1.0), 3)} if f is not None else {}))

    def work():
        with _apply_lock:
            JOBS[job].update(stage="applying")
            try:
                out, sess = mcp_server.apply_proposal(rec, review_app._session, progress=say)
                if rec["tool"] == "apply_alignment":
                    _reload_sample(rec["args"]["sample_id"])
                if rec["tool"] in ("move_piece", "undo_piece_move"):
                    _reload_sample(rec["sample_id"])
                _cell_tables.clear()
                proposals.update(pid, status="done", result=out, session_after=sess, decided=time.time())
            except Exception as e:
                import traceback
                traceback.print_exc()
                proposals.update(pid, status="failed", error=f"{type(e).__name__}: {e}", decided=time.time())
            finally:
                JOBS[job].update(done=True, progress=1.0)
    threading.Thread(target=work, daemon=True).start()
    return _json(rec | {"job": job})


async def api_cache(req: Request):
    """GET: the caches' and the trash's size and limits. POST {limit_gb} / {trash_limit_gb}: a new limit (pruned at
    once); {clear: true}: delete the caches; {empty_trash: true}: empty the trash."""
    from . import cachemgr
    if req.method == "POST":
        b = await req.json()
        try:
            if b.get("limit_gb") is not None:
                cachemgr.set_limit_gb(b["limit_gb"])
            if b.get("trash_limit_gb") is not None:
                cachemgr.set_trash_limit_gb(b["trash_limit_gb"])
            trash = b.get("trash_limit_gb") is not None or b.get("empty_trash")
            n, freed = await asyncio.to_thread(cachemgr.prune_trash if trash else cachemgr.prune, None,
                                               bool(b.get("empty_trash") or b.get("clear")))
        except (ValueError, TypeError) as e:
            return _json({"error": str(e)}, 400)
        return _json(await asyncio.to_thread(cachemgr.usage) | {"deleted": n, "freed_bytes": freed})
    return _json(await asyncio.to_thread(cachemgr.usage))


def _filter_ids(sample):
    """The samples a filter acts on: all slices of the sample's project (one gene panel), else the sample."""
    pid = projects.project_of(sample)
    return [x for x in projects.load(pid)["samples"] if (config.SAMPLES / x / "meta.json").exists()] if pid else [sample]


async def api_sample_qc(req: Request):
    from . import qcfilter
    try:
        ids = _filter_ids(req.path_params["sample"])
        r = await asyncio.to_thread(qcfilter.overview, ids)
        qcfilter.prefetch(ids)  # (the preview and the filter will need the data itself: read meanwhile)
    except (ValueError, OSError) as e:
        return _json({"error": str(e)}, 400)
    sess = [d for x in ids for d in _sample_sessions(x)]
    return _json(r | {"n_sessions": len(sess), "has_embedding": any((config.SAMPLES / x / "embedding").exists() for x in ids)})


async def api_sample_filter(req: Request):
    """The filter (_sample_filter); its progress job filter:<sample> ends whatever happens (a job left running would
    keep the sample busy and refuse Remove all)."""
    job = f"filter:{req.path_params['sample']}"
    try:
        return await _sample_filter(req)
    finally:
        j = JOBS.get(job)
        if j is not None and not j["done"]:
            j.update(done=True, error=j.get("error") or "the filter failed")


async def _sample_filter(req: Request):
    """{params, preview}: preview: what the thresholds keep; else filter the sample (all slices of its project),
    after moving their annotations, chats and PCA / UMAP to trash/<time>_<sample>_filter/ (they number the cells)."""
    from . import qcfilter
    sample, b = req.path_params["sample"], await req.json()
    try:
        ids = _filter_ids(sample)
        if b.get("preview"):
            return _json(await asyncio.to_thread(qcfilter.preview, ids, b.get("params")))
        prm = qcfilter.params(b.get("params"))
        if not prm and not any((config.SAMPLES / x / "original").exists() for x in ids):
            return _json({"error": "set at least one threshold"}, 400)
        job = f"filter:{sample}"   # its progress, for the page's bar while this request runs
        JOBS[job] = {"stage": "checking the thresholds", "progress": 0.0, "done": False, "error": None, "kind": "filter",
                     "sample": sample, "started": time.time()}
        chk = await asyncio.to_thread(qcfilter.preview, ids, prm)  # checks the thresholds before anything is moved
        if prm:  # what the filter itself would refuse, refused now: else the annotations go to the trash for nothing
            if not chk["n_cells_kept"]:
                raise ValueError("these thresholds remove every cell")
            if not chk["n_genes_kept"]:
                raise ValueError("these thresholds remove every gene")
            empty = [x["sample_id"] for x in chk["slices"] if not x["n_cells_kept"]]
            if empty:
                raise ValueError(f"these thresholds remove every cell of {', '.join(empty)}")
    except (ValueError, OSError) as e:
        if f"filter:{sample}" in JOBS:
            JOBS[f"filter:{sample}"].update(done=True, error=str(e))
        return _json({"error": str(e)}, 400)
    sess = [d for x in ids for d in _sample_sessions(x)]
    mine = {d.name for d in sess} | {f"{k}:{x}" for x in ids for k in ("embed", "regfix", "regcheck", "autoalign")} \
        | {f"project:{projects.project_of(sample)}"}  # (an alignment or check: it reads and writes the cells too)
    if any(not j["done"] and (k in mine or k.split(":", 1)[-1] in mine) for k, j in JOBS.items()):
        JOBS[job].update(done=True, error="busy")
        return _json({"error": "an annotation or analysis of this sample is still running; wait until it finishes"}, 409)
    JOBS[job].update(stage="moving the annotations to the trash", progress=0.01)
    trash = config.TRASH / f"{time.strftime('%Y%m%d-%H%M%S')}_{sample}_filter"
    embs = [config.SAMPLES / x / "embedding" for x in ids if (config.SAMPLES / x / "embedding").exists()]
    n_chats = 0
    if sess or embs:
        trash.mkdir(parents=True)
        n_chats = _trash_sessions(sess, trash)
        for e in embs:
            shutil.move(str(e), str(trash / f"embedding_{e.parent.name}"))
    try:
        r = await asyncio.to_thread(qcfilter.apply, ids, prm,
                                    lambda f, m: JOBS[job].update(progress=round(float(f), 3), stage=m))
    except (ValueError, OSError) as e:
        JOBS[job].update(done=True, error=str(e))
        return _json({"error": str(e)}, 400)
    for x in ids:
        _reload_sample(x)
    _cell_tables.clear()
    JOBS[job].update(progress=1.0, stage="done", done=True)
    return _json(r | {"deleted_sessions": len(sess), "deleted_conversations": n_chats, "deleted_embeddings": len(embs),
                      "trash": str(trash) if sess or embs else None})


async def api_sample_placement_undo(req: Request):
    sample = req.path_params["sample"]
    if _busy(sample):  # e.g. a local registration that would apply its correction to the positions undone
        return _json({"error": "the sample is busy (an import, filter, annotation or correction is running): try again when it ends"}, 409)
    try:
        r = importer.undo_placement(sample)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    _reload_sample(sample)
    return _json(r)


ALIGN_REQUEST = ("Align the cells of sample {sample} to its image (I clicked 'Align with Claude'; there is no "
                 "registration file): alignment_status, search_alignment, compare the best candidates on their figures "
                 "(show_alignment), refine_alignment the right one, check the close-ups, the numbers and its deviation check "
                 "(a 'far off' verdict: try another candidate), then apply_alignment. Do not change the annotation. Then "
                 "tell me in three lines what you chose and why, and whether the deviation check advises the local "
                 "registration.")


ALIGN_AGAIN = ("Align the cells of sample {sample} to its image again (I clicked 'Align again' and chose the agent): the "
               "image is already placed, but its cells sit far off their nuclei over much of the tissue. "
               "alignment_status, search_alignment, compare the best candidates on their figures (show_alignment), "
               "refine_alignment the right one, check the close-ups, the numbers and its deviation check (a 'far off' "
               "verdict: try another candidate), then apply_alignment. If no candidate is better than the current "
               "placement, do not apply one and tell me so (the section may be distorted or folded: the local "
               "registration, or a registration file). Do not change the annotation. Then tell me in three lines what "
               "you chose and why, and whether the deviation check advises the local registration.")


ALIGN_MANY = ("Align the cells of these samples to their images, one after the other (I chose them in 'Align with Agent'; "
              "they have no registration file): {samples}. For each: alignment_status, search_alignment, compare the "
              "best candidates on their figures (show_alignment), refine_alignment the right one, check the close-ups, "
              "the numbers and its deviation check (a 'far off' verdict: try another candidate), then apply_alignment, "
              "before going on to the next. Do not change any annotation. When all are done, tell me in one or two lines "
              "per sample what you chose and why, which (if any) need my look, and which the deviation check advises "
              "the local registration for.")


async def api_claude_align(req: Request):
    """Ask the agent to align the cells of one sample ({sample}) or of several ({samples}: one after the other) to
    their images; {again: true}: one sample whose image is already placed (Align again)."""
    b = await req.json()
    many = [x for x in (b.get("samples") or []) if isinstance(x, str)]
    sample = many[0] if many else b["sample"]
    for x in (many or [sample]):  # (each sample: another agent may still be aligning it; all checked, then noted)
        busy = _agent_busy(b, f"align:{x}", "", _align_running(x), start=False)
        if busy is not None:
            return busy
    for x in (many or [sample]):
        claudelink.task_start(f"align:{x}", _chosen_agent(b), f"aligning {_sample_label(x)} to its image (Align with Agent)")
    text = (ALIGN_MANY.format(samples=", ".join(many)) if len(many) > 1
            else (ALIGN_AGAIN if b.get("again") else ALIGN_REQUEST).format(sample=sample))
    if not desktop_mode():
        return _json({"message": text})
    return _json({"claude_code": claudelink.open_claude_code(sample, b.get("session"), text, send_if_open=True)})


def _forget_all_data():
    """Every sample's data the app keeps between requests, dropped (Remove all), and the memory given back."""
    from . import qcfilter, trajectory, model
    qcfilter._data.clear(); qcfilter._light.clear()
    trajectory._CACHE.clear()
    regcheck._moved.clear(); regcheck._checked.clear()
    for p in list(render._slides):
        s = render._slides.pop(p, None)
        if hasattr(s, "close"):
            s.close()
    model._ref = None
    for k in [k for k, j in JOBS.items() if j.get("done")]:  # finished runs' records (their results, if any, too)
        JOBS.pop(k, None)
    osutil.release_memory()


def api_samples_clear(req):
    """Desktop app: delete every sample with all its annotations and chats for good, to import from scratch (and the
    *_all_samples folders an earlier version of this button left in the trash), and the projects with their joint
    results (a project kept would take the next import of the same folder into its old list of slices); marker lists
    are kept."""
    if not desktop_mode():
        return _json({"error": "only in the desktop app"}, 403)
    if any(not j["done"] for j in JOBS.values()):
        return _json({"error": "an import, annotation or niche run is still running; wait until it finishes"}, 409)
    samples = [d for d in sorted(config.SAMPLES.iterdir()) if d.is_dir()] if config.SAMPLES.exists() else []
    sess = [d for d in sorted(config.SESSIONS.iterdir()) if (d / "session.json").exists()] if config.SESSIONS.exists() else []
    old = sorted(config.TRASH.glob("*_all_samples")) if config.TRASH.exists() else []
    projs = sorted(projects.PROJECTS.iterdir()) if projects.PROJECTS.exists() else []
    if not samples and not sess and not old and not projs:
        return _json({"deleted_samples": 0, "deleted_sessions": 0})
    closed = []
    if os.environ.get("STAGENT_REMOTE") != "1":  # the Claude Code this app opened (on this computer) ends with them
        try:  # (on a server the app reaches over SSH, the app on the user's computer closes it)
            closed = claudelink.close_claude_code()
        except Exception as e:
            print(f"could not close Claude Code: {e}")
    n_chats = _trash_sessions(sess, None)
    for d in samples + old:
        render.forget(d)  # images open in the viewer (Windows cannot delete an open file)
        shutil.rmtree(d)
    for d in projs:  # project files and their joint results (embedding, niches of all slices)
        shutil.rmtree(d) if d.is_dir() else d.unlink()
    for cache in (_views, _tiles, _overlays, _colors, _cell_tables, _lr_cache, _gene_cache, _gene_tops, ANALYSES, FIGURES):
        cache.clear()
    review_app._sessions.clear()
    mcp_server._active.pop("session", None)
    _forget_all_data()
    return _json({"deleted_samples": len(samples), "deleted_sessions": len(sess), "deleted_conversations": n_chats,
                  "claude_closed": len(closed)})


async def api_undo(req):
    s = review_app._session(req.path_params["sid"])
    try:
        v = s.undo()
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return _json({"new_version": v, "message": s.state(v)["message"]})


async def api_export(req):
    return _json({"folder": review_app._session(req.path_params["sid"]).export()})


def api_export_csv(req):
    """Download the per-cell table of a version (default: latest); a copy is written to the session's exports."""
    s = review_app._session(req.path_params["sid"])
    v = int(req.query_params["version"]) if req.query_params.get("version") else s.versions()[-1]
    folder = Path(s.export(v))
    name = f"{projects.file_stem(s.sample_id)}_v{v}_cells.csv"
    return FileResponse(folder / "cells.csv", media_type="text/csv", filename=name)


def api_registration_csv(req):
    """The registration in use (file, Claude's alignment or a correction) as an a11..ty CSV."""
    from . import notebook
    sample = req.path_params["sample"]
    return Response(notebook.registration_csv(sample), media_type="text/csv",
                    headers={"Content-Disposition": attachment(f"{projects.file_stem(sample)}_registration.csv")})


def api_positions_csv(req):
    """Every cell's place on the image (local corrections and moved pieces included) as a CSV."""
    from . import notebook
    sample = req.path_params["sample"]
    return Response(notebook.positions_csv(sample), media_type="text/csv",
                    headers={"Content-Disposition": attachment(f"{projects.file_stem(sample)}_cell_positions.csv")})


def _regions_geojson(s, v):
    """(text, info) of the outlines of version v as GeoJSON in the image's full-resolution pixels."""
    from . import regions as regmod
    v_ = view(s.sample_id)
    return regmod.to_geojson(s.state(v)["regions"], s.region_colors(), (v_.W, v_.H) if v_.W else None)


def api_trajectory_last(req):
    """The annotation's last trajectory of each method ({method: its title and run})."""
    from . import trajectory
    s = review_app._session(req.path_params["sid"])
    return _json({"trajectories": trajectory.all_last(s)})


def api_regions_geojson(req):
    """Download the region outlines of a version (default: latest) as GeoJSON (QuPath reads it too)."""
    s = review_app._session(req.path_params["sid"])
    v = int(req.query_params["version"]) if req.query_params.get("version") else s.versions()[-1]
    try:
        text, _ = _regions_geojson(s, v)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return Response(text.encode("utf-8"), media_type="application/geo+json",
                    headers={"Content-Disposition": attachment(f"{projects.file_stem(s.sample_id)}_v{v}_regions.geojson")})


def api_projects_joint_runs(req):
    """The projects and the times their slices were annotated together (each joint run with the annotation of each
    slice it made), for choosing what the notebook of all slices holds: [{project_id, name, samples, runs: [{run,
    label, sessions: {sample: session}, complete}]}], the latest run first."""
    out = []
    for p in projects.list_projects():
        runs = {}
        for smp in p["samples"]:
            for d in _sample_sessions(smp):
                try:
                    j = (json.load(open(d / "session.json")).get("scheme") or {}).get("joint") or {}
                except (OSError, ValueError):
                    continue
                if j.get("project") == p["project_id"] and j.get("run"):
                    runs.setdefault(j["run"], {})[smp] = d.name
        rows = []
        for run, sess in sorted(runs.items(), reverse=True):
            label = re.sub(r"^(\d{4})(\d{2})(\d{2})-(\d{2})(\d{2})\d*$", r"\1-\2-\3 \4:\5", run)
            rows.append({"run": run, "label": label, "sessions": sess, "complete": set(sess) >= set(p["samples"])})
        out.append({"project_id": p["project_id"], "name": p.get("name") or p["project_id"], "samples": p["samples"], "runs": rows})
    return _json({"projects": out})


async def api_project_notebook(req):
    """Download the notebook of a whole project annotated jointly (sessions: the annotation of each slice, as JSON)."""
    from . import notebook
    pid = req.path_params["pid"]
    try:
        sess = json.loads(req.query_params.get("sessions") or "null")
        path = await asyncio.to_thread(notebook.build_project, pid, sess)
    except ValueError as e:
        return _json({"error": str(e)}, 400)
    return FileResponse(path, media_type="application/x-ipynb+json", filename=f"{pid}_all_slices_analysis.ipynb")


def api_export_notebook(req):
    """Download the analysis notebook of a version (default: latest)."""
    from . import notebook
    s = review_app._session(req.path_params["sid"])
    v = int(req.query_params["version"]) if req.query_params.get("version") else s.versions()[-1]
    return FileResponse(notebook.build(s, v), media_type="application/x-ipynb+json",
                        filename=f"{projects.file_stem(s.sample_id)}_v{v}_analysis.ipynb")


def api_export_guide(req):
    """Download the reproduction guide for agents of a version (default: latest) as a zip; ?notebook=0 leaves the
    notebook out."""
    from . import reproguide
    s = review_app._session(req.path_params["sid"])
    v = int(req.query_params["version"]) if req.query_params.get("version") else s.versions()[-1]
    path = reproguide.build(s, v, req.query_params.get("notebook", "1") != "0")
    from starlette.background import BackgroundTask
    return FileResponse(path, media_type="application/zip", filename=reproguide.zip_name(s, v),
                        background=BackgroundTask(lambda: Path(path).unlink(missing_ok=True)))  # (sent: not kept)


def reply_language(text):
    """The language to answer in, decided here instead of by the model: with an empty history the model sometimes
    picked a third language (German) for an English message."""
    if re.search(r"[\u4e00-\u9fff]", text or ""):
        return "Chinese (Simplified)"
    latin = len(re.findall(r"[A-Za-z]", text or ""))
    return "English" if latin >= 0.5 * max(1, len(re.sub(r"\s", "", text or ""))) else None


def language_line(text):
    lang = reply_language(text)
    return f" Reply in {lang}." if lang else " Reply in the language of the user's message."


# ---------------- marker lists ----------------
LIBRARY = config.USER_MARKERS  # marker lists the user imported or saved (there is no built-in default)


def api_panel(req):
    return _json({"genes": panel_genes(req.query_params.get("sample") or None)})


async def api_markers_check(req: Request):
    b = await req.json()
    p = markers.parse(b.get("text", ""), panel_genes(b.get("sample") or None), filtered_genes(b.get("sample") or None))
    return _json({k: p[k] for k in ("ok", "errors", "warnings", "n_types", "depth", "genes", "canonical")})


def api_markers_organs(req):
    from . import organs
    return _json({"organs": organs.organs()})


async def api_markers_organ_draft(req: Request):
    """The built-in list of an organ pruned to the sample's panel: {organ, sample}; "text" is the list in the editor's
    indented format (Name: GENE+ GENE-), as every other list is shown."""
    from . import organs
    b = await req.json()
    try:
        d = organs.draft(b["organ"], panel_genes(b.get("sample") or None))
        return _json(d | {"text": markers.csv_to_text(d["csv"])})
    except (ValueError, KeyError) as e:
        return _json({"error": str(e).strip("'")}, 400)


ORGAN_REQUEST = ("Draft a marker list for {label} for sample {sample} (I chose this organ in Markers…). Start from "
                 "organ_marker_draft(organ='{organ}', sample_id='{sample}'): the built-in list pruned to the panel, with "
                 "the types it had to leave out. {extra}Then add the cell types specific to this tissue that the panel "
                 "can resolve and the draft lacks, and remove types the panel cannot separate (get_panel_genes). Use the "
                 "built-in markers where they fit; for other types search the literature online for their markers when "
                 "you are not sure. Validate with check_marker_list, save the list with save_marker_list(name="
                 "'{name}', sample_id='{sample}'), and tell me in three lines what you changed; I load it in Markers… "
                 "(load a list…).")


REVISE_REQUEST = ("Refine the marker list I have in Markers… for sample {sample}: read it with "
                  "editor_marker_list(sample_id='{sample}'). {organ_line}It is my list: keep its cell types, names and "
                  "structure unless something is wrong. Check every marker against the panel (get_panel_genes(genes=[...])): genes "
                  "not in the panel, markers that do not tell a type from its siblings, types the panel cannot "
                  "separate, missing negative markers; add cell types of this tissue the panel can resolve that the "
                  "list lacks. {builtin}For markers you are not sure of, search the literature online. Validate with "
                  "check_marker_list, save the result with save_marker_list(name='{name}', sample_id='{sample}'), and "
                  "tell me in a few lines what you changed and why; I load it in Markers… (load a list…).")


def editor_list_path(sample):
    """Where the list in the Markers… editor is put for the agent (editor_marker_list); not in the library."""
    import re
    return config.USER_MARKERS / ".editor" / (re.sub(r"[^A-Za-z0-9_.-]+", "_", sample).strip("_") + ".txt")


async def api_claude_markers(req: Request):
    """Ask the agent for the marker list of a sample: with "text" (the list in the Markers… editor) it refines that
    list (the organ, optional, as context); without, it drafts the organ's list from the built-in one."""
    from . import organs
    b = await req.json()
    sample, organ = b.get("sample") or "", (b.get("organ") or "").strip()
    text = (b.get("text") or "").strip()
    if text and sample:
        p = editor_list_path(sample)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text + "\n", encoding="utf-8")
        built = {o["organ"]: o["label"] for o in organs.organs()}
        label = built.get(organ, organ) if organ and organ != "other" else ""
        organ_line = (f"The tissue is {label}. " if label else
                      "Infer the tissue from the list's cell types (and tissue_priors if a session is open). ")
        builtin = (f"Compare with the built-in list organ_marker_draft(organ='{organ}', sample_id='{sample}') for "
                   f"types and markers mine lacks. " if organ in built and organ != "other" else "")
        import re
        base = re.sub(r"[^A-Za-z0-9_.-]+", "_", (b.get("name") or "").strip() or f"{sample}_markers").strip("_")
        name = base if base.endswith("_refined") else base[:52].rstrip("_.-") + "_refined"  # the suffix kept whole
        req_text = REVISE_REQUEST.format(sample=sample, organ_line=organ_line, builtin=builtin, name=name)
        if not desktop_mode():  # the server viewer revises the editor's list itself (Markers… > Draft)
            return _json({"message": (f"Tissue: {label}. " if label else "") + "Refine this list (my own): keep its cell "
                          "types, names and structure unless something is wrong; check every marker against the panel "
                          "(get_panel_genes(genes=[...])): genes not in it, markers that do not tell a type from its siblings, types "
                          "the panel cannot separate; add types of this tissue the panel can resolve that it lacks.",
                          "revise": True})
        return _json({"claude_code": claudelink.open_claude_code(sample, None, req_text, send_if_open=True)})
    if not sample or not organ:
        return _json({"error": "choose a sample and an organ, or put a list in the editor"}, 400)
    built = {o["organ"]: o["label"] for o in organs.organs()}
    if organ in built and organ != "other":
        label, key, extra = built[organ], organ, ""
    else:
        label, key = organ, "other"
        extra = (f"There is no built-in list for {organ}: that draft holds only immune and stromal cells; add the "
                 f"organ's own (parenchymal) cell types and their markers from the literature (search online). ")
    text = ORGAN_REQUEST.format(label=label, organ=key, sample=sample, extra=extra,
                                name=f"{organs.safe_name(organ)}_{sample}"[:60])
    if not desktop_mode():  # the server viewer drafts it itself (Markers… > Draft), without web search
        return _json({"message": f"Organ: {label}. Start from organ_marker_draft(organ='{key}', sample_id='{sample}') "
                                 "and complete it for this tissue: add the cell types specific to it that the panel can "
                                 "resolve, and remove those it cannot separate."})
    return _json({"claude_code": claudelink.open_claude_code(sample, None, text, send_if_open=True)})


def _library_files():
    return sorted([f for f in LIBRARY.glob("*") if f.suffix in (".txt", ".csv")]) if LIBRARY.exists() else []


def api_markers_library(req):
    return _json([{"name": f.stem, "where": f.suffix[1:]} for f in _library_files()])


def _as_text(raw):
    """Marker list in the editor's indented text format (CSV files are converted)."""
    return markers.csv_to_text(raw) if markers.is_csv(raw) else raw


def api_markers_get(req):
    name = req.path_params["name"]
    f = next((f for f in _library_files() if f.stem == name), None)
    if f is None:
        return _json({"error": "not found"}, 404)
    return _json({"name": name, "text": _as_text(osutil.read_text(f))})


async def api_markers_delete(req: Request):
    """Remove a saved marker list from the library (into the trash of the data folder)."""
    name = req.path_params["name"]
    files = [f for f in _library_files() if f.stem == name]
    if not files:
        return _json({"error": f"no saved list {name!r}"}, 404)
    config.TRASH.mkdir(parents=True, exist_ok=True)
    for f in files:
        shutil.move(str(f), str(config.TRASH / f"{time.strftime('%Y%m%d-%H%M%S')}_marker_list_{f.name}"))
    return _json({"removed": name})


def _safe_name(name):
    return "".join(ch for ch in name if ch.isalnum() or ch in "-_ .").strip().replace(" ", "_")


async def api_markers_save(req: Request):
    b = await req.json()
    name = _safe_name(b.get("name", ""))
    if not name:
        return _json({"error": "give the list a name"}, 400)
    LIBRARY.mkdir(parents=True, exist_ok=True)
    (LIBRARY / f"{name}.csv").write_text(markers.text_to_csv(b.get("text", "")), encoding="utf-8")
    return _json({"name": name})


async def api_markers_import(req: Request):
    """Import a marker list file (CSV or text) from a path or its content; a copy goes to the library."""
    b = await req.json()
    try:
        if b.get("path"):
            src = Path(b["path"]).expanduser()
            raw, name = osutil.read_text(src), src.stem
        else:
            raw, name = b.get("text", ""), Path(b.get("name") or "imported").stem
        text = _as_text(raw)
    except (OSError, UnicodeDecodeError, ValueError) as e:
        return _json({"error": str(e)}, 400)
    name = _safe_name(name) or "imported"
    LIBRARY.mkdir(parents=True, exist_ok=True)
    (LIBRARY / f"{name}.csv").write_text(markers.text_to_csv(text) if markers.parse(text, None)["tree"] else raw, encoding="utf-8")
    return _json({"name": name, "text": text})


async def api_reference_inspect(req: Request):
    """A single-cell reference h5ad: cells, label columns, gene overlap with the sample's panel."""
    from . import scref
    b = await req.json()
    try:
        return _json(scref.inspect(Path(b["path"]).expanduser(), panel_genes(b.get("sample"))))
    except (OSError, KeyError, ValueError) as e:
        return _json({"error": f"cannot read the reference: {e}"}, 400)


def api_programs(req):
    """The gene programs scored on an annotation ({key: name, genes, ...}) and the built-in ones."""
    from . import programs
    s = review_app._session(req.path_params["sid"])
    return _json({"scored": programs.saved(s), "builtin": {k: v.split() for k, v in programs.BUILTIN.items()}})


async def api_existing_inspect(req: Request):
    """An annotation CSV (by path, or uploaded text kept in <data folder>/annotations/): columns and matches."""
    from . import existing
    from .session import sample_cell_ids
    b = await req.json()
    try:
        if b.get("text") is not None:
            folder = config.HOME / "annotations"
            folder.mkdir(parents=True, exist_ok=True)
            path = folder / (_safe_name(Path(b.get("name") or "annotation.csv").name) or "annotation.csv")
            path.write_text(b["text"], encoding="utf-8")
        else:
            path = Path(b["path"]).expanduser()
        return _json(existing.inspect(path, sample_cell_ids(b["sample"])))
    except (OSError, KeyError, ValueError, UnicodeDecodeError) as e:
        return _json({"error": f"cannot read the annotation: {e}"}, 400)


async def api_markers_to_csv(req: Request):
    b = await req.json()
    return Response(markers.text_to_csv(b.get("text", "")), media_type="text/csv")


async def api_markers_save_file(req: Request):
    """Write the marker list as CSV to a path the user chose (desktop app: Save dialog)."""
    if not desktop_mode():  # writes to a path of the user's choosing: only the desktop app's own Save dialog
        return _json({"error": "only in the desktop app"}, 403)
    b = await req.json()
    try:
        Path(b["path"]).expanduser().write_text(markers.text_to_csv(b.get("text", "")), encoding="utf-8")
    except (OSError, KeyError) as e:
        return _json({"error": str(e)}, 400)
    return _json({"saved": b["path"]})


async def api_sample_export_to(req: Request):
    """Write the sample's registration (kind "registration") or cell positions (kind "positions") to a path the user
    chose (desktop app: Save dialog), also while none of its annotations is open."""
    if not desktop_mode():  # writes to a path of the user's choosing: only the desktop app's own Save dialog
        return _json({"error": "only in the desktop app"}, 403)
    sample = req.path_params["sample"]
    if sample in ("", ".", "..") or "/" in sample or "\\" in sample or not (config.SAMPLES / sample / "meta.json").exists():
        return _json({"error": f"no sample {sample}"}, 404)
    b = await req.json()
    try:
        from . import notebook
        text = {"registration": notebook.registration_csv, "positions": notebook.positions_csv}[b.get("kind")](sample)
        Path(b["path"]).expanduser().write_text(text, encoding="utf-8")
    except (OSError, KeyError, ValueError) as e:
        return _json({"error": str(e)}, 400)
    return _json({"saved": b["path"]})


async def api_export_to(req: Request):
    """Write the per-cell CSV (kind "csv") or the analysis notebook (kind "notebook") of a version to a path the user
    chose (desktop app: Save dialog)."""
    if not desktop_mode():  # writes to a path of the user's choosing: only the desktop app's own Save dialog
        return _json({"error": "only in the desktop app"}, 403)
    s = review_app._session(req.path_params["sid"])
    b = await req.json()
    v = int(b.get("version") or s.versions()[-1])
    try:
        from . import notebook
        if b.get("kind") == "registration":
            Path(b["path"]).expanduser().write_text(notebook.registration_csv(s.sample_id), encoding="utf-8")
        elif b.get("kind") == "positions":
            Path(b["path"]).expanduser().write_text(notebook.positions_csv(s.sample_id), encoding="utf-8")
        elif b.get("kind") == "regions":
            Path(b["path"]).expanduser().write_text(_regions_geojson(s, v)[0], encoding="utf-8")
        elif b.get("kind") == "guide":  # the reproduction guide for agents (a zip)
            from . import reproguide
            zp = await asyncio.to_thread(reproguide.build, s, v, bool(b.get("notebook", True)))
            try:
                shutil.copy(zp, Path(b["path"]).expanduser())
            finally:
                Path(zp).unlink(missing_ok=True)  # (copied where the user chose: not kept twice)
        elif b.get("kind") == "project_notebook":  # all slices of a project (default the sample's), annotated together
            pid = str(b.get("project") or "") or projects.project_of(s.sample_id)
            if not pid:
                raise ValueError("this sample is not part of a project")
            projects.load(pid)  # (a project that exists)
            shutil.copy(await asyncio.to_thread(notebook.build_project, pid, b.get("sessions")), Path(b["path"]).expanduser())
        else:
            src = notebook.build(s, v) if b.get("kind") == "notebook" else Path(s.export(v)) / "cells.csv"
            shutil.copy(src, Path(b["path"]).expanduser())
    except (OSError, KeyError, ValueError) as e:
        return _json({"error": str(e)}, 400)
    except Exception as e:  # shown in the export dialog instead of "Internal Server Error"
        import traceback
        traceback.print_exc()  # into the viewer's log
        return _json({"error": f"{type(e).__name__}: {e}"}, 500)
    return _json({"saved": b["path"]})


DRAFT_PROMPT = """You draft a hierarchical marker gene list for cell typing of an imaging-based spatial
transcriptomics sample (fixed gene panel). Use ONLY genes from the panel: get_panel_genes lists it (on a large
panel check your genes with get_panel_genes(genes=[...]) instead).
Format, one type per line, children indented by two spaces under their parent (any depth):
  Name: GENE+ GENE- A|B|C+
GENE+ = expressed, GENE- = not expressed (use these to separate siblings), A|B|C+ = any one of these genes
(useful for lineage level). Markers on one line are averaged, so give 2-4 specific markers per type.
Only include types the panel can resolve. Names must be unique. Cell types are the most specific entries: a type
with subtypes is only a group, and every one of its cells will get one of its subtypes, so the subtypes must cover
all of its cells (add a catch-all subtype, e.g. "Effector/memory CD4 T cells", where needed). Validate with check_marker_list and fix
every error before answering. End your answer with the final list in a fenced block that starts with
```markers and ends with ```. Before the block, write at most three short sentences on the main choices and
any types the panel cannot resolve, in the language named in the request (type names stay as in the list)."""


async def api_markers_draft(req: Request):
    if desktop_mode():
        return _json({"error": f"ask the agent ({claudelink.agent_name()}) to draft the list"}, 400)
    b = await req.json()
    instr = (b.get("instructions") or "").strip() or "Draft a complete list for this tissue."
    current = (b.get("current") or "").strip()
    prompt = f"Tissue / context: {b.get('context') or 'see the request'}.{language_line(b.get('instructions'))}\nRequest: {instr}"
    if current:
        prompt += f"\nStart from this existing list and revise it:\n```\n{current}\n```"
    args = _agent_args(prompt, DRAFT_PROMPT, allowed=["get_panel_genes", "check_marker_list", "organ_marker_draft"])

    async def stream():
        texts, err = [], ""
        async for ev in _agent_events(args):
            if ev["kind"] == "text":
                texts.append(ev["text"])
            elif ev["kind"] == "tool":
                yield json.dumps(ev) + "\n"
            elif ev["kind"] == "end":
                err = ev["stderr"]
        full = "\n".join(texts)
        block = full.split("```markers", 1)
        if len(block) == 2:
            yield json.dumps({"kind": "text", "text": block[0].strip()}) + "\n"
            yield json.dumps({"kind": "markers", "text": block[1].split("```", 1)[0].strip("\n")}) + "\n"
        else:
            yield json.dumps({"kind": "error", "text": full[-800:] or err[-600:] or "no marker list returned"}) + "\n"
        yield json.dumps({"kind": "done"}) + "\n"
    return StreamingResponse(stream(), media_type="application/x-ndjson")


# ---------------- the agent's command line, for the chat box and the marker list draft (server viewer) ----------------
def _agent_args(prompt, system, allowed=None, blocked=None, resume=None, new_id=None):
    """The command line of the agent chosen on this computer (claudelink.agent), connected to this app's MCP server
    over HTTP, with no tools but stagent's: Claude Code in print mode (allowed: the only stagent tools; blocked: tools
    left out; resume / new_id: its conversation), or Codex's exec (its conversation resumed by its thread id)."""
    if claudelink.agent() == "codex":
        tv = claudelink.toml_value
        url = json.loads(CHAT_MCP.read_text(encoding="utf-8"))["mcpServers"]["stagent"]["url"]
        args = [*claudelink.direct_command(claudelink.agent_path() or "codex"), "exec", "--json", "--skip-git-repo-check",
                "-c", "features.shell_tool=false",  # (no shell: only stagent's tools, as Claude Code's --tools "" leaves it)
                "-c", "approval_policy='never'", "-c", "sandbox_mode='read-only'",
                "-c", f"mcp_servers.stagent.url={tv(url)}",
                "-c", "mcp_servers.stagent.default_tools_approval_mode='approve'",
                "-c", f"mcp_servers.stagent.tool_timeout_sec={claudelink.CODEX_TOOL_TIMEOUT_S}",
                "-c", f"developer_instructions={tv(system)}"]
        if allowed:
            args += ["-c", f"mcp_servers.stagent.enabled_tools={tv(list(allowed))}"]
        if blocked:
            args += ["-c", f"mcp_servers.stagent.disabled_tools={tv(list(blocked))}"]
        return args + (["resume", resume] if resume else []) + [prompt]
    args = [*claudelink.direct_command(claudelink.claude_code_path() or "claude"), "-p", prompt, "--output-format", "stream-json", "--verbose",
            "--tools", "", "--mcp-config", str(CHAT_MCP), "--strict-mcp-config",
            "--allowedTools", " ".join(f"mcp__stagent__{t}" for t in allowed) if allowed else "mcp__stagent"]
    if blocked:
        args += ["--disallowedTools", " ".join(f"mcp__stagent__{t}" for t in blocked)]
    args += ["--append-system-prompt", system] + claudelink.model_args()  # the model chosen in the app (its default if none)
    if resume:
        args += ["--resume", resume]
    elif new_id:
        args += ["--session-id", new_id]
    return args


def _agent_env():
    """The environment of the chat box's agent: Windows' fresh PATH (an agent installed since the app started), the
    process's PATH elsewhere; none set when there is none."""
    p = osutil.fresh_path()
    return dict(os.environ, **({"PATH": p} if p else {}))


_AGENT_PROCS: dict = {}  # annotation id -> the chat box's agent processes running for it (Cancel ends them)


async def _agent_events(args, key=None):
    """Run the agent's command line and turn its JSON lines into {"kind": "text" | "tool" | "error" | "thread", ...},
    then {"kind": "end", "returncode", "stderr"} (Claude Code's stream-json or Codex's exec --json). key: the
    annotation it works for (kept in _AGENT_PROCS while it runs)."""
    proc = await asyncio.create_subprocess_exec(*args, cwd=str(config.ROOT), stdin=asyncio.subprocess.DEVNULL,
                                                stdout=asyncio.subprocess.PIPE, stderr=asyncio.subprocess.PIPE,
                                                limit=2 ** 24, env=claudelink.with_npm_env(_agent_env(), args[0]))
    if key:
        _AGENT_PROCS.setdefault(key, set()).add(proc)
    try:
        async for ev in _agent_lines(proc):
            yield ev
    finally:
        if key:
            _AGENT_PROCS.get(key, set()).discard(proc)
        if proc.returncode is None:  # (the page went away mid-answer: the run ends with it, as Cancel would end it)
            try:
                proc.terminate()
            except ProcessLookupError:
                pass


async def _agent_lines(proc):
    err_task = asyncio.ensure_future(proc.stderr.read())  # (read alongside: a full stderr pipe would stall the agent)
    async for line in proc.stdout:
        try:
            e = json.loads(line)
        except json.JSONDecodeError:
            continue
        t, it = e.get("type"), e.get("item") or {}
        if t == "assistant":  # Claude Code
            for c in e["message"].get("content", []):
                if c.get("type") == "text" and c["text"].strip():
                    yield {"kind": "text", "text": c["text"]}
                elif c.get("type") == "tool_use":
                    yield {"kind": "tool", "name": c["name"].split("__")[-1]}
        elif t == "result" and e.get("is_error"):
            yield {"kind": "error", "text": str(e.get("result"))}
        elif t == "thread.started":  # Codex
            yield {"kind": "thread", "id": e.get("thread_id")}
        elif t == "item.started" and it.get("type") == "mcp_tool_call":
            yield {"kind": "tool", "name": str(it.get("tool") or "")}
        elif t == "item.completed" and it.get("type") == "agent_message" and str(it.get("text") or "").strip():
            yield {"kind": "text", "text": it["text"]}
        elif t in ("turn.failed", "error"):
            yield {"kind": "error", "text": str((e.get("error") or {}).get("message") or e.get("message") or e)}
    raw = await err_task
    try:
        err = raw.decode("utf-8")
    except UnicodeDecodeError:  # (cmd.exe and Windows tools write the system's code page, e.g. cp936)
        import locale
        err = raw.decode(locale.getpreferredencoding(False) or "utf-8", errors="replace")
    await proc.wait()
    yield {"kind": "end", "returncode": proc.returncode, "stderr": err}


# ---------------- chat bridge to the agent ----------------
SYSTEM_PROMPT = """You are the annotation assistant inside the stagent web viewer.
The user looks at their sample on the H&E with cells colored by type and types into a chat box.
The active session is {sid} (sample {sample}). It is already loaded: never call start_session,
resume_session or list_sessions. Use only the stagent tools.

Reply in the language the context line names (it is detected from the user's message), briefly (2-6
sentences, no tables unless asked); keep cell type and region names as they are. Do not announce what you are
about to do or narrate tool calls; act, then report the outcome. The map refreshes by itself
after every change; do not describe figures you have not seen.

Two kinds of input:
1. A general prior ("epithelial cells are only in the mucosa", "Tfh cells sit next to B cells"): map it to a
   constraint (kind region / depth / neighborhood; names from get_vocabulary), call preview_constraint, tell the
   user in one or two sentences how you understood it and how many labels would change, and ask for a go-ahead.
   Only after the user agrees, call add_constraint with the same arguments and text = the user's words.
2. A correction of cell labels in a region ("the smooth muscle in mucosa_2 is muscularis mucosae", "the cells
   in region X are goblet cells"): apply it directly with label_cells(region=..., cell_type=..., only_types=...
   when only some cells of the region are meant); the instruction itself is the go-ahead. Regions are drawn and
   named by the user with "Draw region" on the map. If the user asks you to draw one, compute the outline
   (preview_compartment, or tiles) and offer it with propose_region: the user accepts it in the review window. After label_cells, report how many cells you
   labeled and how many other cells changed because the model was updated. If the cells differ mainly by location
   (e.g. muscularis mucosae vs muscularis propria smooth muscle), suggest a region or depth prior as well.
Region priors only act on cells inside drawn regions; cells in no region are never penalized. When the user adds
an "only in X" prior, mention which other regions exist so they know where it takes effect.
If the user asks to undo, use revert to the previous version or remove_correction.
Marker step: list_clusters shows the clusters with their marker scores, assignment and Leiden resolution, and
the resolution chosen at each level (it is picked automatically). label_cluster labels a whole cluster when the
user names one ("root/c27 is neurons"). When a cluster is mixed (unassigned with close scores, or the user says it
contains two kinds of cells), when the user wants a type split further, or when the user keeps correcting cells
of one cluster, suggest a local re-clustering: call preview_recluster (target = that cluster id or type;
resolution "auto" or higher for finer; marker_edits to sharpen existing subtypes' markers), report how many marker
labels would change and the new clusters, and on a go-ahead call recluster. Report changes inside and outside the
re-clustered cells separately. Adding or removing cell types needs a revised marker list: the user edits it in
"Markers..." and clicks Annotate with "keep regions, priors and corrections" checked.
Reviewing the annotation (the user asks whether it makes sense): use
your knowledge of tissue biology, marker genes and histology. Check (1) markers with review_markers: do each type's
top genes fit its label, are listed markers weak or unspecific here with a better panel gene available, do
Unassigned cells or unassigned clusters express a type missing from the list, is the composition plausible for the
tissue; (2) space with show_tissue_overview, check_plausibility and show_area: identify the compartments on the H&E
and areas where the annotation contradicts them (vascular smooth muscle, muscularis mucosae, deep crypts or
fistulas in IBD are real). Reply with a short prioritized list of suggestions, each with its evidence and action.
Make them actionable in the viewer: propose_marker_list for a revised marker list (the user opens it from the
Review panel in "Markers..." and annotates again keeping regions and priors), suggest_areas for areas (drawn on the
map; the user adopts them as regions), preview_recluster for a mixed cluster. Once a suggested region exists, apply
its action after a go-ahead: usually an exclude prior on it (preview_constraint, then add_constraint), or
label_cells(region=..., only_types=...) when the user names the target type. Change nothing without agreement.
When asked to check the review candidates (after Review annotation): look at every candidate area on the H&E with
show_area and judge every marker check, then record each verdict with record_review (keep only real problems; cells at
the edge of a sheet, next to mislabeled neighbors or where few cells were segmented are false alarms). Do not change
the annotation while checking.
When asked to review one part of the analysis (annotation, organization, embedding, niches, compare, signaling):
gather its evidence, draft a few items with draft_advice(scope=...), check every draft as a skeptical reviewer and
record check_advice (keep only what holds up, with the evidence). When asked for a report: annotation_facts plus
the review results, saved with write_report.
If a request cannot be expressed with the tools, say so plainly."""

BLOCKED = ["start_session", "resume_session", "list_sessions", "list_samples", "set_region_source"]


async def api_chat(req: Request):
    sid = req.path_params["sid"]
    s = review_app._session(sid)
    b = await req.json()
    msg = (b.get("message") or "").strip()
    if not msg:
        return _json({"error": "empty message"}, 400)
    mcp_server._active["session"] = s
    ctx = [f"[viewer context] session {sid}, current version v{s.versions()[-1]}."]
    reg = s.regions_info()
    if reg["regions"]:
        ctx.append("Regions drawn by the user: " + ", ".join(f"{r['name']} ({r['n_cells']} cells)" for r in reg["regions"])
                   + f"; {reg['n_unknown']} cells are in no region.")
    else:
        ctx.append("The user has not drawn any region yet.")
    prompt = " ".join(ctx) + language_line(msg) + "\n\nUser: " + msg
    meta_p = s.dir / "chat_meta.json"
    meta = json.load(open(meta_p)) if meta_p.exists() else {}
    system = SYSTEM_PROMPT.format(sid=sid, sample=s.sample_id)
    codex = claudelink.agent() == "codex"
    if codex:  # (its thread id comes with its first answer)
        args = _agent_args(prompt, system, blocked=BLOCKED, resume=meta.get("codex_session"))
    else:
        new = None
        if not meta.get("claude_session"):
            meta["claude_session"] = new = str(uuid.uuid4())
            dump_json(meta, meta_p)
        args = _agent_args(prompt, system, blocked=BLOCKED, resume=None if new else meta["claude_session"], new_id=new)
    s._append("chat.jsonl", {"role": "user", "text": msg, "version": s.versions()[-1]})

    async def stream():
        texts, end = [], {}
        async for ev in _agent_events(args, key=sid):
            if ev["kind"] == "thread":
                if codex and ev.get("id") and meta.get("codex_session") != ev["id"]:
                    meta["codex_session"] = ev["id"]
                    dump_json(meta, meta_p)
            elif ev["kind"] == "end":
                end = ev
            else:
                if ev["kind"] == "text":
                    texts.append(ev["text"])
                yield json.dumps(ev) + "\n"
        if end.get("returncode") and not texts:
            yield json.dumps({"kind": "error", "text": end.get("stderr", "")[-800:] or
                              f"{claudelink.agent()} exited with {end.get('returncode')}"}) + "\n"
        s._append("chat.jsonl", {"role": "assistant", "text": "\n\n".join(texts), "version": s.versions()[-1]})
        yield json.dumps({"kind": "done", "version": s.versions()[-1]}) + "\n"
    return StreamingResponse(stream(), media_type="application/x-ndjson")


def api_chat_log(req):
    if not (config.SESSIONS / req.path_params["sid"] / "session.json").exists():
        return _json([])  # an annotation that was just removed
    p = review_app._session(req.path_params["sid"]).dir / "chat.jsonl"
    return _json([json.loads(l) for l in open(p)] if p.exists() else [])


def build_app(port):
    claudelink.write_viewer_state(port=port, pid=os.getpid(), mode="desktop" if desktop_mode() else "web")
    CHAT_MCP.write_text(json.dumps({"mcpServers": {"stagent": {"type": "http", "url": f"http://127.0.0.1:{port}/mcp"}}}), encoding="utf-8")
    mcp_http = mcp_server.mcp.streamable_http_app()

    @contextlib.asynccontextmanager
    async def lifespan(app):
        from . import cachemgr
        cachemgr.start()  # the caches stay under their limit while the app runs
        try:
            _drop_unfinished()
        except Exception as e:
            print(f"unfinished annotations: {e}", flush=True)
        threading.Thread(target=_idle_release, daemon=True, name="idle-release").start()
        if not os.environ.get("STAGENT_NO_PREWARM"):  # pynndescent compiled ahead, a few seconds after the start
            def prewarm():
                time.sleep(5)
                markers.prewarm_approx()
            threading.Thread(target=prewarm, daemon=True, name="prewarm-approx").start()
        if not os.environ.get("STAGENT_NO_QC_BACKFILL"):  # the filter dialog's numbers of samples imported before 0.2.59
            def qc_backfill():
                from . import qcfilter
                time.sleep(20)  # (after the start's own work)
                qcfilter.backfill(busy=lambda: any(not j.get("done") for j in list(JOBS.values())), pause=time.sleep)
            threading.Thread(target=qc_backfill, daemon=True, name="qc-backfill").start()
        async with mcp_server.mcp.session_manager.run():
            yield

    routes = [
        Route("/", index), Route("/review", review_page),
        Mount("/static", StaticFiles(directory=STATIC)),
        Route("/api/samples", api_samples),
        Route("/api/projects", api_projects),
        Route("/api/save_text", api_save_text, methods=["POST"]),
        Route("/api/project/{pid}/annotate", api_project_annotate, methods=["POST"]),
        Route("/api/project/{pid}/embed", api_project_embed, methods=["POST"]),
        Route("/api/project/{pid}/niches", api_project_niches, methods=["POST"]),
        Route("/api/analysis/options", api_analysis_options, methods=["POST"]),
        Route("/api/analysis/run", api_analysis_run, methods=["POST"]),
        Route("/api/coloc/run", api_coloc_run, methods=["POST"]),
        Route("/api/analysis/dots", api_analysis_dots, methods=["POST"]),
        Route("/api/analysis/{key}.csv", api_analysis_csv),
        Route("/api/communication/{key}/bubble", api_communication_bubble),
        Route("/api/figure/pdf", api_figure_pdf, methods=["POST"]),
        Route("/api/figure/{key}.pdf", api_figure_get),
        Route("/api/claude/analysis", api_claude_analysis, methods=["POST"]),
        Route("/api/communication/run", api_communication_run, methods=["POST"]),
        Route("/api/trajectory/run", api_trajectory_run, methods=["POST"]),
        Route("/api/config", api_config),
        Route("/api/viewer/state", api_viewer_state, methods=["POST"]),
        Route("/api/viewer/request", api_viewer_request),
        Route("/api/agent/activity", api_agent_activity),
        Route("/api/claude/status", api_claude_status),
        Route("/api/claude/code", api_claude_code, methods=["POST"]),
        Route("/api/claude/review", api_claude_review, methods=["POST"]),
        Route("/api/claude/report", api_claude_report, methods=["POST"]),
        Route("/api/claude/niches", api_claude_niches, methods=["POST"]),
        Route("/api/s/{sid}/niches", api_niches),
        Route("/api/s/{sid}/embedding/run", api_embedding_run, methods=["POST"]),
        Route("/api/sample/{sample}/embedding", api_embedding),
        Route("/api/sample/{sample}/embedding.bin", api_embedding_bin),
        Route("/api/s/{sid}/niches/run", api_niches_run, methods=["POST"]),
        Route("/api/s/{sid}/advice", api_advice),
        Route("/api/s/{sid}/advice/act", api_advice_act, methods=["POST"]),
        Route("/api/s/{sid}/advice/status", api_advice_status, methods=["POST"]),
        Route("/api/s/{sid}/refine", api_refine),
        Route("/api/s/{sid}/refine/start", api_refine_start, methods=["POST"]),
        Route("/api/s/{sid}/refine/ask", api_refine_ask, methods=["POST"]),
        Route("/api/s/{sid}/refine/message", api_refine_message, methods=["POST"]),
        Route("/api/s/{sid}/refine/decide", api_refine_decide, methods=["POST"]),
        Route("/api/s/{sid}/refine/cancel", api_refine_cancel, methods=["POST"]),
        Route("/api/s/{sid}/refine/finding", api_refine_finding, methods=["POST"]),
        Route("/api/s/{sid}/refine/finding_fig", api_refine_finding_fig),
        Route("/api/sample/{sample}/priors/accept", api_sample_priors_accept, methods=["POST"]),
        Route("/api/s/{sid}/report", api_report),
        Route("/api/s/{sid}/report.md", api_report_md),
        Route("/api/s/{sid}/report/save", api_report_save, methods=["POST"]),
        Route("/api/import/inspect", api_import_inspect, methods=["POST"]),
        Route("/api/fs/list", api_fs_list),
        Route("/api/import", api_import, methods=["POST"]),
        Route("/api/sample/{sample}/he_info", api_he_info),
        Route("/api/sample/{sample}/he/{level:int}/{xy}", he_tile),
        Route("/api/annotate", api_annotate, methods=["POST"]),
        Route("/api/estimate", api_estimate, methods=["POST"]),
        Route("/api/memory", api_memory, methods=["POST"]),
        Route("/api/job/{sid}", api_job),
        Route("/api/sample/{sample}/running", api_sample_running),
        Route("/api/job/{sid}/stop", api_job_stop, methods=["POST"]),
        Route("/api/data_folder", api_data_folder, methods=["POST"]),
        Route("/api/open_folder", api_open_folder, methods=["POST"]),
        Route("/api/s/{sid}/legend", api_legend),
        Route("/api/s/{sid}/overlay/{version:int}/{mode}/{level:int}/{xy}", overlay_tile),
        Route("/api/sample/{sample}/cells.bin", api_cells_bin),
        Route("/api/s/{sid}/colors.bin", api_colors_bin),
        Route("/api/s/{sid}/cell_at", api_cell_at),
        Route("/api/s/{sid}/regions", api_regions),
        Route("/api/s/{sid}/plausibility", api_plausibility),
        Route("/api/s/{sid}/plausibility/suggestions", api_area_suggestions),
        Route("/api/s/{sid}/plausibility/adopt", api_area_adopt, methods=["POST"]),
        Route("/api/s/{sid}/plausibility/dismiss", api_area_dismiss, methods=["POST"]),
        Route("/api/s/{sid}/plausibility/proposal", api_proposal_status, methods=["POST"]),
        Route("/api/s/{sid}/markers/solve", api_marker_check_solve, methods=["POST"]),
        Route("/api/s/{sid}/areas/solve", api_area_solve, methods=["POST"]),
        Route("/api/s/{sid}/review/reopen", api_reopen, methods=["POST"]),
        Route("/api/s/{sid}/regions/add", api_region_add, methods=["POST"]),
        Route("/api/s/{sid}/regions/import", api_regions_import, methods=["POST"]),
        Route("/api/s/{sid}/regions/shape", api_region_shape, methods=["POST"]),
        Route("/api/review_mode", api_review_mode, methods=["GET", "POST"]),
        Route("/api/leiden_parallel", api_leiden_parallel, methods=["GET", "POST"]),
        Route("/api/s/{sid}/steps", api_steps),
        Route("/api/sample/{sample}/steps", api_sample_steps),
        Route("/api/s/{sid}/regions/rename", api_region_rename, methods=["POST"]),
        Route("/api/s/{sid}/regions/delete_region", api_region_delete_named, methods=["POST"]),
        Route("/api/s/{sid}/regions/color", api_region_color, methods=["POST"]),
        Route("/api/s/{sid}/constraint/{cid}/delete", api_constraint_delete, methods=["POST"]),
        Route("/api/sample/{sample}/genes", api_genes),
        Route("/api/diagnostics", api_diagnostics),
        Route("/api/s/{sid}/regions/{rid}/delete", api_region_delete, methods=["POST"]),
        Route("/api/s/{sid}/regions/{rid}/edit", api_region_edit, methods=["POST"]),
        Route("/api/s/{sid}/undo", api_undo, methods=["POST"]),
        Route("/api/sample/{sample}/reset", api_sample_reset, methods=["POST"]),
        Route("/api/sample/{sample}/remove", api_sample_remove, methods=["POST"]),
        Route("/api/samples/restore", api_sample_restore, methods=["POST"]),
        Route("/api/refresh", api_refresh, methods=["POST"]),
        Route("/api/session/{sid}/delete", api_session_delete, methods=["POST"]),
        Route("/api/session/{sid}/rename", api_session_rename, methods=["POST"]),
        Route("/api/projects/assign", api_projects_assign, methods=["POST"]),
        Route("/api/projects/rename", api_projects_rename, methods=["POST"]),
        Route("/api/samples/clear", api_samples_clear, methods=["POST"]),
        Route("/api/sample/{sample}/image", api_sample_image, methods=["POST"]),
        Route("/api/sample/{sample}/images/add", api_sample_image_add, methods=["POST"]),
        Route("/api/sample/{sample}/images/remove", api_sample_image_remove, methods=["POST"]),
        Route("/api/sample/{sample}/image_relink", api_sample_image_relink, methods=["POST"]),
        Route("/api/sample/{sample}/image_stats", api_image_stats),
        Route("/api/project/{pid}/groups", api_project_groups, methods=["GET", "POST"]),
        Route("/api/sample/{sample}/region_groups", api_region_groups, methods=["GET", "POST"]),
        Route("/api/sample/{sample}/image/pending/cancel", api_sample_pending_cancel, methods=["POST"]),
        Route("/api/sample/{sample}/images/match", api_sample_image_match),
        Route("/api/sample/{sample}/registration", api_sample_registration, methods=["POST"]),
        Route("/api/sample/{sample}/rename", api_sample_rename, methods=["POST"]),
        Route("/api/claude/model", api_claude_model, methods=["POST"]),
        Route("/api/sample/{sample}/registration/local", api_registration_local, methods=["POST"]),
        Route("/api/sample/{sample}/registration/check", api_registration_check, methods=["POST"]),
        Route("/api/sample/{sample}/registration/quick", api_registration_quick, methods=["POST"]),
        Route("/api/sample/{sample}/align/auto", api_align_auto, methods=["POST"]),
        Route("/api/sample/{sample}/registration/figure", api_registration_figure),
        Route("/api/sample/{sample}/registration/local/undo", api_registration_local_undo, methods=["POST"]),
        Route("/api/sample/{sample}/priors", api_sample_priors),
        Route("/api/sample/{sample}/priors", api_sample_priors_save, methods=["POST"]),
        Route("/api/sample/{sample}/qc", api_sample_qc),
        Route("/api/proposals", api_proposals),
        Route("/api/cache", api_cache, methods=["GET", "POST"]),
        Route("/api/s/{sid}/results", api_results),
        Route("/api/bug-report", api_bug_contents),
        Route("/api/bug-report", api_bug_save, methods=["POST"]),
        Route("/api/bug-report/upload-url", api_bug_upload_url, methods=["GET", "POST"]),
        Route("/api/bug-report/upload", api_bug_upload, methods=["POST"]),
        Route("/api/bug-report/{key}", api_bug_get),
        Route("/api/s/{sid}/bundle", api_bundle_save, methods=["POST"]),
        Route("/api/bundle/{key}", api_bundle_get),
        Route("/api/bundle-load", api_bundle_load, methods=["POST"]),
        Route("/api/proposal/{pid}/decide", api_proposal_decide, methods=["POST"]),
        Route("/api/proposal/{pid}/cells", api_proposal_cells),
        Route("/api/proposal/{pid}/image", api_proposal_image),
        Route("/api/s/{sid}/regions/assigned/{oid}/cells", api_region_assigned_cells),
        Route("/api/sample/{sample}/filter", api_sample_filter, methods=["POST"]),
        Route("/api/sample/{sample}/placement/undo", api_sample_placement_undo, methods=["POST"]),
        Route("/api/claude/align", api_claude_align, methods=["POST"]),
        Route("/api/s/{sid}/export", api_export, methods=["POST"]),
        Route("/api/s/{sid}/export.csv", api_export_csv),
        Route("/api/s/{sid}/export.ipynb", api_export_notebook),
        Route("/api/s/{sid}/export_guide.zip", api_export_guide),
        Route("/api/project/{pid}/export.ipynb", api_project_notebook),
        Route("/api/projects/joint_runs", api_projects_joint_runs),
        Route("/api/sample/{sample}/registration.csv", api_registration_csv),
        Route("/api/sample/{sample}/cell_positions.csv", api_positions_csv),
        Route("/api/sample/{sample}/export_to", api_sample_export_to, methods=["POST"]),
        Route("/api/s/{sid}/regions.geojson", api_regions_geojson),
        Route("/api/s/{sid}/trajectory", api_trajectory_last),
        Route("/api/s/{sid}/chat", api_chat, methods=["POST"]),
        Route("/api/s/{sid}/chat_log", api_chat_log),
        Route("/api/panel", api_panel),
        Route("/api/markers/check", api_markers_check, methods=["POST"]),
        Route("/api/markers/library", api_markers_library),
        Route("/api/markers/library/{name}", api_markers_get),
        Route("/api/markers/library/{name}/delete", api_markers_delete, methods=["POST"]),
        Route("/api/markers/save", api_markers_save, methods=["POST"]),
        Route("/api/markers/import", api_markers_import, methods=["POST"]),
        Route("/api/markers/save_file", api_markers_save_file, methods=["POST"]),
        Route("/api/markers/to_csv", api_markers_to_csv, methods=["POST"]),
        Route("/api/reference/inspect", api_reference_inspect, methods=["POST"]),
        Route("/api/existing/inspect", api_existing_inspect, methods=["POST"]),
        Route("/api/s/{sid}/programs", api_programs),
        Route("/api/s/{sid}/export_to", api_export_to, methods=["POST"]),
        Route("/api/markers/draft", api_markers_draft, methods=["POST"]),
        Route("/api/markers/organs", api_markers_organs),
        Route("/api/markers/organ_draft", api_markers_organ_draft, methods=["POST"]),
        Route("/api/claude/markers", api_claude_markers, methods=["POST"]),
    ] + [r for r in review_app.app.routes if r.path != "/"] + list(mcp_http.routes)
    async def offline(req, exc):  # (any request to the agent made offline: the reason, not a server error)
        return _json({"error": str(exc), "offline": True}, 503)
    async def no_session(req, exc):  # (an annotation not there: deleted meanwhile, or none open)
        return _json({"error": str(exc)}, 404)
    return SameOrigin(Starlette(routes=routes, lifespan=lifespan,
                                exception_handlers={claudelink.Offline: offline, review_app.NoSession: no_session}))


LOOPBACK = {"127.0.0.1", "localhost", "[::1]", "::1"}
OPEN_HOST = False  # set when the viewer is served on another address than this computer's (--host)


class SameOrigin:
    """Only the app's own page, and clients that are not browsers (Claude Code, the app itself), may change things:
    a page of another site open in the user's browser can send requests to 127.0.0.1 (and could make the app write
    files, delete annotations or send a bug report elsewhere), but its browser marks them with that page's Origin,
    which must then be this server's own. The Host must be this computer (a site that points its own name at
    127.0.0.1 would otherwise read the answers), unless the viewer was served on another address on purpose."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] == "http":
            h = {k.decode("latin-1").lower(): v.decode("latin-1") for k, v in scope.get("headers") or []}
            host = h.get("host", "")
            name = host.split("]")[0] + "]" if host.startswith("[") else host.rsplit(":", 1)[0]
            bad = None
            if host and not OPEN_HOST and name.lower() not in LOOPBACK:
                bad = f"this viewer answers only on this computer (host {host})"
            elif scope["method"] not in ("GET", "HEAD", "OPTIONS"):
                origin = h.get("origin")
                if origin and origin.lower() != f"{scope.get('scheme', 'http')}://{host}".lower():
                    bad = f"a request from another page ({origin}) was refused"
            if bad:
                await JSONResponse({"error": bad}, status_code=403)(scope, receive, send)
                return
        await self.app(scope, receive, send)


def main():
    import uvicorn
    global OPEN_HOST
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8765)
    a = ap.parse_args()
    OPEN_HOST = a.host not in LOOPBACK
    uvicorn.run(build_app(a.port), host=a.host, port=a.port, log_level="warning")


if __name__ == "__main__":
    main()
