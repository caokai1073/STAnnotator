# STAnnotator user guide

The full description of the app: import, the viewer, the agent, the analyses, and how each method works. Installation
and the local / server setups are in the [README](../README.md).

**Contents**

1. [Import a sample](#1-import-a-sample): Xenium (and 10x Atera) and AnnData / R files, Visium HD, Stereo-seq, CosMx and MERFISH,
   H&E only, aligning the image, regions drawn elsewhere, several slices, an example
2. [Marker lists](#2-marker-lists)
3. [Work with the agent](#3-work-with-the-agent): asking, reviewing Claude's changes, working on a server
4. [The viewer](#4-the-viewer): the window, samples, annotating, the map, regions, corrections and Undo, Export,
   Review, Help and About, storage
5. [Analyses](#5-analyses): Embedding, Niche, Compare, Signal, Trajectory, Report
6. [Annotation methods](#6-annotation-methods)
7. [Performance](#7-performance)
8. [Troubleshooting](#8-troubleshooting): bug reports, usage sharing, common problems
9. [Other clients](#other-clients), [On Windows](#on-windows), [Layout](#layout)

## 1. Import a sample

Click **Import** in the app (or use the [commands](#from-the-command-line) below). The dialog asks for three parts:

1. **the cells** (the platform's output, or an h5ad / R file);
2. **No H&E** or an **H&E file**;
3. a **Registration file** or **No registration**.

The file fields of Import grow with what they hold, so long paths and several lines need no scrolling. To give a
sample another image or registration file, import it again with them under the same name and tick **Replace the
existing sample** (its annotations go to the trash with it).

### Xenium

- Only `cells.parquet` (or `cells.csv.gz`) and `cell_feature_matrix.h5` (or `matrix.mtx.gz`, `barcodes.tsv.gz`,
  `features.tsv.gz`) are needed; optionally `experiment.xenium` (the pixel size) and
  `morphology_focus/ch0000_dapi.ome.tif` (shown unless an H&E is aligned).
- Give each file in its field of **Import** (any names). For several slices, one file per line in each field, matched
  by a name prefix such as `GSM1234_`. The command line also takes the whole output folder.
- Control probes are dropped.
- **10x Atera** (Atera Onboard Analysis 1.0 and later) goes in the same way (**Xenium / Atera**): its
  `cell_feature_matrix.zarr.zip` holds the cells (positions in µm, the barcode as cell id) and the counts, so give it
  in **Counts** and leave **Cells** empty; optionally `experiment.spatial` (the pixel size) and
  `morphology_2d/ch0000_dapi.ome.tif`. Or give the output folder. The cell types 10x adds (Azimuth) are not read; an
  H&E is aligned as for Xenium.

### AnnData (h5ad)

- Raw counts: layer `counts`, `X`, or `raw.X` when `X` is normalized (as scanpy leaves it).
- Cell centroids in micrometers: `obs` columns `x_centroid` / `y_centroid` or `x` / `y`, or `obsm["spatial"]`.
- Several files (e.g. one per lineage) are merged; cell type labels in them are ignored.
- When a file holds several sections, the dialog lists the h5ad's columns to pick the section.

### R files (.rds, .rda / .RData)

An R file works in place of an h5ad and is read without R:

- a **Seurat** object: v3/v4 `Assay` counts, or v5 `Assay5` counts layers (also split per sample); coordinates from an
  FOV's centroids as `LoadXenium` / `CreateFOV` make them, SlideSeq coordinates, or `meta.data` columns;
- a **SpatialExperiment / SingleCellExperiment**: assay `counts`, `spatialCoords` or `colData` columns.

Its `meta.data` / `colData` columns act as obs columns. It is converted once into `converted/` of the data folder;
normalized and scaled data, graphs, reductions and commands are skipped while reading.

### H&E image and registration file

- **H&E image**: a pyramidal TIFF / OME-TIFF, or **No H&E**. Without an H&E, Xenium shows the DAPI image of its own
  field; for h5ad / RDS a DAPI or fluorescence image can stand in for the H&E (**Image kind**).
- **Registration file**, one of:
  - an affine CSV with columns `a11,a12,a21,a22,tx,ty` (`px = a11*x + a12*y + tx`, `py = a21*x + a22*y + ty`; cell um
    to the image's full-resolution pixels; with one row per section, the row of the chosen section);
  - a Xenium Explorer alignment matrix (3x3 CSV, image pixels to morphology pixels);
  - or **No registration**.

### No registration file: Align automatically, or Align with Agent

Until the image is registered, the cells are shown on a blank background (or the DAPI) with a yellow notice
("H&E image not aligned yet") among the map's top bars.

**Steps → Image → Align** offers two ways (the notice only says the image waits). **Align automatically** (no agent needed) aligns the open sample's image
by the app alone: the search below gives its best placements, the best 3 are refined and each is checked over the
whole tissue, and the one whose cells sit closest to their nuclei is applied (one whose cells sit far off their nuclei
never is). It takes one to two minutes; then the registration check's window shows the result, with **Undo** and,
when areas sit off their nuclei, **Do local registration**. When another orientation fits almost as well (a
symmetric tissue), or no placement puts the cells on their nuclei (e.g. several sections on one slide), the app says
so: use **Align with Agent** then.

**Align with Agent** (in the same place) asks the agent (your Claude Code) to align it. When several samples wait for
their alignment, the window lists them: tick the ones to align (**All samples** for all of them); the app or the
agent aligns them one after the other (nothing else can be aligned meanwhile), each coming to you for review (applied at once in Auto mode). For each sample:

1. the tissue on the image is matched with the cells' footprint over 4 rotations, mirroring and a range of pixel
   sizes (around the size stored in an OME-TIFF);
2. Claude picks the right section and orientation from the candidates' figures;
3. a refinement moves the cells onto their nuclei (nuclei on the image vs cell centroids in windows, affine fit,
   three rounds).

Then the whole tissue is checked with the refined alignment, as the registration check does it (the nuclei against
the cells in 200 µm windows everywhere, and 600 µm windows for shifts up to 100 µm). The review window of the
alignment shows the result: a histogram of the deviation between the cells and the nuclei, and the windows on the
tissue colored by it. Its verdict:

- **fine**: the cells sit on their nuclei; no local registration needed;
- **some areas sit off their nuclei** (tissue stretched, folded or torn between the run and the staining; one
  alignment cannot fix it): the window offers **Do local registration** instead of Accept: the alignment, then the
  cells moved onto their nuclei where the tissue shifted, at once, without a review (measured over the whole
  tissue and checked by measuring again; about a minute; in **Auto** mode it is done so by itself). **Align anyway**
  applies only the alignment; the step then stays to do (**Steps → Image → Check**), and the check's windows
  are reused, so it starts at once;
- **far off**: hardly any part of the tissue finds its nuclei; this is not the right alignment, and the agent tries
  another candidate instead.

A registration needs at least 90% of the cells on the image. Regions drawn before the cells move are moved along
with them.

On SCP2927 section 147328 (two sections on the slide, rotated 180 degrees) the search took 8 s and the refinement 3
s; the result agreed with the nuclei-corrected registration to 0.5 um (median; 1.6 um for 95% of cells), while the
shipped registration file was 13 um off.

### Visium HD and Visium

Choose Space Ranger's `outs/`, `binned_outputs/` or one `square_XXXum` folder.

**Cells from outlines** (the default when there are outlines):

- Space Ranger 4's `segmented_outputs/cell_segmentations.geojson` is found by itself, or **Cell outlines** takes a
  GeoJSON of outlines in the full-resolution image's pixels (QuPath, StarDist, Cellpose).
- Every 2 um bin is split between the cells it overlaps by area (16 points per bin against the outlines drawn at 0.5
  um): each of its counts goes to a cell with the probability of that cell's share, so counts stay whole and their
  expectation is area-proportional. The part of a bin outside every cell is left out.
- On the mouse small intestine example (Space Ranger 4's 282,346 outlines over its 5,479,660 bins of 2 um) this gave
  281,984 cells (median 52 um2, 335 counts) in 68 s, 92% of all counts in a cell. The cells' totals agree with Space
  Ranger's own whole-bin assignment (sum 0.999, per-cell correlation 0.95; the outlines of its 4.0.1 run sit about 0.6
  um off the 3.0 run's bins, which the area split absorbs). The marker annotation then finds the cells that 8 um bins
  blur: macrophages (16,163 against almost none), enteroendocrine cells (461 against 62), monocytes, neutrophils,
  dendritic cells.

**Bins** (without outlines, or with **Unit: 8 um bins**):

- 2 um bins are pooled into 8 um bins (counts summed by grid position; the pooled bins match Space Ranger's own 8 um
  bins, the same counts for 95% of them). 8 um bins and larger ones (16 um, Visium's 55 um spots) are used as they
  are; given the whole output, its 8 um bins are used.

**Image**: Space Ranger's alignment places everything on its image, so no registration is needed. **H&E file** is the
full-resolution image Space Ranger was given (a copy with zoom levels is made in the sample's folder when it has
none); without it the output's `tissue_hires_image.png` (about 1 um per pixel) is shown.

**Whole transcriptome** (some 19,000 genes): the PCA uses the 3,000 most variable genes, the expression model those
and the marker list's genes (a panel keeps all its genes, Xenium 5K included). The marker annotation of the 282k cells
took 118 s (5.3 GB of memory). The nuclei-based registration check of Review does not apply.

Command line: `stagent import-visium --name si --path outs/ [--segmentation cells.geojson] [--unit bins] [--he image.btf]`.

### Stereo-seq

Give the STOmics SAW output: its folder, or its files. Its spots (DNBs) are 0.5 um apart.

- **Cells**: when SAW segmented the cells (`<SN>.cellbin.gef`, the adjusted one when there is one, or a GEM with a
  cell column, `CellID` or MOSTA's `label`). A DNB is a point, so it belongs to one cell; DNBs outside every cell are
  left out.
- **Bins**: otherwise, or with **Unit: 8 um bins**, the DNBs of the GEM (`<SN>.tissue.gem.gz`, bin1) are pooled into
  8 um bins (16 DNBs a side).
- Genes are named by `geneName` when the file has it (Ensembl ids sharing a name are summed).
- **Image**: the registered image SAW writes (`<SN>_HE_regist.tif`, or the ssDNA one) is in the DNBs' coordinates,
  so no registration is needed; a copy with zoom levels is made in the sample's folder. Another image found (not a
  `_regist.tif`, such as MOSTA's raw ssDNA scan) is not assumed to be aligned: it waits for its alignment (Steps → Image → Align; on
  MOSTA the search finds it mirrored and rotated 270 degrees, x and y swapped, and the refinement ends at 0 um).
- The bin GEF (`tissue.gef`) is not read: use the GEM SAW writes beside it.

Tested on the STOmics demo mouse brain C04042E3 (cell-bin GEF: 130,588 cells, the same median counts as SAW reports,
35 s; its GEM of 247,751,988 rows as 816,465 bins of 8 um, 229 s, 6.7 GB; the cells sit on the H&E's nuclei) and the
MOSTA adult mouse brain (cell-bin GEM: 56,731 cells, 62 s).

Command line: `stagent import-stereoseq --name brain --path saw_outs/ [--unit bins] [--image regist.tif]`.

### CosMx and MERFISH (Vizgen MERSCOPE)

Choose the kind in **Import** and give its two files, each in its field (Counts, Cell metadata); one slide or region
per import (import several one after the other).

- **CosMx**: a slide's AtoMx flat files `<slide>_exprMat_file.csv` and `<slide>_metadata_file.csv` (plain or
  compressed: gzip is recognized from the file's content, also when it is named `.csv`). A cell is
  `fov_cellID` (cell_ID 0, transcripts outside cells, is left out); its position comes from `CenterX/Y_global_px` at
  0.12028 um per pixel (or `x/y_slide_mm`).
- **MERSCOPE**: a region's `cell_by_gene.csv` and `cell_metadata.csv` (`center_x`, `center_y` in um).
- Control probes (NegPrb, Negative, SystemControl, FalseCode, Blank) are left out.
- The instruments' own images (CosMx FOV images, MERSCOPE mosaics) are not read yet: the cells are drawn on a blank
  background, or on your H&E with an affine registration CSV (cell um to H&E pixels), or aligned by Claude (**Align
  with Agent**).
- Claude can import them too (`import_cosmx_merfish`, through the review window).

### H&E only

An image without any cells, e.g. for a pathologist to draw and name regions before the expression data exist.

- Formats: TIFF / OME-TIFF, SVS, NDPI, PNG or JPEG. Other whole-slide formats such as MRXS or CZI must be converted to
  OME-TIFF first. An image without zoom levels is copied into the sample folder as a pyramid.
- The pixel size is read from the image (OME-TIFF, the SVS `MPP`, or the TIFF resolution tags) or typed in; without
  one the app shows no micrometers and gives areas in pixels.
- Such a sample has only the Data tab and the regions (the panel shows each outline's area, mm² with a pixel size).
  **Export** writes the outlines as GeoJSON.
- **Its regions go to the data** in two ways:
  - choose the sample under **Regions from** in **Import** when importing the data registered to the same H&E (the
    same scan: the image size is checked); every annotation of the data starts with them;
  - or give the exported GeoJSON as the import's **Regions** (QuPath opens it too: every outline is an annotation
    classified by its region, with its color).
- **The agent can outline compartments** on such an image when you ask (e.g. "draw the mucosa"):
  1. it needs the organ (it asks you when it does not know it; remembered for the sample): the organ's priors
     (`tissue_priors`: literature-based priors of 13 organs) say how each compartment looks on the H&E ("Compartments
     to draw"); a tissue none of them covers takes the organ-independent ones;
  2. it splits the tissue into classes by its stains (`segment_he`: hematoxylin and eosin by color deconvolution and
     their texture, k-means; each class with its distance to the tissue edge), returned together with those
     descriptions, and matches the classes to the compartments;
  3. it proposes the classes that match as a region (`propose_he_region`, or points read on `show_he`). The outline is
     made valid as the Regions tools save a shape (rings that neither cross nor touch, holes inside, pieces apart:
     QuPath reads it). You see it in the review window; **Accept** adds it as a draft, which you reshape with the
     Regions tools (Brush adds, Alt+Brush erases).

Agent tools: `import_he_only`, `export_regions`, `tissue_priors`, `segment_he`, `show_he`, `propose_he_region`.

### Regions drawn elsewhere (QuPath)

E.g. QuPath annotations on the H&E, exported as GeoJSON in the image's full-resolution pixels.

- **At import**: give the file under **Regions** in **Import** (several slices: one per slice, in their order), and
  every new annotation of the sample starts with them.
- **Later**: click **Import** in the map's Regions panel to add them to the open annotation.
- A region's name is the object's classification (else its name), its color QuPath's. Several outlines of one class
  form one region; holes stay out of it (drawn dashed); points, lines and cell detections are skipped.
- Outlines traced along the image's pixels (QuPath's brush and wand) are a staircase when zoomed in; they are made
  smooth curves at import (99% within about 2 pixels of the original, well under 1 um; a few cells in ten thousand
  change side). Outlines with free points are kept point for point.
- The H&E must be the image the outlines were drawn on. Drawing before the registration is fine (the outlines are in
  the image's own pixels): they apply once the cells sit on it. An H&E still waiting for its alignment keeps the file,
  and new annotations start with the regions after the alignment (for an annotation made before: Regions panel,
  **Import**).

### From the command line

`--he` and `--registration` are optional:

```bash
.venv/bin/stagent import-xenium --name ln1 --xenium /path/to/output-XETG... [--he he.ome.tif --registration he_imagealignment.csv]
.venv/bin/stagent import --name <sample_id> --h5ad cells.h5ad [--he he.ome.tif --registration alignment.csv] \
  [--section-column donor_id --section 147328]
```

### Many samples at once (batch, without the app)

For hundreds or thousands of sections, `stagent batch` runs import, registration and annotation in a server's
terminal and writes CSV files. It decides by itself where the app would ask you (auto mode, the default). The input
is a manifest, one row per sample:

```csv
sample,xenium,he,registration,organ
s001,/data/run1/output-XETG...-s001,/data/he/s001.ome.tif,/data/he/s001_imagealignment.csv,colon
s002,/data/run1/output-XETG...-s002,/data/he/s002.ome.tif,,colon
s003,/data/run2/output-XETG...-s003,,,colon
```

- `xenium`: a Xenium or Atera output folder (for a folder holding several slices, e.g. `GSM1_cells.parquet`,
  `GSM2_cells.parquet`, one row per slice with its name prefix in `section`); or `h5ad` (with `section_column` /
  `section` for an h5ad of several sections, `x_column` / `y_column` when the coordinates are not `x` / `y`). The
  manifest is checked before anything runs.
- `he`, `registration`: optional. With an alignment file the cells are placed by it. Without one, the app's alignment
  search runs and the best candidates are checked over the whole tissue; the one whose cells sit on their nuclei is
  applied (never one the check finds far off). Where the check finds local shifts (tissue stretched or torn), the
  local correction is applied when it brings the cells closer to their nuclei.
- `organ` (a built-in list, pruned to the panel) or `markers` (your own list file); `--organ` / `--markers` set one
  for every row that names none. No agent runs: the list is used as it is, so refine it first on a few samples in
  the app and give that list to the batch.

```bash
.venv/bin/stagent batch manifest.csv --out /scratch/batch1 --jobs 4
# a cluster: one array job per shard, e.g. Slurm with 50 jobs
.venv/bin/stagent batch manifest.csv --out /scratch/batch1 --shard $SLURM_ARRAY_TASK_ID/50
```

What it writes in `--out`:

- `results/<sample>/annotation.csv`: one row per cell (cell type, lineage, levels, confidence, `x_um`, `y_um`);
  `cell_positions.csv`: `cell_id`, `x_um`, `y_um`, and `px`, `py` on the H&E (with corrections) when the cells were
  placed on it; `registration.csv` (placed samples): the affine, how it was made (`file`, `auto (batch)`, plus a local
  correction) and its check; `types_not_found.csv`: the list's cell types that got no cell, with why and how often
  their markers are detected; `qc.json`.
- `summary.csv`: one row per sample: status (`ok`, `flagged`, `failed`), flags (e.g. no alignment found, another
  orientation fits too, local shifts left), cells, median transcripts, the registration check (median and 90th
  percentile offset), types without cells, share of Unassigned cells.
- `logs/<sample>.log`, `status/<sample>.json`.

A stopped run goes on where it stopped: run the same command again (steps done with the same inputs are kept;
`--redo` runs them again). A sample that fails does not stop the others. `--no-auto` chooses no alignment and
applies no correction (those samples are flagged). `data/` is the batch's data folder: open flagged samples in the
app with `STAGENT_HOME=/scratch/batch1/data stagent remote-serve` (Working on a server). It takes about 0.3-0.6 GB per
sample; `--drop-data` removes each sample's data once its results are written (not of flagged samples, to be
opened in the app). Each job needs the memory of one
annotation (about 11 GB for 800,000 cells): choose `--jobs` by the server's memory. The exact neighbor search runs
on a GPU when there is one (jobs share it; a block that does not fit is split); on a server without a GPU,
`--knn approx` is much faster for large sections. `stagent batch --help` lists every option.

### Several slices (projects)

**Importing.** Tick several sections of an h5ad in **Import** (or give the Xenium files of several slices, one per
line in each field). Each slice becomes a sample `<project>_<section>` of one project, with the metadata that is
constant within the slice (condition, day, mouse, …).

- Images: one file for all slices, one image per slice in the order of the slices (one per line), or a table
  (CSV/TSV: section, image path).
- Registration: one file for all slices (a row per slice, matched by its name) or one file per slice in their order.
- The dialog lists which image and registration file each slice gets.
- Without an image, the cells are drawn on a blank background wherever their coordinates are (negative ones too).

**Organizing.** **Change** beside **Project** (Data tab) renames projects (the id, files and annotations stay), puts
any samples into any project, moves a slice to another project or takes
it out ("no project"). The slices of a project need one gene panel; a project left without slices goes away.

**Browsing.** **Project** (Data tab) picks the project, which opens at the slice last open in it; **Slice** below lists
its slices. **◀ ▶** (or `[` `]`) step through the slices and keep what is shown (Color by, legend filters, hidden
H&E, the UMAP window and, on a UMAP of all slices, its zoom and the cells selected on it). **Overview of the project**
shows them side by side, and the **Compare** tab compares them (all slices, by slice).

**All slices together.** With this ticked:

- **Annotate** pools the slices (one marker step and one model; each slice gets its own session);
- **Run PCA + UMAP** makes one embedding of all slices (optionally with **Harmony** on the PCs by slice);
- **Run niches** finds niches shared by all slices; naming them (the agent, or the Review's advice) names them in
  every slice at once, with one Accept.
- A prior you ask the agent to add to all slices goes to every slice of the joint annotation with one Accept (the
  review window shows the cells that change in each slice; a slice without the prior's region is left out and said so).

On four slices of the Cadinu et al. MERFISH mouse colon (healthy, DSS day 3, 9 and 21; 66,818 cells) the joint
annotation took about 15-40 s, the joint embedding 15 s and the niches 9 s. Lineage agreement with the authors' labels
was 87-91% on the healthy, day-3 and day-9 slices (74% for another healthy slice annotated alone) and 46% on the day-21
slice, whose cells have few transcripts (median 47 vs 67-93).

### Example: the IBD Xenium atlas (SCP2927)

Data of Pokatayev et al., Nature 2026.

- Download the five `scp_xenium_human_*.h5ad` files from Single Cell Portal study
  [SCP2927](https://singlecell.broadinstitute.org/single_cell/study/SCP2927).
- Download the H&E image of the slide from [Zenodo record 17518435](https://zenodo.org/records/17518435)
  (`examples/scp2927/he_files.tsv` lists the eight images with sizes, MD5 checksums and download links; 1.4-2.1 GB
  each). Each slide holds two sections (`human_slideid-<slide>-<donor>-<donor>`).
- The registration file is shipped here: `examples/scp2927/registration.csv` (16 sections; columns `slide`, `donor`).

```bash
D=~/Downloads/SCP2927
.venv/bin/stagent import --name 147328 \
  --h5ad $D/scp_xenium_human_{epi,fib,lymph,myeloid,stroma}.h5ad \
  --he $D/human_slideid-0050423-108731-147328.ome.tif \
  --registration examples/scp2927/registration.csv \
  --section-column donor_id --section 147328 --region-column histopathology
```

Marker list for the 480-gene IBD panel: `examples/scp2927/ibd_xenium480_markers.csv` (import it in **Markers…**).

## 2. Marker lists

A sample annotated with marker genes needs a marker list. **Markers…** edits, checks, saves and loads marker lists
(saved lists go to `<data folder>/marker_lists/`).

- **Import…** a CSV (or text) file.
- **Start from an organ**: choose the organ (brain, breast, colon, heart, kidney, liver, lung, lymph node / tonsil,
  pancreas, skin, small intestine, stomach). **Use built-in list** keeps the cell types your panel can resolve (two
  of their markers in the panel, or one decisive marker such as INS) with their first markers, in the editor's
  indented format (`Name: GENE+ GENE-`), and lists what it left out. The built-in lists are in
  `stagent/data/organs/` (sources in its README).
- **Refine with the agent** refines the list in the editor (imported, loaded or your own edits): the agent keeps
  your cell types, names and structure, checks every marker against the panel, fixes what is wrong, adds types of
  the tissue the panel can resolve that the list lacks, and saves the result as `<name>_refined` under "load a
  list…". The organ is optional then (the agent infers it from the list; a built-in organ is used for comparison).
  With the editor empty it completes the organ's built-in list for the tissue and panel (searching the literature
  for types it lacks); for an organ that is not built in (**Other organ…**) the agent starts from the immune and
  stromal cells and adds the organ's own.
- You can also ask Claude Code "draft a marker list for this panel" and load it under "load a list…".
- Imported and saved lists stay in that list for the next samples; **×** after a name removes a saved list (into the
  trash of the data folder).
- **Export CSV** saves the list being edited.

The CSV has one row per cell type:

| cell_type | parent | positive_markers | negative_markers |
|---|---|---|---|
| Epithelial | | EPCAM KRT8 | |
| Absorptive | Epithelial | CA1\|SLC26A3\|FABP2\|AQP8 | SPINK4 |
| Goblet cells | Epithelial | SPINK4 RETNLB ITLN1 | |

`parent` is empty for lineages; markers are separated by spaces (or semicolons); `A|B` means any one of A or B. The
text format and how the list is used are in [Annotation methods](#6-annotation-methods).

## 3. Work with the agent

### Asking

The agent runs in your own Claude Code, with your own Claude account, or in your own Codex, with your own ChatGPT
account (since 0.2.66); the app connects it and shows every change. Click **Agent** (the bar on the map): Terminal
(on Windows, a console window) opens with the agent connected to the app and to the sample you are looking at.
Install it and log in once beforehand ([Claude Code](CLAUDE_CODE.md), [Codex](CODEX.md)). The box next to **Agent**
chooses the agent and, for Claude Code, its model: **Fable**, **Opus**, **Sonnet** or **Haiku** (each the latest
model of its family) or **Default** (Claude Code's own setting); or **Codex**, which uses the model of your own Codex
settings. The agent opened from then on uses it (in a Claude Code already open, type `/model sonnet` and so on). The
choice is kept on the computer the agent runs on; in the server viewer it sets the chat's agent and model.

In this guide "Claude" stands for the agent: with Codex everything works the same way. The agent's reviews were
developed and evaluated with Claude Code.

Claude loads what you are looking at (`use_viewer_session`), and when it starts a new annotation (for example with a
revised marker list) the app switches to it by itself. Changes made by Claude show up within a few seconds. Examples:

- "Review my annotation." (markers and layout; suggestions appear in the app's Review panel)
- "Draft a marker list for this panel." / "Epithelial cells are only found in the mucosa." (priors are previewed; say
  go ahead to apply)
- "Cluster 7 of the T cells is mixed, split it." / "These cells in region crypt_1 are goblet cells."
- "Show me the biggest conflict group." / "Go back to version 3." / "Export the result."

Claude answers in the language you write in. **?** → **Agent** in the app lists what to ask and what comes back.

The app has no chat box of its own: you talk to the agent in its window. The web viewer on a shared server shows a chat
box that uses the server's own logged-in Claude Code or Codex (the agent chosen there; for the server owner's use).

### Reviewing Claude's changes

Claude never changes the data on its own. Every change it makes from the conversation (a prior, labeling cells or a
cluster, re-clustering, going back to a version, aligning the cells to the image, niches and their names, verdicts, a
new annotation or sample) first opens a **Review Claude's change** window in the app with what it does: the cells it
touches, their current labels, the predicted label changes where they can be computed, your words.

- Nothing changes until you click **Accept**.
- **Dismiss** drops it and tells Claude.
- Several waiting changes come one after the other.
- Claude learns the outcome by itself when you decide within about 45 seconds, otherwise when it next checks.
- A change worked out from the annotation as it is (labeling the cells of a region or a cluster, re-clustering,
  going back to a version, naming niches) applies only to the version (and niches) it was proposed on: accepted after
  something else changed, it reports that and Claude proposes it again, so it never does other than the window showed.

**Manual or Auto** (the switch on the map's toolbar, next to Review). **Manual**, the default, is the above.
**Auto** applies every change of Claude as soon as the app sees it, without the review window: a short note says
what was applied, **Undo** takes it back, and Claude is told it was applied without a review. A change that fails
still opens the window with the error. The choice is kept until you switch back.

### Working on a server

The app can work on a server over SSH: the data and every computation stay on the server, this computer shows the
viewer and runs Claude Code.

**Connecting**

1. Click **Local** (in the toolbar on the right, beside **Export**) → **A server over SSH**.
2. Enter the server (a `Host` of `~/.ssh/config` or `user@server`), the full path of STAnnotator's `stagent` command
   there and, optionally, its data folder (default `~/stagent` on the server).
3. **Test**, then **Connect**.

The app remembers the server and connects again when it starts; **Remote** → **Use this computer** goes back.

**On the server**, install STAnnotator once (the same version as the app; no window needed):

```bash
git clone --branch v<version> https://github.com/caokai1073/STAnnotator.git ~/STAnnotator && cd ~/STAnnotator
uv venv .venv --python 3.12 && uv pip install --python .venv/bin/python -e .
# the command to enter in the app: ~/STAnnotator/.venv/bin/stagent
```

The SSH login must work without a password prompt (a key: `ssh-keygen`, then `ssh-copy-id <server>`; or ssh-agent).

**While connected**

- **Choose…** buttons browse the server's files.
- **Export** and the other Save buttons download into files on this computer.
- **Agent** opens Claude Code here with its tools running on the server (through `ssh`), on the same data as the
  viewer.
- The viewer keeps running on the server between connections (`stagent remote-serve` starts it, on the server's own
  localhost only; its process id is in `<data folder>/remote_viewer.json`).

## 4. The viewer

The app's window, or the web viewer (`.venv/bin/stagent viewer`, then http://localhost:8765).

### The window

- **The toolbar** is a panel on the right of the map:
  - at the top: **?** (help), the bug icon (report a bug) and **›** (folds the panel to the right edge for a bigger
    map; also `t`; **‹** brings it back);
  - **Import**, **Export** and **Local** / **Remote** (where the data is: this computer or a server);
  - **Steps** (a panel at the map's top right; the panels opened there go under it): the usual flow for the open
    sample, and where it stands: 1 Import, 2 Image, 3 Filter
    cells and genes, 4 Priors (checked and accepted before annotating: the agent's review of the annotation reads
    them), 5 Annotate, 6 Regions, 7 Review, 8 Analyze (it lists Embed, Niche, Compare,
    Signal and Trajectory, each done or not with a button to its tab; folded when the app starts, its arrow unfolds it). Each step shows what was done
    (✓ and a line such as "5,799 cells removed" or "checked 2026-11-09"), or a button that goes where it is done; the
    next step stands out. **Image** shows **Import** when the sample has no image yet (the image of this sample, and its
    registration file if there is one), **Align** while the image waits for its alignment (automatically or with the
    agent), and **Check** once the cells are on it; **Add** puts another image of the sample under the cells (a
    DAPI, a protein / IF stain, another H&E: with its registration file, or in the same pixels as one of the
    sample's images; a file of exactly the size of one of them is taken as in its pixels by default). An image waiting
    for its alignment can be dropped with **Discard** (the file stays where it is; the cells stay where they are).
    Once placed, **Discard** (beside Add) takes any of the sample's images out (the H&E, the DAPI, a stain, a single
    channel): their files stay where they are and adding a file again brings it back; when the image the cells are
    placed on goes, they move onto the next image by its own registration (or onto none). The instrument's own DAPI
    or stain (a file of the Xenium / Atera output folder the cells came from, found at the import or chosen in Image)
    is put under the cells by their coordinates without a search, and then looked at quickly by itself: the cells
    against its nuclei in 20 windows over the tissue (seconds). A note says whether they sit on its nuclei, or off them
    (another run's DAPI, the wrong file); **Check** (Steps → Image) runs the full check over the whole tissue (about a
    minute), with the local registration when areas are off. A fluorescence file is never taken as an H&E, and a file
    of the instrument's images' size and pixel size (e.g. a multi-channel file made from them) is placed the same way,
    wherever it is. When the image file was
    moved, renamed or deleted after the import, the step says so and offers **Locate…** (with Add and Discard): choose
    the same file where it is now and the cells are on it as before (placement, hidden channels and the registration
    check kept); a different image (the cells off it, or another pixel size) is refused, use Add for that. An image
    still being copied offers **Refresh** instead. The **Image** box on the map (right of the agent's buttons) switches between them: the cells stay where they are,
    each image is placed by its own registration. A fluorescence file of several channels (e.g. an OME-TIFF of DAPI,
    CD45 and PanCK) gives one entry per channel, named from the file. A Xenium / Atera sample lists the instrument's DAPI and its
    other morphology stains (boundary, interior RNA and protein) by themselves; when an H&E is aligned, the image
    shown before stays in the list. **Check** is done by the app, without the agent: the cells against the
    nuclei over the whole tissue (about a minute), shown in a window with the histogram of the deviation and the
    windows on the tissue. Where the tissue shifted it offers **Do local registration**; the cells are then
    measured again and a second window shows the result: **Accept** keeps it, **Undo** puts the cells back where
    they were. It also says when the cells already sit on their nuclei, or when only aligning the image again would
    help. An alignment whose check found the cells on their nuclei, once accepted, needs no further check (Review →
    Spatial organization asks the agent for a wider look, with the organ's priors). Steps 6–8 are optional; a step the sample does not need is grayed (no image: no
    registration; Visium and Stereo-seq are placed by their software). An H&E only (no cells) shows no steps. A
    click on the title folds the list;
  - two tabs, **Data** and **Analysis**. Analysis has the steps **Type**, **Embed**, **Niche**, **Compare**,
    **Signal** and **Trajectory** as a second row and reopens the one last used (a dot on a tab whose analysis is
    running);
  - at the bottom, **Reset analysis** and **Remove all samples**.
- **On the map**: the **Color by** bar (with opacity, dot size, hide cells, hide H&E: struck through while hidden;
  then **Undo** and **Refresh**, as icons), and below it a bar with **Agent** (Claude Code), **Prior**, **Review** and
  **Manual** / **Auto** (their icons only when the map is narrow), and beside it the **Image** box with **Adjust**.
- **Panels on the map**: Regions at the top left, the cell type legend at the bottom left, the
  overview of the whole sample at the bottom right.

### Samples (Data tab)

- **Pick a sample**; earlier annotations are under **Annotation**. **Project** (above) picks the project, or the
  samples in no project, and the box below (**Slice** in a project) lists only those; **Change** beside it sets which
  samples form which project, and the trash beside that removes the project with all its slices (to the data folder's
  trash, as Remove does one sample).
- **Rename** changes the name the app shows (a slice: its name in the project); the id, files
  and annotations stay.
- **Group** (a slice of a project) puts the project's slices into groups to compare them: a grouping (e.g.
  **condition**) gives each slice a group (UC, control; empty: none), and several groupings can be kept (condition,
  patient, ...). Compare lists a grouping whose slices are in at least two groups: **Compare by** (DE genes, top genes,
  composition, signaling, with All slices) and **Replicates** (DESeq2, the slices of a group as its replicates; it needs
  two or more slices in each group). The metadata columns read at import are listed there too and can be edited.
- **Group** in the Regions panel (beside Import) puts the regions into groups the same way (e.g. **compartment**:
  mucosa_1 and mucosa_2 in mucosa): a cell's group is its region's, the cells outside them are in none. In a project the
  groupings belong to the project and apply to every slice by region name; a sample on its own keeps its own. Compare
  lists them in **Compare by** (DE genes, top genes, composition, signaling).
- **Rename** beside **Annotation** names the annotation chosen there (shown before its version and date, in the
  list and in Export); its id, versions and results stay. Leave the name empty for none.
- **Overview of the project** shows the slices of the project chosen (with **No project** chosen: **Overview of all
  samples**, every sample) side by side, each over its image (the **image** box) and colored the
  same way: cell type, lineage, Leiden clusters, niche, region, gene expression or a program (from the annotation
  open, else each sample's latest one), with one legend for all.
  - **gene expression**: type a gene; every slice is on one color scale of normalized expression, the same as on the
    map; a slice whose panel lacks it says so.
  - **program**: the programs scored in Compare > Programs (with how many slices have each), every slice on one
    color scale, the same as on the map; a slice scored in another run than the others says so.
  - Tick legend entries to show only them (e.g. only ILCs; the other cells turn light gray on every sample); **Show
    all** clears the ticks.
  - Click a sample to open it.
  - **Save figure** writes the overview as shown (every sample, its name, the legend) as a PDF.
- **Memory**: the image itself takes little memory (tens of MB of tiles); an open annotation takes much more (its
  counts, model and results: a few hundred MB for 350k cells). The app keeps only the last 3 annotations and 4
  samples' cell positions in memory and reads older ones again from disk when they are opened
  (`STAGENT_OPEN_ANNOTATIONS` sets the number of annotations).
- **Remove** (the trash beside the sample's Rename, Data tab) removes only the open sample: its cells, annotations
  with their chats, regions, niches and PCA / UMAP go to the data folder's `trash/`. A project keeps its other
  slices, and the image and source files stay where they are.
- **Replace a sample** with a new import (e.g. a corrected export of the same slide): import it under the same name
  and tick **Replace the existing sample** (it appears under the name when a sample of that name exists). The old
  sample and its annotations go to the trash first; the new one takes its name, its place in its project and its
  display name; if the import fails or is stopped, the old sample comes back as it was. The agent does the same
  (`remove_sample`, or an import with `replace`), each change through the review window.

### Saving and loading an annotation (Data tab)

- **Save…** under Annotation writes the open annotation into one file (`.stannot`): every version with its regions,
  priors and corrections, the marker step and model, niches and their names, review verdicts and advice, the PCA /
  UMAP / Leiden clusters, and the last result of each analysis (these are kept with the annotation, so **Last result**
  also works after a restart). It also holds the sample's **filter** (thresholds and the genes left out) and its
  **registration** (the placement, local corrections and piece moves, every cell's place on the image, the image's
  size). Chats are left out; so are the data and the image themselves.
- **Load…** opens such a file as a new annotation of the same sample (here or in another data folder); it is marked
  "loaded copy" in the list. The sample can be the one it was saved on, or the same files imported again, with the
  same image but without the filter or the registration: the app then says what it will do and asks first:
  - filter the sample as saved (filtering renumbers the cells, so the sample's annotations and PCA / UMAP go to the
    trash first, as with **Filter cells and genes**);
  - put the cells back where they were on the image (also when the image still waits for a registration), if the
    sample has an image of the saved size; otherwise the annotation is loaded without it and the app says which image
    to add.
- A different PCA / UMAP of that sample goes to the trash first. A file saved before 0.2.52 holds the annotation only:
  the sample must then be filtered and registered as it was.

### Filtering cells and genes (Data tab)

**Filter cells and genes** deletes:

- cells with fewer or more transcripts than you set, with fewer genes, or with a mitochondrial share (MT- genes, when
  the panel has them) above a percentage;
- genes detected in fewer cells than you set.

Histograms show where each threshold cuts and the dialog counts what goes; empty fields are not applied.

- The data as imported stays in the sample folder (`original/`): new thresholds always start from it, and **Restore
  all** brings every cell and gene back.
- In a project one filter covers all slices (they keep one gene panel).
- Annotations and the PCA / UMAP of the filtered samples go to the trash (they number the cells).
- Marker genes the filter removed are left out of marker lists with a warning.

### Annotating (Analysis → Type)

1. Choose the **Method**:
   - *Marker genes*: a marker list (**Markers…**, see [Marker lists](#2-marker-lists));
   - *Single-cell reference*: a labeled reference h5ad (**Reference…**);
   - *Load existing*: a CSV with one cell type per cell (**Annotation file…**).
2. With marker genes, choose **Neighbors**, the neighbor search of the marker step:
   - *Exact* (the default): the true neighbors, the same on every computer, with or without a GPU (cells at exactly
     the same distance are taken in their order, and every row is checked against rounding). The macOS app runs it on
     the Apple GPU (MLX, macOS 14 or later), with the same result. On the CPU it runs on up to 8 threads in small
     tiles: about 9 s for the 188,644 cells of a 5,000-gene Xenium section and under a minute for 400,000 cells on 8
     cores, in under 1 GB of memory;
   - *Approximate* (pynndescent): the default from a million cells (all slices together counting) when the time
     estimate gives it at most half the time of Exact on this kind of computer (the exact search grows with the square
     of the cells). That default comes from the computer's kind of exact search (GPU or CPU) and its memory, not from
     the runs timed on it, so it is the same every time on one computer. A choice you make for a sample is kept
     for it. Its result depends on the number of threads, so it always runs on 8 (also with fewer cores): a rerun
     gives the same labels with the same app version (Intel / AMD and Apple silicon may still differ slightly). Its code is compiled once per app start, in the background a few
     seconds after the app starts.
   - Every annotation keeps checksums of its steps (PCA, neighbors, first clusters, labels) in `base/fingerprints.json`
     and in the app's log, so that two runs can be compared step by step (a bug report carries them).
3. **Advanced** (folded; its line names the switches that are on): **Leave out spillover**, **Parallel
   clustering**, **Keep my regions, priors & corrections** (when an annotation is open: carried into the new one) and
   **Refine with the agent** (on by default: after annotating, the agent reviews the result round by round; with a
   tissue image it looks at the image each round before proposing, and the window says so when it did not).
   While a round is summed up, the agent reviews it, or the sample is annotated again after **Accept**, a window in
   the middle of the screen says so and keeps the rest of the app from being used (changing regions or priors
   meanwhile would change the annotation under the round); a message says when it is done. **Cancel** in it, at any
   time, stops the agent that reviews the round (only that one, when Claude Code and Codex are both open); a proposal
   it still sends is not taken, and **Agent review** asks again. The annotation can be stopped from it too.
   **All slices together** (a project) stays outside it.
   - **Leave out spillover** (marker genes, on by default): in imaging data a cell's outline also catches
     transcripts of its neighbors; on, a gene counts as detected in a cell only where its count is above a tenth of
     the mean count of its 6 nearest cells of the same slice. Turn it off to count every transcript in a cell's
     outline.
   - **Parallel clustering** (marker genes; automatic, on by default; a setting of this computer, for the agent's
     annotations too): the Leiden clusterings each level tries (4 resolutions) run at once in separate processes, as
     many as fit in the free memory left after what the annotation itself needs at its peak (each process about 1.8
     GB for 700,000 cells, 4.6 GB for 2 million). With too little free memory they run one after the other, as with
     the switch off. The same cell types either way; about 20% faster on large samples (708,983 cells: 227 s →
     184 s). The time estimate's details (hover) give the number of processes.
   - **Use protein / IF stains** (every method, on by default; shown for a sample with stains): CosMx and Xenium can
     measure protein or immunofluorescence stains per cell (CosMx: the `Mean.<stain>` columns of the cell metadata,
     e.g. PanCK, CD45, CD3; Xenium: the protein features of the cell feature matrix). They are read at import (older
     samples: when first annotated, if the import's files are still there) and kept with the sample. Each stain is
     made positive or negative per cell (Otsu's threshold on log intensity); each cell type's share of positive cells
     is read from the annotation itself, as two levels per stain (the types it is on in, and the others, so that a stain
     spilling into neighbors does not move cells between immune or stromal types); every cell's stains then reweigh
     its types (tempered). No stain needs to be matched to a type, and stains all types share (DAPI, membrane) change
     nothing. On two CosMx slides, leaving one stain out and using the others, the annotation agreed a little better
     with the one left out about as well or a little better (PanCK AUROC 0.962 → 0.962 and 0.966 → 0.966, CD45 unchanged);
     on a 790,000-cell colon slide 1.6% of the cells changed. The gain is small: the stains help most where the
     transcripts leave a cell between an epithelial and a non-epithelial type. A type that holds cells of another
     kind in the annotation (e.g. "Mast cells" half PanCK-positive) still teaches the stains that mixture. Annotations made before 0.2.61 keep their results.
4. Click **Annotate**.

The cells the marker step could not type get a type from their marker genes and then, round by round, from the cell
types around them (their 10 nearest cells), until the labels settle; the cells the marker step typed keep their own
expression. Annotations made before 0.2.57 keep their results.

**Time estimate.** Under Neighbors the app estimates how long the whole annotation will take here, for both choices
(hover for the steps), and the progress bar shows the time so far against that estimate. The estimate starts from a
short speed test of the computer and learns from every annotation run on it.

**Memory estimate.** The same line gives the memory the annotation needs at its peak (about 1.6 GB + 4.5 GB per
million cells + 1.35 times the counts; about 1.3 times that on a Mac, whose GPU shares the memory). When an annotation,
PCA + UMAP or niche run (one slice or all slices together) would need more than 80% of the computer's memory, the
app says so before it starts; running fewer slices at once keeps it within the memory.

**Stop** under Annotate ends a run at once and removes what it made: the annotation open before stays as it was. The
same Stop button appears under Run PCA + UMAP, Run niches, the Signaling run and Import (a stopped run puts back the
embedding or niches it would have replaced; a stopped import removes the samples it wrote).

The methods themselves are described in [Annotation methods](#6-annotation-methods).

### The map

- The result is drawn on the H&E: pan and zoom down to single cells.
- **The overview** at the bottom right shows the whole sample as the map does (the image, the cells in their colors
  and the region outlines), with the box of the current view.
- **Color by**: cell type, lineage, region, changes, conflicts, confidence, clusters, niche, trajectory, or **gene
  expression** (type any panel gene: cells are colored by its normalized expression, ln(1 + transcripts per 100 of the
  cell's transcripts) as in the analyses, on a color bar from yellow to dark red whose top is the 99th percentile of
  the cells it is detected in; in a project the highest of its slices', so a color means the same value on every
  slice; cells where it is not detected are faint gray and drawn under the others, and a clicked cell shows its
  count and value).
- Click a legend entry to show only that type; click a cell for its label, alternatives and region.
- Opacity (fully opaque by default), dot size, hide cells, hide H&E.
- **Screenshot view** (the camera button at the map's bottom right, above the overview, or the key **s**): every box
  and panel hidden, the legend too unless **Legend** is ticked (the box shows beside the button on hover; the choice
  is remembered), the map alone across the window. A note says for 3 seconds how to come back. The map only pans and
  zooms then (a click shows no cell; drawing tools are put down). The button itself is almost invisible; click it
  again, or press **Esc** or **s**, to bring everything back as it was.
- **Adjust** (the sliders icon beside the **Image** box, right of the agent's buttons): brightness and contrast of the image shown; a fluorescence image (DAPI, a protein
  / IF channel) also its display range (the raw values shown as black and white) and gamma. **Auto** goes back to the
  image's own range (its values from the 1st to the 99.7th percentile), **Reset** to all defaults. Each image and
  channel keeps its own settings in this browser; the project overview draws the images the same way.

### Regions

**Regions are drawn by you**; they start empty.

**Drawing** (the tools and keys of QuPath)

The Regions panel has a row of tools:

| Tool | Key | What it does |
|---|---|---|
| Move | M | Drag moves the map; a click shows the cell; **Alt** (Option) + click selects the region under it, Shift + click adds more |
| Rectangle | R | Drag a rectangle (Shift: a square) |
| Ellipse | O | Drag an ellipse (Shift: a circle) |
| Polygon | P | Click points |
| Pen | F | Hold the mouse button and drag to draw freehand |
| Brush | B | Paint the area |

A second click on the chosen tool, or **Esc**, lets go of it (back to Move; Esc first drops a shape not saved yet, after
asking). With Move, Esc closes the clicked cell's card and clears the selected regions. The chosen tool has a gray
background.

- A Brush stroke that starts on a region (inside it, or with the brush over its edge) changes **that
  region**, as in QuPath, imported outlines included; elsewhere it starts a **new shape**. Rectangle, Ellipse,
  Polygon and Pen add to the selected region, or start a new shape. Hold **Alt** (or turn on **−**) and the tools erase
  instead: brush with Alt over a region to take a piece out of it.
- On a large outline (thousands of points, e.g. from QuPath) the part in view follows the brush while you paint; the
  whole outline is updated when you let go (a fraction of a second).
- Nothing is saved until **Save** (Enter); a new shape is named then (an existing name adds it to that region).
  **Undo** (Backspace) takes back the last stroke, **Cancel** (Esc) drops the changes. Hold Space and drag to move
  the map while drawing; the wheel zooms. The slider sets the brush size (in screen pixels, so zooming in makes it
  finer).
- With the Pen, letting go of the mouse only pauses: the next stroke goes on from the end, until **Finish**,
  Enter or a click on the first point closes it. The outline is kept while you draw, so **Pause** (or another sample,
  or a reload) keeps it.

**Changing regions**

- A selected region (Alt + click on the map, or its row in the list; on an H&E only or with the cells hidden a plain
  click) is named above the list (Selected R3 (submucosa));
  paint over it with the Brush to add, hold Alt (or −) to erase, then **Save**. ✕ (or Esc) clears the
  selection. To delete a polygon or a whole region, use the trash on its row in the list.
- A region keeps its name and priors when its outline changes; its cells are recomputed, and Undo (the toolbar's)
  brings the old outline back. A shape cut in two keeps its id on the larger piece.
- A name can have several polygons; regions can be renamed, deleted, zoomed to and outlined. The trash on a
  region's row deletes the whole region (all its polygons) at once; the trash on a polygon's row only that polygon.
  Priors that use a deleted region keep applying to its cells, and Undo brings it back.
- Click a region's color square to choose one of 15 colors; outlines, cells colored by region and the legend follow,
  and the color stays with the region when it is renamed.
- The selected region is outlined in bright red, so no region is red: a red color (e.g. QuPath's "Tumor" class in an
  imported file) shows as orange or magenta.

**Which cells a region holds**

- Where outlines overlap the smaller one takes the cells, so a region drawn inside another (e.g. a follicle inside
  the mucosa) keeps its cells whichever was drawn first.
- Cells in no region are "unknown", and region priors never apply to them.
- Refer to regions by name when talking to Claude.

**Drawn by the agent.** Ask Claude in Claude Code to draw one ("draw the mucosa", "outline the lymphoid follicles",
"make a region of tiles F3:H6"). Claude computes the outline from where that tissue's cells lie, checks it on the H&E
and proposes it: the review window opens with the outline on the H&E, **Accept** adds the region (Undo takes it back),
then **edit** adjusts it. This needs the sample annotated (the outline follows where a lineage's cells form tissue);
before that, Claude can offer tiles of the grid.

**Before the first annotation.** A sample not annotated yet opens with its cells gray ("Not annotated"). Regions can
already be drawn, edited and imported there, and **Review** offers the registration (Spatial organization: the
cells on their nuclei, the local correction, torn pieces). **Embed** (PCA, UMAP, Leiden) and **Niche** (with NMF
programs as the cells' identity) run on the expression alone, so they work before annotating too; the UMAP is the
sample's, so it shows the cell types as soon as an annotation is open, and niches of NMF programs come along into
the first annotation. Compare, Signal and Trajectory need the cell types. The first annotation of the sample starts
with these regions.

**Priors.** The agent lists the annotation's priors (the user's words and how they were read) and removes one when
asked (`remove_constraint`, a new version); **Undo** takes back the last one added.

### Corrections and Undo

- Hand-labeled cells are locked and fine-tune the expression model (only the involved cell types can move), so similar
  cells elsewhere update too.
- Every step is a version. **Undo** takes back your last action; clicking it again goes further back (it never undoes
  the undo).
- One action is one version made in the app (an outline of the agent added as a region is one version, however many
  pieces it has), or all the versions the agent made for one request (its changes less than 90 s apart): they go back
  together.

### Export

**Export** saves one of the items below. Once the cells sit on their image (a registration file, or Align with
Agent), it is available before any annotation, for the registration and the cell positions; the cells table and
the notebook need an annotation.

- **Annotation report** (Markdown): **Open report…** shows the report the agent writes (see [Report](#report)),
  with the version it was written for; there the agent writes or updates it and **Save…** keeps it.
- **Cells table** (CSV, one row per cell): `cell_id`, `region`, `cell_type`, `lineage`, `level_1`… (the full type
  path), `confidence`, `expression_label`, `marker_cluster`, `hand_labeled`, and when computed `niche`, `leiden`,
  `umap_1`, `umap_2`; then `x_um`, `y_um`.
- **Registration** (CSV): the affine a11..ty that places the cells on the image now, whether it came from the file,
  Claude's alignment or a correction; it can be imported again.
- **Cell positions** (CSV: `cell_id`, `x_um`, `y_um`, `px`, `py`): every cell's place on the image as the app shows
  it. After a local correction or a piece move this is the complete placement, since local shifts and moved pieces
  are not part of the affine.
- **Regions** (GeoJSON): the outlines of the version in the image's full-resolution pixels, named by region with their
  colors, as QuPath writes annotations. Cells moved into a region without an outline are not in it.
- **Analysis notebook** (Jupyter), described below. **Annotation** chooses which of the sample's annotations it
  replays (the open one at the version shown, another at its latest version).
- **Reproduction guide for agents** (zip), described below: for an AI agent (or a person) who repeats the analysis
  without the app. Of the open annotation at the version shown.

**The analysis notebook** runs without this app.

- It needs the data files and `numpy pandas scipy scikit-learn python-igraph pynndescent umap-learn h5py matplotlib`
  (and `pillow` for Visium HD cells built from outlines). Its first code cell installs them with pip into the
  notebook's Python, with pynndescent, numba and igraph at the app's versions (they change the clusters).
- It reads the cells from the original files of every platform as the import did (Xenium, h5ad, CosMx, MERSCOPE,
  Visium HD cells or bins, Stereo-seq cells or bins) and applies the sample's filter when it has one.
- Standard steps are plain code: reading the cells, the registration affine and the corrections made in the app
  (replayed in order), PCA / neighbors / Leiden / UMAP, NMF niches, figures, the table. It also replays the
  annotation's last trajectory from its cells.
- The app's annotation algorithm (marker clustering, expression model, priors) is carried as source code in a folded
  cell and replayed with this annotation's marker list, regions, priors, corrections and re-clusterings.
- The results at export time are filled in, and a rerun checks that labels, Leiden clusters and niches come out the
  same: identical on any computer for annotations made with exact neighbors; with approximate neighbors, identical
  with the pynndescent and numba versions named in the notebook; annotations made before v0.2.22 (no choice of
  neighbors) only on the same kind of machine. UMAP coordinates differ slightly (all cores).
- **Save project…** (under **Save notebook…**, when a project was annotated with **All slices together**):
  choose the **Project** and when its slices were **Annotated together**; each slice's annotation from that run goes
  in (a slice annotated again on its own later does not change it), listed under the choice. One notebook of every
  slice. It reads and places each slice as above, runs the joint marker step and expression model
  on all cells together, then each slice's own regions, priors, corrections and re-clusterings, and checks the labels
  slice by slice; then the joint PCA / UMAP (with Harmony when it was used: `harmonypy`, or the app's NumPy Harmony
  for an analysis made on Windows) and the joint niches, checked against the app. A slice's own notebook of a joint
  annotation replays it on that slice alone, so it says its labels can differ. Agent tool: `export_notebook` with
  `scope="project"`.

**The reproduction guide for agents** is one zip, `<slice>_v<version>_reproduce.zip`:

- `REPRODUCE.md`, written for an AI agent: how to use it (the exact route: run the notebook or install the same
  version of `stagent`; the re-implementation route), then every step in order: the software and package versions,
  the input files (path, size, SHA-256), the cell filter, the placement on the image, the annotation (marker list,
  settings, the Leiden resolution used at every level, regions, priors, corrections, re-clusterings, the types without
  cells), PCA / UMAP / Leiden, niches, the slices' and regions' groupings, every analysis kept with the annotation
  (DE genes, top genes, composition, DESeq2, spatially variable genes, programs, cell-cell communication,
  co-localization, trajectories) with its request, how the figures are drawn (coordinates, colors, the gene color
  scale) and what affects determinism. Each step links to its code in the public source at the commit of this build
  and gives the results to check a replay against (cells per type, Leiden cluster and niche sizes, each analysis's
  headline). An appendix quotes the source's own description of each algorithm used.
- `manifest.json`: the same as data, with the checks.
- `data/`: the cells table, the marker list (text and CSV), `regions.geojson`, `registration.csv`,
  `cell_positions.csv`, `corrections.csv`, `state.json`, `CHANGELOG.md`, `types_not_found.csv`, each kept analysis as
  `results/<kind>.json` with its full table `results/<kind>.csv`, `analyses_log.json` (the last 30 runs), every
  trajectory's per-cell position (`trajectory_<method>.csv`) and `colors.json` (the map's colors of cell types,
  lineages, niches, Leiden clusters and regions, and the gene color scale).
- `analysis.ipynb` with **Include the notebook** (on by default).

The counts and images are not copied (they can be large); the guide names their files with size and checksum.

### Review

**Review** (the bar on the map) asks which part of the analysis the agent should review: **Annotation**,
**Spatial organization**, **Embedding**, **Niches**, **Compare** or **Signaling**. The last four appear once they have
been run; Compare and Signaling review the analyses you ran in those tabs, which the app logs for the agent.

**How the agent reviews**

1. It looks only at that part and drafts its advice (`draft_advice`). For **Annotation** and **Spatial organization**
   it first reads the app's tissue priors of the organ (`tissue_priors`, from
   [tissue_priors.md](../stagent/data/priors/tissue_priors.md)): where each cell type lies, with its exceptions, and
   the compartments to draw. It checks the cell types and the drawn regions against them and names the rule (e.g.
   COL-01) in its advice. The organ is the one given for the sample, else that of the built-in marker list the cell
   types come from, else the one the sample's name or description names; with none, the agent says which organ it
   assumed from the cell types, or that it reviewed without the priors.
   **Prior** (beside Review) shows the organ chosen and its priors, one line each (hover for the whole statement
   and its rule). **×** removes a prior that does not hold for your tissue (**Removed** puts it back); the box below
   adds one in your own words, and the agent writes its rule in the background (with no agent connected, at the
   next Review). Choose another organ, or **another organ…** for one the app does not cover. The organ is kept for
   the sample, and your changes to an organ's priors for every sample of that organ in this data folder; the
   agent's reviews and its H&E outlines use them. **Restore default** goes back to the app's priors.
2. It checks every draft as a skeptical reviewer: it reruns the tool that would confirm or refute it, looks at the
   figure on the H&E and weighs other explanations (spillover, segmentation, batch, too few cells, panel limits), and
   records `check_advice`.
3. Only the drafts that hold up reach the Review panel, each with what was checked ("✓ checked: ..."). The dropped
   ones are folded under "Dropped by the agent after checking" with the reason.

The panel's menu switches between the parts (with the number of open items of each); **Show panel** in the dialog
opens a part without asking the agent. Advice changes nothing until you click; **dismiss** hides it.

**What each part covers**

- *Annotation*:
  - computed marker checks (markers that are weak or unspecific in their cells, negative markers that are detected,
    genes of Unassigned cells) and areas to check (cells of sheet-forming types, such as epithelium or smooth muscle,
    apart from their own lineage), outlined on the map;
  - the agent checks every candidate on the H&E and with marker biology (`record_review`); afterwards only the real
    problems are shown, each with its reason (false alarms are folded away). Verdicts carry over to later versions,
    so only new candidates are checked again; **solve** removes an item you have dealt with;
  - when the labels changed since its last look, it also gives advice on *Cell types* (types to merge, split or add:
    **open in Markers…** for a revised list, **ask the agent** for a re-clustering), *Sample context* and *Technical*
    problems (low-quality tiles, marker spillover next to the epithelium, and the registration, below).
- *Spatial organization*: compartments (outlines of the mucosa, muscularis or lymphoid follicles, computed from where a
  lineage forms tissue and checked on the H&E; **add region**, then **add prior…** for the prior that uses it), and
  gradients and neighbors, found or contradicted (**add prior…**).
- *Embedding*: Leiden clusters against the cell types (mixed clusters, types split over clusters) and, for a joint
  embedding, clusters made of one slice (`embedding_facts`, `show_embedding`); **put in Embed** fills in suggested
  settings.
- *Niches*: what each niche is on the H&E, names (**name the niches**), k and the number of niches (**put in Niche**).
- *Compare* and *Signaling*: what the DE genes, compositions or interactions you looked at mean, the caveats (replicate
  slices, spillover, panel coverage) and the analysis that would settle a question (**put in Compare / Signal**);
  **show on map** colors the map by a gene or a signal.

### Registration check and corrections

Part of the Annotation and Spatial organization reviews.

- **The check** correlates the nuclei on the H&E (hematoxylin) or DAPI with the cell centroids in windows across the
  section and fits an affine.
- **correct registration…** moves every cell onto its nucleus (regions keep their cells; **undo correction** puts them
  back). On SCP2927 section 147328 it found a 0.28% scale mismatch (cells up to 30 um off their nuclei at the corners);
  after the correction the windows agree within 0.5 um.
- **Local correction**: where the H&E is warped, a smooth shift field is added on top of the affine. The 200 um
  windows look up to 25 um away, so a second pass of 600 um windows (up to 100 um) finds larger shifts: those areas
  are moved first and measured again (they show as dashed *large shift* areas in the agent's figure). In a test, a 70
  um bump (Gaussian, sigma 250 um) was corrected to 2 um; a narrower one (sigma 150 um) only to 31 um (correcting
  twice does not help there). A torn or folded piece of tissue cannot be followed by a smooth field.
- Every correction is measured anew on the cells as they are, so correcting again refines the last one.
- **Torn, turned or folded pieces** (cells beside a piece of tissue that holds no cells): outline the piece's cells
  as a region and ask the agent to move it. It searches the rotation, shift (up to 300 um) and mirroring (a folded
  piece shows its back) that put the cells on the nuclei and on the tissue no other cell covers, and proposes the move
  with its figure in the review window (cyan: the cells now, yellow: moved).
  - In tests, pieces 160-600 um across torn off by up to 300 um and turned by up to 180 degrees, mirrored or not, were
    put back within 1-6 um.
  - A fit that is no better than where the cells are, or as good elsewhere, is not proposed: a folded piece out of
    focus shows no nuclei to match.
  - The cells keep their region (the outline stays where it was drawn); the agent can undo the last piece move, and
    **undo correction** undoes all.

### Help and About

**?** (top of the toolbar on the right) has four pages:

- **How to use**: every control.
- **Agent**: what to ask the agent and what comes back (start, data in, alignment, marker lists, priors and
  corrections, regions, analyses, review, reports), with example requests.
- **Methods**: the algorithm of every analysis (data, registration, regions, annotation, embedding, niches, compare,
  signal, trajectory, review).
- **About**: the build, the data folder, whether Claude Code and Codex were found and when the agent last used the tools, with a
  button that copies these details. It also holds the settings below.

**Updates** (desktop app). The app asks GitHub for a newer release when it starts and every hour while it stays
open (also right after the computer wakes from sleep), and offers one by itself at most once a day (**Later** waits until the next day). **Check for updates** in About
asks now and always shows it. Without an internet connection nothing is shown. While a newer version waits, an
**Update** button stays beside **?** (and at the top of the folded toolbar) and opens the window.

- The window shows the notes of every release since the installed one, newest first; **Download and install** fetches the installer in the background.
- **Install and restart** closes the app, puts the new version in its place (macOS: the STAnnotator.app it runs from;
  Windows: the installer, silently, into the same folder) and opens it again. The data folder and the settings stay.
- **Skip this version** stops offering it (and hides the Update button for it).
- A copy run from source is pointed to the release page instead.

**Data folder** (desktop app on this computer).

- **Open** beside the data folder shows it in Explorer / Finder.
- **Change…** picks another folder (another drive) for the data from the next start: **Copy my data there** copies the
  samples and annotations (in the background, with Stop; the old folder stays as it was), or **Use it as it is**
  (empty, or the data folder of an earlier installation).
- The choice is kept in `%APPDATA%\STAnnotator\settings.json` (macOS: `~/Library/Application Support/STAnnotator/`,
  Linux: `~/.config/stagent/`); the `STAGENT_HOME` environment variable, when set, takes precedence.

**Usage sharing** (desktop app) and the daily count: see [Troubleshooting](#usage-sharing).

### Storage, Reset analysis and Remove all samples

- **Caches** of the data folder (figures, exports, the expression model of earlier versions, saved files waiting for
  their download, converted R files, alignment figures: all made again when needed) stay under a limit, 5 GB by
  default: past it the oldest go first (checked every 10 minutes). About shows their size, sets the limit and clears
  them.
- **Trash** (`trash/` of the data folder: what Reset analysis, Remove, Remove project, a replacing import and the cell filter moved away, one folder per
  removal) has a limit of its own, 10 GB by default: past it the oldest removals are deleted for good. About shows its
  size, sets the limit and empties it.
- **Reset analysis** removes every annotation and chat of the selected sample (moved to `<data folder>/trash/`); in a project,
  of this slice or of all slices, and optionally the PCA / UMAP and Leiden clusters too (they are computed from the
  expression alone and stay otherwise).
- **Remove all samples** (bottom of the toolbar, desktop app) deletes every sample with all its annotations and chats for
  good, to import from scratch (it cannot be undone); marker lists stay. The agent (Claude Code) the app opened is
  closed with them.

## 5. Analyses

The steps of the **Analysis** tab after Type. Each has **Ask Agent** to interpret its result.

### Embedding (Embed)

- **Run PCA + UMAP** computes a PCA, a UMAP and Leiden clusters of the sample from expression only (shared by all its
  annotations). About 40–50 s for 356,629 cells: the kNN graph comes from the fast GPU / pynndescent search and is
  handed to UMAP, which starts from PC1/PC2 and runs on all cores.
- **Show UMAP** shows it under the button, in the panel (UMAP or PC1/PC2, colored as the map, by cell type, Leiden cluster or
  niche).
- **Select** (or Shift-drag) draws around cells: they light up on the spatial map and the rest turn gray; **Show on
  map** zooms there.
- Leiden clusters are also a *Color by* option.

### Niche

Places where cells of similar make-up live together.

- **How**: every cell gets an identity, its weights on NMF gene programs (*Identity: NMF programs*, independent of the
  annotation) or its cell type. The identities are averaged over the cell and its *k* nearest cells and clustered
  (k-means) into the chosen number of niches.
- **Run niches** uses one k everywhere (**k: Set k**). With **k: Agent chooses** the same button asks the agent to
  choose k per drawn region from cell density and cell types (or a radius, so neighborhoods cover a similar stretch of
  tissue in dense and sparse areas), run it and name the niches.
- **Result**: *Color by: niche* (names in the legend) and a `niche` column in Export CSV.
- On SCP2927 section 147328 (356,629 cells) a run takes about 6 s (1.5 s once the NMF is cached), and the 8 niches
  match the tissue layers (surface epithelium, crypt base, lamina propria, lymphoid follicles, muscularis mucosae,
  muscularis propria, submucosal vessels and stroma).

### Compare

For this slice, or all slices of a project pooled.

**DE genes**: the genes that differ between one group and the other cells (or another group).

- A group is a cell type, lineage, region, niche, Leiden cluster, the cells selected in the UMAP window, a slice, or a
  value of a slice metadata column such as condition. **Only within** restricts both sides (e.g. fibroblasts in the
  mucosa vs fibroblasts elsewhere).
- Test: Wilcoxon rank-sum on log-normalized expression (up to 20,000 random cells per side; means and detection on all
  cells); genes ranked by AUC with log2 fold change and FDR.
- With pooled slices, the change is checked in every slice that has both groups, or, when the groups are different
  slices, every slice of the group against every slice of the reference. With one slice per side the app says that a
  slice effect cannot be told from a group effect.
- Group **All** runs this for every group of the grouping at once, each against the other cells (groups under 30 cells
  skipped; up to 5,000 cells per side in the test, so that many groups take seconds to a minute or two): the top up
  and down genes of each group, and every group's genes in Save CSV (column `group`).

**DESeq2** (all slices of a project only): the same kind of comparison, done the way DESeq2 is meant to be used, on
pseudobulk counts with replicates.

- The raw counts of each side are summed per **replicate**: a slice, or a patient / donor (a slice metadata column
  with one value per slice; the app picks a column named like patient, donor or subject when there is one, so that
  a patient's slices form one sample). A replicate with fewer than 30 cells on a side is left out.
- It needs at least 2 replicates on each side (3 or more are better); one slice has no replicates, so DESeq2 is not
  offered there (use DE genes).
- When the same replicates hold both sides (e.g. mucosa vs submucosa in the same slices) the design is paired,
  `~ replicate + side`; when the sides are different slices or patients (e.g. condition A vs B), `~ side`.
- The result: up and down genes by adjusted p (< 0.05) with log2 fold change and its standard error, mean normalized
  counts per side, and the pseudobulk samples used (**Samples**). Save CSV has every gene tested. It runs PyDESeq2.
- **Dot plot**: the top up and down genes in the cells of the two sides (as for DE genes); **Volcano**: every gene
  tested, log2 fold change against −log10 adjusted p, the strongest named (click a name to color the map). Save
  figure… writes either as PDF.

**Top genes**: every group against the rest (what sets each niche or cluster apart).

**Composition**: how one grouping splits over another (cell types per niche, niches per region, niches per slice or per
condition, with every slice's own bar), as shares or as log2 enrichment over independence.

- **Test** (all slices, Rows a condition column with one value per slice): whether each cell type (or niche, ...)
  makes up a different share of the cells between the conditions, with the **Replicates** (slices, or patients) as
  the samples, as propeller: each replicate's shares, arcsine-square-root transformed, a linear model per type with
  the variances moderated across types (as limma); two conditions give a moderated t and the log2 ratio of the mean
  shares, more give an F; FDR by Benjamini-Hochberg. It needs 2 or more replicates per condition (3 or more is
  better); replicates under 20 cells are left out. Save CSV keeps the test table.
- On simulated slices (15 types, 3 vs 3 slices) p < 0.05 came out in 4% of unchanged types, and a type 3 times as
  common in one condition was found (FDR < 0.05) in about 90% of runs, 2 times in about half.

**Spatial genes**: genes whose expression forms patches or gradients in the tissue, by Moran's I of each gene over
every cell's 10 nearest cells (slice by slice; 0 = no pattern, near 1 = smooth patches; ranked by I, since with many
cells nearly every pattern is significant).

- **Beyond cell types** (on by default) takes each gene's mean in every cell type out first, so the list shows the
  patterns the cell type composition does not explain (a gradient along the crypt, an inflamed patch); off, the list
  is mostly the cell types' own markers. **Only within** looks inside one type, region or niche.
- All slices: each slice on its own, then the cells-weighted mean I, a combined z and in how many slices each gene is
  among the top. Click a gene to color the map by it.
- On SCP2927 147328 (356,629 cells, 480 genes) it takes about 2 s; beyond the cell types it lists GREM1 (the crypt
  base), DUOX2, DUOXA2, LCN2 and CXCL10 (inflamed epithelium) and FDCSP (follicles).

**Programs**: a gene program's score in every cell: the mean log-normalized expression of its genes minus that of
expression-matched control genes (as scanpy's `score_genes`); above 0 is higher than background. Built in:
proliferation, interferon type I and gamma responses, hypoxia, inflammation (TNF / NF-kB), antigen presentation
(MHC-II), cytotoxicity, T cell exhaustion, EMT, fibrosis / ECM, endothelial activation, stress / immediate early
(short marker sets; human and mouse names match); or **Your genes…**. The result gives the mean and the share above
background per group; **Show on map** colors the cells by the score (the color menu keeps "program: <name>"): at or
below background in faint gray, above it on a color bar from yellow to dark red whose top is the 99th percentile of
the cells above background; in a project the highest of its slices' (each slice's latest scoring), so a color means
the same score on every slice (the legend says "one scale on all N slices"; also in Overview of the project). A program needs 3 of its genes in the panel; the result names those it
used and those missing.

**Dot plot** (DE genes and Top genes): one row per group, dot size = share of cells detecting the gene, color = its
mean expression scaled per gene. For one DE comparison only its two sides (the group and the reference or all other
cells). The number in the window sets how many genes the table and the plot show (DE: 5–60, the plot the top N up and
down; DE of All: 1–30 per group; Top genes: 1–15 per group).

**Buttons**

- **Save figure…** writes the plot as PDF; **Save CSV…** keeps the full table.
- A click on a gene colors the map by it.
- **Last result** reopens the last result of the analysis chosen in the tab (DE genes, DESeq2, Top genes or
  Composition).
  It also shows an analysis the agent ran, and an analysis of all slices on each slice of the project.
- **Ask Agent** asks the agent to interpret the result (it calls the same analysis through `de_genes`, `deseq2`,
  `group_markers` or `composition`).

On SCP2927 (559,539 cells, 480 genes) a DE run takes 1-2 s and the top genes of 8 niches about 10 s.

### Signal

Cell-cell communication, for this slice or all slices of a project pooled.

**Ligand-receptor pairs**

- CellChatDB v2 (pathways and the kind of signaling), CellPhoneDB v5 (human) and the OmniPath consensus that LIANA uses
  (CellPhoneDB, CellChatDB, ICELLNET, connectomeDB2020, CellTalkDB), merged into `stagent/data/lr_human.csv.gz`
  (6,521 pairs) and `lr_mouse.csv.gz` (5,792) by `python -m stagent.lr_resource`; or one of them, or your own CSV
  (agent tools).
- A pair counts when every gene of the ligand and receptor is in the panel (complexes have several subunits; a
  complex's level is its lowest subunit): 109 pairs for the 480-gene Xenium IBD panel, about 1,200 for the 990-gene
  MERFISH mouse colon panel.
- Small-molecule signals (an enzyme stands in for the molecule) are off unless switched on.

**Scoring** at single-cell resolution: neighbor pairs are actual cells, never across slices.

- Contact signals: cells within 15 µm. Secreted and ECM signals: the 30 nearest cells within 50 µm, weighted by a
  Gaussian of the distance.
- The score of sender group A → receiver group B is the mean of ligand (sender) × receptor (receiver) over their
  neighbor pairs (log-normalized expression).
- It is tested against random group labels (the CellPhoneDB idea) with a z-score that counts distinct cells rather
  than pairs (on SCP2927 it is more conservative than 100 label permutations), FDR over all tests. Tested only when
  the ligand is detected in 10% of A and the receptor in 10% of B.
- Colocalization above 1 means the expressing cells sit together more than the group averages imply.

**Results**

- **Interactions**: score, specificity, colocalization, detection, neighbor pairs, FDR.
- **Bubble plot**: the strongest interactions over the sender → receiver pairs (color: score, size: FDR, hollow: not
  significant).
- **Network**: sender × receiver.
- **Circle plot**: arrows from sender to receiver groups as wide as their number of significant interactions (the
  number sets how many links).
- **Pathways**.
- **Save figure…** writes a plot as PDF.
- **show on map** colors the cells by their part in one signal: sending it (its ligand × the receptor around it;
  blue), receiving it (its receptor × the ligand around it; red), both (purple), or only weakly (above / below the
  median of the cells with that signal); a legend entry shows one role alone. On SCP2927 section 147328, CCL19 → CCR7
  is received in the lymphoid follicles.
- **Compare groups** runs it per condition, slice, region or niche (largest differences first, as a table or a bubble
  plot with one column per group; with one slice per group the app says a slice effect cannot be told apart).
- **Last result** reopens the last Interactions or Compare groups result.

Agent tools: `cell_communication`, `compare_communication`, `show_communication` (the signal on the H&E). A run on
356,629 cells takes about 10 s.

### Trajectory

The order of cells and the genes that change along it, for this slice or all slices of a project pooled, optionally
only within a subset (**Only within**, e.g. one lineage).

**Methods**

- **Spatial axis**: each cell's place between two groups of cells of any grouping (cell types, regions, niches), t =
  d_From / (d_From + d_To) with d the distance to the nearest cell of the group in the same slice: 0 at From, 1 at To.
  Without To, the distance to From in um. E.g. the crypt axis from stem cells to colonocytes, or portal to central
  regions in the liver. Under a second for 100,000 cells.
- **Pseudotime**: diffusion pseudotime (Haghverdi et al. 2016): a diffusion map of the neighbor graph of the cells'
  PCA (15 neighbors, adaptive Gaussian kernel, density-normalized, 10 components), and t = the diffusion distance from
  the root group's mean, scaled to 0..1.
  - Up to 1,000,000 cells the graph holds every cell; above, a random sample (the same for every root), and the other
    cells take the mean t of their neighbors that have one. Cells the root does not reach get none.
  - About 3 s for 97,000 epithelial cells, 17 s for all 356,000 cells of a section (with or without space). The PCA,
    graphs and diffusion maps are kept, so another root, weight of space or composition on the same cells takes about
    a second (5 s for 356,000 cells).
- **Expression + space**: the same on W = (1 - w) W_expression + w W_space, the spatial graph joining each cell's 15
  nearest cells in the tissue; **Weight of space** w from 0 (expression only) to 1 (the tissue alone).

**Genes along it**: each gene's correlation with the rank of t (rising, falling) and its mean in 20 bins of equal cell
numbers; the share of its variance between bins (eta squared) finds genes that peak in the middle and fall again on
both sides (transient).

**Results**

- **Gene heatmap**: z-scores of the bin means, genes in the order of their peak.
- **Genes**: r, eta squared, peak t, % cells; a click colors the map by the gene.
- **Composition** along it: shares of a grouping per bin.
- **Save CSV…** (every gene), **Save figure…**, **Ask Agent**.
- **Show on the map** colors the cells in ten steps of t (Color by: trajectory: spatial axis, pseudotime or
  expression + space).
- The three methods are kept apart: each has its own last result (**Last result** opens the one of the method chosen),
  its own color on the map, and its own section in the exported notebook, which replays it from its cells with the
  same code. A saved annotation carries them.

On SCP2927 section 147328 the epithelial cells ordered from stem cells rise in APOB, FABP2, CYP3A4, fall in OLFM4, GPX2,
LGR5, and MKI67, TOP2A, RRM2 peak in between (the transit-amplifying zone). An axis or a root sets the order: a
gradient along a spatial axis is position, not time, and spillover from neighboring cells follows the axis too.

Agent tool: `trajectory`.

### Report

**Export** › **Open report…** shows the annotation report the agent writes (**Ask Agent to write it**): sample,
method and inputs, composition, compartments, quality and open questions, from the tools' facts. **Save…** writes it
as Markdown.

## 6. Annotation methods

### Load existing

A CSV (or TSV) with one row per cell: the cell id as in the sample (h5ad obs names or the Xenium `cell_id`), the cell
type, and optionally a lineage column; the dialog guesses the columns and shows how many cells match.

- Its labels become the annotation (cells not in the file are Unassigned).
- An expression model trained on them adds a confidence per cell and lets priors and corrections act.
- A CSV exported by the app can be loaded back.

Example: `share/celltype.csv` holds the published cell types of SCP2927 section 147328 (`cell_id, cell_type,
lineage`).

### Single-cell reference (like CellTypist)

Give a labeled single-cell h5ad (or a Seurat / SingleCellExperiment `.rds`) of the same tissue, its cell type column,
and optionally a coarser group column (used as lineages for colors and priors).

- A multinomial logistic regression is trained on up to 3,000 reference cells per label, on the genes the reference
  shares with the panel, and labels every cell. Both sides are normalized on the shared genes only, so a
  whole-transcriptome reference fits a panel of a few hundred genes.
- Raw counts are read from `layers["counts"]`, `raw.X` or `X` (log-normalized values are converted back), and gene
  names from the var index or the var column that matches the panel best (e.g. `feature_name` next to Ensembl ids).
- *Majority voting* over-clusters the sample and lets each cluster agree on one label.
- Hand corrections fine-tune the classifier (replaying the reference cells).

Example: a reference built from three other SCP2927 sections labeled section 147328 with 80% agreement on 56 fine types
and 97% on the five lineages (98% with majority voting); a reference from another platform (scRNA-seq) will agree
less.

### Marker genes

A hierarchical marker list. The text format (indent two spaces per level; the CSV in [Marker lists](#2-marker-lists)
is equivalent):

```
# Name: GENE+ GENE- A|B+    (+ expressed, - not expressed, A|B+ = any of A or B)
Epithelial: EPCAM+ KRT8+
  Absorptive: CA1|SLC26A3+ SPINK4-
    BEST4+ colonocytes: BEST4+ OTOP2+
T and NK cells: CD3E|NKG7+ EPCAM-
  CD4 T cells: CD4+ CD8A-
```

Claude can draft a list from the sample's panel genes and checks it before use.

**Top-down annotation.** At each level the parent's cells are re-clustered (PCA, kNN graph, Leiden; the resolution is
chosen per level from 0.5 / 1 / 2 / 4 as the one whose clusters the markers assign best). Each cluster is scored
against the child types' markers and assigned only if the best score and its margin are high enough.

**Cell types are the leaves of the tree** (plus "Unassigned"). A type with subtypes is a lineage, usable in priors but
never a label, so the subtypes of a type should cover all its cells (add a catch-all subtype where needed).

**Expression model.** The leaf labels train an expression model (multinomial logistic regression) on the sample's own
cells, which labels the cells the marker step left at a parent level within their lineage.

**Priors** reweight its probabilities:

| kind | condition | example |
|---|---|---|
| `region` | cell lies in one of the named regions | epithelial cells only in the mucosa |
| `depth` | within a distance of the epithelium (estimated from EPCAM/KRT8) | goblet cells within 30 um of the epithelium |
| `neighborhood` | a fraction of the 15 nearest cells are given types | Tfh cells next to B cells |

Each works as `only`, `exclude` or `enrich` with strength `strong` / `moderate` / `weak`.

**Changing the result**

- Local re-clustering ("this cluster is mixed") re-clusters one cluster or level, is previewed, and keeps regions,
  priors and corrections. A cluster's markers are scored against the other clusters of its level, as in the first run;
  the clusters it replaces leave the list; a cluster under 60 cells is labeled rather than re-clustered.
- To add or remove types, revise the marker list and Annotate again with "Keep my regions, priors & corrections" (under Advanced).

### Review

Claude reviews an annotation with three kinds of evidence:

- *Markers*: for every lineage and cell type, how often each listed marker is detected in its cells compared with its
  siblings, flags (weak, not specific, negative marker detected), and the genes that actually separate those cells in
  this sample; Unassigned cells are described the same way.
- *Space*: a whole-sample overview (H&E with a lettered tile grid next to the lineage map) and computed candidate
  areas, i.e. tiles where cells of a type that forms sheets sit apart from their own lineage, at least 3x more than
  expected from cell density.
- *Biology*: Claude's knowledge of the tissue, cell types and histology, which also tells real structures (vascular
  smooth muscle, muscularis mucosae, deep crypts in IBD) from mislabels.

Nothing changes until the user agrees.

Example (SCP2927 section 146685, ulcerative colitis, scored afterwards against the dataset's own labels): the review
found that 15,514 Unassigned cells expressed CD177, CSF3R and S100A12 (neutrophils missing the myeloid markers) and
that the "dendritic cells" had macrophage genes (C1QC, LYVE1, MS4A7). With the revised markers, Unassigned cells fell
to 195, 97% of the dataset's neutrophils were labeled neutrophils (15% before), and lineage agreement rose from 91.4%
to 98.6%.

## 7. Performance

- Everything runs on the CPU. Installed from source with PyTorch (`gpu` extra), the marker step's exact neighbor
  search uses an NVIDIA or Apple GPU (the same neighbors, only faster). The macOS app runs that search on the Apple
  GPU through MLX (macOS 14 or later), also with the same neighbors.
- The exact neighbor search takes about 9 s for 188,644 cells and under a minute for 400,000 cells on 8 CPU cores.
  The Type tab shows the estimate of the whole annotation for the sample and computer at hand.
- A correction or a local re-clustering takes a few seconds.
- With **Parallel clustering** (Type tab; automatic, on by default), the Leiden clusterings a level tries run at
  once in separate processes when the memory free allows (about 1.8 GB each for 700,000 cells; the same clusters as
  one after the other). `STAGENT_LEIDEN_PARALLEL=1` turns it on and `=0` off whatever the switch says; in your own Python
  scripts it runs only with `STAGENT_LEIDEN_PARALLEL=1` and the annotation under `if __name__ == "__main__":` (a
  started process imports the script again).
- The viewer draws the cells with WebGL, so panning, zooming and changing colors are immediate.

## 8. Troubleshooting

### Reporting a bug

Something went wrong with the agent or the app: click the bug icon (top right, between **?** and **›**).

1. Describe the bug (what you did, what happened, what you expected) and optionally give your name or email.
   Screenshots help with anything you can see: add up to 3 with **Add screenshot…**, or drop or paste them into the
   dialog (any size).
2. **What goes in the report** lists each part and lets you leave it out. The report adds, from the last 1 to 30 days
   (3 by default):
   - your conversations with the agent (Claude Code's or Codex's own records of them, images and account ids left out);
   - every call of the app's tools by the agent (arguments, results, or errors with where in the code they happened);
   - the changes it proposed and what became of them;
   - the open annotation's history (versions, priors, corrections, analyses run; only the latest 10 versions) and its
     sample's description (platform, cells, genes, image, registration);
   - errors in the app's window (scripts, failed requests) and the end of the app's logs.

   It holds no expression data or cell tables, and no images but your screenshots; conversations can include file
   paths, gene names and numbers the agent read.
3. Send it:
   - **Upload to the developers** sends it to the developers' Google Drive folder (the installed app knows where; run
     from source, it asks once for the upload link the developers gave you). Each screenshot goes as a file of its own
     next to the report; one file can be up to 35 MB;
   - **Save to file…** keeps it on this computer to send yourself (privately: an issue on GitHub is public).

With the app working on a server, the report is made there and this computer's conversations and log are added to it.

### Usage sharing

During testing, the desktop app asks once whether it may send the developers a report of its use every 3 days.

- The contents are those of a bug report, for the time since the last one; nothing is sent when the app was not used.
  They include the analyses run in the app in that time, in every annotation (their kind, settings, time taken and
  whether they finished; not their results).
- The reports carry a random id of the installation, not the user's name.
- **?** → **About** → **Usage sharing** shows when the last one was sent, turns it off or on, and sends one now.

**Daily count.** Once a day the desktop app sends the developers its random installation id, its version and the
system (macOS or Windows), nothing else, so they know how many installations are in use. It does not depend on usage
sharing.

### Common problems

- **The app does not open**: see its log, `~/Library/Caches/STAnnotator/app.log` on macOS and
  `%LOCALAPPDATA%\STAnnotator\app.log` on Windows (`<data folder>/app.log` when run from source). Run
  `.venv/bin/stagent app` in a terminal to see errors, or `--browser` to use the browser. The web viewer logs to
  `<data folder>/viewer.log`.
- **Claude Code does not open**: it must be installed and logged in (`claude` works in Terminal). By hand:
  `cd ~/stagent/claude_workspace && claude --mcp-config stagent_mcp.json`.
- **Codex does not open, or does not answer**: it must be installed and logged in (`codex` works in Terminal), and the
  model in `~/.codex/config.toml` must be one your account can use ([Codex setup](CODEX.md)).
- **Import says too few cells land on the H&E**: check the registration file, `--section`, and that the cell
  coordinates are in micrometers.

## Other clients

- Claude Code without the app: `claude mcp add stagent -e STAGENT_HOME=$HOME/stagent -- $PWD/.venv/bin/python -m stagent.mcp_server`
  (run in this folder). `.claude/skills/spatial-annotation/` holds the agent's working rules for Claude Code.
- Shared server: the viewer binds to localhost only. Others reach it through an SSH tunnel
  (`ssh -N -L 8765:localhost:8765 <user>@<server>`), then open http://localhost:8765. The conflict review page for
  pathologists is at http://localhost:8765/review (verdict keys 1-6, rules form, CSV download).

## On Windows

- The installer and the app are not signed yet: Windows asks once (**More info → Run anyway**).
- **Agent** opens Claude Code in its own console window. A request sent while it is open reopens it with the
  request (`claude --continue`, the same conversation), since text cannot be typed into another console.
- Sample names are limited to 100 characters (Windows' 260-character paths).
- Harmony in a project's **Run PCA + UMAP** uses `stagent/harmony.py`, a NumPy version of harmonypy 2.1.0 (which has
  no Windows build): on two slices of 559,539 cells about 20 s, and the same neighbors as harmonypy up to its
  randomness.
- The app writes its start-up log to `%LOCALAPPDATA%\STAnnotator\app.log`; the data folder chosen in the installer is
  kept in `%APPDATA%\STAnnotator\settings.json`.

## Layout

```
stagent/     Python package
  cli.py           stagent app / make-app / import / import-xenium / samples / viewer / mcp
  desktop.py       the desktop app (pywebview window around the local server)
  claudelink.py    connection to the user's Claude Code; viewer <-> agent handoff files
  importer.py      Xenium files (or output folder), or h5ad / RDS + H&E + registration -> sample bundle
  rds.py           R data files (.rds / .rda) read without R: Seurat, SpatialExperiment -> cells, genes, counts, xy
  markers.py       marker list parsing, hierarchical Leiden annotation, re-clustering
  model.py         expression model (training, fine-tuning on corrections)
  constraints.py   priors and Bayesian reweighting
  session.py       sessions, append-only versions, corrections, export
  regions.py       user-drawn regions
  conflicts.py     conflict detection and grouping
  plausibility.py  review of the spatial layout: tile grid, candidate areas, overview figures, area suggestions
  markerqc.py      review of the markers: support per node, flags, top genes, marker list proposals
  mcp_server.py    MCP tools (Claude Code)
  webapp.py        viewer, review page, chat box
  autoshare.py     usage sharing during testing (with the user's consent); the daily count
  report.py        bug reports: contents, upload
  updater.py       the desktop app's updates
  data/            app icon, built-in marker lists (organs/), ligand-receptor pairs
examples/scp2927/  registration of the SCP2927 sections
packaging/         packaging of the macOS and Windows apps
tests/             smoke tests (python tests/smoke_engine.py, tests/smoke_mcp.py expect sample 147328 / 167799; tests/smoke_joint.py runs in a temporary folder)
```
