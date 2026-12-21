import json
import struct
import subprocess
from pathlib import Path

from pipen import Proc  # type: ignore
from biopipen.core.config import config
from biopipen.ns.scrna import CellTypeAnnotation as CellTypeAnnotation_
from biopipen.core.testing import get_pipeline


MAPQUERY_REF = Path(__file__).parent / "data/mapquery_ref.rds"
# The toy mapquery reference is gitignored (a ~350 KB binary fixture is not
# shipped), so build it on demand from Seurat's bundled pbmc_small.
if not MAPQUERY_REF.exists():
    subprocess.run(
        [
            "Rscript",
            str(MAPQUERY_REF.parent / "make_mapquery_ref.R"),
            str(MAPQUERY_REF),
        ],
        check=True,
    )


class PrepData(Proc):
    """Download pbmc3k, normalize, and cluster"""

    input = "name"
    input_data = ["pbmc3k"]
    output = "outfile:file:{{in.name}}.RDS"
    lang = config.lang.rscript
    script = """
        set.seed(8525)
        options(timeout = 600)
        library(Seurat)
        library(SeuratData)
        tryCatch({
            InstallData("pbmc3k")
        }, error = function(e) {
            # https://github.com/satijalab/seurat-data/issues/23#issuecomment-1227111059
            install.packages(
                "pbmc3k.SeuratData",
                repos = "http://seurat.nygenome.org/",
                type = "source"
            )
        })
        pbmc3k <- Seurat::UpdateSeuratObject(pbmc3k)
        pbmc3k$Sample <- paste0("S", sample(1:12, nrow(pbmc3k), replace = TRUE))
        pbmc3k <- NormalizeData(pbmc3k)
        pbmc3k <- FindVariableFeatures(pbmc3k)
        pbmc3k <- ScaleData(pbmc3k)
        pbmc3k <- RunPCA(pbmc3k)
        pbmc3k <- FindNeighbors(pbmc3k, dims = 1:10)
        pbmc3k <- FindClusters(pbmc3k, resolution = 0.8)
        pbmc3k <- RunUMAP(pbmc3k, dims = 1:10)
        saveRDS(pbmc3k, {{out.outfile | quote}})
    """


class CellTypeAnnotation(CellTypeAnnotation_):
    # hitype cluster-level: with envs.ident set, hitype scores each cluster
    # of the column as a whole and assigns it one cell type
    requires = PrepData
    envs = {
        "tool": "hitype",
        "ident": "seurat_clusters",
        "hitype": {"db": "hitypedb_pbmc3k"},
    }


class CellTypeAnnotationCell(CellTypeAnnotation_):
    requires = PrepData
    envs = {
        "tool": "cell",
        "set_ident": False,
        "cell_types": str(Path(__file__).parent / "data/celltype_annotation.tsv#1,2,3"),
    }


class CellTypeAnnotationCellScore(CellTypeAnnotation_):
    # `cell` with a numeric score column in the TSV: the report must colour a
    # second UMAP panel by the score, next to the annotation panel
    requires = PrepData
    envs = {
        "tool": "cell",
        "set_ident": False,
        "cell_types": str(
            Path(__file__).parent / "data/celltype_annotation_score.tsv#1,2,3"
        ),
    }


class CellTypeAnnotationScSorter(CellTypeAnnotation_):
    requires = PrepData
    envs = {
        "tool": "scsorter",
        "scsorter": {
            "db": str(
                Path(__file__).parent.parent
                / "Seurat"
                / "data/tcell.sccatch.RDS#celltype,gene"
            ),
        },
    }


class CellTypeAnnotationScType(CellTypeAnnotation_):
    requires = PrepData
    envs = {
        "tool": "sctype",
        "sctype": {
            "tissue": "Immune system",
            "db": str(Path(__file__).parent / "data/ScTypeDB_short.xlsx"),
        },
    }


class CellTypeAnnotationSCINAUniversal(CellTypeAnnotation_):
    """SCINA with a universal marker table, filtered by species"""

    requires = PrepData
    envs = {
        "tool": "scina",
        "ident": "seurat_clusters",
        "scina": {
            "db": str(Path(__file__).parent / "data/markers.tsv"),
            "species": "Human",
        },
    }


class CellTypeAnnotationScSorterUniversal(CellTypeAnnotation_):
    """scSorter with a universal marker table + # column override"""

    requires = PrepData
    envs = {
        "tool": "scsorter",
        "scsorter": {
            "db": str(Path(__file__).parent / "data/markers.tsv#cell_type,gene"),
        },
    }


class CellTypeAnnotationScTypeUniversal(CellTypeAnnotation_):
    """sctype with a universal marker table (converted to ScType format),
    filtered by tissue (drops the CD20 row tagged with tissue = Blood)
    """

    requires = PrepData
    envs = {
        "tool": "sctype",
        "sctype": {
            "db": str(Path(__file__).parent / "data/markers.tsv"),
            "tissue": "Immune system",
        },
    }


class CellTypeAnnotationUCell(CellTypeAnnotation_):
    """UCell with the universal marker table (cell-level scoring)"""

    requires = PrepData
    envs = {
        "tool": "ucell",
        "ucell": {"db": str(Path(__file__).parent / "data/markers.tsv")},
    }


class CellTypeAnnotationAUCell(CellTypeAnnotation_):
    """AUCell with the universal marker table (cell-level scoring)"""

    requires = PrepData
    envs = {
        "tool": "aucell",
        "aucell": {"db": str(Path(__file__).parent / "data/markers.tsv")},
    }


class CellTypeAnnotationGSVA(CellTypeAnnotation_):
    """GSVA with the universal marker table (cell-level scoring)"""

    requires = PrepData
    envs = {
        "tool": "gsva",
        "gsva": {"db": str(Path(__file__).parent / "data/markers.tsv")},
    }


class CellTypeAnnotationSingscore(CellTypeAnnotation_):
    """singscore with the universal marker table (cell-level scoring)"""

    requires = PrepData
    envs = {
        "tool": "singscore",
        "singscore": {"db": str(Path(__file__).parent / "data/markers.tsv")},
    }


class CellTypeAnnotationDirect(CellTypeAnnotation_):
    requires = PrepData
    envs = {
        "tool": "direct",
        "cell_types": [
            "Naive CD4+ T",
            "NA",
            "Memory CD4+",
            "Naive CD4+ T",
            "DC",
            "DC",
            "CD8+ T",
            "NK",
            "FCFR3A+ Mono",
            "CD8+ T",
        ],
        "merge": True,
    }


class CellTypeAnnotationDirect2(CellTypeAnnotation_):
    requires = PrepData
    envs = {
        "tool": "direct",
        "cell_types": {"c1": "Naive CD4+ T", "c2": "NA", "c5": "B"},
        "merge": True,
    }


class CellTypeAnnotationSCINA(CellTypeAnnotation_):
    requires = PrepData
    envs = {
        "tool": "scina",
        "ident": "seurat_clusters",
        "scina": {"db": str(Path(__file__).parent / "data/scina_signatures.csv")},
    }


class CellTypeAnnotationSingleR(CellTypeAnnotation_):
    requires = PrepData
    envs = {
        "tool": "singler",
        "singler": {"db": str(Path(__file__).parent / "data/singler_ref.rds")},
    }


class CellTypeAnnotationCelliD(CellTypeAnnotation_):
    requires = PrepData
    envs = {
        "tool": "cellid",
        "ident": "seurat_clusters",
        "cellid": {"db": str(Path(__file__).parent / "data/cellid_markers.csv")},
    }


class CellTypeAnnotationMACA(CellTypeAnnotation_):
    requires = PrepData
    envs = {
        "tool": "maca",
        "ident": "seurat_clusters",
        "maca": {"db": str(Path(__file__).parent / "data/markers.tsv")},
    }


class CellTypeAnnotationSCSA(CellTypeAnnotation_):
    """SCSA with the universal marker table (cluster-level: the clusters are
    labeled as a whole, so a cluster whose markers all fail SCSA's own fold
    change/p-value thresholds is left unassigned)"""

    requires = PrepData
    envs = {
        "tool": "scsa",
        "ident": "seurat_clusters",
        "scsa": {"db": str(Path(__file__).parent / "data/markers.tsv")},
    }


class CellTypeAnnotationScInfeR(CellTypeAnnotation_):
    """ScInfeR with the universal marker table (cluster-level: its signature
    requires the clusters, and it labels the cells within a cluster in its own
    second round; the object must carry the reduction it walks -- PrepData's umap)"""

    requires = PrepData
    envs = {
        "tool": "scinfer",
        "ident": "seurat_clusters",
        "scinfer": {"db": str(Path(__file__).parent / "data/markers.tsv")},
    }


class CellTypeAnnotationDeprecated(CellTypeAnnotation_):
    """Old-style flat envs must still work, with a deprecation warning.

    hitype without `envs.ident`: cell-level annotations by default.
    """

    requires = PrepData
    envs = {
        "tool": "hitype",
        "hitype_tissue": None,
        "hitype_db": "hitypedb_pbmc3k",
        "newcol": "CellType_old",
        "set_ident": False,
    }


class CellTypeAnnotationMultiCase(CellTypeAnnotation_):
    """Test multi-case annotation with two cluster-based tools"""

    requires = PrepData
    envs = {
        "cases": {
            "Sctype": {
                "tool": "sctype",
                "sctype": {
                    "tissue": "Immune system",
                    "db": str(Path(__file__).parent / "data/ScTypeDB_short.xlsx"),
                },
            },
            "Direct": {
                "tool": "direct",
                "cell_types": [
                    "Naive CD4+ T",
                    "NA",
                    "Memory CD4+",
                    "Naive CD4+ T",
                    "DC",
                    "DC",
                    "CD8+ T",
                    "NK",
                    "FCFR3A+ Mono",
                    "CD8+ T",
                ],
            },
        },
    }


class CellTypeAnnotationMultiCase2(CellTypeAnnotation_):
    """Test multi-case annotation with add_prefix=False"""

    requires = PrepData
    envs = {
        "add_prefix": False,
        "cases": {
            "Sctype": {
                "tool": "sctype",
                "sctype": {
                    "tissue": "Immune system",
                    "db": str(Path(__file__).parent / "data/ScTypeDB_short.xlsx"),
                },
                "anno_col": "CellType_sctype",
            },
            "Direct": {
                "tool": "direct",
                "cell_types": {
                    "c1": "Naive CD4+ T",
                    "c2": "NA",
                    "c5": "B",
                },
                "anno_col": "CellType_direct",
            },
        },
    }


class CellTypeAnnotationMultiCase3(CellTypeAnnotation_):
    """Test multi-case annotation with ncores"""

    requires = PrepData
    envs = {
        "ncores": 2,
        "cases": {
            "Hitype": {
                "tool": "hitype",
                "hitype": {"db": "hitypedb_pbmc3k"},
            },
            "Direct": {
                "tool": "direct",
                "cell_types": [
                    "Naive CD4+ T",
                    "NA",
                    "Memory CD4+",
                    "Naive CD4+ T",
                    "DC",
                    "DC",
                    "CD8+ T",
                    "NK",
                    "FCFR3A+ Mono",
                    "CD8+ T",
                ],
            },
        },
    }


class CellTypeAnnotationSubset(CellTypeAnnotation_):
    """Complementary per-sample subsets, merged back into one column"""

    requires = PrepData
    envs = {
        "cases": {
            "BM": {
                "tool": "ucell",
                "ucell": {"db": str(Path(__file__).parent / "data/markers.tsv")},
                "subset": "Sample %in% c('S1', 'S2', 'S3', 'S4', 'S5', 'S6')",
                "set_ident": False,
            },
            "PB": {
                "tool": "ucell",
                "ucell": {"db": str(Path(__file__).parent / "data/markers.tsv")},
                "subset": "Sample %in% c('S7', 'S8', 'S9', 'S10', 'S11', 'S12')",
                "set_ident": False,
            },
        },
        "post_mutaters": {
            "CellType:ident": "coalesce(BM_CellType, PB_CellType)",
        },
    }


class CellTypeAnnotationSubsetCluster(CellTypeAnnotation_):
    """Cluster-level cases on complementary cluster subsets"""

    requires = PrepData
    envs = {
        "ident": "seurat_clusters",
        "cases": {
            "Low": {
                "tool": "direct",
                "subset": "seurat_clusters %in% c('0', '1', '2', '3', '4')",
                "cell_types": {str(i): f"CT{i}" for i in range(10)},
                "set_ident": False,
            },
            "High": {
                "tool": "direct",
                "subset": "!seurat_clusters %in% c('0', '1', '2', '3', '4')",
                "cell_types": {str(i): f"CT{i}" for i in range(10)},
                "set_ident": False,
            },
        },
    }


class CellTypeAnnotationMapQuerySubsets(CellTypeAnnotation_):
    """Two mapquery cases on disjoint subsets: each case's reference projection
    is kept under <case>.ref.umap with coordinates only for its subset, and the
    query's own umap reduction is not overwritten"""

    requires = PrepData
    envs = {
        "mapquery": {
            "db": str(MAPQUERY_REF),
            "use": "celltype.l2",
            "map_query": {
                "reference.reduction": "refDR",
                "reduction.model": "refUMAP",
            },
        },
        "cases": {
            "CaseA": {
                "tool": "mapquery",
                "subset": "seurat_clusters %in% c('0', '1', '2', '3', '4')",
                "set_ident": False,
            },
            "CaseB": {
                "tool": "mapquery",
                "subset": "!seurat_clusters %in% c('0', '1', '2', '3', '4')",
                "set_ident": False,
            },
        },
    }


def pipeline():
    return get_pipeline(__file__, enable_report=False).set_starts(PrepData)


def get_proc(pipen, name):
    procs = [proc for proc in pipen.procs if proc.name == name]
    assert procs, (
        f"proc {name!r} was not created (a failing proc earlier in the run stops "
        f"pipen from creating the rest); existing: {[p.name for p in pipen.procs]}"
    )
    return procs[0]


def assert_png_size(path, min_width=800, min_height=600):
    """Multi-panel plots must not be squeezed into degenerate devices."""
    with open(path, "rb") as fh:
        assert fh.read(8) == b"\x89PNG\r\n\x1a\n", f"Not a PNG: {path}"
        fh.seek(16)
        width, height = struct.unpack(">II", fh.read(8))
    assert width >= min_width and height >= min_height, (
        f"PNG too small ({width}x{height}): {path}"
    )


def get_report_contents(pipen, procname, case, section):
    """Contents of a report section, e.g. proc/case/Annotation/flat"""
    report = json.loads(
        (Path(pipen.outdir) / procname / "report.json").read_text()
    )
    return report[case][section]["#"]["flat"]


def assert_score_report(pipen, procname, score_col):
    """A case whose tool returns a score reports one figure carrying the
    annotation and the score panels, and names the score column."""
    outdir = get_proc(pipen, procname).workdir.joinpath("0", "output")
    assert_png_size(outdir / "DEFAULT.annot.umap.png")
    anno_items = get_report_contents(pipen, procname, "DEFAULT", "Annotation")
    images = [item for item in anno_items if item.get("kind") == "image"]
    assert len(images) == 1, (
        f"{procname}: expected one combined figure, got {images}"
    )
    descr = " ".join(
        item.get("content", "")
        for item in anno_items if item.get("kind") == "descr"
    )
    assert score_col in descr, (
        f"{procname}: the score column {score_col!r} is not named in the "
        f"description: {descr!r}"
    )
    report = json.loads(
        (Path(pipen.outdir) / procname / "report.json").read_text()
    )
    assert score_col in json.dumps(report), (
        f"{procname}: the score column {score_col!r} is not named in report.json"
    )


def get_rds_info(pipen, procname):
    """Return (meta.data columns, unique Idents, n cells) of the annotated RDS"""
    proc = get_proc(pipen, procname)
    rds = proc.workdir.joinpath("0", "output", "pbmc3k.annotated.RDS")
    script = f"""
        suppressMessages(library(Seurat))
        obj <- readRDS({str(rds)!r})
        cat("COLS:", paste(colnames(obj@meta.data), collapse = ","), "\\n", sep = "")
        cat("IDENTS:", paste(unique(as.character(Idents(obj))), collapse = ","), "\\n", sep = "")
        cat("NCELLS:", nrow(obj@meta.data), "\\n", sep = "")
    """
    result = subprocess.run(
        ["Rscript", "-e", script],
        capture_output=True, text=True, check=True,
    )
    cols = None
    idents = None
    ncells = None
    for line in result.stdout.splitlines():
        if line.startswith("COLS:"):
            cols = set(line[5:].split(","))
        elif line.startswith("IDENTS:"):
            idents = set(line[7:].split(","))
        elif line.startswith("NCELLS:"):
            ncells = int(line[7:])
    return cols, idents, ncells


def assert_idents_equal(pipen, procname, colname):
    """Assert the final Idents equal the values of meta.data[[colname]]"""
    proc = get_proc(pipen, procname)
    rds = proc.workdir.joinpath("0", "output", "pbmc3k.annotated.RDS")
    script = f"""
        suppressMessages(library(Seurat))
        obj <- readRDS({str(rds)!r})
        stopifnot(identical(
            as.character(Idents(obj)),
            as.character(obj@meta.data[[{colname!r}]])
        ))
    """
    subprocess.run(
        ["Rscript", "-e", script], capture_output=True, text=True, check=True
    )


def assert_meta_checks(pipen, procname, checks):
    """Run R `stopifnot()` checks against the annotated RDS"""
    proc = get_proc(pipen, procname)
    rds = proc.workdir.joinpath("0", "output", "pbmc3k.annotated.RDS")
    body = "\n".join(f"        {check}" for check in checks)
    script = f"""
        suppressMessages(library(Seurat))
        obj <- readRDS({str(rds)!r})
{body}
        cat("META_CHECKS_OK\\n")
    """
    result = subprocess.run(
        ["Rscript", "-e", script], capture_output=True, text=True, check=True
    )
    assert "META_CHECKS_OK" in result.stdout


def assert_mapquery_case_projections(pipen, procname):
    """Assert each mapquery case kept its reference projection under
    <case>.ref.umap with coordinates exactly for its subset (NA elsewhere),
    and the query's own umap reduction was not overwritten"""
    proc = get_proc(pipen, procname)
    rds = proc.workdir.joinpath("0", "output", "pbmc3k.annotated.RDS")
    # the query object comes from the prep class; the harness does not materialise
    # a per-job input directory
    inp_rds = proc.workdir.parent.joinpath("PrepData", "0", "output", "pbmc3k.RDS")
    assert inp_rds.exists(), f"missing prep output: {inp_rds}"
    script = f"""
        suppressMessages(library(Seurat))
        obj <- readRDS({str(rds)!r})
        inp <- readRDS({str(inp_rds)!r})
        stopifnot(all(c("CaseA.ref.umap", "CaseB.ref.umap") %in% Reductions(obj)))
        # the query's own umap reduction is untouched
        stopifnot("umap" %in% Reductions(obj))
        stopifnot(identical(Embeddings(obj, "umap"), Embeddings(inp, "umap")))
        # every reduction the cases added is scoped by its case name
        new_reds <- setdiff(Reductions(obj), Reductions(inp))
        stopifnot(length(new_reds) > 0)
        stopifnot(all(startsWith(new_reds, "CaseA.") | startsWith(new_reds, "CaseB.")))
        # each case's projection holds coordinates exactly for its subset
        embA <- Embeddings(obj, "CaseA.ref.umap")
        embB <- Embeddings(obj, "CaseB.ref.umap")
        subA <- as.character(obj$seurat_clusters) %in% c("0", "1", "2", "3", "4")
        stopifnot(all(!is.na(embA[subA, 1])))
        stopifnot(all(is.na(embA[!subA, 1])))
        stopifnot(all(!is.na(embB[!subA, 1])))
        stopifnot(all(is.na(embB[subA, 1])))
        cat("MAPQUERY_PROJECTIONS_OK\\n")
    """
    result = subprocess.run(
        ["Rscript", "-e", script], capture_output=True, text=True, check=True
    )
    assert "MAPQUERY_PROJECTIONS_OK" in result.stdout


def get_col_non_na(pipen, procname, colname):
    """Return (non-NA cells, all cells) of a metadata column in the RDS"""
    proc = get_proc(pipen, procname)
    rds = proc.workdir.joinpath("0", "output", "pbmc3k.annotated.RDS")
    script = f"""
        suppressMessages(library(Seurat))
        obj <- readRDS({str(rds)!r})
        cat("NONNA:", sum(!is.na(obj@meta.data[[{colname!r}]])), "\\n", sep = "")
        cat("NCELLS:", ncol(obj), "\\n", sep = "")
    """
    result = subprocess.run(
        ["Rscript", "-e", script],
        capture_output=True, text=True, check=True,
    )
    nonna = None
    ncells = None
    for line in result.stdout.splitlines():
        if line.startswith("NONNA:"):
            nonna = int(line[6:])
        elif line.startswith("NCELLS:"):
            ncells = int(line[7:])
    return nonna, ncells


def assert_report_subset_log(pipen, procname, case, colname):
    """A case with a `subset` plots its report on only the cells it annotated.

    Regression: the report plotted the whole object, so scplotter drew every
    cell outside the subset as a grey point. The subset branch logs the size it
    plots, which must be exactly the number of cells the case annotated.
    """
    annotated, ncells = get_col_non_na(pipen, procname, colname)
    assert 0 < annotated < ncells, (
        f"{procname}/{case}: expected the case to annotate a strict subset, "
        f"got {annotated} of {ncells} cells"
    )
    stdout = get_proc(pipen, procname).workdir.joinpath(
        "0", "job.stdout"
    ).read_text()
    expected = (
        f"Plotting the report of case '{case}' on its {annotated} "
        f"annotated cells (of {ncells} in the object)"
    )
    assert stdout.count(expected) == 1, (
        f"{procname}/{case}: expected exactly one subset report log line "
        f"{expected!r}; found:\n  "
        + "\n  ".join(
            line for line in stdout.splitlines() if "Plotting the report" in line
        )
    )


def check_marker_filters_r():
    """Negative checks for the tissue/cancer/species marker filters in
    the marker-table helpers in biopipen.utils (an explicit filter that cannot
    be honored must error, never silently no-op)."""
    script = """
        suppressMessages(library(biopipen.utils))
        # 5 rows: T(1,2) Human/Immune system, B(3,4) Mouse/Blood,
        # NK(5) Human/Blood. Each row count below changes if the
        # corresponding filter is a no-op, so all failures are caught.
        mk <- function() data.frame(
            cell_type = c("T", "T", "B", "B", "NK"),
            gene = c("CD3D", "CD2", "MS4A1", "CD79A", "NKG7"),
            direction = rep("positive", 5),
            species = c("Human", "Human", "Mouse", "Mouse", "Human"),
            tissue = c("Immune system", "Immune system", "Blood", "Blood", "Blood"),
            stringsAsFactors = FALSE
        )
        # Row reduction: species keeps T + NK; tissue keeps only T
        stopifnot(nrow(markers_to_scsorter_df(mk(), species = "Human")) == 3)
        stopifnot(nrow(markers_to_sctype_df(mk(), tissue = "Immune system")) == 1)
        stopifnot(identical(
            markers_to_named_list(mk(), species = "Human")[["T"]], c("CD3D", "CD2")
        ))
        # Both filters compose: T rows only (breaks if either is a no-op)
        stopifnot(nrow(markers_to_sccatch_df(
            mk(), species = "Human", tissue = "Immune system"
        )) == 2)
        # No filter set: everything kept (wide: one row per cell type)
        stopifnot(nrow(markers_to_sctype_df(mk())) == 3)
        # Missing column for a set filter: error naming the column
        err <- function(expr) tryCatch(expr, error = function(e) conditionMessage(e))
        msg <- err(markers_to_scsorter_df(mk(), cancer = "Normal"))
        stopifnot(grepl("no `cancer` column", msg, fixed = TRUE))
        # Value matches nothing: error naming the value
        msg <- err(markers_to_named_list(mk(), tissue = "immune system"))
        stopifnot(grepl("No markers in the marker table match", msg, fixed = TRUE))
        # Native database with a filter env: error (guards call this)
        invisible(stop_on_filtering_native_db(NULL, NULL, NULL))
        msg <- err(stop_on_filtering_native_db("Blood", NULL, NULL))
        stopifnot(grepl("only apply to a universal marker table", msg, fixed = TRUE))
        cat("MARKER_FILTERS_OK\\n")
    """
    result = subprocess.run(
        ["Rscript", "-e", script], capture_output=True, text=True, check=True
    )
    assert "MARKER_FILTERS_OK" in result.stdout


# pyright: reportOperatorIssue=false
def testing(pipen):
    check_marker_filters_r()

    # hitype with envs.ident (cluster-level): CellType column, no cell2celltype.tsv
    proc = get_proc(pipen, "CellTypeAnnotation")
    outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotation")
    assert "CellType" in cols
    cluster_tsv = outfile.with_name(outfile.name + ".cluster2celltype.tsv")
    assert cluster_tsv.is_file()
    lines = cluster_tsv.read_text().splitlines()
    assert lines[0].split("\t")[:3] == ["Cluster", "Size", "DEFAULT"]
    assert sum(int(line.split("\t")[1]) for line in lines[1:]) == ncells
    assert not outfile.with_name(outfile.name + ".cell2celltype.tsv").exists()
    assert "SETTING IDENTS to 'CellType'" in proc.workdir.joinpath("0", "job.stdout").read_text()
    assert_idents_equal(pipen, "CellTypeAnnotation", "CellType")

    # cell tool with set_ident=False: original ident kept
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationCell")
    assert "CellType" in cols
    assert_idents_equal(pipen, "CellTypeAnnotationCell", "seurat_clusters")

    # Report of the cell-level case: the annotation UMAP and the purity of
    # the annotation against the input identity
    proc = get_proc(pipen, "CellTypeAnnotationCell")
    outdir = proc.workdir.joinpath("0", "output")
    assert_png_size(outdir / "DEFAULT.annot.umap.png")
    anno_items = get_report_contents(
        pipen, "CellTypeAnnotationCell", "DEFAULT", "Annotation"
    )
    assert any(
        item.get("kind") == "descr" and "CellType" in item.get("content", "")
        for item in anno_items
    )
    purity_items = get_report_contents(
        pipen, "CellTypeAnnotationCell", "DEFAULT", "Purity"
    )
    assert any(item.get("kind") == "table" for item in purity_items)
    purity_descr = next(
        item["content"] for item in purity_items if item.get("kind") == "descr"
    )
    purity_tsv = outdir / "pbmc3k.annotated.DEFAULT.purity.tsv"
    assert purity_tsv.is_file()
    lines = purity_tsv.read_text().splitlines()
    assert lines[0] == "Cluster\tNCells\tMajorCellType\tNMajor\tPurity"
    rows = [line.split("\t") for line in lines[1:]]
    # the fixture annotates only a subset of the cells; the unannotated ones
    # are NA and dropped from the purity counts
    cell_tsv = outdir / "pbmc3k.annotated.cell2celltype.tsv"
    labeled = sum(
        1
        for line in cell_tsv.read_text().splitlines()[1:]
        if line.split("\t")[1] != "NA"
    )
    assert labeled <= ncells
    assert sum(int(row[1]) for row in rows) == labeled
    assert all(0 < float(row[4]) <= 1 for row in rows)
    overall_purity = sum(int(row[3]) for row in rows) / sum(
        int(row[1]) for row in rows
    )
    assert f"{overall_purity:.3f}" in purity_descr

    # cell tool with a numeric score column: a second UMAP panel coloured by
    # the score, and the score column named in the report
    proc = get_proc(pipen, "CellTypeAnnotationCellScore")
    outdir = proc.workdir.joinpath("0", "output")
    assert_png_size(outdir / "DEFAULT.annot.umap.png")
    anno_items = get_report_contents(
        pipen, "CellTypeAnnotationCellScore", "DEFAULT", "Annotation"
    )
    anno_descr = next(
        item["content"] for item in anno_items if item.get("kind") == "descr"
    )
    assert "score" in anno_descr
    assert_score_report(pipen, "CellTypeAnnotationCellScore", "score")

    # cluster-level case: annotation plot but no purity (no per-cell labels)
    proc = get_proc(pipen, "CellTypeAnnotation")
    outdir = proc.workdir.joinpath("0", "output")
    assert_png_size(outdir / "DEFAULT.annot.umap.png")
    report = json.loads(
        (Path(pipen.outdir) / "CellTypeAnnotation" / "report.json").read_text()
    )
    assert "Annotation" in report["DEFAULT"]
    assert "Purity" not in report["DEFAULT"]
    assert not (outdir / "pbmc3k.annotated.DEFAULT.purity.tsv").exists()

    # SCINA (cell-level with ident): both cell and cluster outputs
    proc = get_proc(pipen, "CellTypeAnnotationSCINA")
    outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationSCINA")
    assert "CellType" in cols
    assert "scina_celltype" in cols
    assert outfile.with_name(outfile.name + ".cluster2celltype.tsv").is_file()
    cell_tsv = outfile.with_name(outfile.name + ".cell2celltype.tsv")
    assert cell_tsv.is_file()
    lines = cell_tsv.read_text().splitlines()
    assert lines[0] == "Cell\tDEFAULT"
    assert len(lines) - 1 == ncells

    # CelliD (cell-level with ident): both cell and cluster outputs
    proc = get_proc(pipen, "CellTypeAnnotationCelliD")
    outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationCelliD")
    assert "CellType" in cols
    assert "cellid_celltype" in cols
    assert outfile.with_name(outfile.name + ".cluster2celltype.tsv").is_file()
    cell_tsv = outfile.with_name(outfile.name + ".cell2celltype.tsv")
    assert cell_tsv.is_file()
    lines = cell_tsv.read_text().splitlines()
    assert lines[0] == "Cell\tDEFAULT"
    assert len(lines) - 1 == ncells
    # Values must be real cell types from the marker db, not barcodes.
    # Regression: RunCellHGT returns cell-types x cells, but annotate_cellid
    # used to assume cells x cell-types, yielding per-pathway garbage that
    # cbind recycled silently when ncells % ncelltypes == 0.
    cell_types = {"B cells", "DC", "Monocytes", "NK cells", "T cells"}
    assert set(line.split("\t")[1] for line in lines[1:]) <= cell_types
    clust_lines = outfile.with_name(
        outfile.name + ".cluster2celltype.tsv"
    ).read_text().splitlines()
    assert clust_lines[0].startswith("Cluster\t")
    assert set(line.split("\t")[-1] for line in clust_lines[1:]) <= cell_types

    # Universal marker table: SCINA (cell-level with ident)
    proc = get_proc(pipen, "CellTypeAnnotationSCINAUniversal")
    outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationSCINAUniversal")
    assert "CellType" in cols
    assert "scina_celltype" in cols
    assert outfile.with_name(outfile.name + ".cluster2celltype.tsv").is_file()
    cell_tsv = outfile.with_name(outfile.name + ".cell2celltype.tsv")
    assert cell_tsv.is_file()
    lines = cell_tsv.read_text().splitlines()
    assert lines[0] == "Cell\tDEFAULT"
    assert len(lines) - 1 == ncells

    # Universal marker table: scSorter with # column override
    proc = get_proc(pipen, "CellTypeAnnotationScSorterUniversal")
    outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationScSorterUniversal")
    assert "CellType" in cols
    assert outfile.with_name(outfile.name + ".cell2celltype.tsv").is_file()

    # Universal marker table: sctype (converted to ScType format)
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationScTypeUniversal")
    assert "CellType" in cols

    # Universal marker table: scorer family (cell-level, one label per cell)
    for name in (
        "CellTypeAnnotationUCell",
        "CellTypeAnnotationAUCell",
        "CellTypeAnnotationGSVA",
        "CellTypeAnnotationSingscore",
    ):
        proc = get_proc(pipen, name)
        outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
        cols, idents, ncells = get_rds_info(pipen, name)
        assert "CellType" in cols
        cell_tsv = outfile.with_name(outfile.name + ".cell2celltype.tsv")
        lines = cell_tsv.read_text().splitlines()
        assert lines[0] == "Cell\tDEFAULT"
        assert len(lines) - 1 == ncells
        assert all(line.split("\t")[1] for line in lines[1:])

    # The scorer tools return the score of the label they assigned: the report
    # carries one figure combining the annotation and the score panels and
    # names the score column
    assert_score_report(pipen, "CellTypeAnnotationAUCell", "aucell.score")

    # Universal marker table: SCSA (cluster-level, with per-cell labels)
    proc = get_proc(pipen, "CellTypeAnnotationSCSA")
    outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationSCSA")
    assert "CellType" in cols
    assert "scsa_celltype" in cols
    cell_tsv = outfile.with_name(outfile.name + ".cell2celltype.tsv")
    lines = cell_tsv.read_text().splitlines()
    assert lines[0] == "Cell\tDEFAULT"
    assert len(lines) - 1 == ncells
    # SCSA labels the clusters, so the labels are the cell types of the marker
    # table, one per cluster: a cluster whose markers all fail SCSA's fold
    # change/p-value thresholds is unassigned, but most clusters are not
    labels = set(line.split("\t")[1] for line in lines[1:])
    assert labels <= {"T_cell", "B_cell", "NK_cell", "Monocyte", "DC", "unassigned"}
    assert len(labels - {"unassigned"}) >= 3
    cluster_tsv = outfile.with_name(outfile.name + ".cluster2celltype.tsv")
    clust_lines = cluster_tsv.read_text().splitlines()
    assert clust_lines[0].split("\t")[:3] == ["Cluster", "Size", "DEFAULT"]
    assert set(line.split("\t")[-1] for line in clust_lines[1:]) == labels

    # ScInfeR (cluster-level, with its own per-cell round)
    proc = get_proc(pipen, "CellTypeAnnotationScInfeR")
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationScInfeR")
    assert "CellType" in cols
    assert "scinfer_celltype" in cols
    outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
    cell_tsv = outfile.with_name(outfile.name + ".cell2celltype.tsv")
    lines = cell_tsv.read_text().splitlines()
    assert lines[0] == "Cell\tDEFAULT"
    assert len(lines) - 1 == ncells
    labels = set(line.split("\t")[1] for line in lines[1:])
    assert labels <= {"T_cell", "B_cell", "NK_cell", "Monocyte", "DC", "unassigned"}
    assert len(labels - {"unassigned"}) >= 3
    cluster_tsv = outfile.with_name(outfile.name + ".cluster2celltype.tsv")
    clust_lines = cluster_tsv.read_text().splitlines()
    assert clust_lines[0].split("\t")[:3] == ["Cluster", "Size", "DEFAULT"]
    assert len(set(line.split("\t")[-1] for line in clust_lines[1:]) - labels) == 0

    # Old-style flat envs: deprecation warnings, newcol -> anno_col.
    # hitype without envs.ident is cell-level by default: per-cell labels
    # in CellType_old, a cell2celltype.tsv and no cluster2celltype.tsv
    proc = get_proc(pipen, "CellTypeAnnotationDeprecated")
    stdout = proc.workdir.joinpath("0", "job.stdout").read_text()
    assert "`envs.hitype_db` is deprecated" in stdout
    assert "`envs.newcol` is deprecated" in stdout
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationDeprecated")
    assert "CellType_old" in cols
    assert_idents_equal(pipen, "CellTypeAnnotationDeprecated", "seurat_clusters")
    outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
    # assert not outfile.with_name(outfile.name + ".cluster2celltype.tsv").exists()
    cell_tsv = outfile.with_name(outfile.name + ".cell2celltype.tsv")
    assert cell_tsv.is_file()
    lines = cell_tsv.read_text().splitlines()
    assert lines[0] == "Cell\tDEFAULT"
    assert len(lines) - 1 == ncells
    assert all(line.split("\t")[1] for line in lines[1:])

    # Multi-case with add_prefix=False: per-case anno_col, last set_ident wins
    proc = get_proc(pipen, "CellTypeAnnotationMultiCase2")
    stdout = proc.workdir.joinpath("0", "job.stdout").read_text()
    assert "Multiple cases have set_ident enabled" in stdout
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationMultiCase2")
    assert "CellType_sctype" in cols
    assert "CellType_direct" in cols
    assert_idents_equal(pipen, "CellTypeAnnotationMultiCase2", "CellType_direct")

    # Per-case subsets: each case column covers exactly its cells and is NA
    # elsewhere; post_mutaters merges them and sets the merged identity.
    proc = get_proc(pipen, "CellTypeAnnotationSubset")
    outfile = proc.workdir.joinpath("0", "output", "pbmc3k.annotated")
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationSubset")
    assert "BM_CellType" in cols
    assert "PB_CellType" in cols
    assert "CellType" in cols
    bm_cells = "obj$Sample %in% c('S1', 'S2', 'S3', 'S4', 'S5', 'S6')"
    pb_cells = "obj$Sample %in% c('S7', 'S8', 'S9', 'S10', 'S11', 'S12')"
    assert_meta_checks(
        pipen,
        "CellTypeAnnotationSubset",
        [
            f"stopifnot(all(!is.na(obj@meta.data[['BM_CellType']][{bm_cells}])))",
            f"stopifnot(all(is.na(obj@meta.data[['BM_CellType']][!({bm_cells})])))",
            f"stopifnot(all(!is.na(obj@meta.data[['PB_CellType']][{pb_cells}])))",
            f"stopifnot(all(is.na(obj@meta.data[['PB_CellType']][!({pb_cells})])))",
            "stopifnot(!anyNA(obj@meta.data[['CellType']]))",
        ],
    )
    assert_idents_equal(pipen, "CellTypeAnnotationSubset", "CellType")
    cell_tsv = outfile.with_name(outfile.name + ".cell2celltype.tsv")
    lines = cell_tsv.read_text().splitlines()
    assert lines[0] == "Cell\tBM\tPB"
    assert len(lines) - 1 == ncells

    # Cluster-level cases: cells sharing a cluster with the subset but outside
    # the subset must stay NA (the cluster mapping is restricted to the subset)
    cols, idents, ncells = get_rds_info(pipen, "CellTypeAnnotationSubsetCluster")
    assert "Low_CellType" in cols
    assert "High_CellType" in cols
    low_cells = "obj$seurat_clusters %in% c('0', '1', '2', '3', '4')"
    high_cells = f"!({low_cells})"
    assert_meta_checks(
        pipen,
        "CellTypeAnnotationSubsetCluster",
        [
            f"stopifnot(all(!is.na(obj@meta.data[['Low_CellType']][{low_cells}])))",
            f"stopifnot(all(is.na(obj@meta.data[['Low_CellType']][!({low_cells})])))",
            f"stopifnot(all(!is.na(obj@meta.data[['High_CellType']][{high_cells}])))",
            f"stopifnot(all(is.na(obj@meta.data[['High_CellType']][!({high_cells})])))",
        ],
    )

    # Two mapquery cases on disjoint subsets: each keeps its reference
    # projection under <case>.ref.umap, with coordinates only for its subset
    assert_mapquery_case_projections(pipen, "CellTypeAnnotationMapQuerySubsets")

    # A case with a `subset` plots the report on only the cells it annotated
    # (regression: the whole object was plotted, with every NA cell grey)
    assert_report_subset_log(
        pipen, "CellTypeAnnotationMapQuerySubsets", "CaseA", "CaseA_CellType"
    )
    assert_report_subset_log(
        pipen, "CellTypeAnnotationMapQuerySubsets", "CaseB", "CaseB_CellType"
    )
    # A case without a subset plots the whole object and logs no subset line
    assert "Plotting the report of case" not in get_proc(
        pipen, "CellTypeAnnotation"
    ).workdir.joinpath("0", "job.stdout").read_text()


if __name__ == "__main__":
    pipen = pipeline()
    assert pipen.run()
    testing(pipen)
