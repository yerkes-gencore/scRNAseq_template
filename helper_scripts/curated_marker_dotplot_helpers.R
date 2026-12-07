## ---------------------------------------------------------------------------
## curated_marker_dotplot_helpers.R
##
## Everything needed to turn a curated marker table into a faceted dot plot that
## shows, for every (gene, cell type) pair, both the MEASURED expression and the
## CURATED EXPECTATION (up or down).
##
## Six functions, used in this order:
##
##   read_marker_table()  read + validate the long marker CSV
##   resolve_features()   map curated symbols onto the symbols in YOUR object
##   build_panel()        one panel (= one dot plot) ready to draw
##   directional_dotplot() draw it
##   panel_width() / panel_height()  figure size for a panel
##
## Plus two small reporting helpers, panel_coverage() and panel_substitutions().
##
## Companion files in this template:
##   analysis_scripts/03.1_michelle_marker_dotplots.runfile.Rmd  calls everything below
##   analysis_scripts/03.1_michelle_marker_dotplots.format.Rmd   renders the report
##   helper_scripts/michelle_gex_markers_CE_tidy.csv             the marker table they read
## ---------------------------------------------------------------------------


## ---- 1. read the marker table ----------------------------------------------

#' Read the long curated marker table
#'
#' Expects one row per (gene, subset) with at least these columns:
#'   panel         which dot plot the row belongs to
#'   subset        facet label within that panel
#'   subset_order  integer fixing facet order (lower = further left)
#'   gene          gene symbol AS CURATED (not necessarily as annotated)
#'   alias         comma-separated other names; used to rescue unmatched symbols
#'   direction     "increased" or "decreased" -- the curated expectation
#'
#' Any other columns (molecule_type, assay, confidence, references, notes, ...)
#' are carried through untouched and can be used to filter.
read_marker_table <- function(path) {
  stopifnot("marker table not found" = file.exists(path))
  tbl <- utils::read.csv(path, stringsAsFactors = FALSE, na.strings = "")

  need <- c("panel", "subset", "subset_order", "gene", "alias", "direction")
  miss <- setdiff(need, names(tbl))
  if (length(miss))
    stop("marker table is missing required column(s): ", paste(miss, collapse = ", "))

  ## Blank character cells come back as NA; downstream code pastes and compares
  ## these, where NA would silently poison labels.
  for (v in names(tbl)[vapply(tbl, is.character, logical(1))])
    tbl[[v]][is.na(tbl[[v]])] <- ""

  tbl$gene      <- trimws(tbl$gene)
  tbl$direction <- tolower(trimws(tbl$direction))

  bad <- setdiff(unique(tbl$direction), c("increased", "decreased"))
  if (length(bad))
    warning("direction values other than increased/decreased will plot grey: ",
            paste(bad, collapse = ", "))
  tbl
}


## ---- 2. map curated symbols onto your annotation ---------------------------

#' Find each curated symbol in the object's feature names
#'
#' Curated marker tables and annotated reference genomes disagree constantly, in
#' three recurring ways, so this tries three things in order and records which
#' one worked:
#'
#'   1. the symbol as curated                           -> "symbol"
#'   2. each alias in turn                              -> "alias"
#'   3. your project-specific overrides in `extra`      -> "override"
#'
#' Step 2 is what does the real work. The table is keyed to Mmul10/Ensembl, so it
#' carries bare Ensembl IDs (`ENSMMUG00000003532`) that exist in no other
#' annotation -- but the alias column says `CD8B`, which does. It also carries
#' PROTEIN names in the gene column with the real symbol parked in the alias
#' (`NKG2D` -> `KLRK1`).
#'
#' `STAMBPL1?` -> `CD95, FAS` is a different case and the "?" is the curator's,
#' not a typo: STAMBPL1 sits immediately adjacent to FAS on the genome, and the
#' question is whether a 3'-biased assay can tell the two apart at all. The
#' marker intended is CD95/FAS. Resolving to FAS is therefore a CHOICE, not a
#' correction -- it is reported by panel_substitutions() like any other
#' substitution, and if you would rather read the locus as annotated, set
#' extra_symbols = list(`STAMBPL1?` = "STAMBPL1") or edit the CSV.
#'
#' Nothing is matched silently: the result records what each row resolved to and
#' how, and panel_substitutions() prints it.
#'
#' @param gene,alias character vectors, same length
#' @param features rownames(obj) -- the symbols actually in your object
#' @param extra named list/vector, curated symbol -> symbol(s) to try instead.
#'   Only consulted when the symbol and its aliases all failed, so an override
#'   left in place on a different annotation does no harm.
#' @return data.frame(resolved, matched_via, present)
resolve_features <- function(gene, alias, features, extra = list()) {
  stopifnot(length(gene) == length(alias))
  feat_lc <- tolower(features)

  out <- data.frame(resolved    = gene,
                    matched_via = "missing",
                    present     = FALSE,
                    stringsAsFactors = FALSE)

  for (i in seq_along(gene)) {
    aliases <- trimws(strsplit(alias[i], ",")[[1]])
    aliases <- aliases[nzchar(aliases)]
    over    <- as.character(unlist(extra[[ gene[i] ]]))

    cand <- c(gene[i], aliases, over)
    via  <- c("symbol",
              rep("alias",    length(aliases)),
              rep("override", length(over)))
    keep <- nzchar(cand) & !is.na(cand)
    cand <- cand[keep]; via <- via[keep]

    ## Exact match across every candidate first, so a correct primary symbol is
    ## never beaten by an alias that happens to differ only in case.
    hit <- which(cand %in% features)[1]
    if (is.na(hit)) {
      hit <- which(tolower(cand) %in% feat_lc)[1]
      if (!is.na(hit)) {
        cand[hit] <- features[match(tolower(cand[hit]), feat_lc)]
        via[hit]  <- paste0(via[hit], " (case)")
      }
    }
    if (!is.na(hit)) {
      out$resolved[i]    <- cand[hit]
      out$matched_via[i] <- via[hit]
      out$present[i]     <- TRUE
    }
  }
  out
}


## ---- 3. build one panel ----------------------------------------------------

#' Assemble one panel (= one dot plot) from the marker table
#'
#' Repeats are kept on purpose. A dot plot normally gets one column per gene,
#' which would mean collapsing a gene listed under several cell types into one
#' column -- and this table encodes a DIRECTION PER CELL TYPE, so collapsing
#' throws that away. In this table `FCER1G` is expected up in CD56bright and down
#' in adaptive NK, `CD3E` down in bulk NK and up in adaptive, `IL7R` up in naive
#' CD4 and down in Treg. Each (gene, subset) pair therefore keeps its own column,
#' carrying identical measured values against a different expectation -- which is
#' the comparison worth seeing.
#'
#' @param markers output of read_marker_table()
#' @param panel which panel to build; one value of markers$panel
#' @param features rownames(obj)
#' @param expand named list, placeholder -> the genes it stands for. The curated
#'   table contains "Several ISGs"; expanding replicates the whole row once per
#'   gene, in every subset that listed the placeholder.
#' @param extra_symbols passed to resolve_features() as `extra`
#' @param keep optional expression (quoted or one-sided formula) evaluated inside
#'   the panel rows to subset it, e.g. ~ molecule_type == "surface marker"
build_panel <- function(markers, panel, features,
                        expand = list(), extra_symbols = list(), keep = NULL) {

  p <- markers[markers$panel == panel, , drop = FALSE]
  if (nrow(p) == 0)
    stop("no rows for panel '", panel, "'. Available: ",
         paste(sort(unique(markers$panel)), collapse = ", "))

  if (!is.null(keep)) {
    e <- if (inherits(keep, "formula")) keep[[length(keep)]] else keep
    p <- p[eval(e, p, parent.frame()), , drop = FALSE]
    if (nrow(p) == 0) stop("`keep` removed every row of panel '", panel, "'")
  }

  ## Expand placeholders. The whole row is replicated, so each expanded gene
  ## inherits the row's subset, direction, molecule_type, references...
  p$curated_gene <- p$gene
  if (length(expand)) {
    hits <- p$gene %in% names(expand)
    if (any(hits)) {
      extra <- do.call(rbind, lapply(which(hits), function(i) {
        g <- expand[[ p$gene[i] ]]
        r <- p[rep(i, length(g)), , drop = FALSE]
        r$gene  <- g
        r$alias <- ""
        r
      }))
      p <- rbind(p[!hits, , drop = FALSE], extra)
    }
  }

  res <- resolve_features(p$gene, p$alias, features, extra = extra_symbols)
  p$gene        <- res$resolved
  p$matched_via <- res$matched_via
  p$present     <- res$present

  ## Drop the gene symbol out of its own alias list. Substitution routinely makes
  ## the alias redundant: ENSMMUG00000003532 carries the alias "CD8B", so once it
  ## resolves the label would otherwise read "CD8B (CD8B)".
  p$alias <- vapply(seq_len(nrow(p)), function(i) {
    a <- trimws(strsplit(p$alias[i], ",")[[1]])
    paste(a[nzchar(a) & a != p$gene[i]], collapse = ", ")
  }, character(1))

  arrow   <- c(increased = "↑", decreased = "↓")[p$direction]
  arrow[is.na(arrow)] <- "?"
  base    <- ifelse(nzchar(p$alias), paste0(p$gene, " (", p$alias, ")"), p$gene)
  p$label <- paste(base, arrow)

  ord      <- unique(p[order(p$subset_order), c("subset", "subset_order")])
  p$subset <- factor(p$subset, levels = ord$subset)
  p        <- p[order(p$subset, p$direction, p$gene), , drop = FALSE]

  ## One column per (subset, gene). make.unique guards the case of a gene listed
  ## twice within one subset -- which would otherwise merge two curated rows.
  p$key <- make.unique(paste(as.character(p$subset), p$gene, sep = "|"), sep = "#")
  attr(p, "panel") <- panel
  rownames(p) <- NULL
  p
}


## ---- 4. draw it ------------------------------------------------------------

#' Dot plot of a panel: measured expression + curated expectation
#'
#' Dots are the usual thing -- colour is mean expression z-scored across groups,
#' size is the percentage of cells with any count.
#'
#' The expectation is shown TWICE, on purpose: as an arrow in every axis label,
#' and as a coloured strip in its own row at the foot of the plot, right next to
#' the gene labels (red = expected up, blue = expected down). The arrow is
#' unambiguous and survives any rendering; the strip is what
#' makes a whole facet readable at a glance. Colouring the axis TEXT instead does
#' not work here -- with scales = "free_x" each facet gets its own scale and a
#' theme colour vector is recycled per facet, silently mis-assigning colours.
#'
#' @param obj Seurat object
#' @param panel output of build_panel()
#' @param group.by metadata column on the y axis (clusters, subsets, ...)
#' @param assay,layer where to read expression from. `layer` is the normalised
#'   layer; the percent-expressing figure always comes from counts.
#' @param col.min,col.max z-score clamp, so one extreme group cannot flatten
#'   every other colour
directional_dotplot <- function(obj, panel, group.by,
                                title = NULL, assay = "RNA", layer = "data",
                                col.min = -2.5, col.max = 2.5,
                                dot_range = c(0, 4.6),
                                dir_row_label = "expected") {

  panel <- panel[panel$present, , drop = FALSE]
  if (nrow(panel) == 0) {
    warning("no plottable genes in this panel"); return(NULL)
  }
  if (!group.by %in% names(obj@meta.data))
    stop("group.by column '", group.by, "' is not in obj@meta.data")

  ## Seurat v5 keeps one layer per split; GetAssayData() on a split object does
  ## not error, it silently returns a fraction of the cells. Catch it here.
  lyr <- SeuratObject::Layers(obj[[assay]])
  for (want in c(layer, "counts")) {
    if (!want %in% lyr && any(grepl(paste0("^", want, "\\."), lyr)))
      stop("assay '", assay, "' has split layers (", paste(lyr, collapse = ", "),
           "). Run obj <- SeuratObject::JoinLayers(obj) first.")
  }

  genes <- unique(panel$gene)
  dat <- SeuratObject::GetAssayData(obj, assay = assay, layer = layer)[genes, , drop = FALSE]
  cnt <- SeuratObject::GetAssayData(obj, assay = assay, layer = "counts")[genes, , drop = FALSE]
  grp <- factor(obj@meta.data[[group.by]])

  ## expm1() undoes the log1p of normalisation, so the mean is a mean of
  ## normalised counts rather than a mean of logs -- Seurat's own convention.
  avg <- t(vapply(levels(grp), function(g)
    Matrix::rowMeans(expm1(dat[, grp == g, drop = FALSE])), numeric(length(genes))))
  pct <- t(vapply(levels(grp), function(g)
    Matrix::rowMeans(cnt[, grp == g, drop = FALSE] > 0) * 100, numeric(length(genes))))

  z <- scale(avg)              # centre+scale each gene across groups
  z[!is.finite(z)] <- 0        # a gene with zero variance across groups
  z <- pmin(pmax(z, col.min), col.max)

  stats <- data.frame(
    grp  = rep(levels(grp), times = length(genes)),
    gene = rep(genes, each = nlevels(grp)),
    z    = as.vector(z),
    pct  = as.vector(pct),
    stringsAsFactors = FALSE)

  ## Repeats are the point: a gene in three subsets joins into three facets,
  ## carrying identical measured values and three different expectations.
  df <- merge(panel[, c("key", "gene", "subset", "direction", "label")],
              stats, by = "gene")

  ## Row order is pinned rather than left to the scale: the strip belongs at the
  ## foot of the plot, touching the gene labels it annotates, and groups should
  ## read top-to-bottom in their natural order. Position 1 is the bottom.
  y_levels <- c(dir_row_label, rev(levels(grp)))
  df$key   <- factor(df$key, levels = panel$key)
  df$y     <- factor(df$grp, levels = y_levels)

  dir_df     <- panel[, c("key", "subset", "direction")]
  dir_df$key <- factor(dir_df$key, levels = panel$key)
  dir_df$y   <- factor(dir_row_label, levels = y_levels)

  ggplot2::ggplot(mapping = ggplot2::aes(x = key, y = y)) +
    ## The strip uses `fill` and the dots use `colour`, so the two scales never
    ## collide and no ggnewscale dependency is needed.
    ggplot2::geom_tile(data = dir_df, ggplot2::aes(fill = direction), height = 0.72) +
    ggplot2::scale_fill_manual(values = c(increased = "#B2182B", decreased = "#2166AC"),
                               name = "expected", na.value = "grey80") +
    ggplot2::geom_point(data = df, ggplot2::aes(size = pct, colour = z)) +
    ggplot2::scale_size_continuous(range = dot_range, limits = c(0, 100),
                                   name = "% expressing") +
    ggplot2::scale_colour_gradient2(low = "#2166AC", mid = "lightgrey", high = "#B2182B",
                                    midpoint = 0, name = "scaled\nexpression") +
    ggplot2::scale_x_discrete(labels = stats::setNames(panel$label, panel$key)) +
    ggplot2::scale_y_discrete(limits = y_levels) +
    ggplot2::facet_grid(cols = ggplot2::vars(subset), scales = "free_x", space = "free_x") +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      axis.text.x      = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5),
      panel.grid.major = ggplot2::element_line(linewidth = 0.2),
      strip.text       = ggplot2::element_text(size = 8))
}


## ---- 5. figure size --------------------------------------------------------

#' Inches of width/height a panel needs, for use in chunk options
#'
#' knitr evaluates chunk options as R code, so these go straight in:
#'   ```{r, fig.width = panel_width(panels[["B cell"]]), ...}
#'
#' Width scales with the number of plotted columns, which is why a 200-gene panel
#' produces an unreadably wide figure -- that is a property of the curation, not
#' a rendering bug. Narrow it with build_panel(keep = ...) or by splitting the
#' panel, rather than by squashing the figure.
panel_width <- function(panel, per_gene = 0.17, legend = 3.2, min = 6, max = 60) {
  n <- sum(panel$present)
  min(max(min, legend + per_gene * n), max)
}

panel_height <- function(obj, group.by, per_group = 0.22, base = 2.6) {
  base + per_group * nlevels(factor(obj@meta.data[[group.by]]))
}


## ---- 6. what happened to the panel ------------------------------------------

#' Per-facet count of plottable vs missing genes
panel_coverage <- function(panel) {
  s <- droplevels(panel$subset)
  data.frame(subset    = levels(s),
             genes     = as.integer(table(s)),
             plottable = as.integer(tapply(panel$present, s, sum)),
             missing   = as.integer(tapply(!panel$present, s, sum)),
             row.names = NULL)
}

#' Rows whose curated symbol is not the symbol that was plotted, and rows that
#' matched nothing. Read this before trusting a panel on a new annotation.
panel_substitutions <- function(panel) {
  keep <- panel$matched_via != "symbol"
  out  <- panel[keep, c("subset", "curated_gene", "alias", "gene",
                        "matched_via", "direction"), drop = FALSE]
  out <- out[!duplicated(out[c("curated_gene", "gene", "matched_via")]), ]
  out[order(out$matched_via, out$curated_gene), ]
}
