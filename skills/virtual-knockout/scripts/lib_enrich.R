# lib_enrich.R — GO/KEGG 基因集获取、GSEA（fgsea）与超几何 ORA

pretty_set_name <- function(x) {
  y <- sub("^(GOBP|GOCC|GOMF|KEGG|KEGG_MEDICUS)_", "", x)
  y <- gsub("_", " ", y)
  y <- tolower(y)
  paste0(toupper(substr(y, 1, 1)), substr(y, 2, nchar(y)))
}
gene_set_collections <- function() {
  list("GO_BP" = c("C5", "GO:BP"), "GO_CC" = c("C5", "GO:CC"), "GO_MF" = c("C5", "GO:MF"), "KEGG" = c("C2", "CP:KEGG_LEGACY"))
}
# 返回 list(collection = list(set_name = genes))；按 msigdbr 版本缓存
get_gene_sets <- function() {
  f <- file.path(cache_dir(), "gene_sets.rds")
  if (file.exists(f)) { gs <- readRDS(f); if (length(gs$sets)) return(gs) }
  out <- list(); src <- list()
  if (has_pkg("msigdbr") || tryCatch({ need_pkgs("msigdbr"); TRUE }, error = function(e) FALSE)) {
    for (nm in names(gene_set_collections())) {
      cc <- gene_set_collections()[[nm]]
      d <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = cc[1], subcollection = cc[2]),
                    error = function(e) tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = cc[1], subcategory = cc[2]), error = function(e2) NULL))
      if (!is.null(d) && nrow(d)) {
        out[[nm]] <- split(d$gene_symbol, d$gs_name)
        src[[nm]] <- paste("MSigDB", unique(d$db_version %||% d$gs_cat)[1], cc[2])
      }
    }
  }
  if (!length(out)) {
    # 退路：GO 用 org.Hs.eg.db 的注释（离线）；KEGG 无法离线获得，跳过
    ok <- tryCatch({ need_pkgs(c("AnnotationDbi", "org.Hs.eg.db", "GO.db")); TRUE }, error = function(e) FALSE)
    if (ok) {
      m <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, "SYMBOL"),
                                                  keytype = "SYMBOL", columns = c("GOALL", "ONTOLOGYALL")))
      m <- m[!is.na(m$GOALL), ]
      term <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = unique(m$GOALL), keytype = "GOID", columns = "TERM"))
      m$TERM <- term$TERM[match(m$GOALL, term$GOID)]
      for (o in c("BP", "CC", "MF")) {
        x <- m[m$ONTOLOGYALL == o, ]
        out[[paste0("GO_", o)]] <- lapply(split(x$SYMBOL, paste0("GO", o, "_", toupper(gsub("[^A-Za-z0-9]+", "_", x$TERM)))), unique)
        src[[paste0("GO_", o)]] <- "org.Hs.eg.db GO annotation"
      }
    }
  }
  gs <- list(sets = out, source = src)
  if (length(out)) saveRDS(gs, f)
  gs
}
run_gsea <- function(stat, sets, min_size = 10, max_size = 500, seed = 1) {
  need_pkgs("fgsea")
  stat <- stat[is.finite(stat)]
  stat <- stat + stats::runif(length(stat), -1e-10, 1e-10)  # 打破并列
  sets <- lapply(sets, intersect, names(stat))
  sets <- sets[lengths(sets) >= min_size & lengths(sets) <= max_size]
  if (!length(sets)) return(NULL)
  set.seed(seed)
  r <- NULL
  invisible(utils::capture.output(r <- suppressMessages(suppressWarnings(fgsea::fgsea(pathways = sets, stats = stat, minSize = min_size,
                                                                                       maxSize = max_size, eps = 0, nproc = 1)))))
  if (!nrow(r)) return(NULL)
  data.frame(pathway = r$pathway, name = pretty_set_name(r$pathway), NES = round(r$NES, 3), pval = signif(r$pval, 3),
             padj = signif(r$padj, 3), size = r$size,
             leading_edge = vapply(r$leadingEdge, function(x) paste(head(x, 12), collapse = ","), ""),
             stringsAsFactors = FALSE)[order(r$pval), ]
}
run_ora <- function(hits, universe, sets, min_size = 10, max_size = 500) {
  hits <- intersect(hits, universe)
  if (length(hits) < 5) return(NULL)
  sets <- lapply(sets, intersect, universe)
  sets <- sets[lengths(sets) >= min_size & lengths(sets) <= max_size]
  if (!length(sets)) return(NULL)
  N <- length(universe); n <- length(hits)
  r <- lapply(names(sets), function(s) { k <- sets[[s]]; x <- intersect(hits, k)
    data.frame(pathway = s, overlap = length(x), size = length(k), pval = stats::phyper(length(x) - 1, length(k), N - length(k), n, lower.tail = FALSE),
               genes = paste(x, collapse = ","), stringsAsFactors = FALSE) })
  r <- do.call(rbind, r)
  if (is.null(r)) return(NULL)
  r <- r[r$overlap > 0, ]
  if (!nrow(r)) return(NULL)
  r$padj <- stats::p.adjust(r$pval, "BH"); r$name <- pretty_set_name(r$pathway)
  r$fold <- round((r$overlap / n) / (r$size / N), 2); r$pval <- signif(r$pval, 3); r$padj <- signif(r$padj, 3)
  r[order(r$pval), c("pathway", "name", "overlap", "size", "fold", "pval", "padj", "genes")]
}
