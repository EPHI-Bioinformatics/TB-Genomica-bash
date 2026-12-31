#!/usr/bin/env Rscript
# =========================================================================
# phylogeny_visualization.R — annotate the IQ-TREE tree with TB-Profiler
#
# Draws three figures from the step 10 tree:
#   1. rectangular phylogram  (branch lengths to scale)
#   2. circular / fan          (compact, with annotation rings)
#   3. rectangular cladogram   (topology only)
#
# Everything optional is optional. The tree is drawn even with no metadata,
# no clusters, no outgroup and no branch-support labels; each annotation is
# added only when the data for it is actually present, and each figure is
# built independently so one failure cannot stop the others.
#
# Inputs are taken from the environment (set by 13_phylogeny_visualization.sh)
# or from --flags:
#   --tree, --metadata, --clusters, --distances, --outdir, --snp-recent,
#   --label-prefix, --outgroup
# =========================================================================

suppressWarnings(suppressMessages({
  need <- c("ape", "ggplot2", "ggtree", "treeio", "dplyr", "ggnewscale")
  miss <- need[!sapply(need, requireNamespace, quietly = TRUE)]
  if (length(miss)) {
    cat("ERROR: missing R package(s):", paste(miss, collapse = ", "), "\n")
    pkg <- ifelse(miss %in% c("ggtree", "treeio"),
                  paste0("bioconductor-", tolower(miss)),
                  paste0("r-", tolower(miss)))
    envn <- Sys.getenv("ENV_PHYLOVIZ")
    into <- if (nzchar(envn)) paste0(" -n ", envn) else ""
    cat("Install with:\n")
    cat("  conda install", into, " -c conda-forge -c bioconda ",
        paste(pkg, collapse = " "), "\n", sep = "")
    bioc <- miss[miss %in% c("ggtree", "treeio")]
    cran <- setdiff(miss, bioc)
    if (length(cran))
        cat("  # or in R: install.packages(c(",
            paste0('"', cran, '"', collapse = ", "), "))\n", sep = "")
    if (length(bioc))
        cat("  # or in R: BiocManager::install(c(",
            paste0('"', bioc, '"', collapse = ", "), "))\n", sep = "")
    quit(status = 1)
  }
  library(ape); library(ggplot2); library(ggtree); library(treeio)
  library(dplyr); library(ggnewscale)
}))
HAS_SVGLITE <- requireNamespace("svglite", quietly = TRUE)
HAS_PHANGORN <- requireNamespace("phangorn", quietly = TRUE)

# ----------------------------------------------------------------- args ---
args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, envvar, default) {
  i <- match(flag, args)
  if (!is.na(i) && length(args) >= i + 1) return(args[i + 1])
  v <- Sys.getenv(envvar, "")
  if (nzchar(v)) return(v)
  default
}
script_dir <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
}, error = function(e) getwd())
proj <- dirname(script_dir)

tree_path    <- getarg("--tree",      "TREE_FILE",
                       file.path(proj, "results/iqtree_phylogeny/mafft_aligned.treefile"))
meta_path    <- getarg("--metadata",  "META_FILE",
                       file.path(proj, "results/tbprofiler_results/tbprofiler_summary_final.csv"))
cluster_path <- getarg("--clusters",  "CLUSTER_FILE",
                       file.path(proj, "results/snp_clustering/TB_Cluster_Assignments.csv"))
out_dir      <- getarg("--outdir",    "TREE_VIZ_DIR",
                       file.path(proj, "results/phylogeny_visualization"))
# The SNP distance matrix, if step 12 wrote one, so a cluster that is not a
# clade can say *why*: an isolate sitting inside its clade at 14 SNPs is a
# threshold artefact, one at 400 is not.  Defaults to beside the cluster file.
dist_path    <- getarg("--distances", "SNP_DIST_FILE",
                       file.path(dirname(cluster_path), "TB_SNP_Distance_Matrix.csv"))
snp_recent   <- as.integer(getarg("--snp-recent", "SNP_RECENT", "12"))
label_prefix <- getarg("--label-prefix", "LABEL_PREFIX", "")
outgroup_arg <- getarg("--outgroup",  "OUTGROUP_NAME", "")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cat("Tree      :", tree_path, "\n")
cat("Metadata  :", if (file.exists(meta_path)) meta_path else "(none)", "\n")
cat("Clusters  :", if (file.exists(cluster_path)) cluster_path else "(none)", "\n")
cat("Output    :", out_dir, "\n\n")

# ----------------------------------------------------------------- tree ---
if (!file.exists(tree_path)) {
  cat("ERROR: tree file not found:", tree_path, "\nRun step 10 first.\n"); quit(status = 1)
}
tree <- tryCatch(read.tree(tree_path), error = function(e) NULL)
if (is.null(tree) || is.null(tree$tip.label) || length(tree$tip.label) < 3) {
  cat("ERROR: could not read a tree with at least 3 tips from", tree_path, "\n"); quit(status = 1)
}
n_tip <- length(tree$tip.label)
cat(sprintf("Tree with %d tips\n", n_tip))

# ---- rooting: outgroup if we have one, else midpoint, else as-is ----
outgroup_tip <- NA_character_
if (nzchar(outgroup_arg) && outgroup_arg %in% tree$tip.label) {
  outgroup_tip <- outgroup_arg
} else if (nzchar(outgroup_arg)) {
  cat("  [info] outgroup", outgroup_arg, "is not a tip in this tree; ignoring it\n")
}
if (!is.na(outgroup_tip)) {
  tree <- tryCatch(ape::root(tree, outgroup = outgroup_tip, resolve.root = TRUE),
                   error = function(e) { cat("  [info] rooting failed:", conditionMessage(e), "\n"); tree })
  cat("  Rooted on outgroup:", outgroup_tip, "\n")
} else if (HAS_PHANGORN && !is.null(tree$edge.length)) {
  tree <- tryCatch(phangorn::midpoint(tree),
                   error = function(e) { cat("  [info] midpoint rooting failed; tree left as read\n"); tree })
  cat("  Midpoint-rooted (no outgroup given)\n")
} else {
  cat("  No outgroup and no phangorn: tree drawn as read\n")
}
# The outgroup has done its job once the tree is rooted.  M. canettii sits
# ~15x further from the root than the whole MTBC ingroup is deep, so keeping it
# in the drawing compresses every isolate into the leftmost few per cent of the
# x-axis and the topology cannot be read at all.  Root on it, say so in the
# subtitle, then prune it.  KEEP_OUTGROUP=1 keeps it.
outgroup_dropped <- FALSE
if (!is.na(outgroup_tip) && !identical(Sys.getenv("KEEP_OUTGROUP"), "1") &&
    length(tree$tip.label) > 3) {
  pruned <- tryCatch(ape::drop.tip(tree, outgroup_tip), error = function(e) NULL)
  if (!is.null(pruned) && length(pruned$tip.label) >= 3) {
    if (!is.null(tree$edge.length) && !is.null(pruned$edge.length)) {
      og_len <- tree$edge.length[tree$edge[, 2] == match(outgroup_tip, tree$tip.label)]
      in_depth <- max(ape::node.depth.edgelength(pruned), na.rm = TRUE)
      if (length(og_len) == 1 && is.finite(in_depth) && in_depth > 0)
        cat(sprintf("  Outgroup branch is %.1fx the depth of the ingroup\n",
                    og_len / in_depth))
    }
    tree <- pruned
    outgroup_dropped <- TRUE
    cat("  Outgroup pruned from the drawing (KEEP_OUTGROUP=1 to keep it)\n")
  }
}
n_tip <- length(tree$tip.label)

tree <- ladderize(tree)
has_branch_lengths <- !is.null(tree$edge.length) && any(tree$edge.length > 0, na.rm = TRUE)
if (!has_branch_lengths)
  cat("  [info] tree has no usable branch lengths; the phylogram will look like a cladogram\n")

# ------------------------------------------------------------- metadata ---
pick_col <- function(df, keys) {
  lower <- tolower(trimws(names(df)))
  for (k in keys) { i <- match(k, lower); if (!is.na(i)) return(names(df)[i]) }
  NA_character_
}
clean_vals <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x == "" | tolower(x) %in% c("na", "nan", "null", "none", "-")] <- "Unknown"
  x
}
short_lin <- function(x) gsub("lineage", "L", x, ignore.case = TRUE)

meta <- data.frame(label = tree$tip.label, stringsAsFactors = FALSE)
have <- list(lineage = FALSE, sublineage = FALSE, drtype = FALSE, family = FALSE)
drug_calls <- NULL   # one column per drug, filled from the TB-Profiler summary
drug_meta  <- NULL

if (file.exists(meta_path)) {
  raw <- tryCatch(read.csv(meta_path, stringsAsFactors = FALSE, check.names = FALSE),
                  error = function(e) NULL)
  if (is.null(raw)) {
    cat("  [warning] could not read the metadata file; drawing an unannotated tree\n")
  } else {
    sc <- pick_col(raw, c("sample", "sample_id", "isolate", "id"))
    if (is.na(sc)) {
      cat("  [warning] no Sample column in the metadata; drawing an unannotated tree\n")
    } else {
      raw[[sc]] <- sub("\\.results$", "", trimws(as.character(raw[[sc]])))
      raw <- raw[!duplicated(raw[[sc]]), , drop = FALSE]
      idx <- match(meta$label, raw[[sc]])
      n_match <- sum(!is.na(idx))
      cat(sprintf("  Metadata rows matching tree tips: %d of %d\n", n_match, n_tip))
      if (n_match == 0)
        cat("  [warning] no sample ID matches a tree tip — check that the IDs agree\n")

      c_lin <- pick_col(raw, c("main_lineage", "lineage", "main lineage"))
      c_sub <- pick_col(raw, c("sublineage", "sub_lineage", "sub lineage"))
      c_dr  <- pick_col(raw, c("drtype", "dr_type", "drug_resistance", "resistance"))
      c_fam <- pick_col(raw, c("family", "spoligotype_family", "clade"))

      # TB-Profiler reports "L3;L4" when it calls more than one lineage, i.e. a
      # mixed infection.  Treated as its own category each combination becomes a
      # legend entry and a colour of its own: here 7 of 18 sub-lineage entries
      # for 9 of 108 isolates, with L3;L4.2.2.2 given a colour as unrelated to
      # L3 as to L4.  Colour by the primary call and flag the mixture instead --
      # it is a finding, not a taxon.
      primary <- function(x) trimws(sub(";.*$", "", x))
      if (!is.na(c_lin)) {
        v <- short_lin(clean_vals(raw[[c_lin]][idx]))
        meta$mixed_call <- grepl(";", v)
        meta$lineage_full <- v
        meta$lineage <- primary(v); have$lineage <- TRUE
      }
      if (!is.na(c_sub)) {
        v <- short_lin(clean_vals(raw[[c_sub]][idx]))
        if (is.null(meta$mixed_call)) meta$mixed_call <- grepl(";", v)
        else meta$mixed_call <- meta$mixed_call | grepl(";", v)
        meta$sublineage_full <- v
        meta$sublineage <- primary(v); have$sublineage <- TRUE
      }
      # TB-Profiler's collate output carries one column per drug, holding the
      # resistance mutation or "-".  tbprofiler_summary_final.csv merges that
      # in, so the per-drug calls are already in this file.
      drug_catalogue <- data.frame(
        col  = c("rifampicin","isoniazid","ethambutol","pyrazinamide","streptomycin",
                 "moxifloxacin","levofloxacin","ofloxacin","ciprofloxacin",
                 "bedaquiline","delamanid","pretomanid","linezolid","clofazimine",
                 "amikacin","kanamycin","capreomycin",
                 "ethionamide","para_aminosalicylic_acid","cycloserine"),
        abbr = c("RIF","INH","EMB","PZA","SM","MFX","LFX","OFX","CIP",
                 "BDQ","DLM","Pa","LZD","CFZ","AMK","KAN","CAP","ETO","PAS","CS"),
        colour = c("#E64A19","#8D6E63","#E8838F","#7A4FA3","#D4B000",
                   "#512DA8","#3A6EA5","#2E6DA4","#1F5FA0",
                   "#00897B","#0097A7","#9E9D24","#558B2F","#EC407A",
                   "#FF7043","#AD1457","#8FC97E","#F2A07B","#2E2E6E","#546E7A"),
        stringsAsFactors = FALSE)
      norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
      raw_norm <- norm(names(raw))
      hit <- match(norm(drug_catalogue$col), raw_norm)
      drug_catalogue$present <- !is.na(hit)
      if (any(drug_catalogue$present)) {
        dd <- data.frame(label = meta$label, stringsAsFactors = FALSE)
        for (k in which(drug_catalogue$present))
          dd[[drug_catalogue$abbr[k]]] <- trimws(as.character(raw[[hit[k]]][idx]))
        drug_calls <- dd
        drug_meta  <- drug_catalogue[drug_catalogue$present, , drop = FALSE]
        cat(sprintf("  Per-drug columns found: %d (%s)\n", nrow(drug_meta),
                    paste(drug_meta$abbr, collapse = " ")))
      }

      if (!is.null(meta$mixed_call)) {
        meta$mixed_call[is.na(meta$mixed_call)] <- FALSE
        if (any(meta$mixed_call))
          cat(sprintf("  %d isolate(s) with more than one lineage called (marked, not coloured separately)\n",
                      sum(meta$mixed_call)))
      }
      if (!is.na(c_dr))  { meta$drtype <- clean_vals(raw[[c_dr]][idx]); have$drtype <- TRUE }
      if (!is.na(c_fam)) { meta$family <- clean_vals(raw[[c_fam]][idx]); have$family <- TRUE }

      for (nm in names(have)) if (isTRUE(have[[nm]]) && length(unique(meta[[nm]])) == 1 &&
                                  meta[[nm]][1] == "Unknown") {
        meta[[nm]] <- NULL; have[[nm]] <- FALSE
      }
      used <- names(have)[unlist(have)]
      cat("  Annotations available:",
          if (length(used)) paste(used, collapse = ", ") else "(none)", "\n")
    }
  }
} else {
  cat("  No metadata file — drawing an unannotated tree\n")
}

# -------------------------------------------------------------- clusters ---
have_clusters <- FALSE
if (file.exists(cluster_path)) {
  cl <- tryCatch(read.csv(cluster_path, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(cl)) {
    ic <- pick_col(cl, c("isolate", "sample", "id"))
    cc <- pick_col(cl, c("cluster", "cluster_id"))
    if (!is.na(ic) && !is.na(cc)) {
      cl <- cl[!is.na(cl[[cc]]) & trimws(as.character(cl[[cc]])) != "", , drop = FALSE]
      if (nrow(cl) > 0) {
        cl_lab <- trimws(as.character(cl[[cc]]))
        cl_lab <- ifelse(grepl("^[0-9]+$", cl_lab), paste0("C", cl_lab), cl_lab)
        meta$cluster <- cl_lab[match(meta$label, trimws(as.character(cl[[ic]])))]
        n_cl <- sum(!is.na(meta$cluster))
        if (n_cl > 0) {
          have_clusters <- TRUE
          cat(sprintf("  Clusters: %d isolate(s) in %d cluster(s)\n",
                      n_cl, length(unique(na.omit(meta$cluster)))))
        } else {
          meta$cluster <- NULL
          cat("  [info] no cluster member matches a tree tip\n")
        }
      }
    }
  }
}

# -------------------------------------------------- branch support (opt) ---
support_df <- NULL
if (!is.null(tree$node.label) && any(nzchar(tree$node.label))) {
  parts <- strsplit(tree$node.label, "/")
  v1 <- suppressWarnings(as.numeric(sapply(parts, function(x) x[1])))
  v2 <- suppressWarnings(as.numeric(sapply(parts, function(x) if (length(x) > 1) x[2] else NA)))
  if (all(is.na(v2))) {           # a single support value per node
    ok <- !is.na(v1) & v1 >= 90
    val <- v1
    cat(sprintf("  Branch support: one value per node; %d node(s) >= 90\n", sum(ok, na.rm = TRUE)))
  } else {                        # IQ-TREE "SH-aLRT/UFboot"
    ok <- !is.na(v1) & !is.na(v2) & v1 >= 80 & v2 >= 95
    val <- pmin(v1, v2)
    cat(sprintf("  Branch support: SH-aLRT/UFboot; %d node(s) pass >=80/>=95\n", sum(ok, na.rm = TRUE)))
  }
  if (length(tree$node.label) == tree$Nnode) {
    support_df <- data.frame(
      node = (Ntip(tree) + 1):(Ntip(tree) + tree$Nnode),
      support_ok = ifelse(is.na(ok), FALSE, ok),
      support_val = val,
      stringsAsFactors = FALSE
    )
  } else {
    cat("  [warning] node-label count does not match the node count; support dots skipped\n")
  }
} else {
  cat("  No branch-support labels on this tree; support dots skipped\n")
}

# -------------------------------------------------------------- palettes ---
PAL <- c("#4C78A8","#F58518","#54A24B","#B279A2","#E45756","#72B7B2","#EECA3B",
         "#9D755D","#7F3C8D","#11A579","#3969AC","#F2B701","#E73F74","#80BA5A",
         "#E68310","#008695","#CF1C90","#A5AA99")

# Clusters get their own palette, and it is the SAME list as CLUSTER_PALETTE in
# tb_figures.py.  Steps 12 and 14 draw the clusters in Python and step 13 draws
# them here; with two palettes the same cluster came out red in one figure and
# blue in another, so a reader cross-referencing two figures of one paper was
# following a different colour for the same isolates.  Keep the two lists in
# step: selftest.py checks that they match.
CLUSTER_PAL <- c("#C1544C","#4C78A8","#59A14F","#B279A2","#E2A63D",
                 "#76B7B2","#9C755F","#D67AB1","#7F7F7F","#B6992D",
                 "#5F9EA0","#A85752","#6A6FA0","#4E9F50","#C97E3E",
                 "#5B8FA8","#8B6BAE","#C3705B","#3E8E7E","#A45C8C")
DR_FIXED <- c("Susceptible" = "#9CCFA2", "Sensitive" = "#9CCFA2",
              "HR-TB" = "#F2B701", "RR-TB" = "#6BAED6", "MDR-TB" = "#D7301F",
              "MDR-TB+BDQ" = "#00897B", "Pre-XDR-TB" = "#9E7BB5",
              "XDR-TB" = "#4D4D4D", "Other" = "#BAB0AC", "Unknown" = "#E8E8E8")

make_palette <- function(vals, fixed = NULL) {
  lv <- sort(unique(as.character(vals[!is.na(vals)])))
  lv <- c(setdiff(lv, "Unknown"), intersect(lv, "Unknown"))
  cols <- setNames(rep(NA_character_, length(lv)), lv)
  if (!is.null(fixed)) for (k in intersect(lv, names(fixed))) cols[k] <- fixed[[k]]
  todo <- which(is.na(cols))
  if (length(todo)) {
    extra <- rep(PAL, length.out = length(todo))
    if ("Unknown" %in% lv) extra[lv[todo] == "Unknown"] <- "#E8E8E8"
    cols[todo] <- extra
  }
  cols
}

strip_pref <- function(x) {
  if (!nzchar(label_prefix)) return(x)
  ifelse(startsWith(x, label_prefix), substring(x, nchar(label_prefix) + 1), x)
}
meta$tip_label <- strip_pref(meta$label)

# The ring on the other figures says only that more than one lineage was
# called. Which two is the question a reader asks next, so it is spelled
# out for the figure that names them: "3.1.1;4.2.2.2" -> "3.1.1 + 4.2.2.2".
meta$mixed_sublineage <- NA_character_
.mix_src <- if (!is.null(meta$sublineage_full)) meta$sublineage_full else
            if (!is.null(meta$lineage_full)) meta$lineage_full else NULL
if (!is.null(.mix_src) && !is.null(meta$mixed_call))
  meta$mixed_sublineage <- ifelse(
    !is.na(meta$mixed_call) & meta$mixed_call,
    gsub("\\s*;\\s*", " + ", .mix_src), NA_character_)

if (have$drtype) {
  dr_levels <- c(intersect(names(DR_FIXED), unique(meta$drtype)),
                 setdiff(sort(unique(meta$drtype)), names(DR_FIXED)))
  meta$drtype <- factor(meta$drtype, levels = dr_levels)
  dr_cols <- make_palette(levels(meta$drtype), DR_FIXED)
}
if (have$lineage) {
  meta$lineage <- factor(meta$lineage, levels = sort(unique(meta$lineage)))
  lin_cols <- make_palette(levels(meta$lineage))
  lin_shapes <- setNames(rep(c(21, 22, 23, 24, 25), length.out = nlevels(meta$lineage)),
                         levels(meta$lineage))
}
# Sub-lineage colours are anchored to the lineage they sit in: every L3.x is a
# blue, every L4.x an orange-red, L7 a violet, shaded light to dark within the
# family.  A flat 18-colour rainbow makes L3.1.1 and L4.2.2.2 look exactly as
# unrelated as L3.1.1 and L3.1, which is the one thing the reader must not
# conclude from a phylogeny.
LIN_HUE <- c("L1" = "#8C6D4B", "L2" = "#6A51A3", "L3" = "#1F6FB4",
             "L4" = "#D9612C", "L5" = "#0E7C7B", "L6" = "#7E9B2F",
             "L7" = "#C2399B", "L8" = "#1793A5")
mix_col <- function(col, with, amount) {
  a <- grDevices::col2rgb(col)[, 1]; b <- grDevices::col2rgb(with)[, 1]
  grDevices::rgb(t(round(a + (b - a) * amount)), maxColorValue = 255)
}
# natural numeric order: L3 < L3.1 < L3.1.1 < L3.2 < L4 ...
sub_key <- function(s) {
  n <- suppressWarnings(as.numeric(strsplit(sub("^L", "", s), ".", fixed = TRUE)[[1]]))
  n[is.na(n)] <- 0
  paste(sprintf("%03d", c(n, rep(0, 6))[1:6]), collapse = ".")
}
lineage_anchored_palette <- function(vals) {
  v <- as.character(vals[!is.na(vals)])
  lv <- setdiff(unique(v), "Unknown")
  if (!length(lv)) return(c("Unknown" = "#E3E3E3"))
  lv <- lv[order(vapply(lv, sub_key, ""))]
  fam <- sub("^(L[0-9]+).*$", "\\1", lv)
  out <- setNames(rep(NA_character_, length(lv)), lv)
  for (f in unique(fam)) {
    i <- which(fam == f)
    base <- if (f %in% names(LIN_HUE)) LIN_HUE[[f]] else "#7F7F7F"
    ramp <- grDevices::colorRampPalette(
      c(mix_col(base, "#FFFFFF", 0.55), base, mix_col(base, "#101010", 0.35)))
    out[i] <- ramp(max(length(i), 3))[seq_len(length(i))]
  }
  if ("Unknown" %in% v) out <- c(out, "Unknown" = "#E3E3E3")
  out
}
if (have$sublineage) {
  meta$sublineage <- factor(meta$sublineage,
                            levels = names(lineage_anchored_palette(meta$sublineage)))
  sub_cols <- lineage_anchored_palette(levels(meta$sublineage))
}

# ---------------------------------------------- mixed sub-lineage colours ---
# On the other figures a mixed isolate is coloured by its primary call and
# the mixture is only ringed.  One figure instead gives each mixture its own
# colour and its own line in the Sub-lineage key, so the ring names which
# sub-lineages were mixed without any text on the tree.  A mixture sits on
# neither family's ramp, so its colour is chosen to lie as far as possible in
# RGB from every single-lineage colour and from the other mixtures.
MIX_CANDIDATES <- c(
  "#111111", "#6A51A3", "#C2399B", "#B3261E", "#E8B700", "#0E7C7B",
  "#7E9B2F", "#1793A5", "#8C6D4B", "#3D348B", "#5F0F40", "#2B4162",
  "#00A6A6", "#9E2A2B", "#4C9F70", "#A23B72", "#BC4B51", "#007F5F",
  "#7A7A7A", "#D55E00", "#CC79A7", "#009E73", "#0072B2", "#56B4E9")
# RGB distance says little about what the eye separates, so the mixtures are
# spread in CIE Lab, where a distance of roughly 25 or more reads as a clearly
# different colour.
.lab <- function(x) grDevices::convertColor(t(grDevices::col2rgb(x)) / 255,
                                            "sRGB", "Lab")
farthest_colours <- function(n, taken) {
  if (n <= 0) return(character(0))
  cand <- MIX_CANDIDATES; out <- character(0); used <- unique(taken)
  for (i in seq_len(n)) {
    if (!length(cand)) { out <- c(out, rep("#555555", n - length(out))); break }
    cm <- .lab(cand); um <- .lab(used)
    d <- if (length(used))
           apply(cm, 1, function(r) min(sqrt(colSums((t(um) - r)^2))))
         else rep(Inf, nrow(cm))
    k <- which.max(d)
    out <- c(out, cand[k]); used <- c(used, cand[k]); cand <- cand[-k]
  }
  out
}
have$sublineage_mix <- FALSE
if (have$sublineage && any(!is.na(meta$mixed_sublineage))) {
  .mixv <- sort(unique(na.omit(meta$mixed_sublineage)))
  # group the mixtures by the sub-lineage they start from
  .mixv <- .mixv[order(vapply(sub(" .*$", "", .mixv), sub_key, ""), .mixv)]
  meta$sublineage_mix <- factor(
    ifelse(!is.na(meta$mixed_sublineage), meta$mixed_sublineage,
           as.character(meta$sublineage)),
    levels = c(levels(meta$sublineage), .mixv))
  sub_mix_cols <- c(sub_cols,
                    setNames(farthest_colours(length(.mixv), unname(sub_cols)),
                             .mixv))
  have$sublineage_mix <- TRUE
  cat("    mixed sub-lineages given their own colour:",
      paste(.mixv, collapse = ", "), "\n")
}
if (have$family)     fam_cols <- make_palette(meta$family)
if (have_clusters) {
  cl_levels <- unique(na.omit(meta$cluster))
  cl_levels <- cl_levels[order(suppressWarnings(as.numeric(gsub("\\D", "", cl_levels))), cl_levels)]
  cl_cols <- setNames(rep(CLUSTER_PAL, length.out = length(cl_levels)), cl_levels)
  # Without this the numeric order above is thrown away: ggplot builds the
  # discrete scale from the data, which for a character column is sorted as
  # text -- C1, C10, C2, C3 ...
  meta$cluster <- factor(meta$cluster, levels = cl_levels)
}

# ------------------------------------------------------------------ save ---
save_fig <- function(p, base, w, h, dpi = 600) {
  path <- file.path(out_dir, base)
  ok <- function(expr, what) tryCatch({ expr; TRUE },
    error = function(e) { cat("    [warning]", what, "failed:", conditionMessage(e), "\n"); FALSE })
  ok(ggsave(paste0(path, ".pdf"), p, width = w, height = h, limitsize = FALSE,
            device = grDevices::cairo_pdf), "PDF (cairo)") ||
    ok(ggsave(paste0(path, ".pdf"), p, width = w, height = h, limitsize = FALSE), "PDF")
  # Cairo's PNG surface tops out near 32767 px, so cap the dpi rather than
  # letting a large canvas fail the render outright.
  # two limits: the long edge against Cairo's PNG surface, and total pixels
  # against memory -- a 24 x 170 in canvas at 300 dpi is 2.6 gigapixels.
  dpi_eff <- floor(min(dpi, 14000 / max(w, h), sqrt(130e6 / (w * h))))
  dpi_eff <- max(dpi_eff, 50)
  if (dpi_eff < dpi)
    cat(sprintf("    [info] PNG dpi %d -> %d so the %.0fx%.0f in canvas stays inside Cairo's limit (PDF/SVG/EPS are vector and unaffected)\n",
                dpi, dpi_eff, w, h))
  ok(ggsave(paste0(path, ".png"), p, width = w, height = h, dpi = dpi_eff, limitsize = FALSE), "PNG")
  if (HAS_SVGLITE)
    ok(ggsave(paste0(path, ".svg"), p, width = w, height = h, limitsize = FALSE,
              device = svglite::svglite), "SVG")
  else
    ok(ggsave(paste0(path, ".svg"), p, width = w, height = h, limitsize = FALSE,
              device = grDevices::svg), "SVG")
  ok(ggsave(paste0(path, ".eps"), p, width = w, height = h, limitsize = FALSE,
            device = grDevices::cairo_ps), "EPS")
  cat("  ->", paste0(base, ".{pdf,png,svg,eps}"), "\n")
}

# Node-support dots are off by default; the counts still print to the log and
# SHOW_SUPPORT=1 draws them.
SHOW_SUPPORT <- identical(Sys.getenv("SHOW_SUPPORT"), "1")

# ---------------------------------------------------------- shared parts ---
add_support <- function(p, size = 1.8) {
  if (is.null(support_df)) return(p)
  p <- p %<+% support_df
  p + geom_point2(aes(subset = (!isTip & !is.na(support_ok) & support_ok)),
                  shape = 21, size = size, colour = "black",
                  fill = "#FFC400", stroke = 0.35, na.rm = TRUE)
}

# A ring around the tip marks an isolate whose caller reported more than one
# lineage -- the same isolates the mixed-infection screen flags.  Shape, not
# colour, so it survives greyscale and does not spend a hue.
add_mixed <- function(p, size = 2.6, key = 7) {
  if (is.null(meta$mixed_call) || !any(meta$mixed_call)) return(p)
  # "(n = 9)" sitting two legend blocks above a list of clusters reads as a
  # cluster count -- it was misread as one.  Say what the number counts, in
  # the label itself, and put no bare "n =" near the Cluster legend.
  .nmix <- sum(meta$mixed_call)
  lab <- sprintf("%d isolate%s with >1 lineage called",
                 .nmix, if (.nmix == 1) "" else "s")
  # Keyed through its own colour scale: the ring used to be explained only in
  # the subtitle, so once that was removed nothing on the figure said what it
  # meant.  An unexplained glyph on a figure is worse than no glyph.
  p + ggnewscale::new_scale_colour() +
    geom_tippoint(aes(subset = (!is.na(mixed_call) & mixed_call), colour = lab),
                  shape = 21, size = size * 1.75, stroke = 0.9,
                  fill = NA, na.rm = TRUE) +
    scale_colour_manual(values = setNames("#111111", lab), name = "Mixed lineage call",
                        guide = guide_legend(order = 3,
                          override.aes = list(shape = 21, fill = NA,
                                              size = key, stroke = 1.1)))
}

add_tippoints <- function(p, size = 2.6, key = 7) {
  if (have$drtype && have$lineage) {
    p + geom_tippoint(aes(shape = lineage, fill = drtype), size = size,
                      stroke = 0.4, colour = "#1A1A1A", na.rm = TRUE) +
      scale_shape_manual(values = lin_shapes, name = "Lineage", na.translate = FALSE) +
      scale_fill_manual(values = dr_cols, name = "Resistance", na.translate = FALSE) +
      guides(fill = guide_legend(order = 1,
               override.aes = list(shape = 21, size = key, stroke = 0.7)),
             shape = guide_legend(order = 2,
               override.aes = list(size = key, stroke = 0.7, fill = "grey70")))
  } else if (have$drtype) {
    p + geom_tippoint(aes(fill = drtype), shape = 21, size = size,
                      stroke = 0.4, colour = "#1A1A1A", na.rm = TRUE) +
      scale_fill_manual(values = dr_cols, name = "Resistance", na.translate = FALSE)
  } else if (have$lineage) {
    p + geom_tippoint(aes(fill = lineage), shape = 21, size = size,
                      stroke = 0.4, colour = "#1A1A1A", na.rm = TRUE) +
      scale_fill_manual(values = lin_cols, name = "Lineage", na.translate = FALSE)
  } else {
    p + geom_tippoint(size = size * 0.7, colour = "#33394A", na.rm = TRUE)
  }
}

# gheatmap installs a default fill scale of its own (and, on a fan layout, a y
# scale), which the manual scale added just after it then replaces.  That is
# exactly what we want, but ggplot announces it for every bar on every figure,
# and a genuine scale collision would be lost among two dozen identical lines.
# Muffle only those two messages; everything else still prints.
quiet_scales <- function(expr) {
  withCallingHandlers(
    expr,
    message = function(m) {
      if (grepl("already present", conditionMessage(m), fixed = TRUE) &&
          grepl("replace the existing scale", conditionMessage(m), fixed = TRUE))
        invokeRestart("muffleMessage")
    },
    # ggtree still passes `size` to line geoms; the lifecycle warning is about
    # ggtree's own code, not this script, and there is nothing to act on here.
    warning = function(w) {
      if (grepl("`size` aesthetic for lines was deprecated",
                conditionMessage(w), fixed = TRUE))
        invokeRestart("muffleWarning")
    })
}

# One annotation ring / column, drawn with gheatmap on its own fill scale
# Each bar carries its own name, so a reader does not have to count columns
# against the legend order to work out which strip is which.
add_ring <- function(p, column, cols, title, offset, width,
                     name_bar = TRUE, name_angle = 90, name_size = 3.2,
                     show_legend = TRUE, legend_ncol = 1) {
  df <- data.frame(x = meta[[column]], row.names = meta$label, stringsAsFactors = FALSE)
  names(df) <- title
  # gheatmap reshapes this frame, and the factor levels set on meta$cluster do
  # not survive the round trip -- ggplot then orders the key as text, giving
  # "C1 C10 C2 C3 ... C9".  With C10 sitting second, reading down the key gives
  # nine labels in sequence and the tenth is easy to miss entirely.  Order the
  # key from the palette instead, which is where the intended order lives, and
  # keep only the values actually drawn so absent categories stay out.
  .vals <- as.character(meta[[column]])
  .present <- intersect(names(cols), unique(.vals[!is.na(.vals) & nzchar(.vals)]))
  ncol <- legend_ncol   # one entry per line unless the key is too long to fit
  build <- function(with_names) quiet_scales({
    g <- gheatmap(p + new_scale_fill(), df, offset = offset, width = width,
                  color = NA,
                  colnames = with_names,
                  colnames_position = "top",
                  colnames_angle = name_angle,
                  colnames_offset_y = if (with_names) n_tip * 0.012 else 0,
                  hjust = 0, font.size = name_size)   # rises from the bar top
    sc <- list(values = cols, name = title, na.value = "#F0F0F0",
               na.translate = FALSE,
               guide = if (show_legend)
                         guide_legend(ncol = ncol, order = 10) else "none")
    if (length(.present)) { sc$breaks <- .present; sc$limits <- .present }
    g + do.call(scale_fill_manual, sc)
  })
  out <- tryCatch(build(name_bar), error = function(e) NULL)
  if (is.null(out) && name_bar)
    out <- tryCatch({ cat("    [info] bar label for", title,
                          "could not be placed; drawing the bar unlabelled\n")
                      build(FALSE) }, error = function(e) NULL)
  if (is.null(out)) {
    cat("    [warning] ring", title, "skipped\n"); return(p)
  }
  out
}

# Each figure is drawn twice: once colouring the Sub-lineage ring by the
# primary call, and once giving every mixture a colour and a key line of its
# own.  The switch is global because all three builders share this one ring,
# and the runner sets it from the job before calling the builder.
MIXED_DETAIL <- FALSE
sub_ring_spec <- function() {
  use <- isTRUE(MIXED_DETAIL) && isTRUE(have$sublineage_mix)
  col <- if (use) "sublineage_mix" else "sublineage"
  list(column = col,
       cols   = if (use) sub_mix_cols else sub_cols,
       # Naming every mixture can double the key; past about 14 entries one
       # column runs off the bottom of the canvas, so it wraps instead.
       ncol   = max(1, min(3, ceiling(length(levels(meta[[col]])) / 14))))
}

# The run details (isolate count, rooting, mixed calls, clusters) all print to
# the log; they are not drawn on the figure.
subtitle_unused <- paste0(
  n_tip, " isolates",
  if (isTRUE(outgroup_dropped))
    paste0(" \u00b7 rooted on ", outgroup_tip, " (pruned)") else "",
  if (!is.null(meta$mixed_call) && any(meta$mixed_call))
    paste0(" \u00b7 ", sum(meta$mixed_call), " with >1 lineage called (ringed)") else "",
  if (have_clusters) paste0(" \u00b7 ", length(unique(na.omit(meta$cluster))),
                            " cluster(s) at \u2264", snp_recent, " SNPs") else "",
  if (!is.null(support_df)) " \u00b7 yellow dots: well-supported nodes" else ""
)

# Type size and canvas move together: asking for a larger font on a canvas
# sized for a smaller one just makes the labels collide.
# A PDF page stops at 14400 pt (200 in), so a canvas that grows linearly with
# the cohort fails outright past about 625 tips.  Cap it, and once a tip row
# is too thin to hold a label, drop the labels instead of shrinking them into
# an unreadable smear -- tree_tip_annotation.csv still lists every isolate.
MAX_CANVAS_IN <- 170
rect_w <- 14 + 0.12 * max(nchar(meta$tip_label))
rect_h <- min(MAX_CANVAS_IN, max(10, n_tip * 0.32))
circ_s <- min(90, max(17, 11 + n_tip * 0.115))

row_pt      <- rect_h * 72 / n_tip                 # vertical room per tip
arc_pt      <- (pi * circ_s * 0.78 * 72) / n_tip   # arc per tip on the fan
# How large the coloured tip symbols are drawn. One knob so the circular
# and rectangular trees keep their relative sizing; raise it if the tips
# still read as too small at the size you print.
TIP_SCALE <- suppressWarnings(as.numeric(Sys.getenv("TBG_TIP_SCALE", "1.8")))
if (is.na(TIP_SCALE) || TIP_SCALE <= 0) TIP_SCALE <- 1.8

SHOW_TIPLAB      <- row_pt >= 7
SHOW_TIPLAB_CIRC <- arc_pt >= 6
if (!SHOW_TIPLAB)
  cat(sprintf("  [info] %d tips: %.1f pt per row, so isolate labels are left off the rectangular figures\n",
              n_tip, row_pt))
if (!SHOW_TIPLAB_CIRC)
  cat(sprintf("  [info] %d tips: %.1f pt of arc per tip, so isolate labels are left off the circular figures\n",
              n_tip, arc_pt))

# ====================================================== 1. RECTANGULAR =====
build_rectangular <- function(cladogram = FALSE) {
  p <- ggtree(tree, layout = "rectangular", size = 0.4, colour = "#33394A",
              branch.length = if (cladogram) "none" else "branch.length") %<+% meta
  if (SHOW_SUPPORT) p <- add_support(p)
  p <- add_tippoints(p, size = 2.6 * TIP_SCALE)
  p <- add_mixed(p, size = 2.6 * TIP_SCALE)

  depth <- max(p$data$x, na.rm = TRUE)
  if (!is.finite(depth) || depth <= 0) depth <- 1
  step <- depth * 0.035

  # Size the tip labels from the room each tip actually has, not from a bare
  # tip count: at 108 tips on an 18 in canvas every tip owns ~12 pt of height,
  # so the old 180/n_tip rule set 4.7 pt where 7 pt fits comfortably.
  tip_mm <- min(6.0, max(2.0, row_pt * 0.74 / 2.845))
  if (SHOW_TIPLAB)
    p <- p + geom_tiplab(aes(label = tip_label), size = tip_mm,
                         offset = step * 0.4, align = TRUE, linetype = "dotted",
                         linesize = 0.15, colour = "black", fontface = "bold")

  # Room for the tip labels before the bars start. The per-character
  # allowance has to scale with the font: at the 6 mm cap an 8-character
  # ID is about 30 mm wide, and a flat 0.010 of tree depth assumed a much
  # smaller label, so the bars were drawn over the last character or two.
  # Floored at the old value, so smaller fonts are never given less room.
  lab_room <- if (SHOW_TIPLAB)
                depth * max(0.010, 0.0035 * tip_mm) *
                  max(nchar(meta$tip_label)) + step else step
  off <- lab_room
  # sub-lineage first: set against the topology it should agree with.  Then the
  # clusters, which are the finding, then the spoligotype for reference.
  # The third bar is the drug-resistance type, which is what the cohort is
  # about; the spoligotype family is still written to tree_tip_annotation.csv.
  # Its colours are the Resistance legend's, so the bar draws no second one.
  bar_mm <- max(4.2, min(6.5, tip_mm * 1.25))
  head_room <- max(60, 0.62 * bar_mm * 2.845 * 13)   # "Sub-lineage" + slack
  .sr <- sub_ring_spec()
  if (have$sublineage) { p <- add_ring(p, .sr$column, .sr$cols, "Sub-lineage", off, 0.032, name_size = bar_mm, legend_ncol = .sr$ncol); off <- off + depth * 0.050 }
  if (have_clusters)   { p <- add_ring(p, "cluster", cl_cols, "Cluster", off, 0.032, name_size = bar_mm);         off <- off + depth * 0.050 }
  if (have$drtype)     { p <- add_ring(p, "drtype", dr_cols, "DR type", off, 0.032, name_size = bar_mm,
                                       show_legend = FALSE);                                                      off <- off + depth * 0.050 }

  # theme_tree2 draws a measured x-axis below the whole figure, and the
  # annotation bars sit on that same x range -- so an unrestricted axis puts
  # tick marks under the bars, where distance has no meaning.  Ticks stop at
  # the tree's own depth.
  if (!cladogram)
    p <- p + scale_x_continuous(breaks = pretty(c(0, depth), n = 4)) +
      xlab("substitutions per site")

  p +
    (if (cladogram) theme_tree() else theme_tree2()) +
    theme(legend.position = "right",
          legend.key.size = unit(0.95, "cm"),
          legend.spacing.y = unit(0.26, "cm"),
          legend.text = element_text(size = 15),
          legend.title = element_text(size = 17, face = "bold"),
          plot.title = element_text(size = 17, hjust = 0),
          axis.text.x = element_text(size = 14),
          axis.title.x = element_text(size = 15, colour = "#4B5563"),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          plot.margin = margin(head_room, 30, 14, 12)) +
    coord_cartesian(clip = "off")
}

# ============================================================ 2. CIRCULAR ==
build_circular <- function(cladogram = FALSE) {
  p <- ggtree(tree, layout = "fan", open.angle = 18, size = 0.4, colour = "#33394A",
              branch.length = if (cladogram) "none" else "branch.length") %<+% meta
  if (SHOW_SUPPORT) p <- add_support(p, size = 1.5)
  p <- add_tippoints(p, size = 2.2 * TIP_SCALE, key = 9)
  p <- add_mixed(p, size = 2.2 * TIP_SCALE, key = 9)

  depth <- max(p$data$x, na.rm = TRUE)
  if (!is.finite(depth) || depth <= 0) depth <- 1

  off <- depth * 0.03
  # In a fan layout the bar name rides the circle, so it is set upright.
  .sr <- sub_ring_spec()
  if (have$sublineage) { p <- add_ring(p, .sr$column, .sr$cols, "Sub-lineage", off, 0.040, name_angle = 90, name_size = 5.6,
                                       legend_ncol = .sr$ncol);                                                                 off <- off + depth * 0.066 }
  if (have_clusters)   { p <- add_ring(p, "cluster", cl_cols, "Cluster", off, 0.040, name_angle = 90, name_size = 5.6);         off <- off + depth * 0.066 }
  if (have$drtype)     { p <- add_ring(p, "drtype", dr_cols, "DR type", off, 0.040, name_angle = 90, name_size = 5.6,
                                       show_legend = FALSE);                                                                    off <- off + depth * 0.066 }

  # Build from p explicitly.  Writing this as
  #   (if (cond) geom_tiplab2(...) else NULL) + theme(...)
  # drops p from the result entirely, and neither branch errors: geom_tiplab2
  # returns a LIST of layers (one per half of the fan), and both
  # `list(...) + theme(...)` and `NULL + theme(...)` fall through every branch
  # of ggplot2's `+.gg` and return NULL invisibly.  The figure was then skipped
  # with no message at all.
  circ_lab <- min(6.2, max(2.0, arc_pt * 0.74 / 2.845))
  if (SHOW_TIPLAB_CIRC)
    p <- p + geom_tiplab2(aes(label = tip_label),
                          size = circ_lab,
                          offset = off + depth * 0.02, align = TRUE,
                          linetype = "dotted", linesize = 0.12, colour = "black", fontface = "bold")

  p +
    theme(legend.position = "right",
          legend.key.size = unit(1.35, "cm"),
          legend.spacing.y = unit(0.32, "cm"),
          legend.text = element_text(size = 20),
          legend.title = element_text(size = 26, face = "bold"),
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(),
          plot.margin = margin(14, 14, 14, 14))
}

# =================================================== 3. PER-DRUG RESISTANCE ==
# One column (rectangular) or ring (circular) per drug, from TB-Profiler's own
# per-drug columns: the cell is filled in the drug's colour where TB-Profiler
# reported a resistance mutation and left blank where it reported "-".  Drugs
# with no resistant isolate in the cohort are dropped rather than drawn as a
# column of empty cells, and are named in the log.
is_resistant_cell <- function(x) {
  x <- trimws(as.character(x))
  !is.na(x) & nzchar(x) & x != "-" & !(tolower(x) %in% c("na", "none", "s", "susceptible"))
}

drug_matrix <- function() {
  if (is.null(drug_calls) || is.null(drug_meta) || nrow(drug_meta) == 0) return(NULL)
  abbrs <- drug_meta$abbr
  n_res <- vapply(abbrs, function(a) sum(is_resistant_cell(drug_calls[[a]])), integer(1))
  keep  <- abbrs[n_res > 0]
  if (!length(keep)) {
    cat("  [info] no drug has a resistance call in this cohort; drug figures skipped\n")
    return(NULL)
  }
  if (any(n_res == 0))
    cat("  Drugs with no resistant isolate (column not drawn): ",
        paste(abbrs[n_res == 0], collapse = ", "), "\n")
  # as a factor in catalogue order, so the legend reads RIF INH EMB ... like
  # the columns do, instead of sorting itself alphabetically
  m <- as.data.frame(lapply(keep, function(a)
         factor(ifelse(is_resistant_cell(drug_calls[[a]]), a, NA_character_),
                levels = keep)),
       stringsAsFactors = FALSE)
  # the header carries the count, so prevalence is readable off the figure;
  # the cell values stay the bare abbreviation so the legend is not repeated
  names(m) <- sprintf("%s (%d)", keep, n_res[n_res > 0])
  rownames(m) <- drug_calls$label
  cat(sprintf("  Drug columns drawn: %d (%s)\n", length(keep), paste(keep, collapse = " ")))

  # A TB-Profiler cell can hold more than one mutation for the same drug.
  # The panel can only show "resistant", so the calls themselves are written
  # out beside the figures and the multi-mutation cells are counted here.
  n_multi <- vapply(keep, function(a)
      sum(is_resistant_cell(drug_calls[[a]]) & grepl("[,;&]", drug_calls[[a]])), integer(1))
  if (any(n_multi > 0))
    cat("  Cells with more than one mutation for the same drug: ",
        paste(sprintf("%s=%d", keep[n_multi > 0], n_multi[n_multi > 0]), collapse = " "),
        "\n", sep = "")
  tbl <- data.frame(label = drug_calls$label, stringsAsFactors = FALSE)
  for (a in keep) tbl[[a]] <- drug_calls[[a]]
  tbl$n_drugs_resistant <- rowSums(vapply(keep,
      function(a) is_resistant_cell(drug_calls[[a]]), logical(nrow(drug_calls))))
  tbl$n_multi_mutation_drugs <- rowSums(vapply(keep,
      function(a) is_resistant_cell(drug_calls[[a]]) & grepl("[,;&]", drug_calls[[a]]),
      logical(nrow(drug_calls))))
  tryCatch({
    write.csv(tbl, file.path(out_dir, "drug_resistance_calls.csv"), row.names = FALSE)
    cat("  Wrote drug_resistance_calls.csv (the table behind the drug panel)\n")
  }, error = function(e) invisible(NULL))
  list(m = m, keep = keep,
       cols = setNames(drug_meta$colour[match(keep, drug_meta$abbr)], keep),
       n_res = n_res[n_res > 0])
}

DRUGS <- drug_matrix()

build_drug_figure <- function(layout = "rectangular", cladogram = FALSE) {
  if (is.null(DRUGS)) return(NULL)
  circular <- identical(layout, "circular")
  p <- ggtree(tree, layout = if (circular) "fan" else "rectangular",
              open.angle = if (circular) 18 else 0,
              size = 0.4, colour = "#33394A",
              branch.length = if (cladogram) "none" else "branch.length") %<+% meta
  p <- add_tippoints(p, size = (if (circular) 2.2 else 2.6) * TIP_SCALE,
                     key = if (circular) 9 else 7)
  p <- add_mixed(p, size = (if (circular) 2.2 else 2.6) * TIP_SCALE,
                 key = if (circular) 9 else 7)

  depth <- max(p$data$x, na.rm = TRUE)
  if (!is.finite(depth) || depth <= 0) depth <- 1
  nd <- length(DRUGS$keep)

  if (circular) {
    off <- depth * 0.03
    lab_sz <- max(4.0, min(6.2, 580 / n_tip))
    bar_mm <- 5.6
  } else {
    tip_mm <- min(6.0, max(2.0, row_pt * 0.74 / 2.845))
    step <- depth * 0.035
    if (SHOW_TIPLAB)
      p <- p + geom_tiplab(aes(label = tip_label), size = tip_mm,
                           offset = step * 0.4, align = TRUE, linetype = "dotted",
                           linesize = 0.15, colour = "black", fontface = "bold")
    off <- if (SHOW_TIPLAB)
             depth * max(0.010, 0.0035 * tip_mm) *
               max(nchar(meta$tip_label)) + step else step
    bar_mm <- max(4.2, min(6.5, tip_mm * 1.25))
  }

  # Which isolates are in a transmission cluster belongs beside the drug
  # calls: clustered resistance is transmitted resistance, and that is the
  # pairing the figure exists to show.
  if (have_clusters) {
    p <- add_ring(p, "cluster", cl_cols, "Cluster", off,
                  if (circular) 0.040 else 0.032, name_size = bar_mm)
    off <- off + depth * (if (circular) 0.066 else 0.050)
  }
  # The overall drug-resistance type sits directly in front of the per-drug
  # columns, so the summary call and the calls it is made of read together.
  # Its colours are the Resistance legend's, so it draws no second legend.
  if (have$drtype) {
    p <- add_ring(p, "drtype", dr_cols, "DR type", off,
                  if (circular) 0.040 else 0.032, name_size = bar_mm,
                  show_legend = FALSE)
    off <- off + depth * (if (circular) 0.066 else 0.050)
  }
  head_room <- max(60, 0.62 * bar_mm * 2.845 * (max(nchar(names(DRUGS$m))) + 3))

  # one gheatmap for every drug at once: each cell holds its own drug's
  # abbreviation when resistant, so the fill scale gives each drug its colour
  # and the column headers name them.
  pan_w <- min(0.62, 0.042 * nd)
  g <- tryCatch(
    quiet_scales(
    gheatmap(p + new_scale_fill(), DRUGS$m, offset = off, width = pan_w,
             color = "white", colnames = TRUE, colnames_position = "top",
             colnames_angle = 90, colnames_offset_y = n_tip * 0.012,
             hjust = 0, font.size = if (circular) 5.2 else 5.6) +
      scale_fill_manual(values = DRUGS$cols, breaks = DRUGS$keep,
                        name = "Resistance mutation",
                        na.value = "#F4F4F6", na.translate = FALSE,
                        guide = guide_legend(ncol = if (nd > 8) 2 else 1, order = 10))),
    error = function(e) { cat("  [warning] drug panel failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(g)) return(NULL)
  p <- g

  if (circular && SHOW_TIPLAB_CIRC)
    p <- p + geom_tiplab2(aes(label = tip_label), size = lab_sz,
                          offset = off + depth * (pan_w + 0.04), align = TRUE,
                          linetype = "dotted", linesize = 0.12, colour = "black", fontface = "bold")

  else if (!cladogram)
    p <- p + scale_x_continuous(breaks = pretty(c(0, depth), n = 4)) +
      xlab("substitutions per site")

  p +
    (if (circular) theme_tree() else if (cladogram) theme_tree() else theme_tree2()) +
    theme(legend.position = "right",
          legend.key.size = unit(if (circular) 1.35 else 0.95, "cm"),
          legend.spacing.y = unit(0.24, "cm"),
          legend.text = element_text(size = if (circular) 20 else 15),
          legend.title = element_text(size = if (circular) 26 else 17, face = "bold"),
          # element_blank() on the PARENT (axis.text) does not override a
          # child that was set explicitly, which is why blanking axis.text
          # left these ticks on the fan.  Blank the child itself.
          axis.text.x = if (circular) element_blank() else element_text(size = 14),
          axis.title.x = element_text(size = 14, colour = "#4B5563"),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          plot.margin = margin(if (circular) 14 else head_room, 30, 14, 12)) +
    # A fan draws its tip-index axis around the circle and the panels sit on
    # the x range, so both axes leak numbers into the drawing unless blanked.
    (if (circular) theme(axis.text = element_blank(), axis.ticks = element_blank(),
                         axis.title = element_blank()) else NULL) +
    # coord_cartesian() REPLACES the coordinate system, and a fan layout is
    # drawn in polar coordinates -- setting it on a fan flattens the circle
    # into a rectangle.  Rectangular layouts only.
    (if (circular) NULL else coord_cartesian(clip = "off"))
}

# ============================================================== build all ==
drug_w_extra <- if (is.null(DRUGS)) 0 else max(2, 0.42 * length(DRUGS$keep))

# ====================================== CLUSTER vs TREE CONSISTENCY CHECK ==
# A cluster called at <=12 SNPs is a statement about recent transmission.  The
# ML tree is independent evidence for the same claim, so the two should agree:
# a cluster whose members do not form a clade -- above all one with unrelated
# isolates sitting inside its smallest containing clade -- is weak evidence
# however tight its pairwise distances are, and is worth looking at before it
# goes into a transmission narrative.
cluster_monophyly <- function() {
  if (!have_clusters) return(invisible(NULL))
  # Read the distance matrix once, if it is there.  Row/column names are the
  # isolate labels; a missing or unreadable file just means no distances.
  DM <- NULL
  if (exists("dist_path") && nzchar(dist_path) && file.exists(dist_path)) {
    DM <- tryCatch({
      m <- read.csv(dist_path, row.names = 1, check.names = FALSE)
      m <- as.matrix(m); storage.mode(m) <- "numeric"; m
    }, error = function(e) NULL)
    if (is.null(DM)) cat("  [warning] could not read", dist_path, "\n")
  }
  # Smallest distance from each intruder to any member of the cluster.
  near <- function(intr, tips) {
    if (is.null(DM) || !length(intr)) return(rep(NA_real_, length(intr)))
    vapply(intr, function(x) {
      if (!(x %in% rownames(DM))) return(NA_real_)
      m <- intersect(tips, colnames(DM))
      if (!length(m)) return(NA_real_)
      suppressWarnings(min(DM[x, m], na.rm = TRUE))
    }, numeric(1))
  }
  cl_v <- meta$cluster
  keep <- !is.na(cl_v) & nzchar(as.character(cl_v))
  if (!any(keep)) return(invisible(NULL))
  groups <- split(meta$label[keep], as.character(cl_v[keep]))
  groups <- groups[order(suppressWarnings(as.numeric(gsub("\\D+", "", names(groups)))),
                         names(groups))]
  rows <- lapply(names(groups), function(nm) {
    tips <- intersect(groups[[nm]], tree$tip.label)
    if (length(tips) < 2)
      return(data.frame(Cluster = nm, N = length(groups[[nm]]),
                        On_tree = length(tips), Monophyletic = NA,
                        Clade_size = NA, Intruders = NA, Verdict = "single isolate",
                        Nearest_intruder_SNP = NA_real_,
                        Intruder_isolates = "", stringsAsFactors = FALSE))
    mono <- isTRUE(try(ape::is.monophyletic(tree, tips), silent = TRUE))
    intr <- character(0); clade_n <- length(tips)
    if (!mono) {
      node <- tryCatch(ape::getMRCA(tree, tips), error = function(e) NULL)
      if (!is.null(node)) {
        clade <- tryCatch(ape::extract.clade(tree, node)$tip.label,
                          error = function(e) character(0))
        intr <- setdiff(clade, tips); clade_n <- length(clade)
      }
    }
    # A few intruders can be an unsampled intermediate or an unresolved node; a
    # clade covering much of the tree means the cluster is not a transmission
    # unit on tree evidence at all.  Those are different findings, so name them.
    # "Scattered" has to mean large relative to the CLUSTER as well as to the
    # tree.  Half the tree alone is not enough: on a small tree a clade holding
    # 4 members plus 3 others is half the tips while still being a tight group.
    verdict <- if (mono) "clade"
               else if (length(intr) <= 2) "near-clade"
               else if (clade_n >= 0.5 * length(tree$tip.label) &&
                        clade_n >= 4 * length(tips)) "scattered across the tree"
               else "not a clade"
    # Cap the list: a scattered cluster would otherwise write a hundred names
    # into one cell, which is neither readable nor informative.
    d <- near(intr, tips)
    # Name each intruder with its distance to the nearest cluster member.
    lab_i <- if (length(intr))
               ifelse(is.finite(d), sprintf("%s(%g SNP)", intr, d), intr)
             else character(0)
    shown <- if (length(lab_i) > 10)
               paste0(paste(utils::head(lab_i, 10), collapse = ";"),
                      sprintf(";…(+%d more)", length(lab_i) - 10))
             else paste(lab_i, collapse = ";")
    nearest <- if (length(d) && any(is.finite(d))) min(d, na.rm = TRUE) else NA_real_
    data.frame(Cluster = nm, N = length(groups[[nm]]), On_tree = length(tips),
               Monophyletic = mono, Clade_size = clade_n,
               Intruders = length(intr), Verdict = verdict,
               Nearest_intruder_SNP = nearest,
               Intruder_isolates = shown, stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  testable <- tab[!is.na(tab$Monophyletic), , drop = FALSE]
  if (nrow(testable)) {
    n_mono <- sum(testable$Monophyletic)
    cat(sprintf("  Clusters that form a clade on the tree: %d of %d\n",
                n_mono, nrow(testable)))
    bad <- testable[!testable$Monophyletic, , drop = FALSE]
    if (nrow(bad))
      for (i in seq_len(nrow(bad)))
        cat(sprintf("    %s (n=%d): %s — smallest clade holding it has %d tip(s)%s\n",
                    bad$Cluster[i], bad$On_tree[i], bad$Verdict[i],
                    bad$Clade_size[i],
                    if (bad$Intruders[i] > 0 && bad$Intruders[i] <= 6)
                      paste0("; also in that clade: ", bad$Intruder_isolates[i])
                    else ""))
    # These isolates share ancestry with cluster members but sit above the
    # transmission threshold, so they are NOT transmission links -- say so
    # plainly rather than describing them as near-misses, which would invite
    # the threshold to be relaxed after the fact.
    thr_snp <- if (exists("snp_recent") && is.finite(snp_recent)) snp_recent else 12L
    above <- testable[!testable$Monophyletic &
                      is.finite(testable$Nearest_intruder_SNP) &
                      testable$Nearest_intruder_SNP > thr_snp, , drop = FALSE]
    if (nrow(above)) {
      # Report the closest one only.  A range here would be the range of each
      # cluster's NEAREST co-occupant, which a reader would take for the range
      # of all of them; the per-cluster lines above already give every value.
      cat(sprintf("    %d %s a clade with isolate(s) above the <=%d SNP transmission threshold, the closest at %g SNPs: phylogenetically related, not transmission links\n",
                  nrow(above),
                  if (nrow(above) == 1) "cluster shares" else "clusters share",
                  thr_snp, min(above$Nearest_intruder_SNP)))
    }
  }
  tryCatch(write.csv(tab, file.path(out_dir, "cluster_monophyly.csv"),
                     row.names = FALSE), error = function(e) invisible(NULL))
  invisible(tab)
}
tryCatch(cluster_monophyly(),
         error = function(e) cat("  [warning] cluster/tree check skipped:",
                                 conditionMessage(e), "\n"))

jobs <- list(
  list(name = "tb_phylogeny_rectangular", fn = function() build_rectangular(FALSE),
       w = rect_w, h = rect_h, what = "RECTANGULAR PHYLOGRAM"),
  list(name = "tb_phylogeny_rectangular_cladogram", fn = function() build_rectangular(TRUE),
       w = rect_w, h = rect_h, what = "RECTANGULAR CLADOGRAM"),
  # The rectangular pair again with the mixtures named in the key. Wider:
  # that key runs to two columns.
  list(name = "tb_phylogeny_rectangular_mixed",
       fn = function() build_rectangular(FALSE), mixed = TRUE,
       w = rect_w + 5, h = rect_h, what = "RECTANGULAR PHYLOGRAM + MIXED SUB-LINEAGES NAMED"),
  list(name = "tb_phylogeny_rectangular_cladogram_mixed",
       fn = function() build_rectangular(TRUE), mixed = TRUE,
       w = rect_w + 5, h = rect_h, what = "RECTANGULAR CLADOGRAM + MIXED SUB-LINEAGES NAMED"),
  list(name = "tb_phylogeny_circular", fn = function() build_circular(FALSE),
       w = circ_s + 4, h = circ_s, what = "CIRCULAR PHYLOGRAM"),
  list(name = "tb_phylogeny_circular_cladogram", fn = function() build_circular(TRUE),
       w = circ_s + 4, h = circ_s, what = "CIRCULAR CLADOGRAM"),
  # The two circular figures again, with each mixture given its own colour
  # and its own line in the Sub-lineage key rather than only being ringed.
  # Wider than their twins above: that key runs to two columns.
  list(name = "tb_phylogeny_circular_mixed",
       fn = function() build_circular(FALSE), mixed = TRUE,
       w = circ_s + 9, h = circ_s,
       what = "CIRCULAR PHYLOGRAM + MIXED SUB-LINEAGES NAMED"),
  list(name = "tb_phylogeny_circular_cladogram_mixed",
       fn = function() build_circular(TRUE), mixed = TRUE,
       w = circ_s + 9, h = circ_s,
       what = "CIRCULAR CLADOGRAM + MIXED SUB-LINEAGES NAMED"),
  list(name = "tb_phylogeny_rectangular_drug_resistance",
       fn = function() build_drug_figure("rectangular", FALSE),
       w = rect_w + drug_w_extra, h = rect_h, what = "RECTANGULAR PHYLOGRAM + PER-DRUG"),
  list(name = "tb_phylogeny_rectangular_cladogram_drug_resistance",
       fn = function() build_drug_figure("rectangular", TRUE),
       w = rect_w + drug_w_extra, h = rect_h, what = "RECTANGULAR CLADOGRAM + PER-DRUG"),
  list(name = "tb_phylogeny_circular_drug_resistance",
       fn = function() build_drug_figure("circular", FALSE),
       w = circ_s + 4, h = circ_s, what = "CIRCULAR PHYLOGRAM + PER-DRUG"),
  list(name = "tb_phylogeny_circular_cladogram_drug_resistance",
       fn = function() build_drug_figure("circular", TRUE),
       w = circ_s + 4, h = circ_s, what = "CIRCULAR CLADOGRAM + PER-DRUG")
)

n_ok <- 0
failed <- character(0)
for (j in jobs) {
  cat("\nBuilding", j$what, "...\n")
  MIXED_DETAIL <- isTRUE(j$mixed)
  p <- tryCatch(quiet_scales(j$fn()), error = function(e) {
    cat("  [ERROR]", conditionMessage(e), "\n"); NULL })
  if (is.null(p)) {
    failed <- c(failed, j$name)
    # A builder can return NULL without raising -- adding a layer list or NULL
    # to a theme yields NULL invisibly.  Say so, or the figure vanishes from
    # the run with nothing in the log pointing at it.
    cat("  [ERROR] builder returned no plot for", j$name,
        "- figure not written\n")
    next
  }
  if (!inherits(p, "ggplot")) {
    failed <- c(failed, j$name)
    cat("  [ERROR]", j$name, "built a", paste(class(p), collapse = "/"),
        "instead of a ggplot - figure not written\n")
    next
  }
  res <- tryCatch({ quiet_scales(save_fig(p, j$name, j$w, j$h)); TRUE },
                  error = function(e) { cat("  [ERROR] saving failed:", conditionMessage(e), "\n"); FALSE })
  if (isTRUE(res)) n_ok <- n_ok + 1 else failed <- c(failed, j$name)
}

# A small table of what each tip was annotated with, for checking
tryCatch({
  # lineage_full / sublineage_full hold what the caller actually reported
  # (e.g. "L3;L4.2.2.2"); lineage / sublineage hold the primary call the
  # figure colours by.  Collapsing to the primary call and keeping only a
  # ring is not a full report of a mixed call.
  keep <- intersect(c("label", "lineage", "sublineage", "lineage_full",
                      "sublineage_full", "mixed_call", "drtype", "family",
                      "cluster"), names(meta))
  write.csv(meta[, keep, drop = FALSE],
            file.path(out_dir, "tree_tip_annotation.csv"), row.names = FALSE)
}, error = function(e) invisible(NULL))

cat(sprintf("\n%d of %d figure(s) written to %s\n", n_ok, length(jobs), out_dir))
if (length(failed))
  cat("  not written:", paste(unique(failed), collapse = ", "), "\n")
if (n_ok == 0) quit(status = 1)
# A partial run is not a success: step 13 should not report COMPLETE and list
# figures that are not on disk.
if (length(failed)) quit(status = 3)
