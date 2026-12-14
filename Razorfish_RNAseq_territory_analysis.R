# Territorial space use covaries with extracellular matrix and cell cycle brain expression in wild razorfish
# By Morro et al. Submitted to Communications Biology.
# Keep the five input files in the same folder as this script.

# 01. Script location, input files and package setup ----
locate_script <- function() {
  existing <- function(p) {
    if (!is.character(p) || length(p) != 1L || is.na(p) || !nzchar(p) ||
        !grepl("[.]r$", p, ignore.case = TRUE) || !file.exists(p) || dir.exists(p)) return(NULL)
    normalizePath(p, winslash = "/", mustWork = TRUE)
  }
  for (frame in rev(sys.frames())) {
    p <- frame$ofile
    path <- existing(p)
    if (is.null(path) && is.character(p) && length(p) == 1L && is.character(frame$owd)) {
      path <- existing(file.path(frame$owd, p))
    }
    if (!is.null(path)) return(list(file = path, cli = FALSE))
  }
  cli <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  path <- existing(sub("^--file=", "", cli))
  if (!is.null(path)) return(list(file = path, cli = TRUE))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    path <- existing(tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) NULL))
    if (!is.null(path)) return(list(file = path, cli = FALSE))
  }
  for (name in c("Razorfish_RNAseq_territory_analysis.R", "Razorfish_territory_analysis.R")) {
    path <- existing(file.path(getwd(), name))
    if (!is.null(path)) return(list(file = path, cli = FALSE))
  }
  if (interactive()) {
    message("Select the saved territory analysis .R file to locate the data folder.")
    path <- existing(file.choose())
    if (!is.null(path)) return(list(file = path, cli = FALSE))
  }
  stop("Open the saved .R file in RStudio and click Source, or supply its path to Rscript.", call. = FALSE)
}

launch <- locate_script()
script_file <- launch$file
script_dir <- dirname(script_file)
stopifnot(is.character(script_dir), length(script_dir) == 1L, dir.exists(script_dir))
args <- if (launch$cli) commandArgs(trailingOnly = TRUE) else character()
check_only <- identical(args, "--check") || identical(Sys.getenv("RAZORFISH_CHECK_ONLY"), "1")
if (identical(args, "--check")) args <- character()
if (length(args) == 1L || length(args) > 6L) stop("Use no arguments, --check, or INPUT_DIR OUTPUT_DIR [stage] [workers] [draws] [block_days].")
input_root <- if (length(args) >= 2L) normalizePath(args[[1L]], mustWork = TRUE) else script_dir
results_dir <- if (length(args) >= 2L) path.expand(args[[2L]]) else file.path(script_dir, "results_territory")
if (!grepl("^([A-Za-z]:)?/", chartr("\\", "/", results_dir))) results_dir <- file.path(getwd(), results_dir)
setwd(script_dir)
stage <- if (check_only) "check" else if (length(args) >= 3L) args[[3L]] else "all"
stages <- c("all", "rerun", "primary", "spatial", "sensitivity", "loo", "propagation",
            "robustness", "recent", "go", "figures", "supplement", "check")
if (!stage %in% stages) stop("Unknown stage. Choose one of: ", paste(stages, collapse = ", "))
positive_integer <- function(x, label) {
  n <- suppressWarnings(as.numeric(x))
  if (length(n) != 1L || !is.finite(n) || n < 1 || n > .Machine$integer.max || n != floor(n)) stop(label, " must be a positive whole number.")
  as.integer(n)
}
workers <- if (length(args) >= 4L) positive_integer(args[[4L]], "workers") else 1L
draws <- if (length(args) >= 5L) positive_integer(args[[5L]], "draws") else 100L
block_days <- if (length(args) >= 6L) positive_integer(args[[6L]], "block_days") else 7L
supplementary_dir <- file.path(results_dir, "supplementary")
figure_dir <- file.path(results_dir, "figures")
sexes <- c("Male", "Female")
contours <- c("KUD50", "KUD95")
input_files <- c("Samples.txt", "txi_gene_all_samples.RDS", "home_range_dist_posi.csv",
                 "protein_definition_withgenID.txt", "TAG annotation.txt")

resolve_inputs <- function(root, filenames) {
  roots <- unique(c(root, file.path(root, c("data", "inputs", "Razorfish_KUD_Analysis"))))
  roots <- roots[dir.exists(roots)]
  missing <- vector("list", length(roots))
  for (i in seq_along(roots)) {
    entries <- list.files(roots[i], full.names = TRUE)
    entries <- entries[!dir.exists(entries)]
    plain <- tolower(basename(entries))
    without_copy <- sub("[[:space:]]*[(][0-9]+[)]([.][^.]+)$", "\\1", plain)
    paths <- vapply(filenames, function(name) {
      exact <- entries[basename(entries) == name]
      if (!length(exact)) exact <- entries[plain == tolower(name)]
      hits <- if (length(exact)) exact else entries[without_copy == tolower(name)]
      if (length(hits) > 1L) stop("Multiple copies match ", name, " in ", roots[i], ". Keep the intended copy under its original name.")
      if (length(hits)) hits[[1L]] else NA_character_
    }, character(1))
    if (!anyNA(paths)) return(paths)
    missing[[i]] <- filenames[is.na(paths)]
  }
  reports <- vapply(seq_along(roots), function(i) paste0(roots[i], "  (missing: ", paste(missing[[i]], collapse = ", "), ")"), character(1))
  stop("The five inputs must be in the same folder. Looked in:\n", paste(reports, collapse = "\n"),
       "\nPlace the saved script beside Samples.txt in the extracted data folder.", call. = FALSE)
}
resolved_inputs <- resolve_inputs(input_root, input_files)
input_dir <- dirname(unname(resolved_inputs[[1L]]))
input_path <- function(name) unname(resolved_inputs[[name]])
message("Data folder: ", input_dir, "\nResults folder: ", results_dir)
cran <- c("lme4", "matrixStats", "ggplot2", "scales", "openxlsx", "DBI")
bioc <- c("DESeq2", "limma", "AnnotationDbi", "org.Dr.eg.db", "GO.db")
packages <- c(cran, bioc)
available <- function(pkgs) vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)

load_analysis_packages <- function() {
  absent <- packages[!available(packages)]
  if (length(absent)) {
    repos <- getOption("repos")
    mirror <- unname(repos["CRAN"])
    if (!length(mirror) || is.na(mirror) || mirror == "@CRAN@") repos["CRAN"] <- "https://cloud.r-project.org"
    old <- options(repos = repos)
    on.exit(options(old), add = TRUE)
    need <- intersect(cran, absent)
    need_bioc <- intersect(bioc, absent)
    if (length(need_bioc) && !requireNamespace("BiocManager", quietly = TRUE)) need <- c(need, "BiocManager")
    if (length(need)) install.packages(need, repos = unname(repos["CRAN"]))
    if (length(need_bioc) && requireNamespace("BiocManager", quietly = TRUE)) BiocManager::install(need_bioc, ask = FALSE, update = FALSE)
    need <- packages[!available(packages)]
    if (length(need)) stop("Install these packages before fitting: ", paste(need, collapse = ", "))
  }
  suppressPackageStartupMessages({
    library(lme4)
    library(DESeq2)
    library(ggplot2)
  })
}

# 02. Parallel refits ----
parallel_map <- function(items, fun, n = workers) {
  if (.Platform$OS.type == "windows" || n == 1L) return(lapply(items, fun))
  invisible(gc())
  out <- parallel::mclapply(items, fun, mc.cores = n, mc.preschedule = TRUE)
  not_returned <- which(vapply(out, is.null, logical(1)))
  for (i in not_returned) {
    message("Retrying task ", i, " in the parent process")
    out[[i]] <- fun(items[[i]])
  }
  failed <- vapply(out, inherits, logical(1), "try-error")
  if (any(failed)) stop(paste(as.character(out[failed]), collapse = "\n"))
  stopifnot(length(out) == length(items), !any(vapply(out, is.null, logical(1))))
  out
}

# 03. Fish, daily tracking, RNA counts and locus annotations ----
display_gene <- function(symbol) {
  sub("(?<=[a-z0-9])-l$", "l", trimws(symbol), perl = TRUE)
}

read_study_data <- function() {
  samples_path <- input_path("Samples.txt")
  sample_columns <- c(ID = "character", sex = "character", size = "numeric",
                      age = "numeric", Experiment = "character")
  header <- names(read.delim(samples_path, nrows = 0L))
  stopifnot(all(names(sample_columns) %in% header))
  sample_types <- rep("NULL", length(header))
  sample_types[match(names(sample_columns), header)] <- unname(sample_columns)
  samples <- read.delim(samples_path, quote = "", fill = TRUE, colClasses = sample_types)
  txi <- readRDS(input_path("txi_gene_all_samples.RDS"))
  stopifnot(is.matrix(txi$counts), identical(txi$countsFromAbundance, "lengthScaledTPM"),
            all(is.finite(txi$counts)), all(txi$counts >= 0))
  counts <- round(txi$counts)
  storage.mode(counts) <- "integer"
  colnames(counts) <- sub("^counts\\.", "", colnames(counts))
  samples <- samples[samples$Experiment != "Lab" & samples$ID != "XN0115" &
                       samples$ID %in% colnames(counts), ]
  sample_info <- data.frame(id = samples$ID, Sex = factor(samples$sex, levels = c("M", "F"),
                                                          labels = sexes),
                            Size = samples$size, Age = samples$age,
                            row.names = samples$ID)
  stopifnot(!anyNA(sample_info), !anyDuplicated(sample_info$id),
            identical(as.integer(table(sample_info$Sex)), c(18L, 10L)))
  counts <- counts[, sample_info$id, drop = FALSE]
  rm(txi)

  tracking_path <- input_path("home_range_dist_posi.csv")
  tracking_columns <- c(id.xn = "character", date = "character", n.pos.crawl = "numeric",
                        area.ud.50 = "numeric", area.ud.95 = "numeric")
  tracking_header <- names(read.csv(tracking_path, nrows = 0L))
  stopifnot(all(names(tracking_columns) %in% tracking_header))
  tracking_types <- rep("NULL", length(tracking_header))
  tracking_types[match(names(tracking_columns), tracking_header)] <- unname(tracking_columns)
  tracking <- read.csv(tracking_path, colClasses = tracking_types)
  tracking <- tracking[tracking$id.xn %in% sample_info$id, ]
  tracking$date <- as.Date(tracking$date)
  tracking_origin <- as.Date("2019-04-29")
  tracking$tracking_day <- as.integer(tracking$date - tracking_origin)
  tracking$Size <- sample_info[tracking$id.xn, "Size"]
  tracking$Sex <- sample_info[tracking$id.xn, "Sex"]
  tracking$KUD50 <- tracking$area.ud.50
  tracking$KUD95 <- tracking$area.ud.95
  tracking <- tracking[order(tracking$id.xn, tracking$date), ]
  stopifnot(!anyDuplicated(tracking[c("id.xn", "date")]))

  annotation <- read.delim(input_path("protein_definition_withgenID.txt"),
                           header = FALSE, sep = "\t", quote = "", fill = TRUE,
                           col.names = c("protein_id", "description", "hit_species", "accession", "symbol"))
  annotation <- annotation[endsWith(annotation$protein_id, "P1"), ]
  annotation$gene_id <- sub("P1$", "", annotation$protein_id)
  annotation$source_symbol <- annotation$symbol
  annotation$symbol <- display_gene(annotation$symbol)
  annotation <- annotation[!duplicated(annotation$gene_id), ]

  tag_annotation <- read.delim(input_path("TAG annotation.txt"), check.names = FALSE,
                               colClasses = "character", quote = "", comment.char = "",
                               fileEncoding = "UTF-8-BOM")
  expected_columns <- c("locus ID", "gene label", "protein annotation",
                        "original KUD50 group", "zebrafish annotation")
  stopifnot(identical(names(tag_annotation), expected_columns))
  names(tag_annotation) <- c("gene_id", "symbol", "description", "group", "zebrafish_symbol")
  tag_annotation[] <- lapply(tag_annotation, function(x) {
    x <- trimws(gsub("\u00A0", " ", x, fixed = TRUE))
    x[x %in% c("", "-")] <- NA_character_
    x
  })
  stopifnot(!anyNA(tag_annotation$gene_id), !anyDuplicated(tag_annotation$gene_id),
            all(tag_annotation$gene_id %in% rownames(counts)))
  tag_annotation$symbol <- display_gene(tag_annotation$symbol)
  list(counts = counts, sample_info = sample_info, tracking = tracking,
       annotation = annotation, tag_annotation = tag_annotation)
}

# 04. File S1 | Daily KUD models, individual tendencies and repeatability ----
all_tasks <- expand.grid(sex = sexes, contour = contours, stringsAsFactors = FALSE)
task_keys <- paste(all_tasks$sex, all_tasks$contour, sep = "_")

fit_for <- function(fits, sex, contour = "KUD50") {
  fits[[paste(sex, contour, sep = "_")]]
}

observed_days <- function(sex, contour, omit = NULL) {
  tracking[tracking$Sex == sex & is.finite(tracking[[contour]]) &
             !(tracking$id.xn %in% omit), ]
}

spatial_model <- function(sex, contour, data = observed_days(sex, contour)) {
  fixed <- if (sex == "Male") "Size + tracking_day" else "Size"
  formula <- as.formula(paste(contour, "~", fixed, "+ (1 | id.xn)"))
  lmer(formula, data = data, REML = TRUE)
}

add_tendency <- function(model, sex) {
  b <- ranef(model, condVar = TRUE)$id.xn
  m <- sample_info[sample_info$Sex == sex & sample_info$id %in% rownames(b), , drop = FALSE]
  m <- droplevels(m)
  m$tendency <- b[m$id, 1]
  sd <- setNames(sqrt(as.vector(attr(b, "postVar"))), rownames(b))
  m$conditional_se <- unname(sd[m$id])
  stopifnot(length(m$id) == nrow(b), !anyNA(m))
  m
}

icc <- function(model) {
  var_i <- as.numeric(VarCorr(model)$id.xn[1])
  var_i / (var_i + sigma(model)^2)
}

fit_spatial_models <- function() {
  fits <- lapply(seq_len(nrow(all_tasks)), function(i) {
    task <- all_tasks[i, ]
    fit <- spatial_model(task$sex, task$contour)
    list(model = fit, meta = add_tendency(fit, task$sex))
  })
  setNames(fits, task_keys)
}

sample_tracking_summary <- function(spatial_fits) {
  do.call(rbind, lapply(sexes, function(s) {
    b50 <- fit_for(spatial_fits, s, "KUD50")$meta
    b95 <- fit_for(spatial_fits, s, "KUD95")$meta
    do.call(rbind, lapply(b50$id, function(id) {
      days <- tracking[tracking$id.xn == id, ]
      valid <- days[is.finite(days$KUD50), ]
      data.frame(id = id, sex = s, length_cm = b50[id, "Size"], age_years = b50[id, "Age"],
                 tracking_rows = nrow(days),
                 KUD50_days = nrow(valid), KUD95_days = sum(is.finite(days$KUD95)),
                 first_valid = min(valid$date), last_valid = max(valid$date),
                 calendar_span_days = as.integer(max(valid$date) - min(valid$date)) + 1L,
                 mean_KUD50 = mean(valid$KUD50), mean_KUD95 = mean(days$KUD95, na.rm = TRUE),
                 mean_positions = mean(valid$n.pos.crawl),
                 adjusted_KUD50 = b50[id, "tendency"], conditional_SE_KUD50 = b50[id, "conditional_se"],
                 adjusted_KUD95 = b95[id, "tendency"], conditional_SE_KUD95 = b95[id, "conditional_se"])
    }))
  }))
}

spatial_checks <- function(spatial_fits, n_boot = 1000L) {
  fit_results <- parallel_map(seq_len(nrow(all_tasks)), function(i) {
    task <- all_tasks[i, ]
    raw <- observed_days(task$sex, task$contour)
    fit <- spatial_fits[[i]]$model
    meta <- spatial_fits[[i]]$meta
    set.seed(41700 + i)
    boot <- suppressMessages(bootMer(fit, icc, nsim = n_boot, type = "parametric", use.u = FALSE))
    ci <- quantile(boot$t, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
    b <- fixef(fit)
    se <- sqrt(diag(vcov(fit)))
    observed <- raw[[task$contour]]
    observed_per_fish <- table(raw$id.xn)
    summary <- data.frame(sex = task$sex, contour = task$contour, formula = deparse(formula(fit)),
                          n_fish = nrow(meta), tracking_rows = sum(tracking$Sex == task$sex),
                          n_valid = nrow(raw),
                          first = min(raw$date), last = max(raw$date), min_days = min(observed_per_fish),
                          median_days = median(observed_per_fish), max_days = max(observed_per_fish),
                          area_mean = mean(observed), area_sd = sd(observed), area_median = median(observed),
                          area_min = min(observed), area_max = max(observed),
                          tendency_q25 = unname(quantile(meta$tendency, .25)),
                          tendency_q75 = unname(quantile(meta$tendency, .75)),
                          tendency_min = min(meta$tendency), tendency_max = max(meta$tendency),
                          tendency_IQR = IQR(meta$tendency),
                          conditional_SE_min = min(meta$conditional_se), conditional_SE_max = max(meta$conditional_se),
                          random_intercept_sd = unname(attr(VarCorr(fit)$id.xn, "stddev")),
                          residual_sd = sigma(fit), ICC = icc(fit), ICC_lower = ci[1], ICC_upper = ci[2],
                          successful_ICC_draws = sum(is.finite(boot$t)))
    coeff <- data.frame(sex = task$sex, contour = task$contour, term = names(b), estimate = unname(b),
                        standard_error = unname(se), CI95_low = unname(b - qnorm(.975) * se),
                        CI95_high = unname(b + qnorm(.975) * se))
    message("Spatial model ", task_keys[i], " finished")
    list(summary = summary, coeff = coeff)
  }, n = min(workers, nrow(all_tasks)))
  list(models = do.call(rbind, lapply(fit_results, `[[`, "summary")),
       fixed_effects = do.call(rbind, lapply(fit_results, `[[`, "coeff")),
       by_fish = sample_tracking_summary(spatial_fits))
}

# 05. File S2 | DESeq2 associations with KUD50 and KUD95 ----
fit_expression <- function(meta, design = ~ tendency, coefficient = "tendency", audit = FALSE) {
  count_data <- counts[, meta$id, drop = FALSE]
  stopifnot(identical(rownames(meta), colnames(count_data)))
  dds <- suppressMessages(DESeqDataSetFromMatrix(countData = count_data, colData = meta, design = design))
  dds <- suppressMessages(DESeq(dds, test = "Wald", quiet = TRUE))
  res <- results(dds, name = coefficient, alpha = 0.05)
  # Apply the 98th-percentile Cook's cutoff within each fit.
  max_cooks <- matrixStats::rowMaxs(assays(dds)[["cooks"]], na.rm = TRUE)
  max_cooks[is.na(max_cooks)] <- -Inf
  cook_cutoff <- unname(quantile(max_cooks, 0.98, na.rm = TRUE))
  delta <- IQR(meta$tendency)
  effect <- res$log2FoldChange * delta
  pass_fdr <- is.finite(res$padj) & res$padj < 0.05
  tag <- pass_fdr & is.finite(effect) & abs(effect) >= log2(1.5) & max_cooks < cook_cutoff
  ans <- list(table = data.frame(gene_id = rownames(dds), as.data.frame(res),
                                log2FC_IQR = effect, max_cooks = max_cooks,
                                FDR05 = pass_fdr, TAG = tag),
              IQR = delta, called = sum(tag), any_FDR = sum(pass_fdr))
  if (audit) {
    ans$audit <- data.frame(
      genes_matrix = nrow(dds), genes_raw_P = sum(is.finite(res$pvalue)),
      genes_BH_P = sum(is.finite(res$padj)), independent_filter = unname(metadata(res)$filterThreshold),
      FDR05 = sum(pass_fdr), Cooks_cutoff = cook_cutoff, TAGs = sum(tag),
      positive_TAGs = sum(tag & effect > 0, na.rm = TRUE),
      negative_TAGs = sum(tag & effect < 0, na.rm = TRUE), adjusted_KUD_IQR = delta)
    ans$size_factors <- sizeFactors(dds)
    ans$normalized <- DESeq2::counts(dds, normalized = TRUE)[tag, , drop = FALSE]
    ans$coefficients <- coef(dds)[tag, , drop = FALSE]
  }
  ans
}

fit_primary_expression <- function(spatial_fits) {
  fits <- parallel_map(seq_len(nrow(all_tasks)), function(i) {
    meta <- spatial_fits[[i]]$meta
    message("Expression model ", task_keys[i])
    list(meta = meta, result = fit_expression(meta, audit = TRUE))
  }, n = min(workers, nrow(all_tasks)))
  names(fits) <- task_keys
  gene_test_counts <- do.call(rbind, lapply(seq_along(fits), function(i) {
    data.frame(all_tasks[i, ], fits[[i]]$result$audit)
  }))
  list(fits = fits, gene_test_counts = gene_test_counts, candidates = annotate_tags(fits))
}

label_tags <- function(genes, sex, kud50_genes) {
  manual <- tag_annotation[match(genes, tag_annotation$gene_id), ]
  source <- annotation[match(genes, annotation$gene_id), ]
  fallback <- function(x, y) {
    missing <- is.na(x) | !nzchar(x)
    x[missing] <- y[missing]
    x
  }
  group <- manual$group
  group[!genes %in% kud50_genes] <- NA_character_
  group <- if (sex == "Female") rep("Female", length(genes)) else fallback(group, rep("Unassigned", length(genes)))
  data.frame(gene_id = genes, symbol = fallback(manual$symbol, source$symbol),
             description = fallback(manual$description, source$description),
             group = group, zebrafish_symbol = manual$zebrafish_symbol,
             annotation_source = ifelse(genes %in% tag_annotation$gene_id, "TAG annotation.txt", "Reference protein annotation"),
             stringsAsFactors = FALSE)
}

reference_tags <- function(full, sex) {
  genes <- full$table$gene_id[full$table$TAG]
  label_tags(genes, sex, genes)
}

annotate_tags <- function(primary_fits) {
  calls <- lapply(sexes, function(sex) {
    fits <- setNames(lapply(contours, function(contour) fit_for(primary_fits, sex, contour)$result$table), contours)
    tags <- lapply(fits, function(x) x[x$TAG, ])
    do.call(rbind, lapply(contours, function(contour) {
      x <- tags[[contour]]
      other <- tags[[setdiff(contours, contour)]]
      labels <- label_tags(x$gene_id, sex, tags$KUD50$gene_id)
      data.frame(sex = sex, contour = contour, x,
                 TAG_in_other_KUD = x$gene_id %in% other$gene_id, labels[, -1, drop = FALSE])
    }))
  })
  do.call(rbind, calls)
}

# 06. File S3 | Otolith age and changes in TAG effect estimates ----
compare_candidate_effects <- function(full, alternative, cohort) {
  gene_id <- cohort$gene_id
  b <- full$table[match(gene_id, full$table$gene_id), ]
  a <- alternative$table[match(gene_id, alternative$table$gene_id), ]
  data.frame(gene_id = gene_id, group = cohort$group, symbol = cohort$symbol,
             original_log2FC_IQR = b$log2FC_IQR,
             new_log2FC_original_IQR = a$log2FoldChange * full$IQR,
             new_log2FC_model_IQR = a$log2FC_IQR,
             same_sign = sign(a$log2FoldChange) == sign(b$log2FoldChange),
             effect_abs_ratio = abs(a$log2FoldChange / b$log2FoldChange),
             new_P = a$pvalue, new_BH = a$padj, retained = a$TAG)
}

compare_summary <- function(sex, model, full, alternative, effects) {
  bind <- function(group) {
    x <- effects[effects$group == group, ]
    data.frame(sex = sex, model = model, group = group, reference_genes = nrow(x),
               agree_in_sign = sum(x$same_sign, na.rm = TRUE),
               retained = sum(x$retained, na.rm = TRUE),
               median_effect_ratio = median(x$effect_abs_ratio, na.rm = TRUE),
               median_log2FC_across_original_IQR = median(x$new_log2FC_original_IQR, na.rm = TRUE))
  }
  groups <- do.call(rbind, lapply(unique(effects$group), bind))
  shared <- sum(full$table$TAG & alternative$table$TAG)
  data.frame(sex = sex, model = model, n_FDR05 = alternative$any_FDR, n_TAG = alternative$called,
             retained_main_TAGs = shared, all_candidates_same_sign = sum(effects$same_sign, na.rm = TRUE),
             fit_IQR = alternative$IQR, groups[, -(1:2)])
}

sensitivity_checks <- function(primary_fits) {
  rs <- parallel_map(as.list(sexes), function(s) {
    b <- fit_for(primary_fits, s)
    meta <- b$meta
    meta$age_z <- as.numeric(scale(meta$Age))
    rho <- cor(meta$tendency, meta$age_z)
    vif <- 1 / (1 - rho^2)
    fit <- fit_expression(meta, ~ age_z + tendency)
    cohort <- reference_tags(b$result, s)
    effects <- compare_candidate_effects(b$result, fit, cohort)
    summary <- compare_summary(s, "Age", b$result, fit, effects)
    candidates <- fit$table[fit$table$TAG, ]
    candidates <- cbind(sex = s, in_original_list = candidates$gene_id %in% cohort$gene_id, candidates)
    message(s, " age-adjusted fit finished")
    list(summary = cbind(summary, predictor_pearson_r = rho, VIF = vif),
         effects = data.frame(sex = s, effects), fit = fit, candidates = candidates)
  })
  names(rs) <- sexes
  list(summary = do.call(rbind, unname(lapply(rs, `[[`, "summary"))),
       effects = lapply(rs, `[[`, "effects"), fits = lapply(rs, `[[`, "fit"),
       candidates = do.call(rbind, unname(lapply(rs, `[[`, "candidates"))))
}

# 07. File S3 | Sex differences in KUD50 expression slopes ----
fit_sex_interaction <- function(primary_fits) {
  # Scale each sex to its own KUD50 IQR.
  combined <- do.call(rbind, lapply(sexes, function(s) {
    m <- fit_for(primary_fits, s)$meta
    m$tendency <- (m$tendency - median(m$tendency)) / IQR(m$tendency)
    m
  }))
  combined$Sex <- factor(combined$Sex, levels = sexes)
  design <- ~ Sex * tendency
  name <- "SexFemale.tendency"
  dat <- DESeqDataSetFromMatrix(counts[, combined$id, drop = FALSE], combined, design)
  dds <- suppressMessages(DESeq(dat, test = "Wald", quiet = TRUE))
  stopifnot(name %in% resultsNames(dds))
  interaction <- results(dds, name = name, alpha = 0.05)
  male <- results(dds, name = "tendency", alpha = 0.05)
  female <- results(dds, contrast = list(c("tendency", name)), alpha = 0.05)
  genes <- rownames(dds)
  int_tbl <- data.frame(gene_id = genes, as.data.frame(interaction),
                        CI95_low = interaction$log2FoldChange - qnorm(.975) * interaction$lfcSE,
                        CI95_high = interaction$log2FoldChange + qnorm(.975) * interaction$lfcSE,
                        male_log2FC_per_IQR = male$log2FoldChange,
                        female_log2FC_per_IQR = female$log2FoldChange,
                        symbol = annotation$symbol[match(genes, annotation$gene_id)])
  int_tbl <- int_tbl[order(int_tbl$pvalue), ]
  kud50_tags <- unique(unlist(lapply(sexes, function(sex) {
    x <- fit_for(primary_fits, sex)$result$table
    x$gene_id[x$TAG]
  })))
  summary <- data.frame(n_male = sum(combined$Sex == "Male"), n_female = sum(combined$Sex == "Female"),
                        tested_Wald = sum(is.finite(interaction$pvalue)),
                        tested_BH = sum(is.finite(interaction$padj)),
                        BH_lt_05 = sum(interaction$padj < .05, na.rm = TRUE),
                        min_BH = min(interaction$padj, na.rm = TRUE))
  message("Sex-by-KUD50 interaction finished")
  list(all_genes = int_tbl, KUD50_TAGs = int_tbl[match(kud50_tags, int_tbl$gene_id), ],
       summary = summary, expression_screen = interaction_expression_check(combined, int_tbl))
}

interaction_expression_check <- function(combined, int_tbl) {
  overlap <- int_tbl[int_tbl$padj < .05 & !is.na(int_tbl$padj), ]
  keep_males <- rowSums(counts[, sample_info$Sex == "Male", drop = FALSE] >= 10L)
  keep_females <- rowSums(counts[, sample_info$Sex == "Female", drop = FALSE] >= 10L)
  names(keep_males) <- names(keep_females) <- rownames(counts)
  hit_support <- data.frame(overlap, male_fish_with_10_counts = keep_males[overlap$gene_id],
                            female_fish_with_10_counts = keep_females[overlap$gene_id])

  adequately_expressed <- keep_males >= 3L & keep_females >= 3L
  dds <- DESeqDataSetFromMatrix(counts[adequately_expressed, combined$id, drop = FALSE],
                              combined, ~ Sex * tendency)
  dds <- suppressMessages(DESeq(dds, test = "Wald", quiet = TRUE))
  res <- results(dds, name = "SexFemale.tendency", alpha = .05)
  genes <- rownames(dds)
  out <- data.frame(gene_id = genes, as.data.frame(res),
                    CI95_low = res$log2FoldChange - qnorm(.975) * res$lfcSE,
                    CI95_high = res$log2FoldChange + qnorm(.975) * res$lfcSE,
                    symbol = annotation$symbol[match(genes, annotation$gene_id)])
  summary <- data.frame(n_male = sum(combined$Sex == "Male"), n_female = sum(combined$Sex == "Female"),
                        genes_pass_prefilter = sum(adequately_expressed),
                        tested_Wald = sum(is.finite(res$pvalue)), tested_BH = sum(is.finite(res$padj)),
                        BH_lt_05 = sum(res$padj < .05, na.rm = TRUE), min_BH = min(res$padj, na.rm = TRUE))
  list(all_genes = out[order(out$pvalue), ], summary = summary, hit_support = hit_support)
}

# 08. File S3 | Omitting each male in turn ----
summarise_repeated_effects <- function(data, groups) {
  strata <- do.call(interaction, c(as.list(data[c(groups, "gene_id")]),
                                   list(drop = TRUE, lex.order = TRUE)))
  do.call(rbind, lapply(split(data, strata), function(x) {
    p <- unname(quantile(x$new_log2FC_original_IQR, c(.025, .5, .975), na.rm = TRUE))
    cbind(x[1, c(groups, "gene_id", "symbol", "group", "original_log2FC_IQR")],
          runs = nrow(x), direction_agreement = mean(x$same_sign, na.rm = TRUE),
          selection_frequency = mean(x$retained, na.rm = TRUE),
          minimum = min(x$new_log2FC_original_IQR, na.rm = TRUE),
          percentile_2.5 = p[1], median = p[2], percentile_97.5 = p[3],
          maximum = max(x$new_log2FC_original_IQR, na.rm = TRUE))
  }))
}

leave_one_male_out <- function(primary_fits) {
  s <- "Male"
  b <- fit_for(primary_fits, s)
  cohort <- reference_tags(b$result, s)
  out <- parallel_map(as.list(b$meta$id), function(id) {
    model <- spatial_model(s, "KUD50", data = observed_days(s, "KUD50", omit = id))
    m <- add_tendency(model, s)
    fit <- fit_expression(m)
    effects <- compare_candidate_effects(b$result, fit, cohort)
    sm <- compare_summary(s, id, b$result, fit, effects)
    message("Omitted ", id, ", retained ", fit$called, " candidates")
    list(summary = sm, effects = data.frame(omitted_fish = id, effects))
  })
  effects <- do.call(rbind, lapply(out, `[[`, "effects"))
  list(by_fish = do.call(rbind, lapply(out, `[[`, "summary")), effects = effects,
       by_gene = summarise_repeated_effects(effects, character()))
}

# 09. File S3 and Figure S6 | Final 7 and 14 calendar days ----
recent_tracking_check <- function(primary_fits) {
  windows <- expand.grid(sex = sexes, window_days = c(7L, 14L), stringsAsFactors = FALSE)
  fits <- parallel_map(seq_len(nrow(windows)), function(i) {
    sex <- windows$sex[i]
    width <- windows$window_days[i]
    observed <- observed_days(sex, "KUD50")
    last_day <- ave(as.integer(observed$date), observed$id.xn, FUN = max)
    recent <- observed[as.integer(observed$date) >= last_day - width + 1L, ]
    days <- table(recent$id.xn)
    eligible <- names(days)[days >= 3L]
    window_model <- spatial_model(sex, "KUD50", recent[recent$id.xn %in% eligible, ])
    meta <- add_tendency(window_model, sex)
    if (IQR(meta$tendency) == 0) stop(sex, " ", width, "-day adjusted KUD50 has zero IQR.")
    window_fit <- fit_expression(meta)
    base <- fit_for(primary_fits, sex)
    full <- if (setequal(meta$id, base$meta$id)) base$result else fit_expression(base$meta[meta$id, ])
    effects <- compare_candidate_effects(full, window_fit, reference_tags(full, sex))

    end <- tapply(observed$date, observed$id.xn, function(d) as.character(max(d)))
    fish <- data.frame(sex, window_days = width, fish = base$meta$id)
    fish$end_of_window <- as.Date(unname(end[fish$fish]))
    fish$n_recent_days <- as.integer(days[fish$fish])
    fish$full_tendency <- base$meta[fish$fish, "tendency"]
    fish$included <- fish$fish %in% meta$id
    fish$window_tendency <- meta[fish$fish, "tendency"]
    fish$window_conditional_se <- meta[fish$fish, "conditional_se"]
    included <- fish[fish$included, ]
    fixed <- fixef(window_model)
    spatial <- data.frame(sex, window_days = width, term = names(fixed), estimate = unname(fixed),
                          standard_error = unname(sqrt(diag(vcov(window_model)))))
    summary <- data.frame(
      sex, window_days = width, fish_available = nrow(included),
      n_daily_KUD50 = sum(included$n_recent_days),
      min_observed_days = min(included$n_recent_days),
      max_observed_days = max(included$n_recent_days),
      singular_spatial_fit = isSingular(window_model),
      full_IQR = full$IQR, window_IQR = window_fit$IQR,
      Spearman_recent_vs_whole = cor(included$window_tendency, included$full_tendency, method = "spearman"),
      full_TAGs = nrow(effects), recent_TAGs = window_fit$called,
      same_direction = sum(effects$same_sign, na.rm = TRUE),
      retained_TAGs = sum(effects$retained, na.rm = TRUE),
      Spearman_TAG_effects = cor(effects$original_log2FC_IQR, effects$new_log2FC_model_IQR,
                                 method = "spearman", use = "complete.obs")
    )
    message(sex, " ", width, "-day tracking refit finished")
    list(fish = fish, spatial = spatial, summary = summary, all_genes = window_fit$table,
         effects = cbind(sex, window_days = width, effects))
  })
  list(by_fish = do.call(rbind, lapply(fits, `[[`, "fish")),
       fixed_effects = do.call(rbind, lapply(fits, `[[`, "spatial")),
       summary = do.call(rbind, lapply(fits, `[[`, "summary")),
       effects = do.call(rbind, lapply(fits, `[[`, "effects")),
       all_genes = setNames(lapply(fits, `[[`, "all_genes"),
                            paste(windows$sex, windows$window_days, "days", sep = "_")))
}

# 10. File S3 | Uncertainty in daily KUD across the whole record ----
block_bootstrap <- function(spatial_fits, primary_fits, n_draws = draws, block_days = 7L) {
  cases <- expand.grid(sex = sexes, replicate = seq_len(n_draws), stringsAsFactors = FALSE)
  reference <- setNames(lapply(sexes, function(s) {
    observed <- observed_days(s, "KUD50")
    model <- fit_for(spatial_fits, s)$model
    base <- fit_for(primary_fits, s)
    list(data = observed, fitted = fitted(model), residual = residuals(model), baseline = base,
         tags = reference_tags(base$result, s))
  }), sexes)
  out <- parallel_map(seq_len(nrow(cases)), function(i) {
    s <- cases$sex[i]
    j <- cases$replicate[i]
    # Offset the blocks by fish, then assign one sign to each block.
    set.seed(68800L + 2L * j + match(s, sexes))
    o <- reference[[s]]
    d <- o$data
    ids <- unique(d$id.xn)
    offsets <- setNames(sample.int(block_days, length(ids), replace = TRUE) - 1L, ids)
    block <- paste(d$id.xn, (as.integer(d$date) + offsets[d$id.xn]) %/% block_days)
    block_levels <- unique(block)
    multiplier <- sample(c(-1, 1), length(block_levels), replace = TRUE)[match(block, block_levels)]
    d$KUD50 <- o$fitted + o$residual * multiplier
    model <- spatial_model(s, "KUD50", data = d)
    meta <- add_tendency(model, s)
    fit <- fit_expression(meta)
    base <- o$baseline
    effects <- compare_candidate_effects(base$result, fit, o$tags)
    sm <- compare_summary(s, j, base$result, fit, effects)
    sm$tendency_r <- cor(meta$tendency, base$meta[meta$id, "tendency"])
    sm$block_days <- block_days
    if (j %% 10L == 0L) message("Block bootstrap ", s, " draw ", j, " completed")
    list(summary = sm, effects = data.frame(sex = s, replicate = j, effects),
         tendency = data.frame(sex = s, replicate = j, id = meta$id, tendency = meta$tendency))
  })
  effects <- do.call(rbind, lapply(out, `[[`, "effects"))
  list(by_draw = do.call(rbind, lapply(out, `[[`, "summary")), effects = effects,
       by_gene = summarise_repeated_effects(effects, "sex"),
       tendencies = do.call(rbind, lapply(out, `[[`, "tendency")))
}

# 11. File S4 and Figures S7-9 | Ranked Gene Ontology with CAMERA ----
ranked_go <- function(primary_fits, age_fits) {
  db <- org.Dr.eg.db::org.Dr.eg.db
  con <- AnnotationDbi::dbconn(db)
  dictionary <- function(db_table, column) {
    sql <- sprintf("SELECT DISTINCT g.gene_id AS entrez, d.%s AS label FROM %s d JOIN genes g USING (_id)",
                   column, db_table)
    DBI::dbGetQuery(con, sql)
  }
  canonical <- dictionary("gene_info", "symbol")
  aliases <- dictionary("alias", "alias_symbol")
  accessions <- dictionary("uniprot", "uniprot_id")
  key <- function(x) {
    x <- trimws(gsub("\u00A0", " ", x, fixed = TRUE))
    tolower(x)
  }
  lookup <- function(input, dict) {
    input <- key(input)
    hits <- split(as.character(dict$entrez), key(dict$label))
    hits <- lapply(hits, unique)
    values <- unname(hits[input])
    n <- lengths(values)
    matched <- vapply(values, function(x) if (length(x) == 1L) x else NA_character_, character(1))
    list(entrez = matched, n = n)
  }
  locus <- rownames(counts)
  a <- annotation[match(locus, annotation$gene_id), ]
  sym <- lookup(a$source_symbol, canonical)
  ali <- lookup(a$source_symbol, aliases)
  # Check accessions against the zebrafish database.
  acc <- lookup(a$accession, accessions)
  ids <- sym$entrez
  tier <- ifelse(is.na(ids), "Unmapped", "SYMBOL")
  recover <- sym$n == 0L & !is.na(ali$entrez)
  ids[recover] <- ali$entrez[recover]
  tier[recover] <- "ALIAS"
  # Use accessions when neither symbol nor alias resolves the locus.
  recover <- is.na(ids) & sym$n == 0L & ali$n <= 1L & !is.na(acc$entrez)
  ids[recover] <- acc$entrez[recover]
  tier[recover] <- "UNIPROT"
  conflict <- !is.na(ids) & !is.na(acc$entrez) & ids != acc$entrez
  tier[conflict] <- "Conflict"
  ids[conflict] <- NA_character_
  tier[tier == "Unmapped" & (sym$n > 1L | ali$n > 1L | acc$n > 1L)] <- "Ambiguous"
  map <- data.frame(locus_id = locus, input_symbol = a$source_symbol, input_accession = a$accession,
                    hit_species = a$hit_species, symbol_matches = sym$n, alias_matches = ali$n,
                    uniprot_matches = acc$n, tier = tier, entrez = ids,
                    zebrafish_symbol = canonical$label[match(ids, canonical$entrez)],
                    mean_rounded_count = rowMeans(counts))
  ontologies <- c("BP", "CC", "MF")
  terms <- do.call(rbind, lapply(ontologies, function(ont) {
    sql <- sprintf("SELECT DISTINCT g.gene_id AS entrez, t.go_id AS GO FROM go_%s_all t JOIN genes g USING (_id)", tolower(ont))
    term <- DBI::dbGetQuery(con, sql)
    data.frame(term[term$entrez %in% ids, ], ontology = ont)
  }))
  labels <- DBI::dbGetQuery(AnnotationDbi::dbconn(GO.db::GO.db),
                            "SELECT go_id AS GO, term AS term FROM go_term WHERE term IS NOT NULL")
  terms <- terms[terms$GO %in% labels$GO, ]
  term_members <- split(terms$entrez, terms$GO)
  term_ont <- setNames(terms$ontology[!duplicated(terms$GO)], unique(terms$GO))
  term_label <- setNames(labels$term, labels$GO)
  annotated <- unique(terms$entrez)
  within_set_r <- 0.01

  camera_rank <- function(wald, pathways) {
    test <- limma::cameraPR(wald, index = pathways, use.ranks = TRUE,
                            inter.gene.cor = within_set_r, sort = FALSE)
    test <- test[match(names(pathways), rownames(test)), , drop = FALSE]
    stopifnot(!anyNA(test$Direction), all(test$Direction %in% c("Up", "Down")))
    ranks <- rank(wald, ties.method = "average")
    n <- length(ranks)
    m <- lengths(pathways)
    rank_sum <- vapply(pathways, function(i) sum(ranks[i]), numeric(1))
    shift <- 100 * (rank_sum - m * (n + 1) / 2) / (m * (n - m))
    list(direction = ifelse(test$Direction == "Down", "Lower", "Higher"),
         shift = unname(shift), p = test$PValue)
  }

  run <- function(full, sex, model) {
    usable <- full[is.finite(full$stat) & is.finite(full$pvalue), ]
    r <- map[match(usable$gene_id, map$locus_id), ]
    r$stat <- usable$stat
    r <- r[order(-r$mean_rounded_count, r$locus_id), ]
    mapped <- r[!is.na(r$entrez), ]
    # Keep the highest mean count per zebrafish gene.
    representative <- mapped[!duplicated(mapped$entrez), ]
    universe <- representative[representative$entrez %in% annotated, ]
    universe <- universe[order(-universe$stat, universe$entrez), ]
    wald <- setNames(universe$stat, universe$entrez)
    index <- lapply(term_members, function(x) {
      y <- match(x, names(wald))
      unique(y[!is.na(y)])
    })
    sizes <- lengths(index)
    index <- index[sizes >= 10L & sizes <= 1000L & sizes < length(wald)]
    metadata <- data.frame(GO = names(index), ontology = unname(term_ont[names(index)]),
                           term = unname(term_label[names(index)]), n_genes = unname(lengths(index)))
    camera <- camera_rank(wald, index)
    results <- data.frame(sex = sex, model = model, within_set_r = within_set_r,
                          metadata, direction = camera$direction,
                          rank_shift_percentile_points = camera$shift,
                          p = camera$p, FDR_all = p.adjust(camera$p, method = "BH"))
    tallies <- data.frame(sex = sex, model = model, Wald_tested_loci = nrow(usable),
                          mapped_loci = nrow(mapped), symbol_loci = sum(mapped$tier == "SYMBOL"),
                          alias_loci = sum(mapped$tier == "ALIAS"), uniprot_loci = sum(mapped$tier == "UNIPROT"),
                          ambiguous_loci = sum(r$tier == "Ambiguous"), conflicting_loci = sum(r$tier == "Conflict"),
                          unique_entrez = nrow(representative), GO_background = length(wald),
                          GO_background_pct_of_tested = 100 * length(wald) / nrow(usable),
                          terms_BP = sum(metadata$ontology == "BP"), terms_CC = sum(metadata$ontology == "CC"),
                          terms_MF = sum(metadata$ontology == "MF"))
    ranks <- cbind(sex = sex, model = model,
                   universe[, c("entrez", "zebrafish_symbol", "locus_id", "tier", "stat")])
    message("CAMERA ", sex, " ", model, ": ", nrow(metadata), " terms")
    list(camera = results, coverage = tallies, ranks = ranks)
  }

  analyses <- list()
  for (s in sexes) {
    b50 <- fit_for(primary_fits, s, "KUD50")$result$table
    b95 <- fit_for(primary_fits, s, "KUD95")$result$table
    age <- age_fits[[s]]$table
    analyses[[paste(s, "primary")]] <- run(b50, s, "KUD50")
    analyses[[paste(s, "age")]] <- run(age, s, "KUD50 + age")
    analyses[[paste(s, "home_range")]] <- run(b95, s, "KUD95")
  }
  bind <- function(name) do.call(rbind, lapply(analyses, `[[`, name))
  camera <- bind("camera")
  list(terms = camera, coverage = bind("coverage"), ranked_genes = bind("ranks"),
       term_membership = terms[terms$GO %in% camera$GO, ], mapping = map)
}

# 12. Figure 1 and Figures S1–S5 | Territory, home range and fitted expression ----
save_figure <- function(plot, stem, width, height, dpi = 350) {
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(file.path(figure_dir, paste0(stem, ".pdf")), plot = plot, device = pdf_device,
                  width = width, height = height, units = "in", bg = "white")
  ggplot2::ggsave(file.path(figure_dir, paste0(stem, ".png")), plot = plot,
                  width = width, height = height, units = "in", dpi = dpi, bg = "white")
}

make_figures <- function(spatial, primary_fits) {
  fill <- c(Females = "#E8B3CF", Males = "#9DC7A8")
  line <- c(Females = "#9A4E7B", Males = "#3E7654")
  base_theme <- theme_classic(base_size = 11) +
    theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = .25),
          strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11),
          legend.position = "none", plot.margin = margin(7, 9, 7, 8))
  
  for (contour in contours) {
    x <- tracking[is.finite(tracking[[contour]]), ]
    x$area <- x[[contour]]
    x$panel <- factor(paste0(x$Sex, "s"), levels = names(fill))
    means <- aggregate(area ~ id.xn + panel, data = x, FUN = mean)
    means <- means[order(means$panel, means$area, means$id.xn), ]
    x$id.xn <- factor(x$id.xn, levels = means$id.xn)
    
    y_axis <- if (contour == "KUD50") {
      expression("Daily territory area (" * m^2 * ")")
    } else {
      expression("Daily home range area (" * m^2 * ")")
    }
    
    plot <- ggplot(x, aes(id.xn, area)) +
      geom_violin(aes(fill = panel, colour = panel), scale = "width", trim = TRUE, linewidth = .30) +
      stat_summary(fun = mean, geom = "point", size = 1.45, colour = "#212121") +
      facet_grid(~ panel, scales = "free_x", space = "free_x") +
      scale_fill_manual(values = fill) + scale_colour_manual(values = line) +
      labs(x = "Fish ID", y = y_axis) + base_theme +
      theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust = 1, size = 8),
            panel.spacing.x = grid::unit(10, "pt"))
    
    label <- if (contour == "KUD50") "Figure1_daily_KUD50" else "FigureS1_daily_KUD95"
    save_figure(plot, label, 7.2, 5.3)
  }
  
  by_fish <- spatial$by_fish
  stats <- spatial$models
  filenames <- c(KUD50 = "FigureS2_adjusted_KUD50", KUD95 = "FigureS3_adjusted_KUD95")
  
  for (contour in contours) {
    model <- stats[stats$contour == contour, ]
    panel_name <- sprintf("%ss   R = %.3f   (95%% CI %.3f to %.3f)",
                          model$sex, model$ICC, model$ICC_lower, model$ICC_upper)
    x <- by_fish
    x$panel <- factor(panel_name[match(x$sex, model$sex)], levels = panel_name)
    x$colour <- paste0(x$sex, "s")
    x$tendency <- x[[paste0("adjusted_", contour)]]
    x$id <- reorder(x$id, x$tendency)
    
    x_axis <- if (contour == "KUD50") {
      expression("Adjusted territory (" * m^2 * ")")
    } else {
      expression("Adjusted home range (" * m^2 * ")")
    }
    
    plot <- ggplot(x, aes(tendency, id)) +
      geom_col(aes(fill = colour), width = .66) +
      geom_vline(xintercept = 0, linewidth = .3, colour = "grey34") +
      facet_wrap(~ panel, ncol = 1, scales = "free", strip.position = "top") +
      scale_fill_manual(values = line) +
      labs(x = x_axis, y = "Fish ID") + base_theme +
      theme(panel.grid.major.y = element_blank(),
            panel.grid.major.x = element_line(colour = "grey92", linewidth = .25),
            strip.text = element_text(hjust = 0, margin = margin(5, 0, 5, 0)),
            panel.spacing.y = grid::unit(12, "pt"), axis.text.y = element_text(size = 8))
    
    save_figure(plot, filenames[[contour]], 6.0, 7.3)
  }
  
  male <- fit_for(primary_fits, "Male")
  cohort <- reference_tags(male$result, "Male")
  
  for (group in c("A", "B")) {
    listed <- cohort[cohort$group == group, ]
    ids <- listed$gene_id
    stopifnot(all(ids %in% rownames(male$result$normalized)))
    
    observed <- do.call(rbind, lapply(ids, function(id) {
      data.frame(gene_id = id, fish = male$meta$id, tendency = male$meta$tendency,
                 abundance = unname(male$result$normalized[id, male$meta$id]))
    }))
    
    fitted <- do.call(rbind, lapply(ids, function(id) {
      x <- seq(min(male$meta$tendency), max(male$meta$tendency), length.out = 80L)
      b <- male$result$coefficients[id, ]
      data.frame(gene_id = id, tendency = x,
                 abundance = 2^(b[["Intercept"]] + b[["tendency"]] * x))
    }))
    
    labels <- setNames(listed$symbol, ids)
    observed$gene_id <- factor(observed$gene_id, levels = ids)
    fitted$gene_id <- factor(fitted$gene_id, levels = ids)
    
    plot <- ggplot(observed, aes(tendency, abundance)) +
      geom_line(data = fitted, linewidth = .55, colour = "#3E7654") +
      geom_point(size = 1.2, alpha = .8, colour = "#2B3934") +
      facet_wrap(~ gene_id, scales = "free_y", ncol = 4,
                 labeller = as_labeller(labels)) +
      scale_y_continuous(trans = scales::pseudo_log_trans(base = 2, sigma = 1)) +
      labs(x = expression("Adjusted territory (" * m^2 * ")"),
           y = "Normalised RNA-seq count") +
      base_theme +
      theme(strip.text = element_text(face = "italic", size = 9),
            axis.text = element_text(size = 8))
    
    stem <- if (group == "A") "FigureS4_expression_group_A" else "FigureS5_expression_group_B"
    save_figure(plot, stem, 8.3, ceiling(length(ids) / 4) * 1.35 + .55)
  }
}


# 13. Figures S6 and S7-9 | Recent tracking and Gene Ontology ----
supplementary_theme <- function() {
  theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          strip.background = element_rect(fill = "#F0F3F4", colour = NA),
          strip.text = element_text(face = "bold"),
          axis.text = element_text(colour = "#20282D"),
          legend.position = "bottom", panel.spacing = grid::unit(9, "pt"))
}

make_recent_figure <- function(recent) {
  d <- subset(recent$by_fish, included)
  summary <- recent$summary
  summary$sex_label <- paste0(summary$sex, "s")
  summary$window <- paste("Last", summary$window_days, "days")
  d$sex_label <- paste0(d$sex, "s")
  d$window <- factor(paste("Last", d$window_days, "days"),
                     levels = c("Last 7 days", "Last 14 days"))
  summary$window <- factor(summary$window, levels = levels(d$window))
  summary$label <- sprintf("Spearman ρ = %.2f", summary$Spearman_recent_vs_whole)
  
  extents <- do.call(rbind, lapply(split(d, d$sex_label), function(z) {
    ends <- range(c(z$full_tendency, z$window_tendency))
    expand.grid(sex_label = unique(z$sex_label),
                window = unique(z$window), bound = ends)
  }))
  
  plot <- ggplot(d, aes(full_tendency, window_tendency)) +
    geom_blank(data = extents, aes(bound, bound)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = .35) +
    geom_point(colour = "#25576B", size = 2.2, alpha = .85) +
    geom_text(data = summary, aes(x = -Inf, y = Inf, label = label),
              inherit.aes = FALSE, hjust = -.16, vjust = 1.4, size = 3.2) +
    facet_wrap(vars(sex_label, window), scales = "free", ncol = 2) +
    labs(x = expression("Whole-period adjusted territory (" * m^2 * ")"),
         y = expression("Short-window adjusted territory (" * m^2 * ")")) +
    supplementary_theme() +
    theme(panel.grid.major.y = element_line(colour = "grey93", linewidth = .25),
          aspect.ratio = 1)
  
  save_figure(plot, "FigureS6_Recent_Tracking_Windows", 8.5, 7.7, dpi = 320)
}

make_go_figures <- function(camera) {
  camera <- subset(camera, model == "KUD50")
  titles <- c(BP = "Biological process", CC = "Cellular component",
              MF = "Molecular function")
  filenames <- c(BP = "FigureS7_Biological_Process",
                 CC = "FigureS8_GO_Cellular_Component",
                 MF = "FigureS9_GO_Molecular_Function")
  
  for (ont in names(titles)) {
    x <- camera[camera$ontology == ont, ]
    x <- do.call(rbind, lapply(
      split(x, list(x$sex, x$direction), drop = TRUE),
      function(part) {
        head(part[order(part$FDR_all, part$p, part$GO), ], 4L)
      }
    ))
    
    key <- paste(x$sex, x$GO)
    x$key <- factor(key, levels = key[order(x$rank_shift_percentile_points, key)])
    labels <- setNames(
      vapply(x$term, function(t) paste(strwrap(t, width = 42), collapse = "\n"),
             character(1)),
      key
    )
    x$sex <- paste0(x$sex, "s")
    x$fdr_class <- factor(
      ifelse(x$FDR_all < .05, "FDR < 0.05", "FDR ≥ 0.05"),
      levels = c("FDR < 0.05", "FDR ≥ 0.05")
    )
    
    plot <- ggplot(x, aes(rank_shift_percentile_points, key)) +
      geom_vline(xintercept = 0, linewidth = .35, colour = "grey55") +
      geom_segment(aes(xend = 0, yend = key), colour = "#D6DBDC", linewidth = .45) +
      geom_point(aes(size = n_genes, fill = fdr_class), shape = 21,
                 colour = "#25576B", stroke = .7) +
      facet_wrap(~ sex, ncol = 1, scales = "free_y") +
      scale_y_discrete(labels = labels) +
      scale_fill_manual(
        values = c("FDR < 0.05" = "#25576B", "FDR ≥ 0.05" = "white"),
        drop = FALSE
      ) +
      scale_size_continuous(range = c(2.5, 6), breaks = scales::breaks_pretty(3)) +
      labs(title = titles[[ont]], y = NULL,
           x = "Mean rank shift (percentile points)",
           fill = "CAMERA across GO", size = "Genes") +
      guides(
        fill = guide_legend(
          order = 1,
          override.aes = list(shape = 21)
        ),
        size = guide_legend(order = 2)
      ) +
      supplementary_theme() +
      theme(axis.text.y = element_text(size = 9.5), legend.box = "vertical")
    
    save_figure(plot, filenames[[ont]], 8.5, 7.7, dpi = 320)
  }
}

# 14. Files S1–S4 | Supplementary workbooks ----
save_supplement <- function(filename, description, sheets) {
  book <- openxlsx::createWorkbook()
  header <- openxlsx::createStyle(fgFill = "#25394C", fontColour = "#FFFFFF",
                                  textDecoration = "bold", valign = "center")
  scientific <- openxlsx::createStyle(numFmt = "0.000E+00")
  decimal <- openxlsx::createStyle(numFmt = "0.000")
  sheets <- c(list("Read me" = data.frame(Note = description)), sheets)
  for (name in names(sheets)) {
    values <- sheets[[name]]
    names(values) <- gsub("_", " ", names(values), fixed = TRUE)
    openxlsx::addWorksheet(book, name, gridLines = FALSE)
    openxlsx::writeData(book, name, values, headerStyle = header, withFilter = nrow(values) > 1)
    sheet <- book$worksheets[[match(name, names(book))]]
    sheet$dimension <- sprintf('<dimension ref="A1:%s%d"/>',
                               openxlsx::int2col(ncol(values)), nrow(values) + 1L)
    openxlsx::freezePane(book, name, firstRow = TRUE)
    openxlsx::setRowHeights(book, name, 1, 21)
    for (j in seq_len(ncol(values))) {
      col <- values[[j]]
      header_len <- nchar(names(values)[j], type = "width") + 4
      width <- if (name == "Read me") 115 else if (is.character(col) && length(col)) {
        min(64, max(13, header_len, as.numeric(quantile(nchar(col, type = "width"), .95, na.rm = TRUE,
                                                       names = FALSE)) + 2, na.rm = TRUE))
      } else min(48, max(14, header_len))
      openxlsx::setColWidths(book, name, j, width)
      if (nrow(values) && is.numeric(col)) {
        label <- tolower(names(values)[j])
        style <- if (grepl("(^p$|p value|fdr|^p |^bh |^new bh|genome wide)", label)) scientific else decimal
        if (!all(is.na(col) | !is.finite(col) | col %% 1 == 0)) {
          openxlsx::addStyle(book, name, style, rows = 2:(nrow(values) + 1L), cols = j, stack = TRUE)
        }
      }
    }
    if (name == "Read me") {
      openxlsx::addStyle(book, name, openxlsx::createStyle(wrapText = TRUE, valign = "center"),
                         rows = 2:(nrow(values) + 1L), cols = 1L, stack = TRUE)
      openxlsx::setRowHeights(book, name, 2:(nrow(values) + 1L), 32)
    }
  }
  openxlsx::saveWorkbook(book, file.path(supplementary_dir, filename), overwrite = TRUE)
  message("Written ", filename)
}

make_supplementary_tables <- function(analysis) {
  # File S1. Spatial models, repeatability and tracking effort
  spatial <- analysis$spatial
  save_supplement("File_S1_Spatial_Models.xlsx", c(
    "Models use daily areas in m². Tracking day 0 is 29 April 2019. Days entered a fit when that daily area was finite.",
    "The Spatial models and Tracking by fish sheets give numbers of rows available and observations used.",
    "Adjusted repeatability is the proportion of residual variance attributable to fish identity. Intervals use 1,000 parametric refits."
  ), list("Spatial models" = spatial$models,
          "Fixed effects" = spatial$fixed_effects,
          "Tracking by fish" = spatial$by_fish))

  # File S2. Territory-associated genes and contour overlap
  candidates <- analysis$primary$candidates
  tab <- data.frame(
    sex = candidates$sex, contour = candidates$contour, locus_ID = candidates$gene_id,
    gene_label = candidates$symbol,
    protein_annotation = candidates$description, annotation_source = candidates$annotation_source,
    original_KUD50_group = ifelse(candidates$group %in% c("A", "B", "Other"), candidates$group, NA_character_),
    zebrafish_annotation = candidates$zebrafish_symbol, mean_normalised_count = candidates$baseMean,
    log2FC_across_IQR = candidates$log2FC_IQR, Wald_p_value = candidates$pvalue,
    FDR = candidates$padj, maximum_Cooks_distance = candidates$max_cooks,
    TAG_in_other_KUD = ifelse(candidates$TAG_in_other_KUD, "Yes", "No"))
  tab <- tab[order(tab$sex, tab$contour, tab$FDR, tab$locus_ID), ]
  tabs <- list()
  for (contour in contours) {
    for (sex in sexes) {
      rows <- tab[tab$sex == sex & tab$contour == contour, -(1:2), drop = FALSE]
      other <- setdiff(contours, contour)
      names(rows)[names(rows) == "TAG_in_other_KUD"] <- paste0("Also_a_", other, "_TAG")
      if (sex == "Male" && contour == "KUD95") {
        curated <- c(Xnov1A001622 = "A", Xnov1A027877 = "A", Xnov1A033446 = "A", Xnov1A019788 = "B")
        rows$KUD95_only_STRING_group <- ifelse(rows$Also_a_KUD50_TAG == "No",
                                               unname(curated[rows$locus_ID]), NA_character_)
      }
      tabs[[paste(contour, sex)]] <- rows
    }
  }
  save_supplement("File_S2_Territory_Associated_Genes.xlsx", c(
    "TAGs have FDR < 0.05, a fitted expression difference of at least 1.5-fold across the within-sex interquartile range of adjusted KUD and a maximum Cook’s distance below the 98th percentile for that fit. Each row represents a locus.",
    "The overlap column is Yes when the same locus meets the TAG criteria for the other contour in that sex.",
    "Positive log2 contrasts indicate higher expression at larger adjusted KUD. Original network groups apply to male KUD50 loci. A blank gene label indicates that the annotation gives no symbol."
  ), c(tabs, list("Gene test counts" = analysis$primary$gene_test_counts)))

  # File S3. Robustness and sex interactions
  age <- analysis$age
  loo <- analysis$loo
  recent <- analysis$recent
  interaction <- analysis$interaction
  expression_screen <- interaction$expression_screen
  kud95 <- subset(candidates, contour == "KUD95")
  kud95_flag <- function(locus, sex) {
    stopifnot(all(sex %in% sexes))
    key <- paste(sex, locus, recycle0 = TRUE)
    ifelse(key %in% paste(kud95$sex, kud95$gene_id), "Yes", "No")
  }
  with_kud95 <- function(x, sex = NULL, pooled = FALSE) {
    if (pooled) {
      x$Male_KUD95_TAG <- kud95_flag(x$gene_id, "Male")
      x$Female_KUD95_TAG <- kud95_flag(x$gene_id, "Female")
    } else {
      if (is.null(sex)) sex <- x$sex
      stopifnot(length(sex) %in% c(1L, nrow(x)))
      x$Also_a_KUD95_TAG <- kud95_flag(x$gene_id, sex)
    }
    x
  }
  tag_counts <- table(candidates$sex[candidates$contour == "KUD50"])
  stability <- lapply(analysis$block, function(fit) {
    x <- fit$by_draw
    x <- x[!duplicated(x[c("sex", "model")]), ]
    result <- lapply(split(x, x$sex), function(z) {
      vals <- z$retained_main_TAGs
      data.frame(sex = z$sex[1], block_days = z$block_days[1], n_runs = nrow(z),
                 original_TAGs = unname(as.integer(tag_counts[z$sex[1]])),
                 min_same_direction = min(z$all_candidates_same_sign),
                 retained_median = median(vals), retained_min = min(vals), retained_max = max(vals))
    })
    do.call(rbind, result)
  })
  save_supplement("File_S3_Robustness_Checks.xlsx", c(
    "Omission tests ask whether any single male drives the expression associations. Age-adjusted models ask whether comparing fish at similar ages changes those associations.",
    "The spatial model was refitted within each sex using each fish’s final 7 or 14 calendar days with at least three observed days. The window-specific random intercepts entered the expression models. Rank correlations compare these intercepts with those from the full record.",
    "The block-resampling check keeps the full tracking record in each draw. Perturbing neighbouring days together gives a sensitivity to tracking uncertainty when nearby days are correlated.",
    "Retained requires all TAG criteria. Same direction requires only the sign. Sex interaction tests compare the KUD50 slopes on the within-sex IQR scale.",
    "The sufficient-expression sensitivity requires ten rounded counts in at least three fish of each sex so both groups inform the slope comparison.",
    "KUD95 overlap refers to the same locus and sex in the primary KUD95 model. Interaction sheets give one Yes/No column per sex."
  ), list("Age adjustment" = age$summary,
          "Age effects males" = with_kud95(age$effects$Male),
          "Age effects females" = with_kud95(age$effects$Female),
          "Omit one male summary" = loo$by_fish,
          "Omit one male by gene" = with_kud95(loo$by_gene, sex = "Male"),
          "Recent tracking summary" = recent$summary,
          "Recent tracking by fish" = recent$by_fish,
          "Recent spatial fixed effects" = recent$fixed_effects,
          "Recent tracking TAG effects" = with_kud95(recent$effects),
          "Block resampling summary" = do.call(rbind, stability),
          "Block 7 days by gene" = with_kud95(analysis$block[["7"]]$by_gene),
          "Block 14 days by gene" = with_kud95(analysis$block[["14"]]$by_gene),
          "Sex interaction summary" = rbind(
            data.frame(screen = "Full", interaction$summary),
            data.frame(screen = "Expressed in both sexes",
                       expression_screen$summary[names(interaction$summary)])),
          "Sex interaction hit support" = with_kud95(expression_screen$hit_support, pooled = TRUE),
          "Sex interaction KUD50 TAGs" = with_kud95(interaction$KUD50_TAGs, pooled = TRUE)))

  # File S4. Ranked Gene Ontology
  camera <- analysis$go$terms
  main <- subset(camera, model == "KUD50")
  term_summary <- function(x) {
    x <- x[order(x$sex, x$FDR_all, x$p, x$GO), ]
    names(x)[names(x) == "p"] <- "CAMERA_p_value"
    names(x)[names(x) == "FDR_all"] <- "FDR_across_ontologies"
    x
  }
  tabs <- setNames(lapply(c("BP", "CC", "MF"), function(o) {
    term_summary(main[main$ontology == o, setdiff(names(main), c("model", "ontology"))])
  }), c("Biological process", "Cellular component", "Molecular function"))
  counts_by <- aggregate(list(n_terms = camera$p), camera[c("sex", "model", "ontology")], length)
  hit_counts <- aggregate(list(n_FDR_below_0_05 = camera$FDR_all < .05),
                          camera[c("sex", "model", "ontology")], sum)
  stopifnot(identical(counts_by[1:3], hit_counts[1:3]))
  save_supplement("File_S4_Ranked_GO.xlsx", c(
    "The first three result sheets give the full KUD50 results. Higher and Lower refer to fitted expression as KUD50 increases within each sex.",
    "Rank-based CAMERA assumes a correlation of 0.01 between genes in a set. The rank shift is the term’s mean percentile rank minus the mean for other ranked genes, in percentage points.",
    "FDR uses one Benjamini–Hochberg correction across Biological Process, Cellular Component and Molecular Function within each sex and model.",
    "Mapping coverage gives per-tier counts before deduplication and the number of unique annotated genes ranked. The remaining result sheets report the KUD95 and age-adjusted KUD50 fits."
  ), c(tabs, list("Mapping coverage" = analysis$go$coverage,
                  "Term counts" = cbind(counts_by, hit_counts[4]),
                  "KUD95" = term_summary(subset(camera, model == "KUD95")),
                  "KUD50 with age" = term_summary(subset(camera, model == "KUD50 + age")))))
}

# 15. Run the analyses and export the figures and supplementary files ----
if (stage == "check") {
  print(data.frame(input = names(resolved_inputs), path = unname(resolved_inputs)), row.names = FALSE)
  versions <- vapply(packages, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "missing", character(1))
  print(data.frame(package = packages, version = unname(versions)), row.names = FALSE)
} else {
  load_analysis_packages()
  study <- read_study_data()
  counts <- study$counts
  sample_info <- study$sample_info
  tracking <- study$tracking
  annotation <- study$annotation
  tag_annotation <- study$tag_annotation
  rm(study)
  full <- stage %in% c("all", "rerun")
  sheets_needed <- full || stage == "supplement"
  figures_needed <- full || stage == "figures"
  recent_figure_needed <- figures_needed || stage %in% c("recent", "robustness")
  robustness_needed <- sheets_needed || stage == "robustness"
  go_needed <- sheets_needed || figures_needed || stage == "go"

  analysis <- list(spatial_fits = fit_spatial_models())
  if (sheets_needed || figures_needed || stage == "spatial") {
    analysis$spatial <- spatial_checks(analysis$spatial_fits)
  }
  if (stage != "spatial") {
    analysis$primary <- fit_primary_expression(analysis$spatial_fits)
  }
  if (robustness_needed || go_needed || stage == "sensitivity") {
    analysis$age <- sensitivity_checks(analysis$primary$fits)
  }
  if (robustness_needed || stage == "sensitivity") {
    analysis$interaction <- fit_sex_interaction(analysis$primary$fits)
  }
  if (robustness_needed || stage == "loo") {
    analysis$loo <- leave_one_male_out(analysis$primary$fits)
  }
  if (robustness_needed || recent_figure_needed) {
    analysis$recent <- recent_tracking_check(analysis$primary$fits)
  }
  if (robustness_needed || stage == "propagation") {
    widths <- if (stage == "propagation") block_days else c(7L, 14L)
    analysis$block <- setNames(lapply(widths, function(width) {
      n_runs <- if (stage == "propagation" || width == 7L) draws else ceiling(draws / 2)
      block_bootstrap(analysis$spatial_fits, analysis$primary$fits,
                      n_draws = n_runs, block_days = width)
    }), as.character(widths))
  }
  if (go_needed) {
    analysis$go <- ranked_go(analysis$primary$fits, analysis$age$fits)
  }

  folders <- c(if (recent_figure_needed) figure_dir, if (sheets_needed) supplementary_dir)
  for (folder in folders) {
    if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) stop("Cannot create ", folder)
  }
  if (figures_needed) make_figures(analysis$spatial, analysis$primary$fits)
  if (recent_figure_needed) make_recent_figure(analysis$recent)
  if (figures_needed) make_go_figures(analysis$go$terms)
  if (sheets_needed) make_supplementary_tables(analysis)
  analysis$session_info <- sessionInfo()
  message("Completed ", stage, ".", if (length(folders)) paste(" Output folder:", results_dir))
}
