#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
  library(corrplot)
  library(lmtest)
  library(sandwich)
  library(openxlsx)
})

defaults <- list(
  oligo_annotation = "data/mpra/reference/AOB.5p15.33.POOL.60K.txt",
  variant_annotation = "data/mpra/reference/5p15_variants.txt",
  count_manifest_dir = "data/mpra/manifests",
  output_dir = "results/mpra",
  min_rna_depth = "30",
  min_dna_depth = "30"
)

parse_args <- function(default_values) {
  parsed <- default_values
  args <- commandArgs(trailingOnly = TRUE)

  for (arg in args) {
    if (!startsWith(arg, "--") || !grepl("=", arg, fixed = TRUE)) {
      stop("Arguments must use --key=value format.", call. = FALSE)
    }

    key_value <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
    key <- gsub("-", "_", key_value[1], fixed = TRUE)
    value <- paste(key_value[-1], collapse = "=")

    if (!key %in% names(parsed)) {
      stop(sprintf("Unknown argument: --%s", gsub("_", "-", key, fixed = TRUE)), call. = FALSE)
    }

    parsed[[key]] <- value
  }

  parsed$min_rna_depth <- as.integer(parsed$min_rna_depth)
  parsed$min_dna_depth <- as.integer(parsed$min_dna_depth)
  parsed
}

resolve_manifest_path <- function(raw_path, manifest_dir) {
  candidates <- c(
    raw_path,
    file.path(manifest_dir, raw_path),
    file.path(manifest_dir, basename(raw_path))
  )

  hits <- candidates[file.exists(candidates)]
  if (length(hits) == 0) {
    stop(sprintf("Could not resolve manifest path: %s", raw_path), call. = FALSE)
  }

  normalizePath(hits[[1]], mustWork = TRUE)
}

compute_and_save_cor_matrix <- function(data, cell_line, output_dir) {
  pool_data <- data %>%
    dplyr::filter(CellLine == cell_line)

  mpra_wide <- pool_data %>%
    dplyr::select(Tag, CellTrans, log2Ratio) %>%
    tidyr::pivot_wider(names_from = CellTrans, values_from = log2Ratio) %>%
    dplyr::select(-Tag)

  if (ncol(mpra_wide) < 2) {
    message(sprintf("Skipping correlation matrix for %s: fewer than two transfections.", cell_line))
    return(invisible(NULL))
  }

  cor_matrix <- stats::cor(mpra_wide, use = "pairwise.complete.obs", method = "pearson")
  median_r <- stats::median(cor_matrix[upper.tri(cor_matrix)], na.rm = TRUE)
  plot_title <- sprintf("%s - Pearson correlation matrix (median r = %.3f)", cell_line, median_r)
  output_path <- file.path(output_dir, sprintf("MA_correlation_matrix_plot_%s.pdf", cell_line))

  grDevices::pdf(output_path, width = 20, height = 20)
  corrplot::corrplot(
    cor_matrix,
    method = "color",
    type = "upper",
    tl.col = "black",
    tl.srt = 45,
    addCoef.col = "black",
    number.cex = 0.7,
    title = plot_title,
    mar = c(0, 0, 2, 0)
  )
  grDevices::dev.off()
}

options <- parse_args(defaults)

for (field in c("oligo_annotation", "variant_annotation", "count_manifest_dir")) {
  if (!file.exists(options[[field]])) {
    stop(sprintf("Required input does not exist: %s", options[[field]]), call. = FALSE)
  }
}

output_dir <- normalizePath(options$output_dir, mustWork = FALSE)
qc_dir <- file.path(output_dir, "qc")
tables_dir <- file.path(output_dir, "tables")
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading MPRA annotations")

chr5_tags <- read.table(
  file = options$oligo_annotation,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
) %>%
  dplyr::select(1, 5)

colnames(chr5_tags) <- c("ID", "Tag")

chr5_tags <- chr5_tags %>%
  dplyr::distinct(Tag, .keep_all = TRUE) %>%
  dplyr::mutate(
    Variant = stringr::str_extract(ID, "rs\\d*"),
    Tag = tolower(paste0("cgccgtgtaataattctaga", Tag))
  )

vcf <- read.table(
  file = options$variant_annotation,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

chr5_tags <- merge(chr5_tags, vcf, by.x = "Variant", by.y = "ID", all.x = TRUE) %>%
  dplyr::mutate(
    Type = dplyr::case_when(
      grepl("_ref_", ID) ~ "ref",
      grepl("_alt_", ID) ~ "alt",
      grepl("SCRAMBLE", ID) ~ "scramble",
      TRUE ~ "X"
    ),
    Strand = dplyr::if_else(grepl("REV", ID), "rev", "fwd"),
    Type_Strand = stringr::str_c(Type, Strand, sep = "_"),
    oligo_allele = stringr::str_extract(ID, "(?<=ref_)[A-Z]|(?<=alt_)[A-Z]")
  ) %>%
  dplyr::filter(Type == "scramble" | (!is.na(oligo_allele) & oligo_allele %in% c(REF, ALT)))

count_paths_files <- list.files(
  path = options$count_manifest_dir,
  pattern = "_count_paths\\.txt$",
  full.names = TRUE
) %>%
  sort()

if (length(count_paths_files) == 0) {
  stop(sprintf("No *_count_paths.txt files found in %s", options$count_manifest_dir), call. = FALSE)
}

message(sprintf("Found %d count manifest files", length(count_paths_files)))

mpra_data <- dplyr::bind_rows(lapply(count_paths_files, function(count_paths_file) {
  transfections <- readr::read_tsv(count_paths_file, show_col_types = FALSE)
  manifest_dir <- dirname(count_paths_file)
  cell_line <- sub("_count_paths\\.txt$", "", basename(count_paths_file))

  dplyr::bind_rows(lapply(seq_len(nrow(transfections)), function(i) {
    rna_path <- resolve_manifest_path(as.character(transfections[i, "RNA"]), manifest_dir)
    dna_path <- resolve_manifest_path(as.character(transfections[i, "DNA"]), manifest_dir)

    rna_data <- readr::read_tsv(rna_path, show_col_types = FALSE)
    dna_data <- readr::read_tsv(dna_path, show_col_types = FALSE)

    chr5_tags %>%
      dplyr::left_join(rna_data, by = "Tag") %>%
      dplyr::left_join(dna_data, by = "Tag", suffix = c("_RNA", "_DNA")) %>%
      dplyr::mutate(
        Transfection = paste0("T", i),
        CellLine = cell_line
      )
  }))
}))

mpra_data <- mpra_data %>%
  dplyr::mutate(CellTrans = paste(CellLine, Transfection, sep = "_"))

grDevices::pdf(file.path(qc_dir, "rna_depth_density_plots.pdf"), width = 8, height = 6)
for (cell_trans in unique(mpra_data$CellTrans)) {
  mpra_filtered <- mpra_data %>%
    dplyr::filter(CellTrans == cell_trans)

  depth_values <- log2(mpra_filtered$Depth_RNA[!is.na(mpra_filtered$Depth_RNA) & mpra_filtered$Depth_RNA > 0])

  if (length(depth_values) < 2) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, paste("Insufficient RNA depth data for", cell_trans))
    next
  }

  graphics::plot(stats::density(depth_values), main = paste("Density Plot for", cell_trans))
  graphics::abline(v = log2(options$min_rna_depth), col = "red", lwd = 2)
}
grDevices::dev.off()

mpra_data_variants <- mpra_data %>%
  dplyr::mutate(Variant_Strand = paste(Variant, Strand, sep = "_")) %>%
  dplyr::group_by(Variant_Strand, Transfection) %>%
  dplyr::mutate(
    TPM_RNA = TPM_RNA + 1,
    TPM_DNA = TPM_DNA + 1
  ) %>%
  dplyr::filter(Depth_DNA >= options$min_dna_depth) %>%
  dplyr::filter(Depth_RNA >= options$min_rna_depth) %>%
  dplyr::mutate(
    TotalCountVariantDNA = sum(Depth_DNA),
    TotalCountVariantRNA = sum(Depth_RNA)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(CellTrans = paste(CellLine, Transfection, sep = "_")) %>%
  dplyr::group_by(CellLine) %>%
  dplyr::mutate(
    RNA_median = median(TPM_RNA, na.rm = TRUE),
    RNA_TPM_norm = TPM_RNA / RNA_median
  ) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(CellTrans) %>%
  dplyr::mutate(
    Ratio = RNA_TPM_norm / TPM_DNA,
    MedianRatio = median(Ratio, na.rm = TRUE),
    AdjustedRatio = Ratio / MedianRatio,
    AdjustedRatio = AdjustedRatio * (1 / median(AdjustedRatio, na.rm = TRUE)),
    AdjustedExp = log2(AdjustedRatio),
    log2Ratio = log2(Ratio)
  ) %>%
  dplyr::ungroup()

summary_table <- mpra_data_variants %>%
  dplyr::group_by(CellLine, Transfection) %>%
  dplyr::summarise(
    median_total_variant_rna = median(TotalCountVariantRNA, na.rm = TRUE),
    .groups = "drop"
  )

readr::write_tsv(summary_table, file.path(tables_dir, "cellline_transfection_summary.tsv"))

for (cell in unique(mpra_data_variants$CellLine)) {
  compute_and_save_cor_matrix(mpra_data_variants, cell, qc_dir)
}

mpra_data_clean <- mpra_data_variants %>%
  dplyr::filter(
    !(CellLine == "PANC1" & Transfection == "T2"),
    CellLine != "MP2_Oct_rerun",
    !(CellLine == "MP2" & Transfection == "T3")
  )

mpra_data_clean <- mpra_data_clean %>%
  dplyr::group_by(Variant) %>%
  dplyr::mutate(
    Type = as.factor(Type),
    Transfection = as.factor(Transfection),
    Strand = as.factor(Strand),
    TypeNumeric = dplyr::case_when(
      Type == "alt" ~ 1,
      Type == "ref" ~ 0,
      TRUE ~ NA_real_
    )
  ) %>%
  dplyr::ungroup()

results_list <- list()
cell_lines <- unique(mpra_data_clean$CellLine)

for (cell_line in cell_lines) {
  message(sprintf("Processing regression for %s", cell_line))

  data_subset <- mpra_data_clean %>%
    dplyr::filter(CellLine == cell_line)

  filtered_data <- data_subset %>%
    dplyr::filter(Type %in% c("ref", "alt"))

  valid_variants <- filtered_data %>%
    dplyr::group_by(Variant) %>%
    dplyr::summarise(n_types = dplyr::n_distinct(Type), .groups = "drop") %>%
    dplyr::filter(n_types == 2) %>%
    dplyr::pull(Variant)

  if (length(valid_variants) == 0) {
    next
  }

  scramble_data <- data_subset %>%
    dplyr::filter(Type == "scramble")

  results <- dplyr::bind_rows(lapply(valid_variants, function(variant_id) {
    variant_data <- filtered_data %>%
      dplyr::filter(Variant == variant_id)

    if (dplyr::n_distinct(variant_data$TypeNumeric) <= 1 || dplyr::n_distinct(variant_data$Transfection) <= 1) {
      return(NULL)
    }

    glm_fit <- tryCatch(
      glm(AdjustedRatio ~ TypeNumeric + Transfection + Strand, data = variant_data),
      error = function(e) NULL
    )

    if (is.null(glm_fit)) {
      return(NULL)
    }

    wald_test <- tryCatch(
      lmtest::coeftest(glm_fit, vcov = sandwich::vcovHC(glm_fit, type = "HC3")),
      error = function(e) NULL
    )

    p_value <- NA_real_
    if (!is.null(wald_test) && is.matrix(wald_test) && "TypeNumeric" %in% rownames(wald_test)) {
      p_value <- wald_test["TypeNumeric", "Pr(>|z|)"]
    }

    if (nrow(scramble_data) > 0) {
      q1 <- as.numeric(stats::quantile(scramble_data$AdjustedExp, 0.25, na.rm = TRUE))
      q3 <- as.numeric(stats::quantile(scramble_data$AdjustedExp, 0.75, na.rm = TRUE))
      iqr_value <- q3 - q1
      upper_limit <- q3 + iqr_value
      lower_limit <- q1 - iqr_value
      median_scramble <- median(scramble_data$AdjustedExp, na.rm = TRUE)
    } else {
      q1 <- NA_real_
      q3 <- NA_real_
      upper_limit <- NA_real_
      lower_limit <- NA_real_
      median_scramble <- NA_real_
    }

    avg_ref_exp <- median(variant_data$AdjustedExp[variant_data$Type == "ref"], na.rm = TRUE)
    avg_alt_exp <- median(variant_data$AdjustedExp[variant_data$Type == "alt"], na.rm = TRUE)

    data.frame(
      Variant_ID = variant_id,
      CellLine = cell_line,
      Log2FoldChange = log2(
        median(variant_data$AdjustedRatio[variant_data$Type == "alt"], na.rm = TRUE) /
          median(variant_data$AdjustedRatio[variant_data$Type == "ref"], na.rm = TRUE)
      ),
      PValue = p_value,
      MPRA_Significant = "N",
      model_used = "AdjustedRatio ~ TypeNumeric + Transfection + Strand",
      ref_activator = ifelse(!is.na(q3) && avg_ref_exp > q3, "Y", "N"),
      ref_supressor = ifelse(!is.na(q1) && avg_ref_exp < q1, "Y", "N"),
      alt_activator = ifelse(!is.na(q3) && avg_alt_exp > q3, "Y", "N"),
      alt_supressor = ifelse(!is.na(q1) && avg_alt_exp < q1, "Y", "N"),
      upper_limit = upper_limit,
      lower_limit = lower_limit,
      Avg_Ref_Exp = avg_ref_exp,
      Avg_Alt_Exp = avg_alt_exp,
      Median_Scramble_Exp = median_scramble,
      stringsAsFactors = FALSE
    )
  }))

  if (nrow(results) == 0) {
    next
  }

  results <- results %>%
    dplyr::mutate(FDR = p.adjust(PValue, method = "fdr"))

  results$MPRA_Significant <- ifelse(
    (results$ref_activator == "Y" |
       results$ref_supressor == "Y" |
       results$alt_activator == "Y" |
       results$alt_supressor == "Y") &
      results$FDR <= 0.01,
    "Y",
    "N"
  )

  results_list[[cell_line]] <- results
}

combined_results <- dplyr::bind_rows(results_list)

annotation_columns <- intersect(c("Variant", "CHROM", "POS", "REF", "ALT"), colnames(chr5_tags))
if ("Variant" %in% annotation_columns) {
  variant_metadata <- chr5_tags %>%
    dplyr::select(dplyr::all_of(annotation_columns)) %>%
    dplyr::distinct()

  combined_results <- combined_results %>%
    dplyr::left_join(variant_metadata, by = c("Variant_ID" = "Variant"))
}

readr::write_csv(combined_results, file.path(tables_dir, "combined_results.csv"))
readr::write_tsv(combined_results, file.path(tables_dir, "combined_results.tsv"))

workbook <- openxlsx::createWorkbook()

if (nrow(combined_results) == 0) {
  openxlsx::addWorksheet(workbook, sheetName = "no_results")
  openxlsx::writeData(workbook, sheet = "no_results", x = data.frame(message = "No regression results generated"))
} else {
  for (cl in unique(combined_results$CellLine)) {
    openxlsx::addWorksheet(workbook, sheetName = cl)
    openxlsx::writeData(
      workbook,
      sheet = cl,
      x = combined_results[combined_results$CellLine == cl, ]
    )
  }
}

openxlsx::saveWorkbook(
  workbook,
  file = file.path(tables_dir, "MPRA_results_by_cellline.xlsx"),
  overwrite = TRUE
)

writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message(sprintf("MPRA analysis complete. Results written to %s", output_dir))
