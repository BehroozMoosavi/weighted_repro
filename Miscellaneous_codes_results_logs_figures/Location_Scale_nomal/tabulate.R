## =====================================================================
## make_coverage_tables.R
##
## Automatically read ALL location-scale coverage CSV files and create
## LaTeX/PDF tables.
##
## Expected files:
##
## coverage_study_n100_ep0.1_nSIM1000.csv
## coverage_study_n100_ep0.3_nSIM1000.csv
## coverage_study_n100_ep1_nSIM1000.csv
## coverage_study_n100_ep3_nSIM1000.csv
## coverage_study_n200_ep1_nSIM1000.csv
## ...
##
## Directory:
## ~/R_Simuls/Location_Scale_nomal/results_coverage/
##
## Outputs:
##   coverage_all_results.csv
##   coverage_table_main.tex
##   coverage_table_main.pdf
##   coverage_table_targeted_efficient.tex
##   coverage_table_targeted_efficient.pdf
## =====================================================================


## =====================================================================
## 1. PATHS
## =====================================================================

PROJECT_DIR <- path.expand(
  "~/R_Simuls/Location_Scale_nomal"
)

RESULTS_DIR <- file.path(
  PROJECT_DIR,
  "results_coverage"
)

dir.create(
  RESULTS_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


## =====================================================================
## 2. FIND ALL COVERAGE CSV FILES
## =====================================================================

coverage_files <- list.files(
  RESULTS_DIR,
  pattern = "^coverage_study_n[0-9]+_ep[0-9.]+_nSIM[0-9]+\\.csv$",
  full.names = TRUE
)


if (length(coverage_files) == 0L) {
  
  stop(
    paste0(
      "\nNo coverage CSV files found in:\n",
      RESULTS_DIR,
      "\n"
    )
  )
}


cat("\n============================================================\n")
cat("FOUND COVERAGE FILES\n")
cat("============================================================\n\n")

for (f in coverage_files) {
  cat(basename(f), "\n")
}

cat("\nNumber of files found:", length(coverage_files), "\n\n")


## =====================================================================
## 3. REQUIRED COLUMNS
## =====================================================================

required_columns <- c(
  "method",
  "coverage_mu",
  "coverage_mu_se",
  "coverage_sigma",
  "coverage_sigma_se",
  "coverage_joint",
  "coverage_joint_se",
  "width_mu",
  "width_mu_se",
  "width_sigma",
  "width_sigma_se",
  "area",
  "area_se",
  "failure_rate",
  "n_joint_valid"
)


## =====================================================================
## 4. READ ONE RESULTS FILE
## =====================================================================

read_one_result <- function(file_name) {
  
  base <- basename(file_name)
  
  
  ## ---------------------------------------------------------------
  ## Parse filename:
  ##
  ## coverage_study_n100_ep1_nSIM1000.csv
  ## ---------------------------------------------------------------
  
  match_obj <- regexec(
    "^coverage_study_n([0-9]+)_ep([0-9.]+)_nSIM([0-9]+)\\.csv$",
    base
  )
  
  pieces <- regmatches(
    base,
    match_obj
  )[[1]]
  
  
  if (length(pieces) != 4L) {
    
    warning(
      paste(
        "Could not parse filename:",
        base
      )
    )
    
    return(NULL)
  }
  
  
  n_value <- as.integer(
    pieces[2]
  )
  
  ep_value <- as.numeric(
    pieces[3]
  )
  
  nsim_value <- as.integer(
    pieces[4]
  )
  
  
  ## ---------------------------------------------------------------
  ## Read CSV
  ## ---------------------------------------------------------------
  
  dat <- read.csv(
    file_name,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  
  missing_columns <- setdiff(
    required_columns,
    names(dat)
  )
  
  
  if (length(missing_columns) > 0L) {
    
    stop(
      paste0(
        "\nMissing columns in:\n",
        file_name,
        "\n\nMissing: ",
        paste(
          missing_columns,
          collapse = ", "
        ),
        "\n"
      )
    )
  }
  
  
  ## ---------------------------------------------------------------
  ## Add experiment settings
  ## ---------------------------------------------------------------
  
  dat$n <- n_value
  dat$epsilon <- ep_value
  dat$nSIM <- nsim_value
  
  
  ## Put settings first
  
  dat <- dat[
    ,
    c(
      "n",
      "epsilon",
      "nSIM",
      required_columns
    )
  ]
  
  
  dat
}


## =====================================================================
## 5. READ AND COMBINE ALL RESULTS
## =====================================================================

all_results_list <- lapply(
  coverage_files,
  read_one_result
)


all_results_list <- Filter(
  Negate(is.null),
  all_results_list
)


if (length(all_results_list) == 0L) {
  
  stop(
    "\nNo valid coverage result files could be read.\n"
  )
}


all_results <- do.call(
  rbind,
  all_results_list
)


rownames(all_results) <- NULL


## Sort by epsilon, n, method

all_results <- all_results[
  order(
    all_results$epsilon,
    all_results$n,
    all_results$method
  ),
  ,
  drop = FALSE
]


cat("\n============================================================\n")
cat("COMBINED RESULTS\n")
cat("============================================================\n\n")

print(
  all_results,
  row.names = FALSE
)


## =====================================================================
## 6. SAVE COMBINED RESULTS
## =====================================================================

combined_csv <- file.path(
  RESULTS_DIR,
  "coverage_all_results.csv"
)


write.csv(
  all_results,
  combined_csv,
  row.names = FALSE
)


cat(
  "\nCombined CSV written to:\n",
  combined_csv,
  "\n\n"
)


## =====================================================================
## 7. HELPERS FOR METHOD NAMES
## =====================================================================

is_mahalanobis <- function(x) {
  x == "Mahalanobis"
}


is_pbadi <- function(x) {
  x == "PB-ADI"
}


is_eff_mu <- function(x) {
  
  grepl(
    "^Efficient",
    x
  ) &
    (
      grepl(
        "\u03bc",
        x,
        fixed = TRUE
      ) |
        grepl(
          "mu",
          x,
          ignore.case = TRUE
        )
    )
}


is_eff_sigma <- function(x) {
  
  grepl(
    "^Efficient",
    x
  ) &
    (
      grepl(
        "\u03c3",
        x,
        fixed = TRUE
      ) |
        grepl(
          "sigma",
          x,
          ignore.case = TRUE
        )
    )
}


latex_method_name <- function(x) {
  
  if (is_mahalanobis(x)) {
    
    return(
      "Mahalanobis"
    )
  }
  
  
  if (is_eff_mu(x)) {
    
    return(
      "Efficient ($\\mu$-interest)"
    )
  }
  
  
  if (is_eff_sigma(x)) {
    
    return(
      "Efficient ($\\sigma$-interest)"
    )
  }
  
  
  if (is_pbadi(x)) {
    
    return(
      "PB-ADI"
    )
  }
  
  
  ## Fallback for unexpected labels
  
  x <- gsub(
    "_",
    "\\\\_",
    x,
    fixed = TRUE
  )
  
  x
}


## =====================================================================
## 8. LATEX COMPILER
## =====================================================================

compile_latex <- function(tex_file) {
  
  tex_file <- normalizePath(
    tex_file,
    mustWork = TRUE
  )
  
  tex_dir <- dirname(
    tex_file
  )
  
  tex_name <- basename(
    tex_file
  )
  
  pdflatex_path <- Sys.which(
    "pdflatex"
  )
  
  
  if (!nzchar(pdflatex_path)) {
    
    stop(
      paste0(
        "\npdflatex was not found.\n",
        "A LaTeX distribution must be installed or loaded.\n"
      )
    )
  }
  
  
  old_wd <- getwd()
  
  on.exit(
    setwd(old_wd),
    add = TRUE
  )
  
  setwd(
    tex_dir
  )
  
  
  ## Two passes
  
  for (pass in 1:2) {
    
    output <- system2(
      command = pdflatex_path,
      args = c(
        "-interaction=nonstopmode",
        "-halt-on-error",
        tex_name
      ),
      stdout = TRUE,
      stderr = TRUE
    )
    
    
    status <- attr(
      output,
      "status"
    )
    
    
    if (
      !is.null(status) &&
      status != 0
    ) {
      
      cat(
        paste(
          output,
          collapse = "\n"
        )
      )
      
      stop(
        paste0(
          "\nLaTeX compilation failed for:\n",
          tex_file,
          "\n"
        )
      )
    }
  }
  
  
  pdf_file <- file.path(
    tex_dir,
    sub(
      "\\.tex$",
      ".pdf",
      tex_name
    )
  )
  
  
  if (!file.exists(pdf_file)) {
    
    stop(
      paste0(
        "\npdflatex completed but PDF was not found:\n",
        pdf_file,
        "\n"
      )
    )
  }
  
  
  cat(
    "\nPDF created:\n",
    pdf_file,
    "\n"
  )
  
  
  invisible(
    pdf_file
  )
}


## =====================================================================
## 9. MAIN LATEX TABLE
## =====================================================================

main_tex_file <- file.path(
  RESULTS_DIR,
  "coverage_table_main.tex"
)


main_con <- file(
  main_tex_file,
  open = "wt",
  encoding = "UTF-8"
)


writeLines(
  c(
    "\\documentclass[10pt]{article}",
    "",
    "\\usepackage[margin=0.35in]{geometry}",
    "\\usepackage{booktabs}",
    "\\usepackage{amsmath}",
    "\\usepackage{amssymb}",
    "\\usepackage{adjustbox}",
    "\\usepackage{caption}",
    "",
    "\\pagestyle{empty}",
    "",
    "\\begin{document}",
    "",
    "\\begin{table}[!ht]",
    "\\centering",
    "",
    "\\caption{Coverage results for the location--scale normal experiment. Coverage Monte Carlo standard errors are reported in parentheses.}",
    "",
    "\\begin{adjustbox}{max width=\\textwidth}",
    "",
    "\\begin{tabular}{rrlcccccc}",
    "",
    "\\toprule",
    "",
    "$n$ & $\\epsilon$ & Method & Cov. $\\mu$ & Cov. $\\sigma$ & Joint Cov. & Width $\\mu$ & Width $\\sigma$ & Area \\\\",
    "",
    "\\midrule"
  ),
  main_con
)


## =====================================================================
## 10. WRITE MAIN TABLE ROWS
## =====================================================================

previous_ep <- NA_real_
previous_n <- NA_integer_


for (i in seq_len(nrow(all_results))) {
  
  current_ep <- all_results$epsilon[i]
  current_n <- all_results$n[i]
  
  
  if (
    i > 1L &&
    (
      current_ep != previous_ep ||
      current_n != previous_n
    )
  ) {
    
    writeLines(
      "\\addlinespace[2pt]",
      main_con
    )
  }
  
  
  method_i <- latex_method_name(
    all_results$method[i]
  )
  
  
  row_i <- paste0(
    
    all_results$n[i],
    
    " & ",
    
    format(
      all_results$epsilon[i],
      scientific = FALSE,
      trim = TRUE
    ),
    
    " & ",
    
    method_i,
    
    " & ",
    
    sprintf(
      "%.3f (%.3f)",
      all_results$coverage_mu[i],
      all_results$coverage_mu_se[i]
    ),
    
    " & ",
    
    sprintf(
      "%.3f (%.3f)",
      all_results$coverage_sigma[i],
      all_results$coverage_sigma_se[i]
    ),
    
    " & ",
    
    sprintf(
      "%.3f (%.3f)",
      all_results$coverage_joint[i],
      all_results$coverage_joint_se[i]
    ),
    
    " & ",
    
    sprintf(
      "%.3f",
      all_results$width_mu[i]
    ),
    
    " & ",
    
    sprintf(
      "%.3f",
      all_results$width_sigma[i]
    ),
    
    " & ",
    
    sprintf(
      "%.3f",
      all_results$area[i]
    ),
    
    " \\\\"
  )
  
  
  writeLines(
    row_i,
    main_con
  )
  
  
  previous_ep <- current_ep
  previous_n <- current_n
}


writeLines(
  c(
    "",
    "\\bottomrule",
    "",
    "\\end{tabular}",
    "",
    "\\end{adjustbox}",
    "",
    "\\vspace{0.15cm}",
    "",
    "\\begin{minipage}{0.98\\textwidth}",
    "\\footnotesize",
    "Notes: The nominal marginal coverage level is 0.95. ",
    "Efficient ($\\mu$-interest) targets $\\mu$ while treating $\\sigma$ as nuisance. ",
    "Efficient ($\\sigma$-interest) targets $\\sigma$ while treating $\\mu$ as nuisance.",
    "\\end{minipage}",
    "",
    "\\end{table}",
    "",
    "\\end{document}"
  ),
  main_con
)


close(
  main_con
)


cat("\n============================================================\n")
cat("MAIN TEX TABLE CREATED\n")
cat("============================================================\n")
cat(main_tex_file, "\n")


## =====================================================================
## 11. COMPILE MAIN TABLE
## =====================================================================

main_pdf <- compile_latex(
  main_tex_file
)


## =====================================================================
## 12. BUILD TARGETED EFFICIENT RESULTS
## =====================================================================

targeted_rows <- list()


configs <- unique(
  all_results[
    ,
    c(
      "n",
      "epsilon"
    ),
    drop = FALSE
  ]
)


configs <- configs[
  order(
    configs$epsilon,
    configs$n
  ),
  ,
  drop = FALSE
]


for (k in seq_len(nrow(configs))) {
  
  n_k <- configs$n[k]
  ep_k <- configs$epsilon[k]
  
  
  tmp <- all_results[
    all_results$n == n_k &
      all_results$epsilon == ep_k,
    ,
    drop = FALSE
  ]
  
  
  mah <- tmp[
    is_mahalanobis(tmp$method),
    ,
    drop = FALSE
  ]
  
  
  eff_mu <- tmp[
    is_eff_mu(tmp$method),
    ,
    drop = FALSE
  ]
  
  
  eff_sigma <- tmp[
    is_eff_sigma(tmp$method),
    ,
    drop = FALSE
  ]
  
  
  ## ---------------------------------------------------------------
  ## Target = mu
  ## ---------------------------------------------------------------
  
  if (
    nrow(mah) == 1L &&
    nrow(eff_mu) == 1L
  ) {
    
    reduction_mu <- 100 *
      (
        mah$width_mu -
          eff_mu$width_mu
      ) /
      mah$width_mu
    
    
    targeted_rows[[length(targeted_rows) + 1L]] <- data.frame(
      
      n = n_k,
      
      epsilon = ep_k,
      
      target = "mu",
      
      mah_width = mah$width_mu,
      
      eff_width = eff_mu$width_mu,
      
      reduction = reduction_mu,
      
      coverage = eff_mu$coverage_mu,
      
      coverage_se = eff_mu$coverage_mu_se,
      
      stringsAsFactors = FALSE
    )
  }
  
  
  ## ---------------------------------------------------------------
  ## Target = sigma
  ## ---------------------------------------------------------------
  
  if (
    nrow(mah) == 1L &&
    nrow(eff_sigma) == 1L
  ) {
    
    reduction_sigma <- 100 *
      (
        mah$width_sigma -
          eff_sigma$width_sigma
      ) /
      mah$width_sigma
    
    
    targeted_rows[[length(targeted_rows) + 1L]] <- data.frame(
      
      n = n_k,
      
      epsilon = ep_k,
      
      target = "sigma",
      
      mah_width = mah$width_sigma,
      
      eff_width = eff_sigma$width_sigma,
      
      reduction = reduction_sigma,
      
      coverage = eff_sigma$coverage_sigma,
      
      coverage_se = eff_sigma$coverage_sigma_se,
      
      stringsAsFactors = FALSE
    )
  }
}


if (length(targeted_rows) == 0L) {
  
  stop(
    paste0(
      "\nCould not construct the targeted Efficient table.\n",
      "Check the method labels in the CSV files.\n\n",
      "Available method labels:\n",
      paste(
        unique(all_results$method),
        collapse = "\n"
      ),
      "\n"
    )
  )
}


targeted <- do.call(
  rbind,
  targeted_rows
)


rownames(targeted) <- NULL


targeted <- targeted[
  order(
    targeted$epsilon,
    targeted$n,
    targeted$target
  ),
  ,
  drop = FALSE
]


## =====================================================================
## 13. PRINT TARGETED RESULTS
## =====================================================================

cat("\n\n============================================================\n")
cat("TARGETED EFFICIENT RESULTS\n")
cat("============================================================\n\n")

print(
  targeted,
  row.names = FALSE
)


## Save targeted results as CSV too

targeted_csv <- file.path(
  RESULTS_DIR,
  "coverage_targeted_efficient.csv"
)


write.csv(
  targeted,
  targeted_csv,
  row.names = FALSE
)


## =====================================================================
## 14. TARGETED LATEX TABLE
## =====================================================================

target_tex <- file.path(
  RESULTS_DIR,
  "coverage_table_targeted_efficient.tex"
)


target_con <- file(
  target_tex,
  open = "wt",
  encoding = "UTF-8"
)


writeLines(
  c(
    "\\documentclass[10pt]{article}",
    "",
    "\\usepackage[margin=0.45in]{geometry}",
    "\\usepackage{booktabs}",
    "\\usepackage{amsmath}",
    "\\usepackage{adjustbox}",
    "\\usepackage{caption}",
    "",
    "\\pagestyle{empty}",
    "",
    "\\begin{document}",
    "",
    "\\begin{table}[!ht]",
    "\\centering",
    "",
    "\\caption{Targeted efficient inference in the location--scale normal experiment.}",
    "",
    "\\begin{adjustbox}{max width=\\textwidth}",
    "",
    "\\begin{tabular}{rrlcccc}",
    "",
    "\\toprule",
    "",
    "$n$ & $\\epsilon$ & Target & Mahalanobis Width & Efficient Width & Reduction & Efficient Coverage \\\\",
    "",
    "\\midrule"
  ),
  target_con
)


## =====================================================================
## 15. WRITE TARGETED TABLE ROWS
## =====================================================================

for (i in seq_len(nrow(targeted))) {
  
  target_label <- if (
    targeted$target[i] == "mu"
  ) {
    "$\\mu$"
  } else {
    "$\\sigma$"
  }
  
  
  row_i <- paste0(
    
    targeted$n[i],
    
    " & ",
    
    format(
      targeted$epsilon[i],
      scientific = FALSE,
      trim = TRUE
    ),
    
    " & ",
    
    target_label,
    
    " & ",
    
    sprintf(
      "%.3f",
      targeted$mah_width[i]
    ),
    
    " & ",
    
    sprintf(
      "%.3f",
      targeted$eff_width[i]
    ),
    
    " & ",
    
    sprintf(
      "%.1f\\%%",
      targeted$reduction[i]
    ),
    
    " & ",
    
    sprintf(
      "%.3f (%.3f)",
      targeted$coverage[i],
      targeted$coverage_se[i]
    ),
    
    " \\\\"
  )
  
  
  writeLines(
    row_i,
    target_con
  )
}


writeLines(
  c(
    "",
    "\\bottomrule",
    "",
    "\\end{tabular}",
    "",
    "\\end{adjustbox}",
    "",
    "\\vspace{0.15cm}",
    "",
    "\\begin{minipage}{0.96\\textwidth}",
    "\\footnotesize",
    "Notes: Width reduction is relative to the corresponding Mahalanobis Repro marginal interval. ",
    "For target $\\mu$, the reported Efficient coverage and width are those of Efficient ($\\mu$-interest). ",
    "For target $\\sigma$, they are those of Efficient ($\\sigma$-interest).",
    "\\end{minipage}",
    "",
    "\\end{table}",
    "",
    "\\end{document}"
  ),
  target_con
)


close(
  target_con
)


cat("\n============================================================\n")
cat("TARGETED TEX TABLE CREATED\n")
cat("============================================================\n")
cat(target_tex, "\n")


## =====================================================================
## 16. COMPILE TARGETED TABLE
## =====================================================================

target_pdf <- compile_latex(
  target_tex
)


## =====================================================================
## 17. REMOVE LATEX AUXILIARY FILES
## =====================================================================

aux_extensions <- c(
  ".aux",
  ".log",
  ".out"
)


for (
  base_name in c(
    "coverage_table_main",
    "coverage_table_targeted_efficient"
  )
) {
  
  for (ext in aux_extensions) {
    
    f <- file.path(
      RESULTS_DIR,
      paste0(
        base_name,
        ext
      )
    )
    
    
    if (file.exists(f)) {
      
      unlink(
        f
      )
    }
  }
}


## =====================================================================
## 18. FINAL REPORT
## =====================================================================

cat("\n\n============================================================\n")
cat("DONE\n")
cat("============================================================\n\n")


cat(
  "Number of result files read: ",
  length(coverage_files),
  "\n\n",
  sep = ""
)


cat(
  "Combined results CSV:\n  ",
  combined_csv,
  "\n\n",
  sep = ""
)


cat(
  "Targeted results CSV:\n  ",
  targeted_csv,
  "\n\n",
  sep = ""
)


cat(
  "Main table TeX:\n  ",
  main_tex_file,
  "\n",
  sep = ""
)


cat(
  "Main table PDF:\n  ",
  main_pdf,
  "\n\n",
  sep = ""
)


cat(
  "Targeted table TeX:\n  ",
  target_tex,
  "\n",
  sep = ""
)


cat(
  "Targeted table PDF:\n  ",
  target_pdf,
  "\n",
  sep = ""
)


cat("\n============================================================\n")