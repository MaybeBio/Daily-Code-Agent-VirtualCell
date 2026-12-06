## app.R
library(shiny)
library(ggplot2)
library(dplyr)
library(ggsci)
library(RColorBrewer)
library(ggbeeswarm)

## =====================
## 0) File paths
## =====================
data_dir <- path.expand("data")
cohort_files <- list(
  PKUPH = list(expr = "pku_rpkm_combined.rds", meta = "PKUPH_bulk_metadata.rds"),
  SGH = list(expr = "SPHOS.RNAseq.OS.rpkm copy.txt", meta = "SGH-OS_metadata.rds"),
  TARGET = list(expr = "TARGET-OS_expression.xlsx", meta = "TARGET-OS_metadata.rds"),
  GSE42352 = list(expr = "GSE42352/GSE42352.rds", meta = "GSE42352/GSE42352_label.rds"),
  GSE21257 = list(expr = "GSE21257/GSE21257.rds", meta = "GSE21257/GSE21257_label.rds")
)

## =====================
## 1) UI
## =====================
ui <- fluidPage(
  tags$head(tags$style(HTML("
    body, h1, h2, h3, h4, h5, h6, p, label,
    input, select, textarea, button, .btn,
    .form-control, .selectize-input, .selectize-input input,
    .selectize-dropdown, .shiny-text-output, .help-block {
      font-family: Arial, 'PingFang SC', 'Microsoft YaHei', sans-serif !important;
    }

    body { background: #f5f6f8; color: #26313d; font-size: 14px; line-height: 1.6; }
    .container-fluid { max-width: 1560px; padding: 0 32px 40px; }
    .bulk-header { margin: 0 -32px 30px; padding: 22px 34px 28px; color: #fff;
      background: radial-gradient(ellipse at top right, #273645 0, #171e27 55%, #101321 100%); border-bottom: none; }
    .brand-line { display: flex; justify-content: space-between; align-items: center; margin-bottom: 24px; gap: 16px; }
    .brand-name { color: white; font-size: 24px; font-weight: 700; letter-spacing: -.7px; }
    .brand-name span { color: #fff; }
    .brand-name:hover { color: white; text-decoration: none; }
    .home-link { color: #c4d3e1; font-size: 13px; }
    .home-link:hover { color: #fff; }
    .module-label { color: #e6b750; font-size: 11px; font-weight: 700; letter-spacing: 2px; }
    .bulk-header h1 { font-size: 32px; font-weight: 700; margin: 7px 0 6px; }
    .bulk-header p { color: #c2cbd6; margin: 0; }
    .well { background: #fff; border: 1px solid #e2e6eb; border-radius: 10px; padding: 24px;
      box-shadow: 0 3px 12px rgba(24,39,55,.04); }
    .section-eyebrow { font-size: 10px; font-weight: 700; letter-spacing: 1.5px; color: #6e8193; }
    .well h3, .plot-card h3 { margin: 7px 0 10px; font-size: 20px; font-weight: 700; }
    .panel-intro { color: #75808b; font-size: 13px; margin-bottom: 24px; }
    .well h4 { font-size: 13px; font-weight: 700; margin-bottom: 9px; }
    hr { border-color: #edf0f3; margin: 22px 0; }
    .form-control, .selectize-input { border: 1px solid #d8dfe7; border-radius: 6px; min-height: 40px; box-shadow: none; font-size: 14px; }
    .form-control:focus, .selectize-input.focus { border-color: #4389b7; box-shadow: 0 0 0 3px rgba(67,137,183,.1); }
    .selectize-dropdown { border-color: #d8dfe7; border-radius: 6px; }
    .selectize-dropdown .active { background: #edf4f9; color: #22648f; }
    .help-block { color: #7b8793; font-size: 12px; line-height: 1.6; }
    .plot-card { background: #fff; border: 1px solid #e2e6eb; border-radius: 10px; padding: 24px 20px 12px; box-shadow: 0 3px 12px rgba(24,39,55,.04); }
    .plot-card-heading { display: flex; justify-content: space-between; align-items: center; gap: 12px; padding: 0 6px 16px; border-bottom: 1px solid #edf0f3; margin-bottom: 18px; }
    .plot-card h3 { margin-bottom: 0; }
    .plot-badge { color: #638098; background: #f0f5f9; padding: 5px 10px; border-radius: 5px; font-size: 11px; white-space: nowrap; }
    .comparison-card { max-width: 520px; margin: 20px 0 0 auto; padding: 24px; background: white; border: 1px solid #e2e6eb; border-radius: 10px; }
    .comparison-card h4 { font-size: 18px; font-weight: 700; margin: 7px 0 18px; }
    .comparison-card label { color: #637386; font-size: 12px; font-weight: 600; }
    #comparison_result { background: #eff5f9; color: #255f86; border-left: 3px solid #4389b7; padding: 12px; border-radius: 4px; font-size: 13px; }
    .btn { border-radius: 6px; padding: 10px 16px; font-size: 13px; font-weight: 600; }
    #download_data { background: #347eaf; color: #fff; border: 1px solid #347eaf; width: 100%; }
    #download_data:hover { background: #28658e; border-color: #28658e; }
    @media(max-width: 991px) and (min-width: 768px) { .well { padding: 16px; } .col-sm-3 { width: 30%; } .col-sm-9 { width: 70%; } }
    @media(max-width: 767px) { .container-fluid { padding: 0 16px 24px; } .bulk-header { margin: 0 -16px 20px; padding: 18px 22px 24px; } .bulk-header h1 { font-size: 27px; } .plot-card { padding: 18px 10px 8px; } .plot-card-heading { align-items: flex-start; flex-direction: column; } .comparison-card { max-width: none; } .brand-name { font-size: 21px; } }

    .analysis-grid { display: grid; grid-template-columns: minmax(0,1fr) minmax(0,1fr); gap: 20px; margin-top: 20px; align-items: start; }
    .analysis-grid .comparison-card { margin: 0; max-width: none; min-width: 0; }
    .summary-card { min-width: 0; background: #fff; border: 1px solid #e2e6eb; border-radius: 10px; padding: 24px; }
    .summary-card h4 { font-size: 18px; font-weight: 700; margin: 7px 0 14px; }
    #summary_caption { color: #637386; font-size: 12px; margin-bottom: 14px; }
    .summary-table-wrap { overflow-x: auto; }
    .summary-card table { font-size: 12px; margin-bottom: 10px; }
    .summary-card th { color: #637386; background: #f5f8fa; font-weight: 600; }
    .summary-card .table>tbody>tr>td, .summary-card .table>thead>tr>th { padding: 9px 8px; border-color: #edf0f3; }
    @media(max-width: 1100px) { .analysis-grid { grid-template-columns: minmax(0,1fr); } }

    /* Balanced analysis layout; avoid Bootstrap column widths leaving unused space. */
    .container-fluid > .row { display: grid; grid-template-columns: 280px minmax(0, 1fr); gap: 24px; margin: 0; align-items: start; }
    .container-fluid > .row::before, .container-fluid > .row::after { display: none; }
    .container-fluid > .row > .col-sm-3, .container-fluid > .row > .col-sm-9 { width: auto; float: none; padding: 0; min-width: 0; }
    .well, .plot-card, .summary-card, .comparison-card { border-radius: 12px; border-color: #e1e6ed; box-shadow: 0 2px 8px rgba(24,39,55,.035); }
    .well { padding: 22px; margin-bottom: 0; }
    .well h3 { font-size: 19px; line-height: 1.35; }
    .well .panel-intro { margin-bottom: 22px; line-height: 1.6; }
    .well h4 { margin-top: 0; margin-bottom: 8px; }
    .well hr { margin: 20px 0; }
    .shiny-input-container:not(.shiny-input-container-inline) { width: 100%; max-width: 100%; }
    .form-control, .selectize-input { height: 42px; min-height: 42px; border-radius: 7px; border-color: #d7dfe8; background: #fff; font-size: 14px; }
    .form-control { padding: 10px 12px; line-height: 20px; }
    .selectize-input { padding: 10px 34px 10px 12px; line-height: 20px; display: flex; align-items: center; }
    .selectize-input > input { line-height: 20px; }
    .selectize-control.single .selectize-input:after { right: 13px; border-top-color: #748394; }
    .selectize-control { margin-bottom: 0; }
    .selectize-dropdown { margin-top: 5px; padding: 4px; border-radius: 8px; box-shadow: 0 6px 20px rgba(24,39,55,.1); }
    .selectize-dropdown .option { padding: 9px 10px; border-radius: 4px; }
    .well .form-group { margin-bottom: 0; }
    .well .help-block { margin-top: 12px; margin-bottom: 0; line-height: 1.7; }
    .plot-card { padding: 22px 20px 12px; }
    .plot-card-heading { padding: 0 4px 16px; }
    .analysis-grid { gap: 20px; align-items: stretch; }
    .summary-card, .comparison-card { padding: 22px; }
    .comparison-card .form-group { margin-bottom: 16px; }
    .comparison-card hr { margin: 18px 0; }
    .comparison-card #download_data { height: 42px; padding: 10px 16px; }
    @media(min-width: 1400px) { .container-fluid > .row { grid-template-columns: 300px minmax(0,1fr); gap: 28px; } }
    @media(max-width: 1100px) { .container-fluid > .row { grid-template-columns: 250px minmax(0,1fr); gap: 20px; } }
    @media(max-width: 800px) { .container-fluid > .row { grid-template-columns: minmax(0,1fr); gap: 20px; } .well { padding: 22px; } }
    @media(max-width: 480px) { .comparison-card .row > .col-sm-6 { width: 100%; } .plot-card { padding: 18px 10px 10px; } }

    /* Narrow settings panel, wide chart; outer edges align with the header. */
    .container-fluid { padding-left: 0; padding-right: 0; }
    .bulk-header { margin-left: 0; margin-right: 0; }
    .container-fluid > .row {
      grid-template-columns: 280px minmax(0, 1fr);
      gap: 24px; margin: 0; align-items: start;
    }
    .container-fluid > .row > .col-sm-3,
    .container-fluid > .row > .col-sm-9 {
      display: block; width: auto; max-width: none;
      float: none; padding: 0; min-width: 0;
    }
    .analysis-grid { display: grid; grid-template-columns: repeat(2, minmax(0,1fr)); gap: 20px; margin-top: 20px; }
    .analysis-grid .comparison-card { max-width: none; margin: 0; }
    @media(min-width: 1400px) {
      .container-fluid > .row { grid-template-columns: 300px minmax(0,1fr); gap: 28px; }
    }
    @media(max-width: 1100px) {
      .container-fluid > .row { grid-template-columns: 250px minmax(0,1fr); gap: 20px; }
      .analysis-grid { grid-template-columns: minmax(0,1fr); }
    }
    @media(max-width: 800px) {
      .container-fluid > .row { grid-template-columns: minmax(0,1fr); }
      .bulk-header { margin-left: 0; margin-right: 0; }
    }
    .bulk-header { position: relative; overflow: hidden; isolation: isolate; background: linear-gradient(160deg, #0c0b23, #1b2529); }
    .header-particles { position: absolute; inset: 0; z-index: -1; pointer-events: none; overflow: hidden; }
    .header-particle { position: absolute; border-radius: 50%; opacity: .55; animation: header-drift ease-in-out infinite alternate; }
    @keyframes header-drift { from { transform: translate3d(-8px,-10px,0); opacity: .35; } to { transform: translate3d(18px,16px,0); opacity: .65; } }
    @media(prefers-reduced-motion: reduce) { .header-particle { animation: none; } }
  "))),
  tags$header(class = "bulk-header",
    tags$div(class = "header-particles", `aria-hidden` = "true",
      lapply(seq_len(80), function(i) {
        colours <- c("#54bdb5", "#6a48ac", "#d17a55", "#b8b54a", "#4798ac")
        size <- 2 + (i %% 3)
        tags$span(class = "header-particle", style = sprintf(
          "left: %.2f%%; top: %.2f%%; width: %dpx; height: %dpx; background: %s; animation-duration: %ds; animation-delay: -%ds;",
          (i * 61.8034) %% 100, (i * 37.174) %% 100, size, size,
          colours[(i %% length(colours)) + 1], 12 + (i %% 17), i %% 23))
      })
    ),
    tags$div(class = "brand-line",
      tags$a(href = "https://ospaedia.org/", class = "brand-name", "OSpaedia.org"),
      tags$a(href = "https://ospaedia.org/", class = "home-link", "← Back to OSpaedia")
    ),
    tags$div(class = "module-label", "TRANSCRIPTOMICS / BULK"),
    tags$h1("OSpaedia-Bulk"),
    tags$p("Explore gene expression across osteosarcoma cohorts.")
  ),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      tags$div(class = "section-eyebrow", "EXPLORE DATA"),
      tags$h3("Expression settings"),
      tags$p(class = "panel-intro", "Choose a cohort, a grouping variable and a gene."),
      h4("Cohort"),
      selectInput("cohort", label = NULL, choices = names(cohort_files),
                  selected = "PKUPH", multiple = FALSE),
      tags$div(class = "help-block", textOutput("cohort_description")),
      hr(),
      h4("Grouping variable"),
      selectInput("group_var", label = NULL,
                  choices = c("Age (year)" = "Age (year)", "Gender" = "Gender",
                              "Molecular subtype" = "Subtype"),
                  selected = "Subtype"),
      hr(),
      h4("Gene"),
      selectizeInput("gene", label = NULL, choices = "PDCD1", selected = "PDCD1",
                     multiple = FALSE,
                     options = list(placeholder = "Type to search gene...", maxOptions = 100, create = FALSE))
    ),
    
    mainPanel(
      width = 9,
      tags$section(class = "plot-card",
        tags$div(class = "plot-card-heading",
          tags$div(tags$div(class = "section-eyebrow", "GENE EXPRESSION"), tags$h3("Expression distribution")),
          tags$span(class = "plot-badge", "Boxplot + sample points")
        ),
        uiOutput("boxplot_ui")
      ),
      tags$div(class = "analysis-grid",
        tags$section(class = "summary-card",
          tags$div(class = "section-eyebrow", "CURRENT DATA"),
          h4("Group summary"),
          textOutput("summary_caption"),
          tags$div(class = "summary-table-wrap", tableOutput("group_summary"))
        ),
        tags$div(
        class = "comparison-card",
        tags$div(class = "section-eyebrow", "STATISTICAL COMPARISON"),
        h4("Compare two groups"),
        fluidRow(
          column(6, selectInput("compare_a", "Group 1", choices = NULL)),
          column(6, selectInput("compare_b", "Group 2", choices = NULL))
        ),
        textOutput("comparison_result"),
        helpText("Two-sided Wilcoxon rank-sum test; unadjusted p-value."),
        hr(),
        downloadButton("download_data", "Download")
        )
      )
    )
  )
)

## =====================
## 2) Server
## =====================
server <- function(input, output, session) {

  output$cohort_description <- renderText({
    req(input$cohort)
    switch(input$cohort,
      PKUPH = "Patient samples collected at Peking University People's Hospital (PKUPH cohort, n=138)",
      SGH = "Patient samples collected at Shanghai General Hospital (SGH-OS cohort, n=101)",
      TARGET = "Patient samples collected from TARGET OS program (n=86).",
      GSE42352 = "Microarray expression profiling of mesenchymal stem cells, osteosarcoma tissues, and osteosarcoma cell lines (GSE42352, n = 118).",
      GSE21257 = "Microarray expression profiling of pre-chemotherapy osteosarcoma biopsies (GSE21257, n = 53)."
    )
  })

  
  ## Cache each cohort independently; load expression only when selected.
  expr_cache <- new.env(parent = emptyenv())
  load_expression <- function(cohort) {
    if (exists(cohort, envir = expr_cache, inherits = FALSE)) {
      return(expr_cache[[cohort]])
    }
    path <- file.path(data_dir, cohort_files[[cohort]]$expr)
    shiny::validate(shiny::need(file.exists(path), paste("File not found:", path)))
    if (cohort == "PKUPH") {
      x <- as.matrix(readRDS(path))  # Already natural-log(RPKM + 1) transformed.
    } else if (cohort %in% c("GSE42352", "GSE21257")) {
      x <- as.matrix(readRDS(path))
      storage.mode(x) <- "double"
      x <- log1p(x)
    } else if (cohort == "SGH") {
      x <- as.matrix(read.table(path, header = TRUE, sep = "\t",
                                row.names = 1, check.names = FALSE))
      x <- log1p(x)
    } else {
      shiny::validate(shiny::need(requireNamespace("readxl", quietly = TRUE),
                    "Please install the readxl package to load TARGET expression."))
      raw <- readxl::read_excel(path, .name_repair = "minimal")
      genes <- as.character(raw[[1]])
      x <- as.matrix(raw[, -1, drop = FALSE])
      storage.mode(x) <- "double"
      rownames(x) <- genes
      x <- log1p(x)
    }
    shiny::validate(shiny::need(!is.null(rownames(x)), "Expression matrix must have gene symbols."),
             shiny::need(!is.null(colnames(x)), "Expression matrix must have sample IDs."))
    expr_cache[[cohort]] <- x
    x
  }

  observeEvent(input$cohort, {
    req(input$cohort)
    genes <- unique(toupper(rownames(load_expression(input$cohort))))
    if ("CD274" %in% genes) genes <- unique(c(genes, "PDL1"))
    selected <- isolate(input$gene)
    if (is.null(selected) || !nzchar(selected)) selected <- "PDCD1"
    selected <- toupper(trimws(selected))
    updateSelectizeInput(session, "gene", choices = unique(c(selected, genes)),
                         selected = selected, server = TRUE)
  }, ignoreInit = FALSE)

  meta <- reactive({
    pieces <- lapply(names(cohort_files), function(cohort) {
      path <- file.path(data_dir, cohort_files[[cohort]]$meta)
      shiny::validate(shiny::need(file.exists(path), paste("File not found:", path)))
      m <- readRDS(path)
      shiny::validate(shiny::need(is.data.frame(m), "Metadata RDS must be a data.frame."))
      mapping <- switch(cohort,
        GSE42352 = c(sampleid = "Sample", "Molecular subtype" = "Subtype"),
        GSE21257 = c(sampleid = "Sample", "Molecular subtype" = "Subtype"),
        SGH = c(Sampleid = "Sample", Age.Group = "Age (year)",
                Position = "Location of sequencing sample",
                Ennking.Stage = "Enneking Staging at onset"),
        TARGET = c(case_submitter_id = "Sample", age_at_index = "Age (year)",
                   gender = "Gender", race = "Race",
                   tissue_or_organ_of_origin = "Location of sequencing sample"),
        character(0)
      )
      for (old in names(mapping)) {
        if (old %in% names(m)) names(m)[names(m) == old] <- mapping[[old]]
      }
      shiny::validate(shiny::need("Sample" %in% names(m), paste(cohort, "metadata missing Sample.")))
      m[] <- lapply(m, as.character)
      m[] <- lapply(m, function(v) {
        v <- trimws(v)
        v[!is.na(v) & v == ""] <- NA_character_
        v
      })
      if (cohort == "TARGET") {
        age <- suppressWarnings(as.numeric(m[["Age (year)"]]))
        m[["Age (year)"]] <- as.character(cut(age, c(0, 18, 45, Inf),
                                               labels = c("1-18", "19-45", ">45")))
        gender <- tolower(m$Gender)
        m$Gender[which(gender == "male")] <- "Male"
        m$Gender[which(gender == "female")] <- "Female"
        race <- tolower(m$Race)
        m$Race <- paste0(toupper(substr(race, 1, 1)), substring(race, 2))
        m$Race[is.na(race)] <- NA_character_
        m$Race[which(race == "black or african american")] <- "Black or African American"
      }
      m$Cohort <- cohort
      m
    })
    bind_rows(pieces)
  })

  # Offer only the three supported grouping fields that have matched sample values.
  observeEvent(input$cohort, {
    req(input$cohort)
    m <- meta()
    m <- m[m$Cohort == input$cohort & m$Sample %in% colnames(load_expression(input$cohort)), , drop = FALSE]
    choices <- c("Age (year)" = "Age (year)", "Gender" = "Gender", "Molecular subtype" = "Subtype")
    choices <- choices[vapply(unname(choices), function(field) {
      field %in% names(m) && any(!is.na(m[[field]]))
    }, logical(1))]
    selected <- isolate(input$group_var)
    if (is.null(selected) || !selected %in% choices) selected <- if ("Subtype" %in% choices) "Subtype" else unname(choices[1])
    updateSelectInput(session, "group_var", choices = choices, selected = selected)
  }, ignoreInit = FALSE)

  expression_scale <- reactive({
    "log(RPKM+1)"
  })

  numeric_fields <- c("ALP", "Cellularity", "Ploidy", "TMB", "HRD.score")
  numeric_bounds <- reactive({
    req(identical(input$cohort, "SGH"), input$group_var %in% numeric_fields)
    m <- meta()
    values <- suppressWarnings(as.numeric(m[m$Cohort == "SGH", input$group_var]))
    values <- values[is.finite(values)]
    shiny::validate(shiny::need(length(values) > 0, "No numeric values available."))
    range(values)
  })
  output$numeric_range <- renderText({
    bounds <- numeric_bounds()
    paste0("Minimum: ", signif(bounds[1], 7), " | Maximum: ", signif(bounds[2], 7))
  })

  ## Join within each cohort so identical sample IDs cannot cross cohorts.
  plot_df <- reactive({
    req(input$gene, input$cohort, input$group_var)
    gene <- toupper(trimws(input$gene))
    pieces <- lapply(input$cohort, function(cohort) {
      x <- load_expression(cohort)
      gene_index <- match(toupper(gene), toupper(rownames(x)))
      if (is.na(gene_index) && toupper(gene) == "PDL1") {
        gene_index <- match("CD274", toupper(rownames(x)))
      }
      if (is.na(gene_index)) return(NULL)
      lookup_gene <- rownames(x)[gene_index]
      data.frame(Sample = colnames(x), Cohort = cohort,
                 Expression = as.numeric(x[lookup_gene, ]), stringsAsFactors = FALSE)
    })
    available <- !vapply(pieces, is.null, logical(1))
    shiny::validate(shiny::need(any(available), paste0("Gene not found in selected cohorts: ", gene)))
    missing <- input$cohort[!available]
    if (length(missing)) {
      showNotification(paste("Gene not found; skipped cohort(s):", paste(missing, collapse = ", ")),
                       type = "warning", id = "missing-cohort-gene")
    } else {
      removeNotification("missing-cohort-gene")
    }
    df <- bind_rows(pieces) %>%
      inner_join(meta(), by = c("Sample", "Cohort"))
    shiny::validate(shiny::need(nrow(df) > 0,
      paste0(input$cohort, ": expression sample IDs do not match the metadata. Please supply matching sample labels.")))
    req(input$group_var %in% names(df))
    df <- df %>% filter(!is.na(.data[[input$group_var]]), is.finite(Expression))
    shiny::validate(shiny::need(nrow(df) > 0, "No matched samples with values for the selected grouping variable."))
    if (identical(input$cohort, "SGH") && input$group_var %in% numeric_fields &&
        isTRUE(input$bin_numeric)) {
      req(input$numeric_groups)
      n <- input$numeric_groups
      shiny::validate(shiny::need(is.finite(n) && n >= 2 && n <= 20 && n == floor(n),
                                 "Number of groups must be an integer from 2 to 20."))
      bounds <- numeric_bounds()
      shiny::validate(shiny::need(bounds[1] < bounds[2], "All values are equal; interval grouping is unavailable."))
      values <- suppressWarnings(as.numeric(df[[input$group_var]]))
      df <- df[is.finite(values), , drop = FALSE]
      values <- values[is.finite(values)]
      breaks <- if (identical(input$numeric_method, "width")) {
        seq(bounds[1], bounds[2], length.out = n + 1)
      } else {
        unique(as.numeric(stats::quantile(values, probs = seq(0, 1, length.out = n + 1),
                                           na.rm = TRUE, names = FALSE)))
      }
      shiny::validate(shiny::need(length(breaks) >= 2, "Too few distinct values for grouping."))
      groups <- cut(values, breaks = breaks, include.lowest = TRUE, right = TRUE, dig.lab = 7)
      counts <- tabulate(as.integer(groups), nbins = nlevels(groups))
      levels(groups) <- paste0(levels(groups), " (n=", counts, ")")
      df[[input$group_var]] <- groups
    } else if (input$group_var %in% c("ALP", "HRD.score")) {
      value_labels <- unique(as.character(df[[input$group_var]]))
      numeric_values <- suppressWarnings(as.numeric(value_labels))
      df[[input$group_var]] <- factor(
        df[[input$group_var]],
        levels = value_labels[order(numeric_values, na.last = TRUE)]
      )
    }
    df$Subtype <- factor(
      df$Subtype,
      levels = c("Proliferating-like", "Osteoblast-like", "Chondroblast-like",
                 "Fibroblast-like", "Mixed")
    )
    df
  })

  group_summary_df <- reactive({
    df <- plot_df()
    group <- df[[input$group_var]]
    groups <- if (is.factor(group)) levels(droplevels(group)) else sort(unique(as.character(group)))
    bind_rows(lapply(groups, function(label) {
      values <- df$Expression[as.character(group) == label]
      q <- stats::quantile(values, c(0.25, 0.5, 0.75), names = FALSE)
      data.frame(Group = label, N = length(values), Median = q[2], Q1 = q[1], Q3 = q[3])
    }))
  })
  output$summary_caption <- renderText({
    df <- plot_df()
    paste0(input$cohort, " · ", toupper(trimws(input$gene)), " · ", nrow(df), " samples")
  })
  output$group_summary <- renderTable({
    summary <- group_summary_df()
    names(summary)[names(summary) == "Q1"] <- "25th percentile (Q1)"
    names(summary)[names(summary) == "Q3"] <- "75th percentile (Q3)"
    summary
  }, digits = 3, rownames = FALSE, striped = TRUE, bordered = FALSE, spacing = "s")

  ## Export precisely the samples and grouping used in the current plot.
  download_df <- reactive({
    df <- plot_df()
    group_label <- switch(input$group_var, "Subtype" = "Molecular subtype",
                          "Age (year)" = "Age (year)", input$group_var)
    data.frame(
      Sample = df$Sample,
      Cohort = df$Cohort,
      Gene = toupper(trimws(input$gene)),
      Expression = df$Expression,
      Expression_scale = expression_scale(),
      Grouping_variable = group_label,
      Group = as.character(df[[input$group_var]]),
      stringsAsFactors = FALSE
    )
  })
  output$download_data <- downloadHandler(
    filename = function() {
      name <- paste(input$cohort, toupper(trimws(input$gene)), input$group_var, sep = "_")
      paste0(gsub("[^A-Za-z0-9_.-]", "_", name), ".csv")
    },
    content = function(file) {
      utils::write.csv(download_df(), file, row.names = FALSE, fileEncoding = "UTF-8")
    },
    contentType = "text/csv; charset=utf-8"
  )

  ## Keep comparison choices in sync with the displayed groups.
  observeEvent(plot_df(), {
    df <- plot_df()
    group <- df[[input$group_var]]
    choices <- if (is.factor(group)) levels(droplevels(group)) else sort(unique(as.character(group)))
    previous_a <- isolate(input$compare_a)
    previous_b <- isolate(input$compare_b)
    default_a <- if ("Fibroblast-like" %in% choices) "Fibroblast-like" else choices[1]
    a <- if (length(previous_a) == 1 && previous_a %in% c(choices, "__REST__")) previous_a else default_a
    comparison_choices <- c(stats::setNames(choices, choices), "All other samples" = "__REST__")
    alternatives <- setdiff(unname(comparison_choices), a)
    default_b <- if ("__REST__" %in% alternatives) "__REST__" else alternatives[1]
    b <- if (length(previous_b) == 1 && previous_b %in% alternatives) previous_b else default_b
    updateSelectInput(session, "compare_a", choices = comparison_choices, selected = a)
    updateSelectInput(session, "compare_b", choices = comparison_choices,
                      selected = if (length(b) && !is.na(b)) b else character(0))
  })

  comparison <- reactive({
    req(input$compare_a, input$compare_b)
    shiny::validate(shiny::need(input$compare_a != input$compare_b, "Please select two different groups."))
    df <- plot_df()
    group <- as.character(df[[input$group_var]])
    a <- df$Expression[if (input$compare_a == "__REST__") group != input$compare_b else group == input$compare_a]
    b <- df$Expression[if (input$compare_b == "__REST__") group != input$compare_a else group == input$compare_b]
    shiny::validate(shiny::need(length(a) > 0 && length(b) > 0, "Both groups must contain samples."))
    shiny::validate(shiny::need(length(unique(c(a, b))) > 1, "All expression values are identical; p-value is unavailable."))
    result <- stats::wilcox.test(a, b, alternative = "two.sided", exact = FALSE)
    list(p = result$p.value, n_a = length(a), n_b = length(b))
  })
  output$comparison_result <- renderText({
    result <- comparison()
    paste0("p-value = ", format.pval(result$p, digits = 4, eps = 1e-16),
           " | Group 1: n=", result$n_a, " | Group 2: n=", result$n_b)
  })

  ## Give dense categorical axes enough space without shrinking their labels.
  output$boxplot_ui <- renderUI({
    df <- plot_df()
    n_group <- length(unique(df[[input$group_var]]))
    plot_width <- if (n_group > 12) paste0(max(900, n_group * 55), "px") else "100%"
    tags$div(
      style = "width: 100%; max-width: 100%; overflow-x: auto;",
      plotOutput("boxplot", width = plot_width, height = 520)
    )
  })

  ## Boxplot
  output$boxplot <- renderPlot({
    df <- plot_df()
    
    ## Subtype 专用配色（固定）
    subtype_colors <- c(
      "Proliferating-like" = "#FFFFB3",
      "Osteoblast-like"    = "#8DD3C7",
      "Chondroblast-like"  = "#FB8072",
      "Fibroblast-like"    = "#BEBADA",
      "Mixed"              = "#999999"
    )
    
    p <- ggplot(
      df,
      aes(
        x = .data[[input$group_var]],
        y = Expression,
        fill = .data[[input$group_var]]
      )
    ) +
      geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.5,
                   colour = "black") +
      ggbeeswarm::geom_quasirandom(
        method = "smiley",
        width = 0.3,
        size = 1.6,
        alpha = 0.8,
        colour = "black"
      ) +
      theme_classic(base_family = "Arial") +
      theme(
        axis.text = element_text(color = "black", size = 15),
        axis.title = element_text(color = "black", size = 15),
        axis.text.x = element_text(angle = 30, hjust = 1, color = "black", size = 15),
        axis.text.y = element_text(color = "black"),
        plot.title = element_text(size = 17, face = "bold"),
        axis.title.x = element_text(size = 15, face = "bold"),
        legend.position = "none"
      ) +
      labs(
        x = switch(input$group_var, "Subtype" = "Molecular subtype",
                   "Age (year)" = "Age (year)", input$group_var),
        y = expression_scale(),
        title = paste0(toupper(trimws(input$gene)), " expression")
      )
    
    n_group <- length(unique(df[[input$group_var]]))
    if (n_group > 12) {
      # Keep every original group; horizontal scrolling makes all labels readable.
      p <- p + theme(axis.text.x = element_text(angle = 90, hjust = 1,
                                                vjust = 0.5, size = 11))
    } else if (input$group_var == "Location of sequencing sample") {
      p <- p +
        scale_x_discrete(labels = function(x) vapply(x, function(label) {
          paste(strwrap(label, width = 20), collapse = "\n")
        }, character(1))) +
        theme(
          axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11,
                                     margin = margin(t = 8)),
          axis.title.x = element_text(margin = margin(t = 12)),
          plot.margin = margin(t = 12, r = 25, b = 15, l = 25)
        )
    }

    ## === 配色逻辑（Set3）===
    if (input$group_var == "Subtype") {
      p <- p + scale_fill_manual(values = subtype_colors)
    } else {
      n_group <- length(unique(df[[input$group_var]]))
      set3_base <- RColorBrewer::brewer.pal(12, "Set3")
      set3_ext <- colorRampPalette(set3_base)(n_group)
      p <- p + scale_fill_manual(values = set3_ext)
    }
    
    p
  })
}

shinyApp(ui, server)
