## app.R
library(shiny)
library(Seurat)
library(ggplot2)
library(jsonlite)

##=====================
## 1) Sample path mapping (lazy loading; paths only, no preload)
##=====================
sample_paths <- c(
  CancerRes2025_OS1 = path.expand("spatial_rds/CancerRes2025_OS1.rds"),
  CancerRes2025_OS2 = path.expand("spatial_rds/CancerRes2025_OS2.rds"),
  CancerRes2025_OS3 = path.expand("spatial_rds/CancerRes2025_OS3.rds"),
  CancerRes2025_OS4 = path.expand("spatial_rds/CancerRes2025_OS4.rds"),
  CancerRes2025_OS5 = path.expand("spatial_rds/CancerRes2025_OS5.rds"),
  CancerRes2025_OS6 = path.expand("spatial_rds/CancerRes2025_OS6.rds"),
  CancerRes2025_OS7 = path.expand("spatial_rds/CancerRes2025_OS7.rds"),
  CancerRes2025_OS8 = path.expand("spatial_rds/CancerRes2025_OS8.rds"),
  CancerRes2025_OS9 = path.expand("spatial_rds/CancerRes2025_OS9.rds"),
  JHematolOncol2024_BS3 = path.expand("spatial_rds/JHematolOncol2024_BS3.rds")
)

##=====================
## 2) Fixed pt.size.factor per sample (no UI control)
##=====================
sample_pt_size <- c(
  CancerRes2025_OS1 = 1500,
  CancerRes2025_OS2 = 1200,
  CancerRes2025_OS3 = 2300,
  CancerRes2025_OS4 = 1500,
  CancerRes2025_OS5 = 500,
  CancerRes2025_OS6 = 2200,
  CancerRes2025_OS7 = 2000,
  CancerRes2025_OS8 = 1000,
  CancerRes2025_OS9 = 400,
  JHematolOncol2024_BS3 = 2
)

disabled_samples <- c("CancerRes2025_OS3", "CancerRes2025_OS5", "CancerRes2025_OS7")
selectable_samples <- setdiff(names(sample_paths), disabled_samples)
sample_cohorts <- sub("_[^_]+$", "", names(sample_paths))
cohort_names <- unique(sample_cohorts)
default_sample <- names(sample_paths)[1]
default_genes <- c("SOX9", "SATB2", "POSTN")

##=====================
## 3) Load sample information.json
##=====================
info_path <- "information.json"  # if not in wd, use absolute path
sample_info <- jsonlite::fromJSON(info_path, simplifyVector = TRUE)

# One shared sample per R worker: reuse reads and compatibility updates across sessions.
spatial_object_cache <- new.env(parent = emptyenv())
spatial_object_cache$key <- NULL
spatial_object_cache$object <- NULL
load_spatial_object <- function(path) {
  info <- file.info(path)
  key <- paste(normalizePath(path), info$size, as.numeric(info$mtime),
               as.character(packageVersion("Seurat")), as.character(packageVersion("SeuratObject")))
  if (identical(spatial_object_cache$key, key)) return(spatial_object_cache$object)
  # Release the previous cached object before reading another large sample.
  spatial_object_cache$object <- NULL
  spatial_object_cache$key <- NULL
  gc(verbose = FALSE)
  obj <- readRDS(path)
  # Seurat objects were upgraded offline before saving.
  spatial_object_cache$object <- obj
  spatial_object_cache$key <- key
  obj
}

spatial_card <- function(title, subtitle, output_id) {
  tags$section(class = "spatial-card",
    tags$div(class = "card-heading",
      tags$h3(if (grepl("^p_feat[1-3]$", output_id)) {
        textOutput(paste0(output_id, "_title"), inline = TRUE)
      } else title),
      tags$span(subtitle)),
    plotOutput(output_id, height = 550),
    tags$div(class = "plot-download", downloadButton(paste0("download_", output_id), "Download"))
  )
}

ui <- fluidPage(
  tags$head(tags$style(HTML("
    body, input, select, button, .selectize-input, .selectize-dropdown {
      font-family: Arial, 'PingFang SC', 'Microsoft YaHei', sans-serif;
    }
    body { background: #f5f6f8; color: #26313d; font-size: 14px; line-height: 1.6; }
    .container-fluid { max-width: 1560px; padding: 0 0 32px; }
    .spatial-header { background: radial-gradient(ellipse at top right,#273645,#171e27 55%,#101321); color: white; padding: 22px 32px 26px; border-bottom: none; margin-bottom: 26px; }
    .brand-row { display: flex; justify-content: space-between; align-items: center; gap: 16px; margin-bottom: 22px; }
    .brand { color: white; font-size: 24px; font-weight: 700; letter-spacing: -.7px; }
    .brand span { color: #fff; }
    .brand:hover { color: white; text-decoration: none; }
    .back-link { color: #c4d3e1; font-size: 13px; }
    .back-link:hover { color: white; }
    .eyebrow { font-size: 10px; font-weight: 700; letter-spacing: 1.6px; color: #6e8193; }
    .spatial-header .eyebrow { color: #e6b750; }
    .spatial-header h1 { font-size: 32px; font-weight: 700; margin: 7px 0; }
    .spatial-header p { color: #c2cbd6; margin: 0; }
    .container-fluid > .row { display: grid; grid-template-columns: 280px minmax(0,1fr); gap: 24px; margin: 0; align-items: start; }
    .container-fluid > .row::before, .container-fluid > .row::after { display: none; }
    .container-fluid > .row > .col-sm-3, .container-fluid > .row > .col-sm-9 { float: none; width: auto; padding: 0; min-width: 0; }
    .well, .spatial-card, .information-card { background: white; border: 1px solid #e1e6ed; border-radius: 12px; box-shadow: 0 2px 8px rgba(24,39,55,.035); }
    .well { padding: 22px; }
    .well h3 { font-size: 19px; font-weight: 700; margin: 6px 0 20px; }
    .well h4 { font-size: 13px; font-weight: 700; margin-bottom: 14px; }
    label { font-size: 13px; }
    .shiny-input-container:not(.shiny-input-container-inline) { width: 100%; max-width: 100%; }
    .form-control, .selectize-input { border-color: #d7dfe8; border-radius: 7px; min-height: 40px; font-size: 14px; box-shadow: none; }
    .selectize-input { padding: 9px 30px 9px 12px; }
    .selectize-dropdown { border-color: #d7dfe8; border-radius: 7px; }
    .selectize-dropdown .active { background: #edf4f9; color: #22648f; }
    .selectize-dropdown .option { padding: 8px 12px; }
    .selectize-input.focus, .form-control:focus { border-color: #4389b7; box-shadow: 0 0 0 3px rgba(67,137,183,.1); }
    input[type=checkbox] { accent-color: #347eaf; }
    .irs--shiny .irs-bar, .irs--shiny .irs-single { background: #347eaf; border-color: #347eaf; }
    hr { border-color: #edf0f3; margin: 22px 0; }
    .spatial-grid { display: grid; grid-template-columns: repeat(2,minmax(0,1fr)); gap: 20px; }
    .spatial-card { min-width: 0; overflow: hidden; padding: 18px 12px 8px; }
    .card-heading { margin: 0 6px 12px; padding-bottom: 12px; border-bottom: 1px solid #edf0f3; display: flex; align-items: center; justify-content: space-between; gap: 12px; }
    .card-heading h3 { font-size: 16px; font-weight: 700; margin: 0; }
    .card-heading > span { color: #6e8193; font-size: 11px; }
    .card-heading h3, .card-heading h3 .shiny-text-output {
      font-family: Arial, 'PingFang SC', 'Microsoft YaHei', sans-serif;
      font-size: 16px; font-weight: 700; color: #26313d;
    }
    .information-card { margin-top: 20px; padding: 22px; overflow-x: auto; }
    .information-card h3 { font-size: 20px; font-weight: 700; margin: 6px 0 18px; }
    .information-card table { margin-bottom: 0; font-size: 13px; }
    .information-card .table>tbody>tr>th, .information-card .table>tbody>tr>td { border-color: #edf0f3; padding: 10px 12px; overflow-wrap: anywhere; }
    .information-card .table th { color: #607386; font-weight: 600; width: 38%; white-space: normal !important; }
    .information-card .table td { padding-left: 12px !important; }
    @media(max-width: 1100px) { .container-fluid > .row { grid-template-columns: 240px minmax(0,1fr); gap: 18px; } .spatial-grid { gap: 14px; } .card-heading { align-items: flex-start; flex-direction: column; gap: 3px; } }
    @media(max-width: 900px) { .spatial-grid { grid-template-columns: minmax(0,1fr); } }
    @media(max-width: 700px) { .container-fluid > .row { grid-template-columns: minmax(0,1fr); } .spatial-header { padding: 20px; } .spatial-header h1 { font-size: 27px; } .brand { font-size: 21px; } }
    .plot-download { display: flex; justify-content: flex-end; padding: 10px 6px 8px; border-top: 1px solid #edf0f3; margin-top: 10px; }
    .plot-download .btn { font-family: Arial, sans-serif; background: #347eaf; color: white; border: 1px solid #347eaf; border-radius: 6px; padding: 7px 14px; font-size: 12px; }
    .plot-download .btn:hover { background: #28658e; }
    .spatial-header { position: relative; overflow: hidden; isolation: isolate; background: linear-gradient(160deg, #0c0b23, #1b2529); }
    .header-particles { position: absolute; inset: 0; z-index: -1; pointer-events: none; overflow: hidden; }
    .header-particle { position: absolute; border-radius: 50%; opacity: .55; animation: header-drift ease-in-out infinite alternate; }
    @keyframes header-drift { from { transform: translate3d(-8px,-10px,0); opacity: .35; } to { transform: translate3d(18px,16px,0); opacity: .65; } }
    @media(prefers-reduced-motion: reduce) { .header-particle { animation: none; } }
  "))),
  tags$header(class = "spatial-header",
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
    tags$div(class = "brand-row",
      tags$a(class = "brand", href = "https://ospaedia.org/", "OSpaedia.org"),
      tags$a(class = "back-link", href = "https://ospaedia.org/", "← Back to OSpaedia")
    ),
    tags$div(class = "eyebrow", "TRANSCRIPTOMICS / SPATIAL"),
    tags$h1("OSpaedia-Spatial"),
    tags$p("Explore cell types and gene expression in their tissue context.")
  ),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      tags$div(class = "eyebrow", "EXPLORE DATA"),
      tags$h3("Spatial settings"),
      selectInput("cohort", "Cohort", choices = cohort_names, selected = "CancerRes2025"),
      selectInput(
        "sample",
        "Sample",
        choices = names(sample_paths)[sample_cohorts == "CancerRes2025" & names(sample_paths) %in% selectable_samples],
        selected = default_sample
      ),
      
      checkboxInput("show_he", "Show H&E image", value = TRUE),
      
      sliderInput(
        "point_alpha",
        "Alpha",
        min = 0,
        max = 1,
        value = 1,
        step = 0.1,
        ticks = FALSE
      ),
      
      hr(),
      
      h4("Gene"),
      lapply(seq_along(default_genes), function(i) {
        selectizeInput(paste0("gene", i), label = paste("Gene", i),
                       choices = NULL, selected = NULL, multiple = FALSE,
                       options = list(placeholder = "Type to search gene...", maxOptions = 5000))
      })
    ),
    
    mainPanel(
      width = 9,
      tags$div(class = "spatial-grid",
        spatial_card("Cell types", "Cell-type annotation", "p_dim"),
        spatial_card("Gene 1", "Spatial expression", "p_feat1"),
        spatial_card("Gene 2", "Spatial expression", "p_feat2"),
        spatial_card("Gene 3", "Spatial expression", "p_feat3")
      ),
      tags$section(class = "information-card",
        tags$div(class = "eyebrow", "SAMPLE DETAILS"),
        h3("Information"),
        uiOutput("sample_info_ui")
      )
    )
  )
)

server <- function(input, output, session) {
  # Small cache keys avoid hashing the multi-gigabyte Seurat object.
  plot_data_key <- reactive({
    req(input$sample, input$sample %in% selectable_samples)
    path <- sample_paths[[input$sample]]
    info <- file.info(path)
    list(sample = input$sample, size = info$size, modified = as.numeric(info$mtime))
  })
  plot_image_cache <- cachem::cache_mem(max_size = 64 * 1024^2)
  session$onSessionEnded(function() plot_image_cache$reset())

  observeEvent(input$cohort, {
    choices <- names(sample_paths)[sample_cohorts == input$cohort & names(sample_paths) %in% selectable_samples]
    current <- isolate(input$sample)
    selected <- if (length(current) == 1 && current %in% choices) current else choices[1]
    updateSelectInput(session, "sample", choices = choices, selected = selected)
  }, ignoreInit = FALSE)

  
  ##=====================
  ## Fallback: ensure a sample is selected on first load (rare edge case)
  ##=====================
  observeEvent(TRUE, {
    if (is.null(input$sample) || identical(input$sample, "")) {
      updateSelectInput(session, "sample", selected = default_sample)
    }
  }, once = TRUE)
  
  ##=====================
  ## Helper: attach major_celltype to ggplot p$data if missing
  ##=====================
  add_major_by_coords <- function(p, obj) {
    if ("major_celltype" %in% colnames(p$data)) return(p)
    
    md <- obj@meta.data
    shiny::validate(shiny::need(
      "major_celltype" %in% colnames(md),
      "meta.data missing: major_celltype"
    ))
    
    ## (A) Preferred: join by cell/barcode
    if ("cell" %in% colnames(p$data)) {
      p$data$major_celltype <- as.character(md[p$data$cell, "major_celltype"])
      shiny::validate(shiny::need(
        any(!is.na(p$data$major_celltype)),
        "Failed to attach major_celltype by cell id (all NA). Check that p$data$cell matches rownames(meta.data)."
      ))
      return(p)
    }
    
    ## (B) Fallback: join by spatial coordinates
    normalize_xy_to_imagecol <- function(df) {
      if (all(c("imagecol", "imagerow") %in% colnames(df))) return(df)
      
      if (all(c("x", "y") %in% colnames(df))) {
        df$imagecol <- df$x
        df$imagerow <- df$y
        return(df)
      }
      
      if (all(c("col", "row") %in% colnames(df))) {
        df$imagecol <- df$col
        df$imagerow <- df$row
        return(df)
      }
      
      stop(paste0(
        "Cannot standardize coordinates. Columns are: ",
        paste(colnames(df), collapse = ", ")
      ))
    }
    
    p$data <- normalize_xy_to_imagecol(p$data)
    
    coords <- Seurat::GetTissueCoordinates(obj)
    coords <- normalize_xy_to_imagecol(coords)
    
    coords$spot_id <- rownames(coords)
    coords$major_celltype <- as.character(md[coords$spot_id, "major_celltype"])
    
    coords2 <- coords[, c("imagecol", "imagerow", "major_celltype"), drop = FALSE]
    
    p$data <- merge(
      p$data,
      coords2,
      by = c("imagecol", "imagerow"),
      all.x = TRUE,
      sort = FALSE
    )
    
    shiny::validate(shiny::need(
      any(!is.na(p$data$major_celltype)),
      "Failed to attach major_celltype by coordinates (all NA). Check whether p$data and GetTissueCoordinates use the same coordinate system."
    ))
    
    p
  }
  
  ##=====================
  ## Lazy-load Seurat object (readRDS only when sample is selected)
  ##=====================
  seurat_obj <- reactive({
    req(input$sample)
    shiny::validate(shiny::need(input$sample %in% selectable_samples, "This sample is unavailable."))
    rds_path <- sample_paths[[input$sample]]
    shiny::validate(shiny::need(
      file.exists(rds_path),
      paste("File not found:", rds_path)
    ))
    load_spatial_object(rds_path)
  })
  
  ##=====================
  ## Fixed pt.size.factor per sample
  ##=====================
  pt_size_factor <- reactive({
    req(input$sample)
    shiny::validate(shiny::need(
      input$sample %in% names(sample_pt_size),
      paste("No pt.size.factor defined for sample:", input$sample)
    ))
    sample_pt_size[[input$sample]]
  })
  
  ##=====================
  ## Check whether spatial image exists
  ##=====================
  has_spatial_image <- reactive({
    obj <- seurat_obj()
    tryCatch(
      length(Seurat::Images(obj)) > 0,
      error = function(e) FALSE
    )
  })
  
  ##=====================
  ## Dynamically update gene list when sample changes
  ##=====================
  genes_initialized <- FALSE
  observeEvent(seurat_obj(), {
    feats <- rownames(seurat_obj())
    for (i in seq_along(default_genes)) {
      selected <- if (!genes_initialized) default_genes[i] else isolate(input[[paste0("gene", i)]])
      # Preserve the selection even if this sample lacks the gene; its plot reports the missing gene.
      updateSelectizeInput(session, paste0("gene", i),
                           choices = unique(c(selected, feats)), selected = selected, server = TRUE)
    }
    genes_initialized <<- TRUE
  }, ignoreInit = FALSE)
  
  ##=====================
  ## Display parameters
  ##=====================
  image_alpha <- reactive(if (isTRUE(input$show_he)) 1 else 0)
  
  point_alpha <- reactive({
    req(input$point_alpha)
    input$point_alpha
  })
  
  ##=====================
  ## SpatialDimPlot
  ##=====================
  dim_plot <- reactive({
    obj <- seurat_obj()
    shiny::validate(shiny::need(
      has_spatial_image(),
      "No spatial image found in this Seurat object (Images(obj) is empty)."
    ))
    
    color <- c(
      "Non-cancer area"      = "#cccccc",
      "Necrosis"             = "#cccccc",
      "Osteoblast-like"      = "#fbb1bd",
      "Chondroblast-like"    = "#d53e4f",
      "Fibroblast-like"      = "#6a0572",
      "Proliferating-like"   = "#c7eae5",
      "Endothelial"          = "#1b7837",
      "Lymphoid"             = "#e6f598",
      "Myeloid"              = "#fee08b",
      "Osteoclast"           = "#66c2a5",
      "Pericyte"             = "#3288bd",
      "Alveolar epithelial"  = "#cccccc",
      "Undefined"            = "#737373"
    )
    
    p <- SpatialDimPlot(
      obj,
      group.by = "major_celltype",
      label = FALSE,
      pt.size.factor = pt_size_factor(),
      image.alpha = image_alpha(),
      alpha = point_alpha()
    ) + scale_fill_manual(values = color)
    
    p <- add_major_by_coords(p, obj)
    
    legend_columns <- 5L
    p <- p +
      guides(
        fill = guide_legend(
          ncol = legend_columns, byrow = TRUE,
          title = NULL,
          override.aes = list(size = 3.5)
        )
      ) +
      theme(
        legend.title = element_text(size = 11),
        legend.text  = element_text(size = 10),
        legend.key.size = grid::unit(0.4, "cm"),
        legend.spacing.x = grid::unit(0.1, "cm"),
        legend.margin = margin(0, 0, 2, 0),
        legend.box.spacing = grid::unit(0.1, "cm")
      )
    p & theme(legend.position = "top", legend.box = "vertical",
              text = element_text(family = "Arial"),
              legend.title = element_text(family = "Arial"),
              legend.text = element_text(family = "Arial"))
  })
  
  ##=====================
  ## SpatialFeaturePlot
  ##=====================
  for (i in seq_along(default_genes)) local({
    index <- i
    output[[paste0("p_feat", index, "_title")]] <- renderText({
      gene <- input[[paste0("gene", index)]]
      if (is.null(gene) || !nzchar(gene)) gene <- default_genes[index]
      paste0("Gene ", index, " · ", gene)
    })
    feature_plot <- reactive({
      gene <- input[[paste0("gene", index)]]
      req(gene)
      obj <- seurat_obj()
      shiny::validate(shiny::need(gene %in% rownames(obj), paste("Gene not found:", gene)))
      shiny::validate(shiny::need(has_spatial_image(), "No spatial image found."))
      p <- SpatialFeaturePlot(obj, features = gene,
                              pt.size.factor = pt_size_factor(),
                              image.alpha = image_alpha(), alpha = point_alpha())
      p & theme(legend.position = "top", text = element_text(family = "Arial"),
                legend.title = element_text(family = "Arial"),
                legend.text = element_text(family = "Arial"))
    })
    output[[paste0("p_feat", index)]] <- shiny::bindCache(
      renderPlot({ feature_plot() }),
      plot_data_key(), input[[paste0("gene", index)]], image_alpha(), point_alpha(),
      cache = plot_image_cache
    )
    output[[paste0("download_p_feat", index)]] <- downloadHandler(
      filename = function() paste0(input$sample, "_", gsub("[^A-Za-z0-9_.-]", "_", input[[paste0("gene", index)]]), ".png"),
      content = function(file) {
        ggplot2::ggsave(file, plot = feature_plot(), device = "png",
                        width = 8, height = 8, units = "in", dpi = 300, bg = "white")
      }, contentType = "image/png"
    )
  })

  output$p_dim <- shiny::bindCache(
    renderPlot({ dim_plot() }), plot_data_key(), image_alpha(), point_alpha(),
    cache = plot_image_cache
  )
  output$download_p_dim <- downloadHandler(
    filename = function() paste0(input$sample, "_Cell_types.png"),
    content = function(file) {
      ggplot2::ggsave(file, plot = dim_plot(), device = "png",
                      width = 8, height = 8, units = "in", dpi = 300, bg = "white")
    }, contentType = "image/png"
  )

  ##=====================
  ## Information tab (shows info for current sample)
  ##=====================
  output$sample_info_ui <- renderUI({
    req(input$sample)
    
    info <- sample_info[[input$sample]]
    
    if (is.null(info)) {
      return(tags$div(
        tags$h4("Information"),
        tags$p(tags$strong("No information found for this sample.")),
        tags$p(paste0("Sample: ", input$sample))
      ))
    }
    
    if (is.data.frame(info)) {
      info <- as.list(info[1, , drop = TRUE])
    }
    
    # show Sample first if exists
    if ("Sample" %in% names(info)) {
      ord <- c("Sample", setdiff(names(info), "Sample"))
      info <- info[ord]
    }
    
    tags$div(
      tags$table(
        class = "table table-striped table-sm",
        style = "table-layout: fixed; width: 100%;",
        tags$colgroup(
          tags$col(style = "width: 38%;"),  # 第一列宽度 = 字符数 + 2（可调）
          tags$col()
        ),
        tags$tbody(
          lapply(names(info), function(k) {
            v <- info[[k]]
            if (is.null(v) || length(v) == 0 || (length(v) == 1 && is.na(v))) v <- ""
            v <- paste(as.character(v), collapse = ", ")
            
            tags$tr(
              tags$th(
                style = "white-space: nowrap;",
                k
              ),
              tags$td(
                style = "padding-left: 0.25rem;",
                v
              )
            )
          })
        )
      )
    )
    
  })
}

shinyApp(ui, server)
