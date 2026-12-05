library(shiny)
library(plotly)
library(DT)
library(tidyverse)

# load data and create a single numerical genomic coordinate so that I don't 
# have to deal with different chromosomes
segs <- read.csv('segs.csv')
genes <- read.csv('genes.csv')

chr_order <- c(paste0('chr', 1:22), 'chrX', 'chrY')
ends <- bind_rows(
  dplyr::select(segs, Chromosome, End),
  dplyr::select(genes, Chromosome, End)
)
chrom <- group_by(ends, Chromosome) %>% summarize(End = max(End)) %>% ungroup() %>%
  arrange(match(Chromosome, chr_order))
chrom$offset <- c(0, head(cumsum(as.numeric(chrom$End)), -1))
chrom$right <- chrom$offset + chrom$End
genome_end <- max(chrom$right)

add_coordinates <- function(d) {
  offset <- chrom$offset[match(d$Chromosome, chrom$Chromosome)]
  d$xstart <- d$Start + offset
  d$xend <- d$End + offset
  return(d)
}

segs <- add_coordinates(segs)
genes <- add_coordinates(genes)
gene_columns <- c('Symbol', 'Description', 'Ensembl_ID', 'Chromosome', 'Start', 'End', 'Copy_Number')
segs$state <- case_when(
  segs$Copy_Number > 2 ~ 'Gain',
  segs$Copy_Number < 2 ~ 'Loss',
  TRUE ~ 'CN = 2'
)
# cn plot hover text
segs$hover <- paste0(segs$Chromosome, ':', format(segs$Start, big.mark = ',', scientific = FALSE, trim = TRUE), 
                     '-', format(segs$End, big.mark = ',', scientific = FALSE, trim = TRUE))

# gui code
ui <- fluidPage(
  titlePanel('Interactive Copy Number Explorer'),
  p("A visualization of DNA copy number changes derived from whole-genome sequencing data of an ovarian cancer patient. Also helps to associate genes with copy number changes through an interactive table."),
  p("Data source: https://portal.gdc.cancer.gov/projects/TCGA-OV, case TCGA-13-0797"),
  h3('Instructions'),
  p("- Click and drag on the plot to zoom into a specific region"),
  p("- Enter a valid genomic range in the indicated format under 'Genomic region' and click 'Go to region' for precise zoom"),
  p("- Apply a filter in the table below to highlight resulting genes in the plot"),
  fluidRow(
    column(6, textInput('region', 'Genomic region', placeholder = 'chr1:1000000-50000000')),
    column(6, tags$div(style = 'padding-top: 25px;', actionButton('go', 'Go to region'), actionButton('reset', 'Reset zoom')))
  ),
  plotlyOutput('cn_plot', height = '500px'),
  tags$hr(),
  h3('Genes in visible region'),
  DTOutput('gene_table')
)

# server code
server <- function(input, output, session) {
  view <- reactiveVal(c(0, genome_end))
  set_view <- function(r) {
    r <- sort(as.numeric(r))
    if (length(r) != 2 || any(!is.finite(r))) return(invisible(NULL))
    
    r <- pmax(0, pmin(genome_end, r))
    if (diff(r) <= 0) return(invisible(NULL))
    if (!isTRUE(all.equal(isolate(view()), r, tolerance = 1e-10))) view(r)
  }
  
  observeEvent(input$reset, {
    set_view(c(0, genome_end))
    updateTextInput(session, 'region', value = '')
  })
  
  observeEvent(input$go, {
    txt <- gsub('[,[:space:]]', '', input$region)
    m <- regmatches(txt, regexec('^(chr(?:[0-9]+|X|Y)):([0-9]+)-([0-9]+)$', txt, 
                                 ignore.case = TRUE, perl = TRUE))[[1]]
    i <- match(tolower(m[2]), tolower(chrom$Chromosome))
    a <- as.numeric(m[3])
    b <- as.numeric(m[4])
    set_view(chrom$offset[i] + c(a, b))
  })

  # retrieve plotly interactive actions 
  relayout <- reactive(event_data('plotly_relayout', source = 'cn', priority = 'event'))
  observeEvent(relayout(), {
    e <- relayout()
    if (isTRUE(e[['xaxis.autorange']])) {
      set_view(c(0, genome_end))
    } else if (!is.null(e[['xaxis.range']])) {
      set_view(unlist(e[['xaxis.range']]))
    } else if (!is.null(e[['xaxis.range[0]']]) && !is.null(e[['xaxis.range[1]']])) {
      set_view(c(e[['xaxis.range[0]']], e[['xaxis.range[1]']]))
    }
  })
  
  visible_idx <- reactive({
    r <- view()
    which(genes$xstart <= r[2] & genes$xend >= r[1])
  })
  
  filter_active <- reactive({
    query <- input$gene_table_search
    !is.null(query) && nzchar(trimws(query))
  })
  
  filtered_genes <- reactive({
    g <- genes[visible_idx(), , drop = FALSE]
    if (!filter_active()) {
      return(g)
    }
    idx <- DT::doGlobalSearch(
      data = g[, gene_columns, drop = FALSE],
      search_string = input$gene_table_search,
      options = list(
        regex = TRUE,
        smart = FALSE,
        caseInsensitive = TRUE
      )
    )
    g[idx, , drop = FALSE]})
  
  # gene table
  output$gene_table <- renderDT({
    datatable( genes[visible_idx(), gene_columns], rownames = FALSE,
      options = list(
        pageLength = 10,
        scrollX = TRUE,
        search = list(
          search = isolate(input$gene_table_search %||% ''),
          regex = TRUE,
          smart = FALSE,
          caseInsensitive = TRUE
        ),
        language = list(
          searchPlaceholder = 'Regex enabled'
        )
      )
    ) %>% formatRound('Copy_Number', digits = 1)}, server = TRUE)

  # merging logic for gene highlights
  merge_ranges <- function(a, b) {
    if (!length(a)) return(list())
    
    o <- order(a, b)
    a <- a[o]
    b <- b[o]
    out <- list()
    left <- a[1]
    right <- b[1]
    
    if (length(a) > 1) {
      for (i in 2:length(a)) {
        if (a[i] <= right) {
          right <- max(right, b[i])
        } else {
          out[[length(out) + 1]] <- c(left, right)
          left <- a[i]
          right <- b[i] 
        }
      }
    }
    
    out[[length(out) + 1]] <- c(left, right)
    return(out)
  }
  
  # cn plot with plotly 
  output$cn_plot <- renderPlotly({
    r <- view()
    p <- plot_ly(source = 'cn')
    colors <- c('Loss' = 'blue', 'CN = 2' = 'grey', 'Gain' = 'red')
    for (state in names(colors)) {
      s <- segs[segs$state == state,]
      if (!nrow(s)) next
      x <- as.vector(rbind(s$xstart, s$xend, NA))
      y <- as.vector(rbind(s$Copy_Number, s$Copy_Number, NA))
      hover <- as.vector(rbind(s$hover, s$hover, NA))
      p <- add_trace(p, x = x, y = y, text = hover, type = 'scatter', mode = 'lines',
                     name = state, line = list(color = colors[[state]], width = 3),
                     hoverinfo = 'text')
    }
    
    # plotly shapes for chr boundaries
    boundaries <- lapply(chrom$offset[-1], function(x) list(type = 'line', xref = 'x',
                                                            yref = 'paper', x0 = x, 
                                                            x1 = x, y0 = 0, y1 = 1, 
                                                            line = list(color = '#cccccc', 
                                                                        width = 1, dash = 'dot'), 
                                                            layer = 'below'))
    # plotly shapes for gene highlights
    highlights <- list()
    if (filter_active()) {
      g <- filtered_genes()
      mid <- (g$xstart + g$xend) / 2
      half <- pmax((g$xend - g$xstart) / 2, diff(r) * 0.001)
      ci <- match(g$Chromosome, chrom$Chromosome)
      a <- pmax(chrom$offset[ci], mid - half)
      b <- pmin(chrom$right[ci], mid + half)
      highlights <- lapply(merge_ranges(a, b), function(z) list(type = 'rect', xref = 'x', 
                                                                yref = 'paper', x0 = z[1], 
                                                                x1 = z[2], y0 = 0, y1 = 1, 
                                                                fillcolor = 'rgba(255,193,7,0.3)', 
                                                                line = list(width = 0), layer = 'below'))
    }

    # change x tick labels based on zoom (chromosome vs coordinate)
    overlap <- which(chrom$offset < r[2] & chrom$right > r[1])
    if (length(overlap) == 1) {
      i <- overlap[1]
      ticks <- pretty(r - chrom$offset[i], n = 6)
      ticks <- ticks[ticks >= r[1] - chrom$offset[i] & ticks <= r[2] - chrom$offset[i]]
      tickvals <- ticks + chrom$offset[i]
      ticktext <- format(ticks, big.mark = ',', scientific = FALSE, trim = TRUE)
      axis_title <- paste(chrom$Chromosome[i], 'position (bp)')
    } else {
      tickvals <- (pmax(chrom$offset[overlap], r[1]) + pmin(chrom$right[overlap], r[2])) / 2
      ticktext <- sub('chr', '', chrom$Chromosome[overlap])
      axis_title <- 'Chromosome'
    }
    # generate cn plot with plotly
    p <- layout(p, xaxis = list(title = axis_title, range = r, autorange = FALSE, 
                                tickmode = 'array', tickvals = tickvals, 
                                ticktext = ticktext, rangeslider = list(visible = TRUE, range = c(0, genome_end), 
                                                                        autorange = FALSE, thickness = 0.2)),
                yaxis = list(title = 'Copy number', fixedrange = TRUE, 
                             range = c(-0.25, max(segs$Copy_Number) + 0.5), dtick = 1),
                shapes = c(boundaries, highlights), dragmode = 'zoom', hovermode = 'closest',
                legend = list(orientation = 'h', x = 0, y = 1), margin = list(t = 50, b = 50),
                uirevision = paste(format(r, scientific = FALSE, digits = 16), collapse = ':'))
    event_register(p, 'plotly_relayout')
  })
}

shinyApp(ui, server)
