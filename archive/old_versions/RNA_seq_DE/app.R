# Load necessary libraries
library(shiny)
library(DESeq2)
library(pheatmap)
library(ggplot2)
library(RColorBrewer)
library(tximport)
library(pwr)

# Define UI for application
ui <- fluidPage(
  titlePanel("RNA-Seq Differential Expression Analysis"),
  sidebarLayout(
    sidebarPanel(
      fileInput("countFile", "Upload Count Table CSV", accept = ".csv"),
      fileInput("annotationFile", "Upload Annotation File (BED)", accept = ".bed"),
      textInput("controlColor", "Control Color", value = "blue"),
      textInput("treatmentColor", "Treatment Color", value = "red"),
      sliderInput("filterCounts", "Filter Counts (Minimum Expression)", min = 1, max = 100, value = 20),
      numericInput("effectSize", "Effect Size (d):", value = 1, min = 0.1, max = 3, step = 0.1),
      sliderInput("significanceLevel", "Significance Level (alpha):", min = 0.01, max = 0.1, value = 0.05, step = 0.01),
      sliderInput("desiredPower", "Desired Power:", min = 0.1, max = 0.99, value = 0.8, step = 0.01),
      actionButton("analyze", "Run DE Analysis")
    ),
    mainPanel(
      tabsetPanel(
        tabPanel("Count Table", tableOutput("countTable")),
        tabPanel("Sample Sums", plotOutput("barPlot")),
        tabPanel("Dispersion Plot", plotOutput("dispersionPlot")),
        tabPanel("P-value Histogram", plotOutput("pValueHist")),
        tabPanel("Cluster Dendrogram", plotOutput("dendrogram")),
        tabPanel("Heatmap", plotOutput("heatmap")),
        tabPanel("PCA", plotOutput("pcaPlot")),
        tabPanel("Power Analysis", verbatimTextOutput("powerAnalysis"))
      )
    )
  )
)

# Define server logic
server <- function(input, output) {
  
  # Reactive expression to load and preprocess count data
  countData <- reactive({
    req(input$countFile)
    d <- read.csv(input$countFile$datapath)
    
    # Extract columns after "Geneid" as count data
    count_table <- d[, -1]  # Assume first column is "Geneid"
    rownames(count_table) <- d$Geneid
    
    # Identify control and treatment columns based on column names containing "Cont" and "Heat"
    control_columns <- grep("Cont", colnames(count_table))
    treatment_columns <- grep("Heat", colnames(count_table))
    
    # Ensure that the number of selected samples does not exceed available columns
    num_controls <- min(length(control_columns), input$numControlSamples)
    num_treatments <- min(length(treatment_columns), input$numTreatmentSamples)
    
    # Sample columns based on available number
    if (num_controls > 0 && num_treatments > 0) {
      selected_control <- sample(control_columns, num_controls)
      selected_treatment <- sample(treatment_columns, num_treatments)
      selected_columns <- c(selected_control, selected_treatment)
      count_table <- count_table[, selected_columns]
    } else {
      count_table <- NULL
    }
    
    # Return count table along with the number of selected samples
    list(count_table = count_table, num_controls = num_controls, num_treatments = num_treatments)
  })
  
  # Reactive expression for sampleTable
  sampleTable <- reactive({
    # Check if countData is NULL
    if (is.null(countData()$count_table)) {
      return(NULL)
    }
    # Generate the sample table with matching rows
    data.frame(condition = factor(rep(c("Cont", "Heat"), times = c(countData()$num_controls, countData()$num_treatments))))
  })
  
  # Render count table
  output$countTable <- renderTable({
    req(countData()$count_table)
    head(countData()$count_table, 10)
  })
  
  # Bar plot of sample sums
  output$barPlot <- renderPlot({
    req(countData()$count_table)
    sums <- apply(countData()$count_table, 2, sum)
    barplot(sums / 10^6, ylim = c(0, 20), ylab = "", xlab = "Library",
            main = "Mapped reads (millions)", col = c(rep(input$controlColor, countData()$num_controls), 
                                                      rep(input$treatmentColor, countData()$num_treatments)))
  })
  
  # Run DESeq2 and filter genes
  dds <- eventReactive(input$analyze, {
    req(countData()$count_table, sampleTable())
    # Make sure colData matches the count matrix in terms of sample count
    if (ncol(countData()$count_table) == nrow(sampleTable())) {
      dds <- DESeqDataSetFromMatrix(countData()$count_table, colData = sampleTable(), design = ~condition)
      aboveFilter <- rowMeans(countData()$count_table) > input$filterCounts
      dds <- dds[aboveFilter, ]
      DESeq(dds)
    } else {
      stop("Number of columns in count matrix does not match rows in sample table.")
    }
  })
  
  
  # Dispersion plot
  output$dispersionPlot <- renderPlot({
    req(dds())
    plotDispEsts(dds())
  })
  
  # P-value histogram
  output$pValueHist <- renderPlot({
    req(dds())
    res <- results(dds())
    hist(res$pvalue, breaks = 50, col = "red", xlab = "p-values", main = "Plot of p-values density")
  })
  
  # Cluster dendrogram
  output$dendrogram <- renderPlot({
    req(dds())
    normalized.counts <- counts(dds(), normalized = TRUE)
    distance <- dist(t(normalized.counts))
    clusters <- hclust(distance)
    plot(clusters)
  })
  
  # Heatmap
  output$heatmap <- renderPlot({
    req(dds())
    vsd <- vst(dds(), blind = FALSE)
    sampleDists <- dist(t(assay(vsd)))
    sampleDistMatrix <- as.matrix(sampleDists)
    rownames(sampleDistMatrix) <- colnames(vsd)
    colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
    pheatmap(sampleDistMatrix, clustering_distance_rows = sampleDists,
             clustering_distance_cols = sampleDists, col = colors)
  })
  
  # PCA plot
  output$pcaPlot <- renderPlot({
    req(dds())
    vsd <- vst(dds(), blind = FALSE)
    plot_DEseq <- plotPCA(vsd, intgroup = c("condition"), returnData = TRUE)
    ggplot(plot_DEseq, aes(x = PC1, y = PC2, col = condition, label = name)) + 
      geom_point() + geom_text(alpha = 0.6)
  })
  
  # Power Analysis
  output$powerAnalysis <- renderPrint({
    power_analysis <- pwr.t.test(d = input$effectSize, power = input$desiredPower,
                                 sig.level = input$significanceLevel, type = "two.sample",
                                 alternative = "two.sided")
    power_analysis
  })
}

# Run the application 
shinyApp(ui = ui, server = server)
