# Load necessary libraries
library(shiny)
library(DESeq2)
library(pheatmap)
library(ggplot2)
library(RColorBrewer)
library(pwr)

# Define UI for application
ui <- fluidPage(
  titlePanel("RNA-Seq Differential Expression Analysis"),
  sidebarLayout(
    sidebarPanel(
      fileInput("countFile", "Upload Count Table CSV", accept = ".csv"),
      fileInput("annotationFile", "Upload Annotation File", accept = ".csv"),
      textInput("controlPattern", "Control Column Pattern", value = "Cont"),
      textInput("treatmentPattern", "Treatment Column Pattern", value = "Heat"),
      numericInput("numControlSamples", "Number of Control Samples", value = 5, min = 1, max = 10),
      numericInput("numTreatmentSamples", "Number of Treatment Samples", value = 5, min = 1, max = 10),
      textInput("controlColor", "Control Color", value = "blue"),
      textInput("treatmentColor", "Treatment Color", value = "red"),
      sliderInput("filterCounts", "Filter Counts (Minimum Expression)", min = 1, max = 100, value = 20),
      numericInput("effectSize", "Effect Size (d):", value = 1, min = 0.1, max = 3, step = 0.1),
      sliderInput("significanceLevel", "Significance Level (alpha):", min = 0.01, max = 0.1, value = 0.05, step = 0.01),
      sliderInput("desiredPower", "Desired Power:", min = 0.1, max = 0.99, value = 0.8, step = 0.01),
      actionButton("analyze", "Run DE Analysis"),
      downloadButton("downloadDEGenes", "Download DE Genes CSV"),
      downloadButton("downloadMerged", "Download Merged DE Genes with Annotation")
    ),
    mainPanel(
      tabsetPanel(
        tabPanel("Count Table", tableOutput("countTable")),
        tabPanel("Annotation Table", tableOutput("annotationTable")),
        tabPanel("Sample Sums", plotOutput("barPlot")),
        tabPanel("Dispersion Plot", plotOutput("dispersionPlot")),
        tabPanel("Volcano Plot", plotOutput("volcanoPlot")),
        tabPanel("Cluster Dendrogram", plotOutput("dendrogram")),
        tabPanel("Heatmap", plotOutput("heatmap")),
        tabPanel("PCA", plotOutput("pcaPlot")),
        tabPanel("Power Analysis", verbatimTextOutput("powerAnalysis")),
        tabPanel("Merged DE Genes with Annotation", tableOutput("mergedTable"))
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
    
    # Identify control and treatment columns based on user-defined patterns
    control_columns <- grep(input$controlPattern, colnames(count_table), value = FALSE)
    treatment_columns <- grep(input$treatmentPattern, colnames(count_table), value = FALSE)
    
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
    req(countData()$count_table)
    data.frame(condition = factor(rep(c("Cont", "Heat"), times = c(countData()$num_controls, countData()$num_treatments))))
  })
  
  # Render count table
  output$countTable <- renderTable({
    req(countData()$count_table)
    head(countData()$count_table, 10)
  })
  # Load annotation file and make it available as a reactive data frame
  annotationData <- reactive({
    req(input$annotationFile)
    # Read annotation file with headers
    annotation <- read.csv(input$annotationFile$datapath, header = TRUE)
    annotation
  })
  
  # Render annotation table to display the first 10 rows in the UI
  output$annotationTable <- renderTable({
    req(annotationData())
    head(annotationData(), 10)  # Directly access annotationData() as a data frame
  })
  # Bar plot of sample sums
  output$barPlot <- renderPlot({
    req(countData()$count_table)
    sums <- apply(countData()$count_table, 2, sum)
    barplot(sums / 10^6, ylim = c(0, 20), ylab = "", xlab = "Library",
            main = "Mapped reads (millions)", col = c(rep(input$controlColor, countData()$num_controls), 
                                                      rep(input$treatmentColor, countData()$num_treatments)))
  })
  
  # DESeq2 Dataset Preparation
  dds <- eventReactive(input$analyze, {
    req(countData()$count_table, sampleTable())
    
    if (ncol(countData()$count_table) == nrow(sampleTable())) {
      dds <- DESeqDataSetFromMatrix(countData()$count_table, colData = sampleTable(), design = ~condition)
      
      # Filter lowly expressed genes
      keep <- rowMeans(counts(dds)) >= input$filterCounts
      dds <- dds[keep, ]
      dds <- DESeq(dds)
      
      dds  # Return DESeqDataSet object
    } else {
      showNotification("Mismatch between count matrix columns and sample table rows.", type = "error")
      NULL
    }
  })
  
  # DESeqResults for Analysis
  de_analysis <- reactive({
    req(dds())
    res <- results(dds())
    res <- res[order(res$padj, na.last = NA), ]
    subset(res, padj < input$significanceLevel)
  })
  
  # Volcano Plot for Up- and Downregulated Genes
  output$volcanoPlot <- renderPlot({
    req(de_analysis())
    res <- de_analysis()
    
    # Define thresholds
    lfc_threshold <- 1  # Adjust based on desired log2 fold change threshold
    pval_threshold <- input$significanceLevel
    
    # Prepare data for plotting
    res$threshold <- "Not Significant"
    res$threshold[res$log2FoldChange > lfc_threshold & res$padj < pval_threshold] <- "Upregulated"
    res$threshold[res$log2FoldChange < -lfc_threshold & res$padj < pval_threshold] <- "Downregulated"
    
    # Create volcano plot
    ggplot(res, aes(x = log2FoldChange, y = -log10(padj), color = threshold)) +
      geom_point(alpha = 0.8) +
      scale_color_manual(values = c("blue", "gray", "red")) +
      labs(title = "Volcano Plot", x = "Log2 Fold Change", y = "-Log10 Adjusted p-value") +
      theme_minimal() +
      theme(legend.position = "top") +
      geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), col = "black", linetype = "dashed") +
      geom_hline(yintercept = -log10(pval_threshold), col = "black", linetype = "dashed")
  })
  # Cluster Dendrogram
  output$dendrogram <- renderPlot({
    req(dds())
    norm_counts <- counts(dds(), normalized = TRUE)
    dist_matrix <- dist(t(norm_counts))
    hc <- hclust(dist_matrix)
    plot(hc, main = "Sample Dendrogram", xlab = "Samples", ylab = "Distance")
  })
  
  # Heatmap
  output$heatmap <- renderPlot({
    req(dds())
    vsd <- vst(dds(), blind = FALSE)
    sample_dist <- dist(t(assay(vsd)))
    heatmap_matrix <- as.matrix(sample_dist)
    
    rownames(heatmap_matrix) <- colnames(vsd)
    colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
    pheatmap(heatmap_matrix, clustering_distance_rows = sample_dist, clustering_distance_cols = sample_dist, col = colors)
  })
  
  # PCA Plot
  output$pcaPlot <- renderPlot({
    req(dds())
    vsd <- vst(dds(), blind = FALSE)
    pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
    percent_var <- round(100 * attr(pca_data, "percentVar"))
    
    ggplot(pca_data, aes(x = PC1, y = PC2, color = condition)) +
      geom_point(size = 3) +
      labs(title = "PCA of Samples", x = paste0("PC1: ", percent_var[1], "% variance"), y = paste0("PC2: ", percent_var[2], "% variance")) +
      theme_minimal()
  })
  
  # Power Analysis
  output$powerAnalysis <- renderPrint({
    tryCatch({
      pwr.t.test(d = input$effectSize, sig.level = input$significanceLevel, power = input$desiredPower, type = "two.sample", alternative = "two.sided")
    }, error = function(e) {
      showNotification("Error in power analysis calculation", type = "error")
      NULL
    })
  })
  

  
  # Merge DE genes with annotation
  mergedData <- reactive({
    req(de_analysis(), annotationData())
    de_genes <- as.data.frame(de_analysis())
    if (!"Geneid" %in% colnames(de_genes)) {
      de_genes$Geneid <- rownames(de_genes)
    }
    
    annotation <- annotationData()
    if (!"Geneid" %in% colnames(annotation)) {
      showNotification("The annotation file must contain a 'Geneid' column.", type = "error")
      return(NULL)
    }
    
    merged <- merge(de_genes, annotation, by = "Geneid", all.x = TRUE)
    merged
  })
  
  # Display merged data table in UI
  output$mergedTable <- renderTable({
    req(mergedData())
    head(mergedData(), 10)
  })
  
  # Download merged DE genes with annotation
  output$downloadMerged <- downloadHandler(
    filename = function() { "Merged_DE_genes_with_annotation.csv" },
    content = function(file) {
      req(mergedData())
      write.csv(as.data.frame(mergedData()), file, row.names = FALSE)
    }
  )
}

# Run the application
shinyApp(ui = ui, server = server)
