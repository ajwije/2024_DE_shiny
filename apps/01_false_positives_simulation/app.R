
library(shiny)

# UI for the app
ui <- fluidPage(
  titlePanel("False Positives Simulation"),
  sidebarLayout(
    sidebarPanel(
      numericInput("mean1", "Mean of Sample 1:", value = 100),
      numericInput("mean2", "Mean of Sample 2:", value = 100),
      numericInput("sd1", "Standard Deviation of Sample 1:", value = 15),
      numericInput("sd2", "Standard Deviation of Sample 2:", value = 15),
      numericInput("n", "Sample Size per Group:", value = 30, min = 1),
      numericInput("reps", "Number of Simulations:", value = 10000, min = 1),
      numericInput("alpha", "Significance Level (α):", value = 0.05, min = 0, max = 1),
      actionButton("simulate", "Simulate")
    ),
    mainPanel(
      plotOutput("pvalHist"),
      textOutput("falsePosRate")
    )
  )
)

# Server logic
server <- function(input, output) {
  observeEvent(input$simulate, {
    # Reactive expression to perform simulations
    pvalues <- reactive({
      set.seed(123) # For reproducibility
      replicate(input$reps, {
        sample1 <- rnorm(input$n, mean = input$mean1, sd = input$sd1)
        sample2 <- rnorm(input$n, mean = input$mean2, sd = input$sd2)
        t.test(sample1, sample2)$p.value
      })
    })
    
    # Render the histogram of p-values
    output$pvalHist <- renderPlot({
      hist(pvalues(), breaks = 50, main = "Histogram of P-values", xlab = "P-value",
           col = "skyblue", border = "white")
    })
    
    # Calculate and display the false positive rate
    output$falsePosRate <- renderText({
      falsePos <- sum(pvalues() < input$alpha)
      rate <- (falsePos / input$reps) * 100
      paste("False Positive Rate: ", falsePos, "out of", input$reps,
            "(", round(rate, 2), "%)")
    })
  })
}

# Run the application
shinyApp(ui = ui, server = server)
