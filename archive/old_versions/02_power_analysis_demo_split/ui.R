# Load required libraries
library(shiny)
library(ggplot2)
library(dplyr)
library(pwr)

# Sample data for heat stress (replace with your actual data)
set.seed(42)
xp_heat_stress <- tibble(expression = rnorm(n = 1000, mean = 2.5, sd = 0.3),
                         condition = "heat stress")

# Define UI
ui <- fluidPage(
  titlePanel("HSF2A Expression Levels under Normal and Heat Stress Conditions"),
  sidebarLayout(
    sidebarPanel(
      sliderInput("normal_sd", "Standard Deviation for Normal Condition:", 
                  min = 0.1, max = 1.5, value = 0.5, step = 0.1),
      h3("Power Analysis Settings"),
      numericInput("effect_size", "Effect Size (d):", value = 1, min = 0.1, max = 3, step = 0.1),
      sliderInput("sig_level", "Significance Level (alpha):", 
                  min = 0.01, max = 0.1, value = 0.05, step = 0.01),
      sliderInput("desired_power", "Desired Power:", 
                  min = 0.1, max = 0.99, value = 0.8, step = 0.01)
    ),
    mainPanel(
      plotOutput("densityPlot"),
      verbatimTextOutput("tTestResult"),
      verbatimTextOutput("powerAnalysis")
    )
  )
)

# Define Server
server <- function(input, output) {
  
  # Reactive expression to generate the "normal" condition data with adjustable spread
  xp_normal_conditions_more_spread <- reactive({
    tibble(expression = rnorm(n = 1000, mean = 2, sd = input$normal_sd),
           condition = "normal")
  })
  
  # Combined data for plotting
  xp2 <- reactive({
    bind_rows(xp_normal_conditions_more_spread(), xp_heat_stress)
  })
  
  # Generate density plot
  output$densityPlot <- renderPlot({
    # Calculate dynamic x-axis limits based on data range
    x_limits <- range(xp2()$expression, na.rm = TRUE) + c(-0.5, 0.5)
    
    ggplot(xp2(), aes(x = expression, fill = condition)) +
      ggtitle("Distribution of HSF2A Expression Levels in 1000 Samples") +
      geom_density(color = "black", alpha = 0.4) + 
      scale_x_continuous(limits = x_limits) +
      theme_minimal()
  })
  
  # Perform t-test and display result
  output$tTestResult <- renderPrint({
    t.test(x = xp_normal_conditions_more_spread()$expression, 
           y = xp_heat_stress$expression, 
           alternative = "two.sided",
           var.equal = FALSE, 
           conf.level = 0.95)
  })
  
  # Perform power analysis and display results
  output$powerAnalysis <- renderPrint({
    # Power analysis based on user inputs for effect size, significance level, and power
    power_analysis <- pwr.t.test(d = input$effect_size,
                                 power = input$desired_power,
                                 sig.level = input$sig_level,
                                 type = "two.sample",
                                 alternative = "two.sided")
    
    # Display result
    power_analysis
  })
}

# Run the application 
shinyApp(ui = ui, server = server)

