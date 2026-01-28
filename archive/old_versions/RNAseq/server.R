#
# This is the server logic of a Shiny web application. You can run the
# application by clicking 'Run App' above.
#
# Find out more about building applications with Shiny here:
#
#    http://shiny.rstudio.com/
#

library(shiny)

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
    # Power analysis for a large effect size (d = 2)
    power_large_effect <- pwr.t.test(d = 2,
                                     power = 0.8,
                                     sig.level = 0.05,
                                     type = "two.sample",
                                     alternative = "two.sided")
    
    # Power analysis for a subtle effect size (d = 1)
    power_subtle_effect <- pwr.t.test(d = 1,
                                      power = 0.8,
                                      sig.level = 0.05,
                                      type = "two.sample",
                                      alternative = "two.sided")
    
    # Display both results
    list(
      "Power Analysis for Large Effect Size (d = 2)" = power_large_effect,
      "Power Analysis for Subtle Effect Size (d = 1)" = power_subtle_effect
    )
  })
}
