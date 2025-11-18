
# HPDI exploration -------------------------------------------------------------

library(shiny)
library(ggplot2)
library(dplyr)

ui <- fluidPage(
  titlePanel("Interactive Binomial Likelihood with Threshold"),

  sidebarLayout(
    sidebarPanel(
      numericInput("successes", "Number of successes (x):", value = 8, min = 0),
      numericInput("size", "Number of trials (n):", value = 10, min = 1),

      sliderInput("threshold",
                  label = "Likelihood threshold:",
                  min = 0,
                  max = 1,   # Will update in server
                  value = 0.05,
                  step = 0.0001),

      helpText("Use the slider to move the horizontal threshold line.")
    ),

    mainPanel(
      plotOutput("likelihoodPlot"),
      h4(textOutput("areaText"), align = "center")
    )
  )
)

server <- function(input, output, session) {

  # Reactive expression to compute p-grid and corresponding binomial likelihood
  likelihood_data <- reactive({
    req(input$size >= input$successes)  # Basic check

    # Create a grid of p in [0,1]
    p_grid <- seq(0, 1, length.out = 300)

    # Compute binomial likelihood
    lik_vals <- dbinom(input$successes, size = input$size, prob = p_grid)

    # For convenience, store in a data frame
    df <- data.frame(
      p = p_grid,
      lik = lik_vals
    )

    df
  })

  # Observe the maximum of the likelihood to set the slider max
  observe({
    df <- likelihood_data()
    max_lik <- max(df$lik)
    # Update threshold slider
    updateSliderInput(session, "threshold",
                      min = 0,
                      max = round(max_lik, 4),
                      value = min(input$threshold, max_lik))
  })

  # Render the plot using ggplot2
  output$likelihoodPlot <- renderPlot({
    df <- likelihood_data()
    thr <- input$threshold

    # Step 1: Identify where the likelihood is above the threshold
    df <- df %>%
      mutate(above = (lik >= thr))

    # Find contiguous runs for indices where 'above' is TRUE
    # so we can draw vertical lines at boundary points.
    above_idx <- which(df$above)

    # In case the threshold is so high that no points are above
    # or so low that all points are above
    if (length(above_idx) == 0) {
      # No points above threshold -> just plot the likelihood with a line
      p <- ggplot(df, aes(x = p, y = lik)) +
        geom_line(color = "blue", size = 1) +
        geom_hline(yintercept = thr, color = "red", linetype = "dashed") +
        labs(title = "Binomial Likelihood", x = "p", y = "L(p)") +
        theme_classic()
      return(p)
    }

    # Split the above_idx into contiguous "runs" (in case of multiple intervals)
    run_breaks <- c(0, which(diff(above_idx) != 1), length(above_idx))
    run_list <- list()

    for (i in seq_along(run_breaks)[-1]) {
      start_idx <- above_idx[ run_breaks[i-1] + 1 ]
      end_idx   <- above_idx[ run_breaks[i] ]

      # The boundary p-values
      x_min <- df$p[start_idx]
      x_max <- df$p[end_idx]


      # Build polygon for that segment
      seg_df <- data.frame(
        p = c(df$p[start_idx:end_idx], rev(df$p[start_idx:end_idx])),
        y = c(df$lik[start_idx:end_idx], rep(0, end_idx - start_idx + 1)),
        group_id = i  # so ggplot knows this is one polygon
      )
      run_list[[i]] <- seg_df
    }

    # Combine all segment data frames
    poly_df <- do.call(rbind, run_list)

    # Boundary lines at each x_min and x_max
    boundary_x <- c()
    for (i in seq_along(run_list)) {
      chunk <- run_list[[i]]
      # The left boundary is the min of p for that chunk, ignoring the reversed portion
      chunk_min <- min(chunk$p)
      chunk_max <- max(chunk$p)
      boundary_x <- c(boundary_x, chunk_min, chunk_max)
    }

    # Step 2: Create the plot
    p <- ggplot(df, aes(x = p, y = lik)) +
      # The base likelihood curve
      geom_line(color = "blue", size = 1) +

      # The polygons for shading
      geom_polygon(data = poly_df,
                   aes(x = p, y = y, group = group_id),
                   fill = "green", alpha = 0.2) +

      # The threshold line
      geom_hline(yintercept = thr, color = "red", linetype = "dashed") +

      # The vertical lines at boundary points
      geom_vline(xintercept = boundary_x, color = "darkgreen", linetype = 3) +

      labs(x = "prob",
           y = "P(prob | data)") +
      theme_classic()

    p
  })

  # Integrate
  output$areaText <- renderText({
    df <- likelihood_data()
    thr <- input$threshold

    # Simple grid approximation
    p_grid <- df$p
    dx <- mean(diff(p_grid))  # approximate step size
    lik_vals <- df$lik

    # Keep only where lik_vals >= thr
    lik_above <- ifelse(lik_vals >= thr, lik_vals, 0)
    area_estimate <- sum(lik_above * dx) / sum(lik_vals * dx)

    paste("Confidence level:",
          round(area_estimate, 6))
  })
}

shinyApp(ui = ui, server = server)



# P(prob = 0.5) ----------------------------------------------------------------

library(shiny)
library(ggplot2)

ui <- fluidPage(
  titlePanel("Binomial Posterior: Vertical Lines Around p = 0.5"),

  sidebarLayout(
    sidebarPanel(
      numericInput("successes", label = "Number of successes (x):",
                   value = 5, min = 0, step = 1),
      numericInput("size", label = "Number of trials (n):",
                   value = 10, min = 1, step = 1),
      sliderInput("distance", label = "Distance from 0.5:",
                  min = 0, max = 0.5, value = 0.1, step = 0.001),
      helpText("Vertical lines will be drawn at [0.5 - distance, 0.5 + distance].
                We compute the posterior area between those lines.")
    ),

    mainPanel(
      plotOutput("posteriorPlot"),
      h3(textOutput("areaText"), align = "center")
    )
  )
)

server <- function(input, output, session) {

  # Compute (normalized) posterior across p in [0,1]
  posteriorData <- reactive({
    # 1) Build a grid of p
    p_grid <- seq(0, 1, length.out = 501)

    # 2) Compute the unnormalized posterior = dbinom(successes, size, p_grid)
    successes <- input$successes
    size      <- input$size
    unnorm_post <- dbinom(successes, size, p_grid)

    # 3) Normalize so it integrates to 1 over [0,1]
    dx <- mean(diff(p_grid))
    total_area <- sum(unnorm_post) * dx
    post_vals <- unnorm_post / total_area

    data.frame(p = p_grid, posterior = post_vals)
  })

  # Render the plot with two vertical lines and shaded area in between
  output$posteriorPlot <- renderPlot({
    df <- posteriorData()
    p_grid <- df$p
    post_vals <- df$posterior

    distance <- input$distance

    # Determine the left and right boundaries
    left_bound  <- max(0, 0.5 - distance)
    right_bound <- min(1, 0.5 + distance)

    # Subset for shading region
    shade_idx <- which(p_grid >= left_bound & p_grid <= right_bound)
    # We'll build a small data frame for geom_ribbon
    df_shade <- data.frame(
      p = p_grid[shade_idx],
      posterior = post_vals[shade_idx]
    )

    # Plot using ggplot2
    ggplot(df, aes(x = p, y = posterior)) +
      geom_line(color = "blue", size = 1) +
      geom_ribbon(data = df_shade,
                  aes(ymin = 0, ymax = posterior),
                  fill = "green", alpha = 0.3) +
      # Add vertical lines
      geom_vline(xintercept = left_bound, color = "red", linetype = "dashed") +
      geom_vline(xintercept = right_bound, color = "red", linetype = "dashed") +
      theme_classic(base_size = 14) +
      labs(
        x = "`prob` (probability of success)",
        y = "P(`prob` | data)"
      )
  })

  # Calculate and display the area between the two vertical lines
  output$areaText <- renderText({
    df <- posteriorData()
    p_grid <- df$p
    post_vals <- df$posterior

    distance <- input$distance
    left_bound  <- max(0, 0.5 - distance)
    right_bound <- min(1, 0.5 + distance)

    # Identify region in [left_bound, right_bound]
    shade_idx <- which(p_grid >= left_bound & p_grid <= right_bound)
    dx <- mean(diff(p_grid))
    area <- sum(post_vals[shade_idx]) * dx

    if(left_bound == right_bound){
      area <- 0
    }

    paste0(
      "Probability that true `prob` is between vertical lines: ", round(area, 4)
    )
  })
}

shinyApp(ui = ui, server = server)


