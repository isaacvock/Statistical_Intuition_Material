
# app.R
library(shiny)
library(ggplot2)
library(dplyr)

ui <- fluidPage(
  titlePanel("Poisson quantile viewer"),

  sidebarLayout(
    sidebarPanel(
      numericInput(
        inputId = "lambda",
        label = "Poisson rate (lambda):",
        value = 100,
        min = 0,
        step = 0.5
      ),
      numericInput(
        inputId = "alpha",
        label = "Alpha (FPR):",
        value = 0.125,
        min = 0,
        max = 1,
        step = 0.01
      ),
      radioButtons(
        inputId = "tail_type",
        label = "Hypothesis:",
        choices = c("Differentially Expressed" = "two", "Downregulated" = "lower", "Upregulated" = "upper"),
        selected = "two"
      )
    ),

    mainPanel(
      plotOutput("poissonPlot")
    )
  )
)

server <- function(input, output, session) {

  output$poissonPlot <- renderPlot({
    lambda <- input$lambda
    alpha  <- input$alpha
    tail_type <- input$tail_type

    # Safety checks for input
    if (lambda <= 0) lambda <- 0.001
    if (alpha <= 0) alpha <- 0.00001
    if (alpha >= 1) alpha <- 0.99999

    # We will compute quantiles depending on the tail type.
    if (tail_type == "two") {
      # Two-tailed: lines at alpha/2 and 1-alpha/2
      lower_q <- qpois(p = alpha/2, lambda)
      upper_q <- qpois(p = 1 - alpha/2, lambda)
    } else if (tail_type == "lower") {
      # Lower-tailed: line at alpha
      lower_q <- qpois(p = alpha, lambda)
      upper_q <- NA  # Not used
    } else {
      # Upper-tailed: line at 1-alpha
      lower_q <- NA  # Not used
      upper_q <- qpois(p = 1 - alpha, lambda)
    }

    # Create a reasonable sequence of x-values for the Poisson PMF
    # We'll go from 0 up to either the upper quantile + a buffer
    # or something like lambda + 4*sqrt(lambda), whichever is larger
    # For lower-tailed, we use that quantile as well.
    # For upper-tailed, we use that quantile. We want a maximum coverage for all.
    possible_qs <- c(
      if (!is.na(lower_q)) lower_q,
      if (!is.na(upper_q)) upper_q
    )

    lower_bound <- qpois(1e-6, lambda)
    upper_bound <- qpois(1 - 1e-6, lambda)
    x_vals <- lower_bound:upper_bound

    # Compute the Poisson pmf for these x-values
    pmf_vals <- dpois(x_vals, lambda)

    # Initialize the data frame
    df <- data.frame(
      x = x_vals,
      pmf = pmf_vals
    )

    # Add a 'region' column based on the tail type
    if (tail_type == "two") {
      # Region = 'inside' if x in [lower_q, upper_q], else 'outside'
      df <- df %>%
        mutate(region = ifelse(x >= lower_q & x <= upper_q, "inside", "outside"))

      # We'll have lines at both lower_q and upper_q
      vlines <- c(lower_q, upper_q)
      fill_values <- c("inside" = "darkgray", "outside" = "darkred")

    } else if (tail_type == "lower") {
      # Region = 'below' if x <= lower_q, else 'above'
      df <- df %>%
        mutate(region = ifelse(x < lower_q, "outside", "inside"))

      vlines <- lower_q
      fill_values <- c("inside" = "darkgray", "outside" = "darkred")

    } else {
      # tail_type == "upper"
      # Region = 'above' if x >= upper_q, else 'below'
      df <- df %>%
        mutate(region = ifelse(x > upper_q, "outside", "inside"))

      vlines <- upper_q
      fill_values <- c("inside" = "darkgray", "outside" = "darkred")
    }

    ggplot(df, aes(x = x, y = pmf, fill = region)) +
      geom_bar(color = NA,
               stat = "identity") +
      scale_fill_manual(values = fill_values) +
      # Add vertical lines (1 or 2 depending on tail_type)
      geom_vline(
        xintercept = vlines,
        linetype = 2,
        color = "blue"
      ) +
      labs(
        x = "# of reads",
        y = "Probability",
        title = paste0("P(data in red region | not DE) \u2264 ", alpha)
      ) +
      theme_classic() +
      theme(
        title = element_text(size = 16)
      )
  })
}

shinyApp(ui = ui, server = server)


