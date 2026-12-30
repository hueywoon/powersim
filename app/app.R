library(shiny)
library(ggplot2)

default_params <- list(
  mu_exp = 10,
  sd_exp = 5,
  n_exp = 2L,
  mu_ctrl = 10,
  sd_ctrl = 5,
  n_ctrl = 2L
)

ui <- fluidPage(
  titlePanel("Effect of effect size, variability, and sample size on statistical power"),
  sidebarLayout(
    sidebarPanel(
      h4("Experimental population"),
      numericInput("mu_exp", "Mean", value = 10, step = 1),
      numericInput("sd_exp", "SD", value = 5, min = 0.01, step = 0.5),
      numericInput("n_exp", "Sample size", value = 2, min = 2, max = 10000, step = 1),
      hr(),
      h4("Control population"),
      numericInput("mu_ctrl", "Mean", value = 10, step = 1),
      numericInput("sd_ctrl", "SD", value = 5, min = 0.01, step = 0.5),
      numericInput("n_ctrl", "Sample size", value = 2, min = 2, max = 10000, step = 1),
      hr(),
      numericInput("seed", "Seed (optional)", value = 42, min = 1, step = 1),
      actionButton("draw", "Draw sample", class = "btn-primary"),
      actionButton("reset", "Reset to default values", class = "btn-info")
    ),
    mainPanel(
      plotOutput("panels", height = "620px"),
      verbatimTextOutput("stats")
    )
  )
)

server <- function(input, output, session) {
  reset_trig <- reactiveVal(0L)
  use_defaults <- reactiveVal(FALSE)
  
  observeEvent(input$reset, {
    updateNumericInput(session, "mu_exp", value = default_params$mu_exp)
    updateNumericInput(session, "sd_exp", value = default_params$sd_exp)
    updateNumericInput(session, "n_exp", value = default_params$n_exp)
    updateNumericInput(session, "mu_ctrl", value = default_params$mu_ctrl)
    updateNumericInput(session, "sd_ctrl", value = default_params$sd_ctrl)
    updateNumericInput(session, "n_ctrl", value = default_params$n_ctrl)
    updateNumericInput(session, "seed", value = 42)
    use_defaults(TRUE)
    reset_trig(reset_trig() + 1L)
  })
  
  observeEvent(input$draw, {
    use_defaults(FALSE)
  }, ignoreInit = TRUE)
  
  params <- reactive({
    req(input$mu_exp, input$sd_exp, input$n_exp, input$mu_ctrl, input$sd_ctrl, input$n_ctrl)
    validate(
      need(input$sd_exp > 0 && input$sd_ctrl > 0, "Population SD must be greater than 0."),
      need(input$n_exp >= 2 && input$n_ctrl >= 2, "Sample sizes must be at least 2.")
    )
    list(
      mu_exp = as.numeric(input$mu_exp),
      sd_exp = as.numeric(input$sd_exp),
      n_exp = as.integer(input$n_exp),
      mu_ctrl = as.numeric(input$mu_ctrl),
      sd_ctrl = as.numeric(input$sd_ctrl),
      n_ctrl = as.integer(input$n_ctrl)
    )
  })
  
  samples <- eventReactive(
    list(input$draw, reset_trig()),
    {
      if (isTRUE(use_defaults())) {
        p <- default_params
        set.seed(42L)
      } else {
        p <- params()
        if (!is.null(input$seed) && !is.na(input$seed)) {
          set.seed(as.integer(input$seed))
        }
      }
      list(
        exp = rnorm(p$n_exp, mean = p$mu_exp, sd = p$sd_exp),
        ctrl = rnorm(p$n_ctrl, mean = p$mu_ctrl, sd = p$sd_ctrl),
        params = p
      )
    },
    ignoreNULL = FALSE
  )
  
  test_res <- reactive({
    s <- samples()
    x <- s$exp
    y <- s$ctrl
    n1 <- length(x)
    n2 <- length(y)
    
    tt <- t.test(x, y, var.equal = TRUE, alternative = "two.sided")
    
    m1 <- mean(x)
    m2 <- mean(y)
    s1 <- sd(x)
    s2 <- sd(y)
    
    sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))
    cohens_d <- (m1 - m2) / sp
    abs_diff <- abs(m1 - m2)
    
    list(
      m1 = m1, m2 = m2,
      t_stat = unname(tt$statistic),
      df = unname(tt$parameter),
      p_val = tt$p.value,
      cohens_d = cohens_d,
      abs_diff = abs_diff
    )
  })
  
  output$stats <- renderPrint({
    r <- test_res()
    p_txt <- if (r$p_val < 0.0001) "< 0.0001" else sprintf("%.4f", r$p_val)
    cat(sprintf("Experimental sample mean: %.3f | Control sample mean: %.3f\n", r$m1, r$m2))
    cat(sprintf("t(%.0f) = %.3f | p = %s\n", r$df, r$t_stat, p_txt))
    cat(sprintf("Cohen's d: %.3f | Absolute effect size (|diff|): %.3f\n", r$cohens_d, r$abs_diff))
  })
  
  output$panels <- renderPlot({
    s <- samples()
    r <- test_res()
    p <- s$params
    
    x_min <- min(p$mu_exp - 4 * p$sd_exp, p$mu_ctrl - 4 * p$sd_ctrl, min(s$exp), min(s$ctrl))
    x_max <- max(p$mu_exp + 4 * p$sd_exp, p$mu_ctrl + 4 * p$sd_ctrl, max(s$exp), max(s$ctrl))
    x_grid <- seq(x_min, x_max, length.out = 400)
    
    dens_exp <- data.frame(x = x_grid, density = dnorm(x_grid, p$mu_exp, p$sd_exp))
    dens_ctrl <- data.frame(x = x_grid, density = dnorm(x_grid, p$mu_ctrl, p$sd_ctrl))
    
    pts_exp <- data.frame(x = s$exp, y = 0)
    pts_ctrl <- data.frame(x = s$ctrl, y = 0)
    
    jitter_exp <- max(dens_exp$density) * 0.04
    jitter_ctrl <- max(dens_ctrl$density) * 0.04
    
    p_top <- ggplot() +
      geom_line(data = dens_exp, aes(x = x, y = density), linewidth = 1, colour = "#1b9e77") +
      geom_point(
        data = pts_exp,
        aes(x = x, y = y),
        position = position_jitter(height = jitter_exp, width = 0),
        alpha = 0.75,
        size = 2.2,
        colour = "#1b9e77"
      ) +
      geom_vline(xintercept = r$m1, linewidth = 1.1, colour = "#0b533b") +
      geom_vline(xintercept = p$mu_exp, linetype = "dashed", linewidth = 0.8, colour = "#0b533b") +
      coord_cartesian(xlim = c(x_min, x_max)) +
      labs(
        title = sprintf("Experimental (pop mean = %.2f, SD = %.2f, n = %d)", p$mu_exp, p$sd_exp, p$n_exp),
        x = NULL,
        y = "Density"
      ) +
      theme_minimal(base_size = 13)
    
    p_bot <- ggplot() +
      geom_line(data = dens_ctrl, aes(x = x, y = density), linewidth = 1, colour = "#d95f02") +
      geom_point(
        data = pts_ctrl,
        aes(x = x, y = y),
        position = position_jitter(height = jitter_ctrl, width = 0),
        alpha = 0.75,
        size = 2.2,
        colour = "#d95f02"
      ) +
      geom_vline(xintercept = r$m2, linewidth = 1.1, colour = "#7a3300") +
      geom_vline(xintercept = p$mu_ctrl, linetype = "dashed", linewidth = 0.8, colour = "#7a3300") +
      coord_cartesian(xlim = c(x_min, x_max)) +
      labs(
        title = sprintf("Control (pop mean = %.2f, SD = %.2f, n = %d)", p$mu_ctrl, p$sd_ctrl, p$n_ctrl),
        x = "Value",
        y = "Density"
      ) +
      theme_minimal(base_size = 13)
    
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
    print(p_top, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(p_bot, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  })
}

shinyApp(ui = ui, server = server)