# Shiny App for Utility Score and ROSE Design Sample Size Calculation
# Enhanced with Bias & Type I Error Analysis
# Version: 2.0

library(shiny) 
library(shinythemes)
library(DT)
library(shinyBS)

library(DoseOptDesign)

# The design, bias and simulation functions are those of the DoseOptDesign
# package, so the app gives the same results as the package and the paper.


# ============================================================================
# SHINY UI + SERVER (v2.4)
# Updated: 15-Feb-2026
#
# KEY FIXES from v2.3:
#   1. Binary table restructured: split into Bias table + T1E table.
#      Observed appears ONCE per test; utility-based and max-bound predictions
#      shown alongside so the hierarchy is visible.
#   2. TTE tables: same restructuring — observed is the ground truth reference,
#      plugin/surrogate/upper are predictions that should bracket it.
#   3. Formulas tab: one-arm exponential updated to show log-scale as the
#      CURRENT implementation (not "planned"). Hazard-scale section removed.
# ============================================================================

ui <- fluidPage(
  theme = shinytheme("cerulean"),
  titlePanel("Dose Optimization: Design, Bias, and Type I Error Analysis (v2.4)"),
  
  tabsetPanel(
    
    # ================================================================
    # 1. General Utility Score Design (unchanged)
    # ================================================================
    tabPanel("General Utility Score Design",
             sidebarLayout(
               sidebarPanel(
                 selectInput("mode", "Specification Mode:", 
                             choices = c("Margin-based (Mode 1)" = "margin-based",
                                         "Partial Direct (Mode 2)" = "partial-direct",
                                         "Full Direct (Mode 3)" = "full-direct")),
                 conditionalPanel(
                   condition = "input.mode == 'margin-based' || input.mode == 'partial-direct'",
                   numericInput("pL", "Base Response Rate (pL):", value = 0.3, min = 0, max = 1, step = 0.01),
                   numericInput("qL", "Base No-AE Rate (qL):", value = 0.9, min = 0, max = 1, step = 0.01)
                 ),
                 conditionalPanel(
                   condition = "input.mode == 'margin-based'",
                   numericInput("delta", "Efficacy Margin (delta):", value = 0.1, min = 0, step = 0.01),
                   numericInput("d", "Safety Margin (d):", value = 0.2, min = 0, step = 0.01),
                   numericInput("eta", "Interaction (eta):", value = 0, step = 0.05),
                   helpText("Utility that having both good results adds beyond the sum of",
                            "the pure gains; 0 under additive independence. The scores are",
                            "u = (1, (1 - eta)/(1 + r), r(1 - eta)/(1 + r), 0) with r = delta/d,",
                            "and eta must lie in [-min(r, 1/r), 1].")
                 ),
                 conditionalPanel(
                   condition = "input.mode == 'partial-direct'",
                   h5("Scenario L - High Dose:"),
                   numericInput("pH_L", "Response Rate (pH_L):", value = 0.3, min = 0, max = 1, step = 0.01),
                   numericInput("qH_L", "No-AE Rate (qH_L):", value = 0.7, min = 0, max = 1, step = 0.01),
                   h5("Scenario H - Low Dose:"),
                   numericInput("pL_H", "Response Rate (pL_H):", value = 0.2, min = 0, max = 1, step = 0.01),
                   numericInput("qL_H", "No-AE Rate (qL_H):", value = 0.9, min = 0, max = 1, step = 0.01)
                 ),
                 conditionalPanel(
                   condition = "input.mode == 'full-direct'",
                   h5("Scenario L:"),
                   numericInput("pL_L", "Low Dose Response (pL_L):", value = 0.3, min = 0, max = 1, step = 0.01),
                   numericInput("qL_L", "Low Dose No-AE (qL_L):", value = 0.9, min = 0, max = 1, step = 0.01),
                   numericInput("pH_L", "High Dose Response (pH_L):", value = 0.3, min = 0, max = 1, step = 0.01),
                   numericInput("qH_L", "High Dose No-AE (qH_L):", value = 0.7, min = 0, max = 1, step = 0.01),
                   h5("Scenario H:"),
                   numericInput("pL_H", "Low Dose Response (pL_H):", value = 0.2, min = 0, max = 1, step = 0.01),
                   numericInput("qL_H", "Low Dose No-AE (qL_H):", value = 0.9, min = 0, max = 1, step = 0.01),
                   numericInput("pH_H", "High Dose Response (pH_H):", value = 0.3, min = 0, max = 1, step = 0.01),
                   numericInput("qH_H", "High Dose No-AE (qH_H):", value = 0.9, min = 0, max = 1, step = 0.01)
                 ),
                 numericInput("phi", "Correlation Coefficient (phi):", value = 0, min = -1, max = 1, step = 0.01),
                 numericInput("alpha_L", "Target PCS under Scenario L:", value = 0.8, min = 0, max = 1, step = 0.01),
                 numericInput("alpha_H", "Target PCS under Scenario H:", value = 0.8, min = 0, max = 1, step = 0.01),
                 conditionalPanel(
                   condition = "input.mode != 'margin-based'",
                   textInput("u", "Utility Scores (comma-separated):", value = "1,0.667,0.333,0")
                 ),
                 selectInput("method", "Calculation Method:", 
                             choices = c("Approximate" = "approx", "Exact" = "exact")),
                 conditionalPanel(
                   condition = "input.method == 'exact'",
                   numericInput("max_n", "Max Sample Size to Search:", value = 500),
                   numericInput("buffer", "Search Buffer:", value = 10),
                   numericInput("den", "Denominator for Integer Scaling:", value = 10)
                 ),
                 actionButton("compute_util", "Compute Sample Size", class = "btn-primary")
               ),
               mainPanel(
                 verbatimTextOutput("util_result")
               )
             )
    ),
    
    # ================================================================
    # 2. ROSE Design (unchanged)
    # ================================================================
    tabPanel("ROSE Design",
             sidebarLayout(
               sidebarPanel(
                 numericInput("pL_rose", "Base Response Rate (pL):", value = 0.3, min = 0, max = 1, step = 0.01),
                 numericInput("delta_rose", "Efficacy Margin (delta):", value = 0.1, min = 0, step = 0.01),
                 numericInput("alpha_L_rose", "Target PCS under Scenario L:", value = 0.8, min = 0, max = 1, step = 0.01),
                 numericInput("alpha_H_rose", "Target PCS under Scenario H:", value = 0.8, min = 0, max = 1, step = 0.01),
                 selectInput("method_rose", "Calculation Method:", 
                             choices = c("Approximate" = "approx", "Exact" = "exact")),
                 conditionalPanel(
                   condition = "input.method_rose == 'exact'",
                   numericInput("max_n_rose", "Max Sample Size to Search:", value = 500),
                   numericInput("buffer_rose", "Search Buffer:", value = 10)
                 ),
                 actionButton("compute_rose", "Compute Sample Size", class = "btn-primary")
               ),
               mainPanel(
                 verbatimTextOutput("rose_result")
               )
             )
    ),
    
    # ================================================================
    # 3. Simulation Analysis — RESTRUCTURED TABLES
    # ================================================================
    tabPanel("Simulation Analysis",
             sidebarLayout(
               sidebarPanel(
                 width = 4,
                 h4("Endpoint Selection"),
                 checkboxInput("perform_tte_sim", "Include Time-to-Event (TTE) Endpoint Analysis", value = TRUE),
                 conditionalPanel(
                   condition = "input.perform_tte_sim == true",
                   h5("TTE Parameters"),
                   numericInput("tte_rate_sim", "True TTE Event Rate (lambda):", 0.1, min = 0, step = 0.01),
                   numericInput("corr_eff_tte_sim", "Corr(Efficacy, TTE) [latent Gaussian]:", 0.3, min = -1, max = 1, step = 0.1),
                   numericInput("landmark_time_sim", "Landmark Time (tau):", 24, min = 1),
                   numericInput("alpha_tte_sim", "TTE Significance Level (alpha_tte):", 0.025),
                   h5("Censoring Settings"),
                   numericInput("entry_time_max_sim", "Max Entry Time:", 52),
                   numericInput("admin_censor_time_sim", "Admin Censor Time:", 76),
                   numericInput("dropout_rate_sim", "Annual Dropout Rate:", 0.05, min = 0, max = 1)
                 ),
                 hr(),
                 h4("Simulation Parameters"),
                 numericInput("p_sim", "Null Response Rate (p):", 0.4, min = 0, max = 1, step = 0.01),
                 numericInput("q_sim", "Null No-AE Rate (q):", 0.8, min = 0, max = 1, step = 0.01),
                 numericInput("phi_sim", "Correlation (phi):", 0.3, min = -1, max = 1, step = 0.1),
                 textInput("u_sim", "Utility Scores (comma-separated):", "1, 0.8, 0.2, 0"),
                 numericInput("n1_sim", "Stage 1 Size (n1):", 50, min = 1),
                 numericInput("n2_sim", "Stage 2 Size (n2):", 100, min = 0),
                 numericInput("lambda_u_sim", "Selection Threshold (lambda_u):", 0),
                 numericInput("alpha_sim", "Significance Level (alpha):", 0.025, min = 0.001, max = 0.1),
                 sliderInput("nSim", "Number of Simulations:", min = 100, max = 50000, value = 1000, step = 100),
                 numericInput("seed", "Random Seed:", 123),
                 actionButton("run_simulation", "Run Simulation", class = "btn-primary btn-lg", icon = icon("play"))
               ),
               mainPanel(width = 8,
                         tabsetPanel(id = "results_tabs",
                                     tabPanel("Binary Endpoint Results",
                                              h4("Response Rate Bias"),
                                              DTOutput("binary_bias_table"),
                                              hr(),
                                              h4("Type I Error: Binary Tests"),
                                              DTOutput("binary_type1_table"),
                                              downloadButton("download_binary", "Download Binary Results"),
                                              plotOutput("bias_comparison_plot_sim", height = "400px"),
                                              plotOutput("binary_type1_plot_sim", height = "400px")
                                     ),
                                     tabPanel("TTE Endpoint Results",
                                              h4("Landmark Survival Bias"),
                                              DTOutput("tte_bias_table"),
                                              hr(),
                                              h4("Type I Error: All TTE Tests"),
                                              DTOutput("tte_type1_table"),
                                              hr(),
                                              h4("Correlation Diagnostics"),
                                              DTOutput("tte_corr_table"),
                                              downloadButton("download_tte_full", "Download Full TTE Results"),
                                              plotOutput("tte_bias_plot_sim", height = "400px"),
                                              plotOutput("tte_type1_plot_sim", height = "400px")
                                     )
                         )
               )
             )
    ),
    
    # ================================================================
    # 4. Formulas & Methods — UPDATED for log-scale one-arm test
    # ================================================================
    tabPanel("Formulas & Methods",
             withMathJax(),
             fluidPage(
               h3("Key Formulas from the Manuscript"),
               
               # --- Sample Size ---
               h4("1. Sample Size (Approximate Method)"),
               wellPanel(
                 p("$$n = \\left[ \\frac{z_{\\alpha_L}\\sqrt{v_{SL}} - z_{1-\\alpha_H}\\sqrt{v_{SH}}}
                     {\\Delta\\mu_{SH} - \\Delta\\mu_{SL}} \\right]^2$$"),
                 p("Under margin-based specification with trade-off ratio \\(r = \\delta/d\\) and interaction \\(\\eta\\):"),
                 p("$$u = \\left(1,\\ \\frac{1-\\eta}{1+r},\\ \\frac{r(1-\\eta)}{1+r},\\ 0\\right), \\qquad
                     \\Delta\\mu_{SH} - \\Delta\\mu_{SL} = \\frac{2\\delta(1-\\eta)}{1+r}$$")
               ),
               
               # --- Binary Bias ---
               h4("2. Selection-Induced Bias (Utility-based)"),
               wellPanel(
                 p("$$\\text{Bias}(\\hat{p}_{\\text{sel}}) = 
                     \\frac{\\text{Cov}(X, U)}{\\sigma_U \\sqrt{n_1}} \\cdot 
                     \\frac{1}{\\sqrt{\\pi}} \\exp\\!\\left(-\\frac{\\lambda_u^2 n_1}{4\\sigma_U^2}\\right)$$"),
                 p("where \\(\\text{Cov}(X,U) = \\sum_{k=1}^4 x_k u_k \\pi_k - p\\mu\\) and \\(\\sigma_U^2 = \\text{Var}(U)\\)."),
                 p(em("Derived via truncated bivariate normal lemma (Rosenbaum, 1961): for \\(D = Z_H - Z_L \\sim N(0,2)\\),")),
                 p("$$E[Z_H \\cdot \\mathbf{1}\\{D > k\\}] + E[Z_L \\cdot \\mathbf{1}\\{D \\le k\\}] 
                     = \\frac{1}{\\sqrt{\\pi}} e^{-k^2/4}$$")
               ),
               
               # --- Max Bias ---
               h4("3. Upper Bound Bias (Response-only, Bauer et al. 2010)"),
               wellPanel(
                 p("$$\\text{Bias}_{\\max} = \\frac{\\sqrt{p(1-p)}}{\\sqrt{n_1\\pi}}$$"),
                 p("Attained when \\(U = X\\) (i.e., \\(\\text{Corr}(X,U)=1\\), selection based on efficacy alone).")
               ),
               
               # --- Binary Type I Error ---
               h4("4. Type I Error (Binary Endpoints)"),
               wellPanel(
                 h5("Z-test:"),
                 p("$$\\text{Type I Error}_Z = 1 - \\Phi\\!\\left(z_{1-\\alpha} - 
                     \\frac{\\text{Bias}_{\\text{comb}}}{\\text{SE}_0}\\right), 
                     \\quad \\text{SE}_0 = \\sqrt{\\frac{p_0(1-p_0)}{n_1+n_2}}$$"),
                 h5("Binomial test:"),
                 p("$$\\text{Type I Error}_{\\text{Bin}} = P(X > k_c \\mid p = p_0 + \\text{Bias}_{\\text{comb}})$$"),
                 p("where \\(\\text{Bias}_{\\text{comb}} = \\frac{n_1}{n_1+n_2} \\cdot \\text{Bias}_{\\text{Stage 1}}\\) (dilution).")
               ),
               
               hr(),
               h3("Time-to-Event Bias Propagation"),
               
               # --- Landmark Survival Bias ---
               h4("5. Landmark Survival Bias"),
               wellPanel(
                 h5("Plugin (direct Cov estimation):"),
                 p("$$\\text{Bias}(\\hat{S}(\\tau)) = 
                     \\frac{n_1}{n}\\cdot\\frac{\\widehat{\\text{Cov}}(S_i(\\tau), U)}{\\hat\\sigma_U\\sqrt{n_1}} \\cdot 
                     \\frac{1}{\\sqrt{\\pi}}\\exp\\!\\left(-\\frac{\\lambda_u^2 n_1}{4\\hat\\sigma_U^2}\\right)$$"),
                 h5("Surrogate-adjusted:"),
                 p("$$\\text{Bias}(\\hat{S}(\\tau)) \\approx 
                     \\hat\\rho_{X,S(\\tau)} \\cdot \\frac{\\hat\\sigma_{S(\\tau)}}{\\hat\\sigma_X} \\cdot 
                     \\text{Bias}_{\\max}(\\hat{p})$$"),
                 p("Captures bias transmitted ", em("through"), " the response endpoint \\(X\\). 
                    Uses the response upper bound as anchor."),
                 h5("Upper bound (\\(\\rho_{X,S(\\tau)}=1\\)):"),
                 p("$$\\text{Bias}_{\\max}(\\hat{S}(\\tau)) = 
                     \\frac{\\hat\\sigma_{S(\\tau)}}{\\hat\\sigma_X} \\cdot \\text{Bias}_{\\max}(\\hat{p})$$"),
                 h5("Landmark Z-test Type I Error:"),
                 p("$$\\text{Type I Error}_{\\text{Lm}} = 1 - \\Phi\\!\\left(z_{1-\\alpha} - 
                     \\frac{\\text{Bias}(\\hat{S}(\\tau))_{\\text{comb}}}{\\text{SE}_0}\\right), \\quad 
                     \\text{SE}_0 = \\sqrt{\\frac{S_0(1-S_0)}{n}}$$")
               ),
               
               # --- One-Arm Exponential (LOG-SCALE — current implementation) ---
               h4("6. One-Arm Exponential Test (Log-Scale)"),
               wellPanel(
                 h5("Test statistic (variance-stabilized):"),
                 p("$$Z_{\\log} = \\left(\\log\\hat\\lambda - \\log\\lambda_0\\right)\\cdot\\sqrt{D}$$"),
                 p("where \\(\\hat\\lambda = D / \\sum T_i\\), \\(D\\) = observed events, 
                    and \\(\\text{SE}(\\log\\hat\\lambda) = 1/\\sqrt{D}\\)."),
                 p("Reject \\(H_0\\!: \\lambda \\ge \\lambda_0\\) when \\(Z_{\\log} \\le -z_{1-\\alpha}\\) 
                    (treatment has lower hazard)."),
                 p(em("Advantage over hazard-scale formulation: SE is independent of \\(\\hat\\lambda\\),
                       eliminating numerator-denominator correlation and Jensen's inequality bias.")),
                 h5("Bias on log-hazard scale (delta method):"),
                 p("$$\\text{Bias}(\\log\\hat\\lambda) 
                     \\approx \\frac{\\text{Bias}(\\hat\\lambda)}{\\lambda_0} 
                     = -\\text{Bias}(\\bar{T})\\cdot\\lambda_0$$"),
                 p("where \\(\\text{Bias}(\\bar{T})\\) is the mean TTE bias from Section 5 via \\(\\text{Cov}(T, U)\\)."),
                 h5("Plugin Type I Error:"),
                 p("$$\\text{Type I Error}_{\\text{Exp}} = \\Phi\\!\\left(-z_{1-\\alpha} 
                     - \\text{Bias}(\\log\\hat\\lambda) \\cdot \\sqrt{E[D]}\\right)$$"),
                 h5("Expected events with staggered entry (Unif\\((0, E_{\\max})\\)):"),
                 p("$$E[D] = n\\left(1 - \\frac{e^{-\\lambda A}(e^{\\lambda E_{\\max}}-1)}{\\lambda E_{\\max}}\\right)$$"),
                 p("where \\(A\\) = admin censor time, \\(E_{\\max}\\) = max entry time.")
               ),
               
               # --- Two-Arm Cox ---
               h4("7. Two-Arm Cox / Log-Rank Test"),
               wellPanel(
                 h5("Four-step delta method chain:"),
                 p("$$\\text{Bias}(\\bar{T}) \\xrightarrow{\\times(-\\lambda_0^2)} 
                     \\text{Bias}(\\hat\\lambda) \\xrightarrow{\\div\\lambda_0}
                     \\text{Bias}(\\log\\text{HR}) \\xrightarrow{\\times\\sqrt{D_{\\text{tot}}/4}}
                     \\text{Bias}(Z_{\\text{cox}})$$"),
                 h5("Type I Error:"),
                 p("$$\\text{Type I Error}_{\\text{Cox}} = 
                     \\Phi\\!\\left(-z_{1-\\alpha} - \\text{Bias}(Z_{\\text{cox}})\\right)$$"),
                 p("Since \\(\\text{Bias}(Z_{\\text{cox}}) < 0\\) (treatment appears better), 
                    the argument exceeds \\(-z_{1-\\alpha}\\), confirming inflation."),
                 h5("Why the event-count approach fails:"),
                 p("Error 1: Landmark-to-event conversion depends on the full censoring distribution, 
                    not just \\(S_0(\\tau)\\)."),
                 p("Error 2: In a two-arm test, perturbing \\(D_{\\text{trt}}\\) by \\(\\Delta\\) shifts 
                    \\(O_{\\text{trt}} - E_{\\text{trt}}\\) by only \\(\\Delta/2\\), not \\(\\Delta\\).")
               ),
               
               # --- Inflation Hierarchy ---
               h4("8. Type I Error Inflation Hierarchy"),
               wellPanel(
                 p("Binary Z-test (\\(\\sim 1.9\\times\\alpha\\)) > 
                    Landmark Z-test (\\(\\sim 1.2\\times\\)) > 
                    One-arm exponential (\\(\\sim 1.1\\text{--}1.3\\times\\)) > 
                    Two-arm Cox (\\(\\sim 1.1\\times\\))"),
                 p("Follows from: \\(|\\text{Corr}(X,U)| > |\\text{Corr}(S(\\tau),U)| > |\\text{Corr}(T,U)|\\) 
                    under imperfect surrogacy.")
               ),
               
               # --- Copula Note ---
               h4("9. Copula Correlation Attenuation"),
               wellPanel(
                 p("The Gaussian copula parameter \\(\\rho\\) is the ", em("latent"), " correlation. 
                    The observed point-biserial between Bernoulli(\\(p\\)) and Exp(\\(\\lambda\\)) 
                    is always attenuated:"),
                 p("$$r_{\\text{obs}} < \\rho \\quad \\text{(typically 70--80\\% of } \\rho \\text{)}$$"),
                 p("Sources: discretization of \\(Z_1\\) into binary; nonlinear quantile transform 
                    \\(T = -\\log(1-\\Phi(Z_2))/\\lambda\\) (Genest & Neslehova 2007; Demirtas & Hedeker 2011).")
               ),
               
               hr(),
               p(em("Formulas from manuscript Sections 2.5--2.7 and Appendices B--D. 
                     Key references: Bauer et al. (2010), Rosenbaum (1961), Prentice (1989)."))
             )
    )
  )
)


# ============================================================================
# SERVER
# ============================================================================

server <- function(input, output, session) {
  
  rv <- reactiveValues(simulation = NULL)
  
  # ──────────────────────────────────────────────────────────────
  # Helper: safe column accessor
  # ──────────────────────────────────────────────────────────────
  safe_get <- function(s, name) {
    if (name %in% names(s)) as.numeric(s[[name]]) else NA_real_
  }
  
  # ──────────────────────────────────────────────────────────────
  # Utility Score Design (unchanged)
  # ──────────────────────────────────────────────────────────────
  observeEvent(input$compute_util, {
    tryCatch({
      u_vec <- if (input$mode != "margin-based" && nchar(input$u) > 0) {
        as.numeric(unlist(strsplit(input$u, ",")))
      } else NULL
      
      params <- list(
        pL = if (input$mode %in% c("margin-based", "partial-direct")) input$pL else NULL,
        qL = if (input$mode %in% c("margin-based", "partial-direct")) input$qL else NULL,
        delta = if (input$mode == "margin-based") input$delta else NULL,
        d = if (input$mode == "margin-based") input$d else NULL,
        pL_L = if (input$mode == "full-direct") input$pL_L else NULL,
        qL_L = if (input$mode == "full-direct") input$qL_L else NULL,
        pH_L = if (input$mode == "full-direct") input$pH_L else if (input$mode == "partial-direct") input$pH_L else NULL,
        qH_L = if (input$mode == "full-direct") input$qH_L else if (input$mode == "partial-direct") input$qH_L else NULL,
        pL_H = if (input$mode == "full-direct") input$pL_H else if (input$mode == "partial-direct") input$pL_H else NULL,
        qL_H = if (input$mode == "full-direct") input$qL_H else if (input$mode == "partial-direct") input$qL_H else NULL,
        pH_H = if (input$mode == "full-direct") input$pH_H else NULL,
        qH_H = if (input$mode == "full-direct") input$qH_H else NULL,
        phi = input$phi,
        alpha_L = input$alpha_L, alpha_H = input$alpha_H,
        u = u_vec,
        eta = if (input$mode == "margin-based") input$eta else 0
      )
      
      if (input$method == "approx") {
        res <- do.call(calc_sample_size_utility_approx, params)
      } else {
        params$max_n <- input$max_n
        params$buffer <- input$buffer
        params$den <- input$den
        res <- do.call(calc_sample_size_utility_exact, params)
      }
      
      output$util_result <- renderPrint({ print(res) })
      
    }, error = function(e) {
      output$util_result <- renderPrint({ cat("Error: ", e$message) })
      showNotification(paste("Error:", e$message), type = "error")
    })
  })
  
  # ──────────────────────────────────────────────────────────────
  # ROSE Design (unchanged)
  # ──────────────────────────────────────────────────────────────
  observeEvent(input$compute_rose, {
    tryCatch({
      if (input$method_rose == "approx") {
        res <- calc_sample_size_rose_approx(
          pL = input$pL_rose, delta = input$delta_rose,
          alpha_L = input$alpha_L_rose, alpha_H = input$alpha_H_rose
        )
      } else {
        res <- calc_sample_size_rose_exact(
          pL = input$pL_rose, delta = input$delta_rose,
          alpha_L = input$alpha_L_rose, alpha_H = input$alpha_H_rose,
          max_n = input$max_n_rose, buffer = input$buffer_rose, verbose = FALSE
        )
      }
      output$rose_result <- renderPrint({ print(res) })
    }, error = function(e) {
      output$rose_result <- renderPrint({ cat("Error: ", e$message) })
      showNotification(paste("ROSE Error:", e$message), type = "error")
    })
  })
  
  # ──────────────────────────────────────────────────────────────
  # Simulation Analysis – Main observer
  # ──────────────────────────────────────────────────────────────
  observeEvent(input$run_simulation, {
    withProgress(message = 'Running Simulation...', value = 0, {
      incProgress(0.1, detail = "Gathering parameters...")
      
      p <- input$p_sim; q <- input$q_sim; phi <- input$phi_sim
      u <- tryCatch(as.numeric(unlist(strsplit(input$u_sim, ","))),
                    error = function(e) stop("Invalid utility scores"))
      if (length(u) != 4) stop("Utility must have 4 values")
      
      n1 <- input$n1_sim; n2 <- input$n2_sim
      lambda_u <- input$lambda_u_sim; alpha <- input$alpha_sim
      nSim <- input$nSim; seed <- input$seed
      perform_tte <- input$perform_tte_sim
      
      incProgress(0.1, detail = "Calculating analytical benchmarks...")
      analytical_bias_comp <- calc_analytical_bias(p, q, phi, u, n1, n2, lambda_u)
      analytical_t1e_util <- calc_analytical_type1_error(p, analytical_bias_comp$bias_utility_combined, n1 + n2, alpha)
      analytical_t1e_resp <- calc_analytical_type1_error(p, analytical_bias_comp$bias_response_combined, n1 + n2, alpha)
      
      incProgress(0.3, detail = "Simulating trial stages...")
      sim_results <- compare_bias_methods_fast_enhanced_v2(
        pL = p, pH = p, qL = q, qH = q, phi = phi,
        N1 = n1, N2 = n2, lambda_u = lambda_u, u = u,
        nSim = nSim, ranseed = seed, Alpha = alpha,
        perform_tte_analysis = perform_tte,
        tte_rate = input$tte_rate_sim,
        corr_efficacy_tte = input$corr_eff_tte_sim,
        landmark_time = input$landmark_time_sim,
        entry_time_max = input$entry_time_max_sim,
        admin_censor_time = input$admin_censor_time_sim,
        dropout_rate = input$dropout_rate_sim,
        tte_rate_historical = input$tte_rate_sim,
        Alpha_tte = input$alpha_tte_sim,
        return_raw = FALSE,
        two_arm_survival_flag = TRUE,
        use_internal_parallel = TRUE
      )
      
      incProgress(0.9, detail = "Finalizing results...")
      
      rv$simulation <- list(
        sim = sim_results$Summary_Results,
        analytical = list(
          bias_utility = analytical_bias_comp$bias_utility_combined,
          bias_response = analytical_bias_comp$bias_response_combined,
          bias_U_score = analytical_bias_comp$bias_U_score_combined,
          t1e_z_utility = analytical_t1e_util$type1_z,
          t1e_z_response = analytical_t1e_resp$type1_z,
          t1e_bin_utility = analytical_t1e_util$type1_bin,
          t1e_bin_response = analytical_t1e_resp$type1_bin
        ),
        was_tte_run = perform_tte
      )
      
      cat("Simulation completed.\n")
    })
  })
  
  # Show/hide TTE tab
  observe({
    if (!is.null(rv$simulation) && rv$simulation$was_tte_run) {
      showTab("results_tabs", "TTE Endpoint Results")
    } else {
      hideTab("results_tabs", "TTE Endpoint Results")
    }
  })
  
  # ================================================================
  # BINARY ENDPOINT — Bias Table (long format, Observed appears ONCE)
  # ================================================================
  output$binary_bias_table <- renderDT({
    req(rv$simulation)
    res <- rv$simulation; s <- res$sim
    
    df <- data.frame(
      Method = c(
        "Observed (simulation mean)",
        "Analytical (utility-based, Cov(X,U))",
        "Analytical (max bound, response-only)",
        "Plugin mean (utility-based, Cov(X,U))",
        "Plugin mean (max bound, response-only)",
        "Utility score bias (observed, for U itself)",
        "Utility score bias (analytical, for U itself)",
        "Utility score bias (plugin, for U itself)"
      ),
      Bias = c(
        safe_get(s, "mean_bias_observed_selected_combined"),
        res$analytical$bias_utility,
        res$analytical$bias_response,
        safe_get(s, "mean_bias_utility_plugin_selected_combined"),
        safe_get(s, "mean_bias_response_plugin_selected_combined"),
        safe_get(s, "mean_bias_utility_score_observed_combined"),
        res$analytical$bias_U_score,
        safe_get(s, "mean_bias_utility_score_plugin_combined")
      )
    )
    
    datatable(df, rownames = FALSE, options = list(dom = 't', pageLength = 10),
              caption = "Response Rate Bias & Utility Score Bias: Observed is the ground truth; utility-based and max-bound are predictions.") %>%
      formatRound(columns = 2, digits = 6)
  })
  
  # ================================================================
  # BINARY ENDPOINT — Type I Error Table (Observed appears ONCE per test)
  # ================================================================
  output$binary_type1_table <- renderDT({
    req(rv$simulation)
    res <- rv$simulation; s <- res$sim
    alpha_val <- input$alpha_sim
    nSim <- input$nSim
    
    # Helper: MC SE for observed (Bernoulli) = sqrt(p*(1-p)/n)
    mc_se_bern <- function(p, n) sqrt(pmax(p * (1 - p), 0) / n)
    # Helper: MC SE for plugin mean = sd / sqrt(n)
    mc_se_mean <- function(sd_key) safe_get(s, sd_key) / sqrt(nSim)
    
    t1e_vals <- c(
      # Z-test
      safe_get(s, "mean_reject_H0_z"),
      res$analytical$t1e_z_utility,
      res$analytical$t1e_z_response,
      safe_get(s, "mean_type1_z_utility_plugin"),
      safe_get(s, "mean_type1_z_response_plugin"),
      # Binomial
      safe_get(s, "mean_reject_H0_bin"),
      res$analytical$t1e_bin_utility,
      res$analytical$t1e_bin_response,
      safe_get(s, "mean_type1_bin_utility_plugin"),
      safe_get(s, "mean_type1_bin_response_plugin")
    )
    
    # MC SE: Bernoulli for observed, 0 for analytical (exact), sd/sqrt(n) for plugin
    mc_se_vals <- c(
      mc_se_bern(t1e_vals[1], nSim),
      NA,  # analytical (exact formula, no MC error)
      NA,
      mc_se_mean("sd_type1_z_utility_plugin"),
      mc_se_mean("sd_type1_z_response_plugin"),
      mc_se_bern(t1e_vals[6], nSim),
      NA,
      NA,
      mc_se_mean("sd_type1_bin_utility_plugin"),
      mc_se_mean("sd_type1_bin_response_plugin")
    )
    
    df <- data.frame(
      Test = c(
        rep("Z-test", 5),
        rep("Binomial", 5)
      ),
      Method = rep(c(
        "Observed (simulation)",
        "Analytical (utility-based)",
        "Analytical (max bound)",
        "Plugin mean (utility-based)",
        "Plugin mean (max bound)"
      ), 2),
      Type_I_Error = t1e_vals,
      MC_SE = mc_se_vals
    )
    
    df$Inflation <- round(df$Type_I_Error / alpha_val, 3)
    
    # Caption with conditional MC warning
    cap <- paste0(
      "Binary Type I Error (nominal alpha = ", alpha_val, "). ",
      "Expected ordering per test: Utility-based <= Observed <= Max bound."
    )
    if (nSim < 10000) {
      cap <- paste0(
        cap,
        " WARNING: nSim = ", nSim, " is low; MC SE (~",
        round(mc_se_bern(0.025, nSim), 4),
        " at alpha) may obscure the true ordering. ",
        "Consider nSim >= 10,000 for reliable comparisons."
      )
    }
    
    datatable(df, rownames = FALSE, options = list(dom = 't', pageLength = 12),
              caption = cap) %>%
      formatRound(columns = c("Type_I_Error", "MC_SE"), digits = 5) %>%
      formatRound(columns = "Inflation", digits = 3)
  })
  
  # ================================================================
  # BINARY — Download
  # ================================================================
  output$download_binary <- downloadHandler(
    filename = "binary_results.csv",
    content = function(file) {
      res <- rv$simulation; s <- res$sim
      alpha_val <- input$alpha_sim
      nSim <- input$nSim
      mc_se_bern <- function(p, n) sqrt(pmax(p * (1 - p), 0) / n)
      mc_se_mean <- function(sd_key) safe_get(s, sd_key) / sqrt(nSim)
      
      df <- data.frame(
        Test = c(rep("Bias", 5), rep("T1E Z-test", 5), rep("T1E Binomial", 5)),
        Method = rep(c("Observed", "Analytical (utility)", "Analytical (max)",
                       "Plugin (utility)", "Plugin (max)"), 3),
        Value = c(
          safe_get(s, "mean_bias_observed_selected_combined"),
          res$analytical$bias_utility, res$analytical$bias_response,
          safe_get(s, "mean_bias_utility_plugin_selected_combined"),
          safe_get(s, "mean_bias_response_plugin_selected_combined"),
          safe_get(s, "mean_reject_H0_z"),
          res$analytical$t1e_z_utility, res$analytical$t1e_z_response,
          safe_get(s, "mean_type1_z_utility_plugin"),
          safe_get(s, "mean_type1_z_response_plugin"),
          safe_get(s, "mean_reject_H0_bin"),
          res$analytical$t1e_bin_utility, res$analytical$t1e_bin_response,
          safe_get(s, "mean_type1_bin_utility_plugin"),
          safe_get(s, "mean_type1_bin_response_plugin")
        ),
        MC_SE = c(
          # Bias
          mc_se_mean("sd_bias_observed_selected_combined"),
          NA, NA,  # analytical (exact)
          mc_se_mean("sd_bias_utility_plugin_selected_combined"),
          mc_se_mean("sd_bias_response_plugin_selected_combined"),
          # T1E Z-test
          mc_se_bern(safe_get(s, "mean_reject_H0_z"), nSim),
          NA, NA,
          mc_se_mean("sd_type1_z_utility_plugin"),
          mc_se_mean("sd_type1_z_response_plugin"),
          # T1E Binomial
          mc_se_bern(safe_get(s, "mean_reject_H0_bin"), nSim),
          NA, NA,
          mc_se_mean("sd_type1_bin_utility_plugin"),
          mc_se_mean("sd_type1_bin_response_plugin")
        )
      )
      write.csv(df, file, row.names = FALSE, na = "")
    }
  )
  
  # ================================================================
  # BINARY — Bias bar plot
  # ================================================================
  output$bias_comparison_plot_sim <- renderPlot({
    req(rv$simulation)
    res <- rv$simulation; s <- res$sim
    
    vals <- c(
      safe_get(s, "mean_bias_observed_selected_combined"),
      res$analytical$bias_utility,
      res$analytical$bias_response,
      safe_get(s, "mean_bias_utility_plugin_selected_combined"),
      safe_get(s, "mean_bias_response_plugin_selected_combined")
    )
    nms <- c("Observed", "Anal.\n(utility)", "Anal.\n(max)", "Plugin\n(utility)", "Plugin\n(max)")
    cols <- c("#2ca02c", "#1f77b4", "#ff7f0e", "#1f77b4", "#ff7f0e")
    border_cols <- c("black", NA, NA, NA, NA)
    
    bp <- barplot(vals, names.arg = nms,
                  main = "Response Rate Bias Comparison",
                  ylab = "Bias", col = cols, border = border_cols)
    abline(h = 0, lty = 2, col = "gray40")
    
    # Mark observed with a heavier border
    rect(bp[1] - 0.5, 0, bp[1] + 0.5, vals[1], border = "black", lwd = 2)
  })
  
  # ================================================================
  # BINARY — Type I Error bar plot
  # ================================================================
  output$binary_type1_plot_sim <- renderPlot({
    req(rv$simulation)
    res <- rv$simulation; s <- res$sim
    alpha_val <- input$alpha_sim
    
    # Z-test values
    z_vals <- c(
      safe_get(s, "mean_reject_H0_z"),
      res$analytical$t1e_z_utility,
      res$analytical$t1e_z_response,
      safe_get(s, "mean_type1_z_utility_plugin"),
      safe_get(s, "mean_type1_z_response_plugin")
    )
    # Binomial values
    bin_vals <- c(
      safe_get(s, "mean_reject_H0_bin"),
      res$analytical$t1e_bin_utility,
      res$analytical$t1e_bin_response,
      safe_get(s, "mean_type1_bin_utility_plugin"),
      safe_get(s, "mean_type1_bin_response_plugin")
    )
    
    plot_mat <- rbind(`Z-test` = z_vals, Binomial = bin_vals)
    colnames(plot_mat) <- c("Observed", "Anal.(util)", "Anal.(max)", "Plugin(util)", "Plugin(max)")
    
    barplot(plot_mat, beside = TRUE,
            main = "Binary Type I Error by Method",
            ylab = "Type I Error Rate",
            col = c("#1f77b4", "#ff7f0e"),
            legend.text = TRUE,
            args.legend = list(x = "topleft", bty = "n"))
    abline(h = alpha_val, lty = 2, col = "red", lwd = 2)
    text(0.5, alpha_val + 0.003, paste0("Nominal alpha = ", alpha_val),
         adj = 0, col = "red", cex = 0.9)
  })
  
  # ================================================================
  # TTE — Landmark Bias Table
  # ================================================================
  output$tte_bias_table <- renderDT({
    req(rv$simulation, rv$simulation$was_tte_run)
    s <- rv$simulation$sim
    
    df <- data.frame(
      Method = c("Observed (simulation mean)",
                 "Plugin (direct Cov(S(tau),U))",
                 "Surrogate-adjusted",
                 "Upper bound (response-based)",
                 "Upper bound (utility-based)"),
      Landmark_Bias_S_tau = c(
        safe_get(s, "mean_bias_landmark_observed_combined"),
        safe_get(s, "mean_bias_landmark_plugin_combined"),
        safe_get(s, "mean_bias_landmark_surrogate_adjusted_combined"),
        safe_get(s, "mean_bias_landmark_upper_bound_combined"),
        safe_get(s, "mean_bias_landmark_utility_upper_combined")
      ),
      Mean_TTE_Bias_T_bar = c(
        NA_real_,
        safe_get(s, "mean_bias_TTE_plugin"),
        NA_real_,
        NA_real_,
        NA_real_
      )
    )
    datatable(df, rownames = FALSE, options = list(dom = 't'),
              caption = paste0(
                "Landmark S(tau) Bias. Expected ordering: ",
                "Plugin <= Observed <= Upper bound(s). ",
                "Surrogate-adjusted anchors on utility plugin bias via rho_{X,S(tau)}."
              )) %>%
      formatRound(columns = 2:3, digits = 6)
  })
  
  # ================================================================
  # TTE — Type I Error Table (Observed ONCE per test)
  # ================================================================
  output$tte_type1_table <- renderDT({
    req(rv$simulation, rv$simulation$was_tte_run)
    s <- rv$simulation$sim
    alpha_tte <- input$alpha_tte_sim
    nSim <- input$nSim
    
    # Helper: MC SE for observed (Bernoulli) = sqrt(p*(1-p)/n)
    mc_se_bern <- function(p, n) sqrt(pmax(p * (1 - p), 0) / n)
    # Helper: MC SE for plugin mean = sd / sqrt(n)
    mc_se_mean <- function(sd_key) safe_get(s, sd_key) / sqrt(nSim)
    
    # Extract Type I error values
    t1e_vals <- c(
      safe_get(s, "mean_reject_H0_landmark_z"),
      safe_get(s, "mean_type1_landmark_z_plugin"),
      safe_get(s, "mean_type1_landmark_z_surrogate"),
      safe_get(s, "mean_type1_landmark_z_upper_bound"),
      safe_get(s, "mean_type1_landmark_z_utility_upper"),
      safe_get(s, "mean_reject_H0_exp_one_arm"),
      safe_get(s, "mean_type1_exp_one_arm_plugin"),
      safe_get(s, "mean_type1_exp_one_arm_upper"),
      safe_get(s, "mean_type1_exp_one_arm_utility_upper"),
      safe_get(s, "mean_reject_H0_logrank_two_arm"),
      safe_get(s, "mean_type1_logrank_two_arm_plugin"),
      safe_get(s, "mean_type1_logrank_two_arm_upper"),
      safe_get(s, "mean_type1_logrank_two_arm_utility_upper")
    )
    
    # MC SE: Bernoulli for observed rows, sd/sqrt(n) for plugin/analytical rows
    mc_se_vals <- c(
      mc_se_bern(t1e_vals[1], nSim),
      mc_se_mean("sd_type1_landmark_z_plugin"),
      mc_se_mean("sd_type1_landmark_z_surrogate"),
      mc_se_mean("sd_type1_landmark_z_upper_bound"),
      mc_se_mean("sd_type1_landmark_z_utility_upper"),
      mc_se_bern(t1e_vals[6], nSim),
      mc_se_mean("sd_type1_exp_one_arm_plugin"),
      mc_se_mean("sd_type1_exp_one_arm_upper"),
      mc_se_mean("sd_type1_exp_one_arm_utility_upper"),
      mc_se_bern(t1e_vals[10], nSim),
      mc_se_mean("sd_type1_logrank_two_arm_plugin"),
      mc_se_mean("sd_type1_logrank_two_arm_upper"),
      mc_se_mean("sd_type1_logrank_two_arm_utility_upper")
    )
    
    df <- data.frame(
      Test = c(
        rep("Landmark Z-test", 5),
        rep("One-Arm Exp (log-scale)", 4),
        rep("Two-Arm Cox/Log-Rank", 4)
      ),
      Method = c(
        "Observed (simulation)", "Plugin", "Surrogate-adj", "Upper (resp-based)", "Upper (utility-based)",
        "Observed (simulation)", "Plugin", "Upper (resp-based)", "Upper (utility-based)",
        "Observed (simulation)", "Plugin", "Upper (resp-based)", "Upper (utility-based)"
      ),
      Type_I_Error = t1e_vals,
      MC_SE = mc_se_vals
    )
    
    df$Inflation <- round(df$Type_I_Error / alpha_tte, 3)
    
    # Caption with conditional MC warning
    cap <- paste0(
      "TTE Type I Error (nominal alpha = ", alpha_tte, "). ",
      "Expected ordering per test: Plugin <= Observed <= Upper bound."
    )
    if (nSim < 10000) {
      cap <- paste0(
        cap,
        " WARNING: nSim = ", nSim, " is low; MC SE (~",
        round(mc_se_bern(0.025, nSim), 4),
        " at alpha) may obscure the true Plugin <= Observed ordering. ",
        "Consider nSim >= 10,000 for reliable comparisons."
      )
    }
    
    datatable(df, rownames = FALSE, options = list(dom = 't', pageLength = 15),
              caption = cap) %>%
      formatRound(columns = c("Type_I_Error", "MC_SE"), digits = 5) %>%
      formatRound(columns = "Inflation", digits = 3)
  })
  
  # ================================================================
  # TTE — Correlation Diagnostics (unchanged)
  # ================================================================
  output$tte_corr_table <- renderDT({
    req(rv$simulation, rv$simulation$was_tte_run)
    s <- rv$simulation$sim
    
    df <- data.frame(
      Quantity = c(
        "Latent Gaussian copula rho (input)",
        "Observed Corr(Efficacy, TTE) [point-biserial]",
        "Observed Corr(Response, Landmark S(tau))",
        "Observed Corr(TTE, Utility)",
        "Observed phi(Efficacy, Safety)",
        "Mean Events (Stage 1)",
        "Mean Events (Stage 2)",
        "Mean HR (Two-Arm)"
      ),
      Value = c(
        input$corr_eff_tte_sim,
        safe_get(s, "mean_corr_tte_est"),
        safe_get(s, "mean_corr_response_landmark_plugin"),
        safe_get(s, "mean_corr_TTE_U_plugin"),
        safe_get(s, "mean_phi_est"),
        safe_get(s, "mean_events_stage1"),
        safe_get(s, "mean_events_stage2"),
        safe_get(s, "mean_hr")
      )
    )
    datatable(df, rownames = FALSE, options = list(dom = 't'),
              caption = "Correlation & Diagnostic Summaries") %>%
      formatRound(columns = 2, digits = 4)
  })
  
  # ================================================================
  # TTE — Download (unchanged)
  # ================================================================
  output$download_tte_full <- downloadHandler(
    filename = "tte_full_results.csv",
    content = function(file) {
      s <- rv$simulation$sim
      nSim <- input$nSim
      mc_se_bern <- function(p, n) sqrt(pmax(p * (1 - p), 0) / n)
      mc_se_mean <- function(sd_key) safe_get(s, sd_key) / sqrt(nSim)
      
      bias_df <- data.frame(
        Category = "Bias",
        Endpoint = c("Landmark S(tau)", "Landmark S(tau)", "Landmark S(tau)", 
                      "Landmark S(tau)", "Landmark S(tau)", "Mean TTE"),
        Method = c("Observed", "Plugin", "Surrogate-adj", "Upper (resp-based)", 
                   "Upper (utility-based)", "Plugin"),
        Value = c(
          safe_get(s, "mean_bias_landmark_observed_combined"),
          safe_get(s, "mean_bias_landmark_plugin_combined"),
          safe_get(s, "mean_bias_landmark_surrogate_adjusted_combined"),
          safe_get(s, "mean_bias_landmark_upper_bound_combined"),
          safe_get(s, "mean_bias_landmark_utility_upper_combined"),
          safe_get(s, "mean_bias_TTE_plugin")
        ),
        MC_SE = c(
          mc_se_mean("sd_bias_landmark_observed_combined"),
          mc_se_mean("sd_bias_landmark_plugin_combined"),
          mc_se_mean("sd_bias_landmark_surrogate_adjusted_combined"),
          mc_se_mean("sd_bias_landmark_upper_bound_combined"),
          mc_se_mean("sd_bias_landmark_utility_upper_combined"),
          mc_se_mean("sd_bias_TTE_plugin")
        )
      )
      
      t1e_vals <- c(
        safe_get(s, "mean_reject_H0_landmark_z"),
        safe_get(s, "mean_type1_landmark_z_plugin"),
        safe_get(s, "mean_type1_landmark_z_surrogate"),
        safe_get(s, "mean_type1_landmark_z_upper_bound"),
        safe_get(s, "mean_type1_landmark_z_utility_upper"),
        safe_get(s, "mean_reject_H0_exp_one_arm"),
        safe_get(s, "mean_type1_exp_one_arm_plugin"),
        safe_get(s, "mean_type1_exp_one_arm_upper"),
        safe_get(s, "mean_type1_exp_one_arm_utility_upper"),
        safe_get(s, "mean_reject_H0_logrank_two_arm"),
        safe_get(s, "mean_type1_logrank_two_arm_plugin"),
        safe_get(s, "mean_type1_logrank_two_arm_upper"),
        safe_get(s, "mean_type1_logrank_two_arm_utility_upper")
      )
      
      t1e_df <- data.frame(
        Category = "Type I Error",
        Endpoint = c(rep("Landmark Z-test", 5), rep("One-Arm Exp", 4), rep("Two-Arm Cox", 4)),
        Method = c("Observed", "Plugin", "Surrogate-adj", "Upper (resp)", "Upper (util)",
                   "Observed", "Plugin", "Upper (resp)", "Upper (util)",
                   "Observed", "Plugin", "Upper (resp)", "Upper (util)"),
        Value = t1e_vals,
        MC_SE = c(
          mc_se_bern(t1e_vals[1], nSim),
          mc_se_mean("sd_type1_landmark_z_plugin"),
          mc_se_mean("sd_type1_landmark_z_surrogate"),
          mc_se_mean("sd_type1_landmark_z_upper_bound"),
          mc_se_mean("sd_type1_landmark_z_utility_upper"),
          mc_se_bern(t1e_vals[6], nSim),
          mc_se_mean("sd_type1_exp_one_arm_plugin"),
          mc_se_mean("sd_type1_exp_one_arm_upper"),
          mc_se_mean("sd_type1_exp_one_arm_utility_upper"),
          mc_se_bern(t1e_vals[10], nSim),
          mc_se_mean("sd_type1_logrank_two_arm_plugin"),
          mc_se_mean("sd_type1_logrank_two_arm_upper"),
          mc_se_mean("sd_type1_logrank_two_arm_utility_upper")
        )
      )
      
      corr_df <- data.frame(
        Category = "Correlation",
        Endpoint = c("Eff-TTE", "Resp-Landmark", "TTE-Utility", "Eff-Safety"),
        Method = rep("Observed", 4),
        Value = c(
          safe_get(s, "mean_corr_tte_est"),
          safe_get(s, "mean_corr_response_landmark_plugin"),
          safe_get(s, "mean_corr_TTE_U_plugin"),
          safe_get(s, "mean_phi_est")
        ),
        MC_SE = c(
          mc_se_mean("sd_corr_tte_est"),
          mc_se_mean("sd_corr_response_landmark_plugin"),
          mc_se_mean("sd_corr_TTE_U_plugin"),
          mc_se_mean("sd_phi_est")
        )
      )
      
      write.csv(rbind(bias_df, t1e_df, corr_df), file, row.names = FALSE, na = "")
    }
  )
  
  # ================================================================
  # TTE — Bias Plot (unchanged)
  # ================================================================
  output$tte_bias_plot_sim <- renderPlot({
    req(rv$simulation, rv$simulation$was_tte_run)
    s <- rv$simulation$sim
    
    values <- c(
      safe_get(s, "mean_bias_landmark_observed_combined"),
      safe_get(s, "mean_bias_landmark_plugin_combined"),
      safe_get(s, "mean_bias_landmark_surrogate_adjusted_combined"),
      safe_get(s, "mean_bias_landmark_upper_bound_combined"),
      safe_get(s, "mean_bias_landmark_utility_upper_combined")
    )
    nms <- c("Observed", "Plugin", "Surrogate-adj", "Upper (resp)", "Upper (util)")
    cols <- c("#2ca02c", "#1f77b4", "#9467bd", "#ff7f0e", "#d62728")
    
    barplot(values, names.arg = nms,
            main = "Landmark Survival Bias: All Estimation Methods",
            ylab = "Bias(S(tau))", col = cols, border = NA, las = 2)
    abline(h = 0, lty = 2, col = "gray40")
  })
  
  # ================================================================
  # TTE — Type I Error Plot
  # ================================================================
  output$tte_type1_plot_sim <- renderPlot({
    req(rv$simulation, rv$simulation$was_tte_run)
    s <- rv$simulation$sim
    alpha_tte <- input$alpha_tte_sim
    
    obs_vals <- c(
      safe_get(s, "mean_reject_H0_landmark_z"),
      safe_get(s, "mean_reject_H0_exp_one_arm"),
      safe_get(s, "mean_reject_H0_logrank_two_arm")
    )
    plugin_vals <- c(
      safe_get(s, "mean_type1_landmark_z_plugin"),
      safe_get(s, "mean_type1_exp_one_arm_plugin"),
      safe_get(s, "mean_type1_logrank_two_arm_plugin")
    )
    resp_upper_vals <- c(
      safe_get(s, "mean_type1_landmark_z_upper_bound"),
      safe_get(s, "mean_type1_exp_one_arm_upper"),
      safe_get(s, "mean_type1_logrank_two_arm_upper")
    )
    util_upper_vals <- c(
      safe_get(s, "mean_type1_landmark_z_utility_upper"),
      safe_get(s, "mean_type1_exp_one_arm_utility_upper"),
      safe_get(s, "mean_type1_logrank_two_arm_utility_upper")
    )
    
    plot_mat <- rbind(Observed = obs_vals, Plugin = plugin_vals, 
                      `Upper(resp)` = resp_upper_vals, `Upper(util)` = util_upper_vals)
    colnames(plot_mat) <- c("Landmark Z", "One-Arm Exp\n(log-scale)", "Two-Arm Cox")
    
    barplot(plot_mat, beside = TRUE,
            main = "TTE Type I Error: Observed vs Plugin vs Upper Bounds",
            ylab = "Type I Error Rate",
            col = c("#2ca02c", "#1f77b4", "#ff7f0e", "#d62728"),
            legend.text = TRUE,
            args.legend = list(x = "topright", bty = "n"))
    abline(h = alpha_tte, lty = 2, col = "red", lwd = 2)
    text(0.5, alpha_tte + 0.002, paste0("Nominal alpha = ", alpha_tte),
         adj = 0, col = "red", cex = 0.9)
  })
}

# Run the application
shinyApp(ui = ui, server = server)
