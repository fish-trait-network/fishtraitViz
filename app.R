
## packages -----------------------------------------------------
library(shiny)
library(fishtraitR)
library(reshape2)
library(bslib)

## trait distribution plots (copy of phylosem's plot method, see file)
source("plot_traits.R", local = TRUE)

## for metadata table
addResourcePath(
  prefix = "static",
  directoryPath = "www"
)

cache_dir <- file.path(getwd(), "cache")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
if (file.access(cache_dir, 2) != 0) cache_dir <- file.path(tempdir(), "cache")
options(fishtraitR.cache = TRUE,
        fishtraitR.cache_dir = cache_dir)

.versions <- new.env()

get_versions <- function(max_age = 3600) {
  if (is.null(.versions$tab) ||
      difftime(Sys.time(), .versions$time, units = "secs") > max_age) {
    tab <- tryCatch(fishtraitR::list_trait_versions(), error = function(e) NULL)
    ## keep old version if any problem
    if (!is.null(tab)) {
      .versions$tab  <- tab
      .versions$time <- Sys.time()
    }
  }
  .versions$tab
}

version_choices <- function() {
  tab <- get_versions()
  if (is.null(tab)) return(c("0.0.1.9000 (fallback)" = "23590966"))
  lab <- paste0(tab$version, " (", tab$publication_date, ")")
  lab[1] <- paste(lab[1], "- latest")
  stats::setNames(tab$record_id, lab)
}

## Derived quantities shown in the app, by name in the output of get_r
derived_info <- data.frame(
  quantity = c("intrinsic_growth_rate", "generation_time",
               "steepness_h", "mature_biomass_per_recruit"),
  label = c("Intrinsic growth rate (r)", "Generation time",
            "Steepness (h)", "Mature biomass per recruit"),
  unit = c("per year", "years", "", "grams"),
  xlab = c("r (per year)", "gt (years)", "h", "mbpr (grams)")
)

## Derived quantities (rows) for each row of a matrix with traits in columns
calc_derived <- function(traits) {
  M <- exp(traits[, "log(natural_mortality)"])
  mapply(
    FUN = fishtraitR::get_r,
    K = exp(traits[, "log(growth_coefficient)"]),
    Winf = exp(traits[, "log(weight_infinity)"]),
    a_mat = exp(traits[, "log(age_maturity)"]),
    CR = 1 + exp(traits[, "phi"]),
    M = M,
    ## get_r fails if survival to a_max underflows to 0 (M > 7.4 for the
    ## default of 100); survival beyond exp(-500) is negligible anyway
    a_max = pmin(100, floor(500 / M))
  )
}

## Format numbers with 3 significant digits, e.g. 0.300, 12.1, 4,670
format_signif3 <- function(x) {
  x <- signif(x, 3)
  digits <- ifelse(x == 0, 2, pmax(0, 2 - floor(log10(abs(x)))))
  mapply(function(xi, di) formatC(xi, format = "f", digits = di, big.mark = ","),
         x, digits)
}


## ui -----------------------------------------------------------
ui <- page_sidebar(

  theme = bs_theme(bootswatch = "sandstone"),  ## themes: https://bootswatch.com/

  title = "fishtraitViz",

  ## centered spinner, shown as long as a withProgress() notification is open
  tags$head(tags$style(HTML("
    body:has(.shiny-progress-notification)::after {
      content: '';
      position: fixed;
      top: calc(50% - 2rem);
      left: calc(50% - 2rem);
      width: 4rem;
      height: 4rem;
      box-sizing: border-box;
      border: 0.4rem solid rgba(0, 0, 0, 0.15);
      border-top-color: var(--bs-primary);
      border-radius: 50%;
      animation: dataset-spin 1s linear infinite;
      z-index: 2000;
      pointer-events: none;
    }
    @keyframes dataset-spin {
      to { transform: rotate(360deg); }
    }
  "))),  

  sidebar = sidebar(
    width = 400,

    h4("Taxa"),

    p("Select the taxa you are interested in. You can select up to 8 taxa at once; selecting more may affect the app's ability to display the information properly. Note that only the first 100 of the 35000 taxa are initally displayed as options. Start typing a taxon name to search for additional taxa. Use the remove buttons to remove individual selections or the 'Remove all taxa' button below to remove all."),

    selectizeInput(
      inputId = "taxa",
      label = "Select taxa",
      choices = NULL,
      multiple = TRUE,
      options = list(
        placeholder = "Type taxa...",
        maxOptions = 100,  ## TODO: 40000 works, but slows everything down... all species can still be found by start typing the name
        maxItems = 8,
        plugins = list("remove_button"),
        create = FALSE
      )
    ),

    actionButton("remove_all_taxa", "Remove all taxa"),

    br(),

    h4("Traits"),

    p("Select the traits you are interested in. You can select as many traits as are available in the database. Note that the available traits might differ between database versions. Use the remove buttons to remove individual selections or the buttons below to select all and remove all traits from the selection. Find more information about the traits in the 'METADATA' tab."),

    selectizeInput(
      inputId = "traits",
      label = "Select traits",
      choices = NULL,
      multiple = TRUE,
      options = list(
        placeholder = "Type traits...",
        maxOptions = 100,
        plugins = list("remove_button"),
        create = FALSE
      )
    ),

    actionButton("select_all_traits", "Select all traits"),
    actionButton("remove_all_traits", "Remove all traits"),

    br(),

    h4("Database version"),

    p("By default the latest version of the fishtrait database is used, but you can also select an older version."),

    selectInput("record_id", "Select database", choices = NULL) ## TODO: caching on server

  ),

  navset_tab(

    nav_panel(
      "Estimates",

      br(),

      h3("Estimates"),

      p("Explore the predicted values of selected traits across selected taxa. Traits are shown in rows and taxa in columns. Many traits are predicted on the log scale, and you can choose the scale used in the table:"),

      tags$ul(
        tags$li(strong("Natural scale:"), " median with the 95% interval in brackets. Traits predicted on the log scale are back-transformed; all other traits keep their scale."),
        tags$li(strong("Model scale:"), " estimate (predicted mean) with the standard deviation (SD) in brackets, both on the scale given in the trait name, e.g. log(age_maturity).")
      ),

      p("The choice only affects this table. The plots and the csv files in the 'DOWNLOAD' tab use the model scale for all traits. See the 'METADATA' tab for the units."),

      radioButtons(
        inputId = "est_scale",
        label = "Scale",
        choices = c("Natural scale: median (95% interval)" = "natural",
                    "Model scale: estimate (SD)" = "model"),
        selected = "natural",
        inline = TRUE,
        width = "100%"
      ),

      ## scrolls sideways if the table is wider than the window
      div(style = "overflow-x: auto;",
          div(style = "width: max-content; margin: 0 auto;",
              tableOutput("est_table")))
    ),

    nav_panel(
      "Univariate plots",

      br(),

      h3("Univariate plots"),

      p("Explore the distribution of each traits visually, and optionally compare distributions across different taxa."),

      ## selectizeInput(
      ##   inputId = "traits_uni",
      ##   label = "Optionally subset traits",
      ##   choices = NULL,
      ##   multiple = TRUE,
      ##   width = "80%",
      ##   options = list(
      ##     placeholder = "Type traits...",
      ##     maxOptions = 500,
      ##     plugins = list("remove_button"),
      ##     create = FALSE
      ##   )
      ## ),

      div(style = "display: flex; justify-content: center;",
          plotOutput("plot_uni", width = "1200px", height = "auto"))

    ),

    nav_panel(
      "Bivariate plots",

      br(),

      h3("Bivariate plots"),

      p("Explore the covariance between two traits visually, and optionally compare covariances across different taxa. All pairwise combinations between a maximum of 4 traits can be displayed at once. The covariance matrices can be downloaded as a zip archive in the 'DOWNLOAD' tab."),

      selectizeInput(
        inputId = "traits_bi",
        label = "Select up to 4 traits",
        choices = NULL,
        multiple = TRUE,
        width = "80%",
        options = list(
          placeholder = "Type traits...",
          maxOptions = 500,
          maxItems = 4,
          plugins = list("remove_button"),
          create = FALSE
        )
      ),

      div(style = "display: flex; justify-content: center;",
          plotOutput("plot_bi", width = "1200px", height = "auto"))

    ),

    nav_panel(
      "Derived quantities",

      br(),

      h3("Derived quantities"),

      p("Explore quantities calculated from the predicted growth coefficient, asymptotic weight, age at maturity, natural mortality and phi of each taxon. The trait selection in the sidebar does not affect them. The table shows the estimate at the predicted trait values with a 95% interval in brackets; the histograms show the samples behind the intervals. The table can be downloaded as a csv file in the 'DOWNLOAD' tab."),

      p("Note that the intervals only reflect the uncertainty in the predicted traits, not in the life-history model used to calculate the derived quantities (e.g. its fixed slope of the maturity ogive)."),

      div(style = "display: flex; justify-content: center;",
          tableOutput("derived_table")),

      br(),

      div(style = "display: flex; justify-content: center;",
          ## same size as the rendered plot, otherwise it is left-aligned
          plotOutput("plot_derived", width = "1200px", height = "800px"))
      
    ),        

    nav_panel(
      "Download",

      br(),

      h3("Download"),

      br(),

      p("You can download the estimates and standard deviations (SD) for all your taxa and traits combined as a csv file in long format. The dataset has a column for the traits, one for the type of estimate ('est' or 'sd'), one for the taxa, and one with the value."),

      div(style = "display: flex; justify-content: center;",
          downloadButton("download_est",
                         label = "Estimates and SD")),

      br(), br(), br(),

      p("Additionally, you can download the covariance matrix between traits for each species. A csv file by species will be created and all files will be compiled in a zip file."),

      div(style = "display: flex; justify-content: center;",
          downloadButton("download_cov",
                         label = "Covariance matrices")),

      br(), br(), br(),

      p("You can also download the derived quantities for all your taxa as a csv file. The dataset has a column for the taxa, the quantity, its unit, the estimate, and the lower and upper limit of the 95% interval."),

      div(style = "display: flex; justify-content: center;",
          downloadButton("download_derived",
                         label = "Derived quantities")),

      br(), br(), br(),

      p("Finally, you can download the figures for your current selection as a zip file with one pdf file each for the univariate plots, bivariate plots and derived quantities. The bivariate plots are only included if at least two traits are selected in the 'BIVARIATE PLOTS' tab."),

      div(style = "display: flex; justify-content: center;",
          downloadButton("download_fig",
                         label = "Figures"))

      ),


    nav_panel(
      "Metadata",

      br(),

      h3("Metadata"),

      br(),

      p("The below table is Table S1 from Thorson et al. (in prep; LINK TO PAPER) and provides information about the units, source, and description of all variables."),

      tags$iframe(
        src = "static/table_s1.pdf",
        width = "100%",
        height = "900px",
        style = "border: none;"
      )

    ),


    nav_panel(
      "Information",
      br(),

      h3("About"),
      p("fishtraitViz lets you explore imputed life-history traits, with their ",
        "uncertainty, for about 35,000 fish taxa. The estimates come from the ",
        a("fish-trait-network", href = "https://github.com/fish-trait-network",
          target = "_blank"), ", which has three stages:"),
      tags$ol(
        tags$li(strong("Compilation:"), " collecting and harmonising life-history ",
                "measurements and related records (e.g., stock-recruitment data)."),
        tags$li(strong("Imputation:"), " phylogenetic trait imputation with ",
                "phylogenetic structural equation models (",
                a("phylosem", href = "https://github.com/James-Thorson-NOAA/phylosem",
                  target = "_blank"),
                "), sharing information among related taxa and correlated traits."),
        tags$li(strong("Distribution:"), " publishing versioned releases of the ",
                "estimates on Zenodo and providing access through the ",
                a("fishtraitR", href = "https://github.com/fish-trait-network/fishtraitR",
                  target = "_blank"), " R package and this app.")
      ),

      h3("How to read the estimates"),
      p("Each trait is given as a predicted value with predictive uncertainty. ",
        "Many traits are on a transformed scale, e.g., log(natural_mortality). ",
        "The table in the 'ESTIMATES' tab can show them in natural units; for the ",
        "plots and downloads, back-transform them (e.g., exp()). Pairwise plots ",
        "show the predicted covariance between traits. For taxa with few or no ",
        "observations the estimates rely mainly on relatives and correlated traits, ",
        "so their uncertainty is larger."),

      h3("Database versions"),
      p("The database is updated regularly. Each release is archived on Zenodo with ",
        "its own DOI and can be selected in the sidebar. By default the app uses ",
        "the latest release. Please cite the version you used."),

      h3("How to cite"),
      p("Paper: Thorson et al. (in prep). The blind man and the elephantfish: ",
        " A collaborative framework estimates bioenergetics and consumption rates ",
        "for all fishes. Fish and Fisheries."),
      p("Data: ", uiOutput("version_citation", inline = TRUE)),

      h3("Use the data in R"),
      p("All estimates, including the full covariance matrices, are available ",
        "through the fishtraitR package:"),
      tags$pre("pak::pak(\"fish-trait-network/fishtraitR\")\nlibrary(fishtraitR)\ntraits <- get_traits(\"Gadus morhua\")"),

      h3("Source code and contact"),
      p("App code: ", a("fishtraitViz on GitHub", href = "https://github.com/fish-trait-network/fishtraitViz", target = "_blank"),
        ". Report problems or suggest features via GitHub issues. ")
      # TODO: contact, funding, acknowledgements
    )

  )

)

## server ---------------------------------------------------------
server <- function(input, output, session) {

  ## record ID
  observe({
    ch <- version_choices()
    updateSelectInput(session, "record_id", choices = ch, selected = ch[1])
  })

  ## get database
  dataset <- reactive({
    rec <- input$record_id
    req(rec)
    withProgress(message = "Loading trait database", value = 0, {
      incProgress(0.2, detail = paste("Downloading Zenodo record", rec,
                                      "(first time only, may take a minute)"))
      ds <- tryCatch(
        fishtraitR:::get_dataset(record_id = rec, quiet = TRUE),
        error = function(e) {
          showNotification(
            paste("Could not load database version", rec, ":", conditionMessage(e)),
            type = "error", duration = NULL)
          NULL
        })
      incProgress(0.8)
    })
    req(ds)
    ds
  })





  ## taxa selector ----------------------------------------------------------
  all_taxa <- reactive({
    data <- dataset()
    req(data)
    sort(unique(dplyr::pull(dplyr::distinct(data, taxon), taxon)))
  })

  observe({
    updateSelectizeInput(
      session,
      "taxa",
      choices = all_taxa(),
      selected = character(0),
      server = TRUE
    )
  })

  observeEvent(input$remove_all_taxa, {
    updateSelectizeInput(
      session,
      "taxa",
      choices = all_taxa(),
      selected = character(0),
      server = TRUE
    )
  })


  ## traits selector --------------------------------------------------

  all_traits <- reactive({
    req(input$record_id)
    sort(unique(fishtraitR:::get_trait_names(input$record_id)))
  })

  observe({
    updateSelectizeInput(
      session,
      "traits",
      choices = all_traits(),
      selected = character(0),
      server = TRUE
    )
  })

  observeEvent(input$select_all_traits, {
    updateSelectizeInput(
      session,
      "traits",
      choices = all_traits(),
      selected = all_traits(),
      server = TRUE
    )
  })

  observeEvent(input$remove_all_traits, {
    updateSelectizeInput(
      session,
      "traits",
      choices = all_traits(),
      selected = character(0),
      server = TRUE
    )
  })

  ## observe({
  ##   updateSelectizeInput(
  ##     session,
  ##     "traits_uni",
  ##     choices = input$traits,
  ##     selected = input$traits,
  ##     server = TRUE
  ##   )
  ## })

  observe({
    req(input$traits)
    maxi <- min(length(input$traits), 4)
    updateSelectizeInput(
      session,
      "traits_bi",
      choices = input$traits,
      selected = input$traits[seq_len(maxi)],
      server = TRUE
    )
  })


  ## get results -------------------------------------------------------
  results <- reactive({
    req(dataset(), input$taxa)
    get_traits(input$taxa, input$record_id)
  })

  get_est <- reactive({
    res <- results()
    req(res)
    req(input$traits)
    tr <- intersect(input$traits, rownames(res$est))
    est <- as.data.frame(res$est[tr, , drop = FALSE])
    est <- cbind(tr, est)
    colnames(est) <- c("Traits", colnames(res$est))
    est
  })

  get_sd <- reactive({
    res <- results()
    req(res)
    req(input$traits)
    tr <- intersect(input$traits, rownames(res$est))
    sd <- matrix(sapply(seq_len(dim(res$cov)[3]), function(i) {
      cov <- matrix(res$cov[tr, tr, i, drop = FALSE],
                    nrow = length(tr), ncol = length(tr))
      sqrt(diag(cov))
    }), nrow = length(tr), ncol = ncol(res$est))
    sd <- cbind(tr, as.data.frame(sd))
    colnames(sd) <- c("Traits", colnames(res$est))
    sd
  })

  get_cov <- reactive({
    res <- results()
    req(res)
    req(input$traits)
    tr <- intersect(input$traits, rownames(res$est))
    cov <- list()
    for (i in 1:dim(res$cov)[3]) cov[[i]] <- matrix(res$cov[tr, tr, i], length(tr), length(tr), dimnames = list(tr, tr))
    names(cov) <- attributes(res$cov)$dimnames[[3]]
    cov
  })

  ## table with median (95% interval) on the natural scale or estimate (SD) on
  ## the model scale
  output$est_table <- renderTable({

    validate(need(length(input$traits) >= 1,
                  "Please select at least one trait to display estimates."))

    validate(need(length(input$taxa) >= 1,
                  "Please select at least one taxa to display estimates."))

    est <- get_est()
    sd <- get_sd()
    if (input$est_scale == "model") {
      est[-1] <- Map(function(e, s) sprintf("%.3f (%.3f)", e, s),
                     est[-1], sd[-1])
      return(est)
    }

    ## quantiles can be back-transformed directly, SDs cannot
    is_log <- grepl("^log\\(.*\\)$", est$Traits)
    back <- function(x) format_signif3(ifelse(is_log, exp(x), x))
    z <- stats::qnorm(0.975)
    est[-1] <- Map(function(e, s) {
      paste0(back(e), " (", back(e - z * s), " \u2013 ", back(e + z * s), ")")
    }, est[-1], sd[-1])
    est$Traits <- sub("^log\\((.*)\\)$", "\\1", est$Traits)
    est
  })

  ## plots -------------------------------------------------------------
  output$plot_uni <- renderPlot({

    validate(need(length(input$traits) >= 1,
                  "Please select at least one trait to display univariate plots."))

    validate(need(length(input$taxa) >= 1,
                  "Please select at least one taxa to display univariate plots."))

    res <- results()
    req(res) ##, input$traits_uni)

    draw_uni(res, input$traits)

  }, height = function() fig_height(length(input$traits)), width = 1200)


  output$plot_bi <- renderPlot({
    validate(need(length(input$traits) >= 1,
                  "Please select at least one trait to display bivariate plots."))

    validate(need(length(input$taxa) >= 1,
                  "Please select at least one taxa to display bivariate plots."))

    res <- results()

    validate(need(length(input$traits_bi) >= 2,
                  "Please select at least two traits to display bivariate plots (max 4)."))

    req(res)

    draw_bi(res, input$traits_bi)

  }, height = function() fig_height(choose(length(input$traits_bi), 2)),
  width = 1200)


  ## samples of the derived quantities: list by taxon (quantities x samples).
  ## Fixed seed per taxon, so that the results are reproducible and do not
  ## depend on which other taxa are selected.
  sample_traits <- repeatable(mvtnorm::rmvnorm, seed = 1234)

  derived <- reactive({
    res <- results()
    req(res)
    out <- lapply(seq_len(ncol(res$est)), function(i) {
      ## sample from predictive distribution
      calc_derived(sample_traits(n = 1000, mean = res$est[, i],
                                 sigma = res$cov[, , i]))
    })
    stats::setNames(out, colnames(res$est))
  })

  ## estimates at the predicted trait values with 95% intervals (long format)
  derived_est <- reactive({
    samples <- derived()
    est <- calc_derived(t(results()$est))
    vars <- derived_info$quantity
    do.call(rbind, lapply(seq_along(samples), function(i) {
      ci <- apply(samples[[i]][vars, ], 1, stats::quantile,
                  probs = c(0.025, 0.975))
      data.frame(taxa = names(samples)[i],
                 quantity = vars,
                 unit = derived_info$unit,
                 est = unname(est[vars, i]),
                 lower = unname(ci[1, ]),
                 upper = unname(ci[2, ]))
    }))
  })

  output$derived_table <- renderTable({
    ## message for missing selections is shown by the plot below
    req(input$taxa)

    d <- derived_est()
    cells <- paste0(format_signif3(d$est), " (", format_signif3(d$lower),
                    " \u2013 ", format_signif3(d$upper), ")")
    tab <- as.data.frame(matrix(cells, nrow = nrow(derived_info)))
    names(tab) <- unique(d$taxa)
    unit <- ifelse(derived_info$unit == "", "",
                   paste0(" [", derived_info$unit, "]"))
    cbind("Derived quantities" = paste0(derived_info$label, unit), tab)
  })

  output$plot_derived <- renderPlot({
    validate(need(length(input$taxa) >= 1,
                  "Please select at least one taxa to display derived quantities."))

    draw_derived(derived(), derived_info)

  }, height = 800, width = 1200)


  ## traits_env <- get(".traits_env", envir = asNamespace("fishtraitR"))

  ## download -----------------------------------------------------------
  output$download_est <- downloadHandler(
    filename = function() {
      time_stamp <- format(Sys.time(), "%Y%m%d")
      paste0("fishtraits_est_", time_stamp, ".csv")
    },
    content = function(file) {
      est <- get_est()
      sd <- get_sd()
      res <- rbind(reshape2::melt(cbind(est, type = "est")),
                   reshape2::melt(cbind(sd, type = "sd")))
      colnames(res) <- c("trait", "type", "taxa", "value")
      write.csv(res, file, row.names = FALSE)
    }
  )

  output$download_cov <- downloadHandler(
    filename = function() {
      time_stamp <- format(Sys.time(), "%Y%m%d")
      paste0("fishtraits_cov_", time_stamp, ".zip")
    },
    content = function(file) {
      cov <- get_cov()

      tmp <- tempfile()
      dir.create(tmp)

      taxa_list <- gsub(" ", "_", names(cov))
      for (i in 1:length(taxa_list)) {
        write.csv(cov[[i]], file = file.path(tmp, paste0(taxa_list[i], ".csv")))
      }

      old_wd <- setwd(tmp)
      utils::zip(zipfile = file, files = list.files(tmp))
      setwd(old_wd)
    }
  )

  output$download_derived <- downloadHandler(
    filename = function() {
      time_stamp <- format(Sys.time(), "%Y%m%d")
      paste0("fishtraits_derived_", time_stamp, ".csv")
    },
    content = function(file) {
      write.csv(derived_est(), file, row.names = FALSE)
    }
  )

  output$download_fig <- downloadHandler(
    filename = function() {
      time_stamp <- format(Sys.time(), "%Y%m%d")
      paste0("fishtraits_figures_", time_stamp, ".zip")
    },
    content = function(file) {
      res <- results()
      req(res)

      tmp <- tempfile()
      dir.create(tmp)
      on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

      ## same size as in the app (72 pixels per inch)
      save_pdf <- function(name, height, draw) {
        grDevices::pdf(file.path(tmp, name), width = 1200 / 72,
                       height = height / 72)
        on.exit(grDevices::dev.off(), add = TRUE)
        draw()
      }

      if (length(input$traits) >= 1) {
        save_pdf("univariate.pdf", fig_height(length(input$traits)),
                 function() draw_uni(res, input$traits))
        if (length(input$traits_bi) >= 2) {
          save_pdf("bivariate.pdf",
                   fig_height(choose(length(input$traits_bi), 2)),
                   function() draw_bi(res, input$traits_bi))
        }
      }
      save_pdf("derived_quantities.pdf", 800,
               function() draw_derived(derived(), derived_info))

      ## -j: without folder names
      utils::zip(zipfile = file, files = list.files(tmp, full.names = TRUE),
                 flags = "-r9Xjq")
    }
  )

  output$version_citation <- renderUI({
    tab <- get_versions()
    row <- tab[tab$record_id == input$record_id,]
    req(nrow(row) == 1)
    tagList("fish-trait-network (", substr(row$publication_date, 1, 4),
            "). Imputed fish traits, version ", row$version, ". Zenodo. ",
            a(paste0("https://doi.org/", row$doi),
              href = paste0("https://doi.org/", row$doi), target = "_blank"))
  })

}



## run app -------------------------------------------------------------
shinyApp(ui, server)
