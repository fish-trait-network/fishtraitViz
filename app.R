
## packages -----------------------------------------------------
library(shiny)
library(fishtraitR)
library(bslib)

## trait distribution plots (copy of phylosem's plot method, see file)
source("plot_traits.R", local = TRUE)

## labels and units of the traits
source("trait_labels.R", local = TRUE)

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

## Same as fishtraitR::get_traits, but also correct for older database versions.
## These store the full covariance matrix, while fishtraitR (0.0.1.9001) always
## expects the lower triangle and returns wrong covariances with only a warning.
load_traits <- function(taxa, record_id) {
  raw <- fishtraitR:::get_dataset(record_id) |>
    dplyr::filter(taxon %in% !!taxa) |>
    dplyr::collect()
  raw <- raw[match(taxa, raw$taxon), ]
  p <- length(raw$mu[[1]])
  if (!all(lengths(raw$Vlt_vz) == p^2)) {
    return(fishtraitR::get_traits(taxa, record_id))
  }
  nm <- fishtraitR:::get_trait_names(record_id)
  list(est = matrix(unlist(raw$mu), nrow = p, dimnames = list(nm, taxa)),
       cov = array(unlist(raw$Vlt_vz), dim = c(p, p, length(taxa)),
                   dimnames = list(nm, nm, taxa)))
}

## Format numbers with 3 significant digits, e.g. 0.300, 12.1, 4,670
format_signif3 <- function(x) {
  x <- signif(x, 3)
  digits <- ifelse(x == 0, 2, pmax(0, 2 - floor(log10(abs(x)))))
  mapply(function(xi, di) formatC(xi, format = "f", digits = di, big.mark = ","),
         x, digits)
}

## Citation of the app, with version and year from DESCRIPTION
app_url <- "https://github.com/fish-trait-network/fishtraitViz"
app_citation <- local({
  desc <- read.dcf("DESCRIPTION", fields = c("Version", "Date"))
  paste0("Mildenberger, T. K. and Thorson, J. T. (",
         substr(desc[1, "Date"], 1, 4), "). fishtraitViz: Visualize fish ",
         "traits. Version ", desc[1, "Version"], ". ")
})

## Version, year and link of a database version. Falls back to the Zenodo record
## if the list of versions is not available.
version_info <- function(record_id) {
  tab <- get_versions()
  row <- tab[tab$record_id == record_id, ]
  if (is.null(row) || nrow(row) != 1) {
    return(list(version = paste("Zenodo record", record_id), year = "n.d.",
                url = paste0("https://zenodo.org/records/", record_id)))
  }
  list(version = row$version, year = substr(row$publication_date, 1, 4),
       url = paste0("https://doi.org/", row$doi))
}

## Text of README.txt in the zip download
readme_text <- function(taxa, version) {
  c("fishtraitViz download",
    "=====================",
    "",
    paste("Downloaded:      ", format(Sys.Date())),
    paste("Database version:", version$version),
    paste("Database link:   ", version$url),
    paste("Taxa:            ", paste(taxa, collapse = ", ")),
    "",
    "Files",
    "-----",
    "",
    "traits.csv: all traits",
    "  taxa   taxon name",
    "  trait  trait name, including its scale, e.g. log(age_maturity)",
    "  label  label of the trait in the app",
    "  unit   unit on the natural scale; empty if there is none or it is unknown",
    "  est    estimate (predicted mean) on the scale given in the trait name",
    "  sd     standard deviation on the same scale",
    "  For traits on the log scale, exp(est) is the median and",
    "  exp(est -/+ 1.96 * sd) the 95% interval on the natural scale.",
    "",
    "derived_quantities.csv: quantities calculated from the traits with",
    "fishtraitR::get_r",
    "  taxa          taxon name",
    "  quantity      name of the derived quantity",
    "  unit          unit (empty for steepness, which has no unit)",
    "  est           estimate at the predicted trait values",
    "  lower, upper  95% interval (quantiles of 1000 samples of the traits)",
    "  The intervals only reflect the uncertainty in the predicted traits, not in",
    "  the life-history model.",
    "",
    "covariance/: covariance matrix between all traits, one file per taxon, on the",
    "scale given in the trait names",
    "",
    "figures/: figures as shown in the app, for the traits selected there",
    "",
    "How to cite",
    "-----------",
    "",
    "Paper: Thorson et al. (in prep). The blind man and the elephantfish: A",
    "collaborative framework estimates bioenergetics and consumption rates for all",
    "fishes. Fish and Fisheries.",
    "",
    paste0("Data: fish-trait-network (", version$year, "). Imputed fish traits, ",
           "version ", version$version, ". Zenodo. ", version$url),
    "",
    paste0("App: ", app_citation, app_url))
}

## Example selection when the app opens
example_taxa <- c("Gadus morhua", "Clupea harengus")
example_traits <- c("log(age_maturity)", "log(length_infinity)",
                    "log(natural_mortality)", "log(growth_coefficient)")

## Links to a selection --------------------------------------------
## ?species=Gadus%20morhua,Clupea%20harengus&traits=age_maturity,phi

## Values of a link parameter: NULL if missing, otherwise character vector
link_values <- function(query, name) {
  value <- query[[name]]
  if (is.null(value)) return(NULL)
  value <- trimws(strsplit(value, ",", fixed = TRUE)[[1]])
  unique(value[nzchar(value)])
}

## Find the requested names in choices, ignoring case, underscores and log()
match_names <- function(requested, choices) {
  key <- function(x) tolower(gsub("[_ ]+", " ", short_trait(x)))
  ind <- match(key(requested), key(choices))
  list(found = unique(choices[ind[!is.na(ind)]]),
       missing = requested[is.na(ind)])
}

## Link parameters for a selection
link_query <- function(taxa, traits) {
  encode <- function(x) {
    paste(vapply(x, utils::URLencode, "", reserved = TRUE), collapse = ",")
  }
  paste0("?species=", encode(taxa), "&traits=", encode(short_trait(traits)))
}

## Copies the address of the app with the parameters of the current selection.
## Shows the link instead if the browser does not allow copying.
copy_link_js <- "
  var linkQuery = '';
  Shiny.addCustomMessageHandler('link_query', function(x) { linkQuery = x; });
  function copyLink(button) {
    var url = window.location.origin + window.location.pathname + linkQuery;
    var show = function() { window.prompt('Copy this link:', url); };
    if (!navigator.clipboard) { show(); return; }
    navigator.clipboard.writeText(url).then(function() {
      button.textContent = 'Link copied';
      setTimeout(function() { button.textContent = 'Copy link'; }, 2000);
    }, show);
  }
"

## Ocean theme: navy title bar, blue as in the plots, teal highlights
app_theme <- bs_theme(
  version = 5,
  preset = "shiny",
  primary = "#0072B2",
  info = "#13A89E",
  "navbar-bg" = "#0B2545",
  "bslib-sidebar-bg" = "#F1F6FA",
  "link-hover-color" = "#0E7F78"
) |>
  bs_add_rules("
    body.bslib-page-sidebar > .navbar { border-bottom: 4px solid $info; }
    .nav-tabs .nav-link:hover:not(.active) { color: $link-hover-color; }
  ")


## ui -----------------------------------------------------------
ui <- page_sidebar(

  theme = app_theme,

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
    gap = "0.75rem",

    h4("Taxa"),

    p("Type part of a scientific name to search all 35,000 taxa. The list shows at most 100 matches at a time. You can compare up to 8 taxa."),

    selectizeInput(
      inputId = "taxa",
      label = "Select taxa",
      choices = NULL,
      multiple = TRUE,
      options = list(
        placeholder = "Type a scientific name, e.g. Gadus morhua",
        maxOptions = 100,  ## TODO: 40000 works, but slows everything down... all species can still be found by start typing the name
        maxItems = 8,
        plugins = list("remove_button"),
        create = FALSE
      )
    ),

    actionButton("remove_all_taxa", "Remove all taxa", class = "btn-sm"),

    br(), br(),

    h4("Traits", class = "mt-4"),

    p("Choose the traits to show in the table and plots. The available traits can differ between database versions. Units and descriptions are in the 'Metadata' tab."),

    selectizeInput(
      inputId = "traits",
      label = "Select traits",
      choices = NULL,
      multiple = TRUE,
      options = list(
        placeholder = "Choose or type a trait, e.g. Age at 50% maturity",
        searchField = c("label", "value"),  ## also find original names
        maxOptions = 100,
        plugins = list("remove_button"),
        create = FALSE
      )
    ),

    div(style = "display: flex; gap: 0.5rem;",
        actionButton("select_all_traits", "Select all traits",
                     class = "btn-sm flex-fill"),
        actionButton("remove_all_traits", "Remove all traits",
                     class = "btn-sm flex-fill")),

    br(), br(),

    h4("Database version", class = "mt-4"),

    p("By default the latest version of the fishtrait database is used, but you can also select an older version."),

    selectInput("record_id", "Select database", choices = NULL) ## TODO: caching on server

  ),

  navset_tab(
    id = "tabs",

    nav_panel(
      "Estimates",

      br(),

      h3("Estimates"),

      p("Imputed life-history traits with uncertainty for about 35,000 fish taxa. Choose taxa and traits on the left. New here? See the ",
        actionLink("go_info", "Information tab.")),

      radioButtons(
        inputId = "est_scale",
        label = "Scale",
        choices = c("Natural scale: median (95% interval)" = "natural",
                    "Model scale: estimate (SD)" = "model"),
        selected = "natural",
        inline = TRUE,
        width = "100%"
      ),

      br(),

      ## scrolls sideways if the table is wider than the window
      div(style = "overflow-x: auto;",
          div(style = "width: max-content; margin: 0 auto;",
              tableOutput("est_table")))
    ),

    nav_panel(
      "Univariate plots",

      br(),

      h3("Univariate plots"),

      p("Explore the distribution of each trait visually, and optionally compare distributions across different taxa."),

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

      p("Explore the covariance between two traits visually, and optionally compare covariances across different taxa. All pairwise combinations between a maximum of 4 traits can be displayed at once. The covariance matrices can be downloaded in the 'Download & share' tab."),

      selectizeInput(
        inputId = "traits_bi",
        label = "Select up to 4 traits",
        choices = NULL,
        multiple = TRUE,
        width = "80%",
        options = list(
          placeholder = "Type traits...",
          searchField = c("label", "value"),  ## also find original names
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

      p("Explore quantities calculated from the predicted growth coefficient, asymptotic weight, age at maturity, natural mortality and phi of each taxon. The trait selection in the sidebar does not affect them. The table shows the estimate at the predicted trait values with a 95% interval in brackets; the histograms show the samples behind the intervals. The table can be downloaded in the 'Download & share' tab."),

      p("Note that the intervals only reflect the uncertainty in the predicted traits, not in the life-history model used to calculate the derived quantities (e.g. its fixed slope of the maturity ogive)."),

      div(style = "display: flex; justify-content: center;",
          tableOutput("derived_table")),

      br(),

      div(style = "display: flex; justify-content: center;",
          ## same size as the rendered plot, otherwise it is left-aligned
          plotOutput("plot_derived", width = "1200px", height = "auto"))
      
    ),        

    nav_panel(
      "Download & share",

      br(),

      h3("Download"),

      br(),

      p("Download the results for the selected taxa as a single zip file. It contains:"),

      tags$ul(
        tags$li(strong("README.txt:"), " database version, selected taxa, description of all files and how to cite."),
        tags$li(strong("traits.csv:"), " estimate and standard deviation (SD) of each trait and taxon."),
        tags$li(strong("derived_quantities.csv:"), " estimate and 95% interval of each derived quantity and taxon."),
        tags$li(strong("covariance:"), " folder with the covariance matrix between traits as one csv file per taxon."),
        tags$li(strong("figures:"), " folder with the figures as pdf files.")
      ),

      p("The csv files always include all traits, on the model scale (often log). The figures show the traits currently selected in the sidebar and in the 'Bivariate plots' tab; the univariate and bivariate figures are left out if no traits, or fewer than two traits, are selected there."),

      br(),

      conditionalPanel(
        condition = "input.taxa && input.taxa.length > 0",
        div(style = "display: flex; justify-content: center;",
            downloadButton("download_all", label = "Download all (zip)",
                           class = "btn-primary"))
      ),
      conditionalPanel(
        condition = "!input.taxa || input.taxa.length == 0",
        p(style = "text-align: center;",
          em("Please select at least one taxa to download the results."))
      ),

      br(),

      h3("Share a link"),

      p("Copy a link that opens the app with the current taxa and traits. It always uses the latest database version. See the 'Information' tab for how to write such links yourself."),

      div(style = "display: flex; justify-content: center;",
          tags$button("Copy link", type = "button", class = "btn btn-default",
                      onclick = "copyLink(this)")),
      tags$script(HTML(copy_link_js))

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

      p(strong("Authors: "),
        a("Tobias K. Mildenberger", href = "https://orcid.org/0000-0002-6631-7524",
          target = "_blank"),
        " and ",
        a("James T. Thorson", href = "https://orcid.org/0000-0001-7415-1010",
          target = "_blank")),

      h3("How to read the estimates"),
      p("Each trait is given as a predicted value with predictive uncertainty. ",
        "Many traits are predicted on the log scale, e.g., natural mortality. ",
        "The table in the 'Estimates' tab can show two scales:"),
      tags$ul(
        tags$li(strong("Natural scale:"), " median with the 95% interval in ",
                "brackets. Traits predicted on the log scale are back-transformed; ",
                "all other traits keep their scale."),
        tags$li(strong("Model scale:"), " estimate (predicted mean) with the ",
                "standard deviation (SD) in brackets. Both are on the log scale for ",
                "traits starting with 'log', where the unit in square brackets ",
                "refers to the value before taking the log.")
      ),
      p("The plots and downloads always use the model scale; back-transform log ",
        "traits with exp() to get natural units. The units are listed in the ",
        "'Metadata' tab. Pairwise plots ",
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
      p("App: ", app_citation, a(app_url, href = app_url, target = "_blank")),

      h3("Link to a selection"),
      p("The 'Copy link' button in the 'Download & share' tab gives a link to the current ",
        "selection. You can also write links yourself, e.g., to link to a species ",
        "from another website. Separate several species (up to 8) or traits with ",
        "commas; traits can be left out:"),
      tags$pre("?species=Gadus%20morhua,Clupea%20harengus&traits=age_maturity,natural_mortality"),

      h3("Use the data in R"),
      p("All estimates, including the full covariance matrices, are available ",
        "through the fishtraitR package:"),
      tags$pre("pak::pak(\"fish-trait-network/fishtraitR\")\nlibrary(fishtraitR)\ntraits <- get_traits(\"Gadus morhua\")"),

      h3("Source code and contact"),
      p("App code: ", a("fishtraitViz on GitHub", href = app_url, target = "_blank"),
        ". Report problems or suggest features via GitHub issues. "),

      h3("Development and use of AI"),
      p("Tobias Mildenberger designed the app and developed its first version. ",
        "James Thorson, co-author of the app, contributed ideas, ",
        "feedback and the original plotting code (phylosem). The development of later ",
        "versions were assisted by AI (Claude Code by Anthropic). ",
        "Tobias Mildenberger reviewed and tested all ",
        "changes and is responsible for the app. ",
        "The trait estimates come from the fish-trait-network database.")
      # TODO: contact, funding, acknowledgements
    )

  )

)

## server ---------------------------------------------------------
server <- function(input, output, session) {

  observeEvent(input$go_info, nav_select("tabs", "Information"))

  ## parameters in the link used to open the app
  query <- parseQueryString(isolate(session$clientData$url_search))

  ## parameters for the 'Copy link' button
  observe({
    session$sendCustomMessage("link_query", link_query(input$taxa, input$traits))
  })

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

  ## selection from the link or example when the app opens; the current
  ## selection is kept when changing the version, as far as available
  start_taxa <- link_values(query, "species")
  if (is.null(start_taxa)) start_taxa <- example_taxa
  observe({
    choices <- all_taxa()
    if (is.null(start_taxa)) start_taxa <<- isolate(input$taxa)
    start <- match_names(start_taxa, choices)
    updateSelectizeInput(
      session,
      "taxa",
      choices = choices,
      selected = utils::head(start$found, 8),
      server = TRUE
    )
    if (length(start$missing) > 0) {
      showNotification(paste("Taxa not found in this database version:",
                             paste(start$missing, collapse = ", ")),
                       type = "warning", duration = 15)
    }
    if (length(start$found) > 8) {
      showNotification("Only the first 8 taxa in the link are shown.",
                       type = "warning", duration = 15)
    }
    start_taxa <<- NULL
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
    nm <- unique(fishtraitR:::get_trait_names(input$record_id))
    nm[order(trait_label(nm))]
  })

  ## selection from the link or example when the app opens; the current
  ## selection is kept when changing the version, as far as available
  start_traits <- link_values(query, "traits")
  if (is.null(start_traits)) start_traits <- example_traits
  observe({
    choices <- all_traits()
    if (is.null(start_traits)) start_traits <<- isolate(input$traits)
    start <- match_names(start_traits, choices)
    updateSelectizeInput(
      session,
      "traits",
      choices = trait_choices(choices),
      selected = start$found,
      server = TRUE
    )
    if (length(start$missing) > 0) {
      showNotification(paste("Traits not found in this database version:",
                             paste(start$missing, collapse = ", ")),
                       type = "warning", duration = 15)
    }
    start_traits <<- NULL
  })

  observeEvent(input$select_all_traits, {
    updateSelectizeInput(
      session,
      "traits",
      choices = trait_choices(all_traits()),
      selected = all_traits(),
      server = TRUE
    )
  })

  observeEvent(input$remove_all_traits, {
    updateSelectizeInput(
      session,
      "traits",
      choices = trait_choices(all_traits()),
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
      choices = trait_choices(input$traits),
      selected = input$traits[seq_len(maxi)],
      server = TRUE
    )
  })


  ## get results -------------------------------------------------------
  results <- reactive({
    req(dataset(), input$taxa)
    ## after changing the version, the selection can briefly contain names that
    ## do not exist in the new version
    taxa <- intersect(input$taxa, all_taxa())
    req(length(taxa) > 0)
    load_traits(taxa, input$record_id)
  })

  sel_traits <- reactive(intersect(input$traits, all_traits()))
  sel_traits_bi <- reactive(intersect(input$traits_bi, all_traits()))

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
      est$Traits <- trait_label(est$Traits, "model")
      return(est)
    }

    ## quantiles can be back-transformed directly, SDs cannot
    is_log <- is_log_trait(est$Traits)
    back <- function(x) format_signif3(ifelse(is_log, exp(x), x))
    z <- stats::qnorm(0.975)
    est[-1] <- Map(function(e, s) {
      paste0(back(e), " (", back(e - z * s), " \u2013 ", back(e + z * s), ")")
    }, est[-1], sd[-1])
    est$Traits <- trait_label(est$Traits, "natural")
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

    req(length(sel_traits()) >= 1)
    draw_uni(res, sel_traits())

  }, height = function() fig_height(length(sel_traits()), length(input$taxa)), width = 1200)


  output$plot_bi <- renderPlot({
    validate(need(length(input$traits) >= 1,
                  "Please select at least one trait to display bivariate plots."))

    validate(need(length(input$taxa) >= 1,
                  "Please select at least one taxa to display bivariate plots."))

    res <- results()

    validate(need(length(input$traits_bi) >= 2,
                  "Please select at least two traits to display bivariate plots (max 4)."))

    req(res)

    req(length(sel_traits_bi()) >= 2)
    draw_bi(res, sel_traits_bi())

  }, height = function() fig_height(choose(length(sel_traits_bi()), 2), length(input$taxa)),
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

  }, height = function() fig_height(nrow(derived_info), length(input$taxa), 2),
  width = 1200)


  ## traits_env <- get(".traits_env", envir = asNamespace("fishtraitR"))

  ## download -----------------------------------------------------------
  output$download_all <- downloadHandler(
    filename = function() {
      paste0("fishtraits_", format(Sys.time(), "%Y%m%d"), ".zip")
    },
    content = function(file) {
      res <- results()
      req(res)
      taxa <- colnames(res$est)

      tmp <- tempfile()
      dir.create(file.path(tmp, "covariance"), recursive = TRUE)
      dir.create(file.path(tmp, "figures"))
      on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

      ## data: all traits, independent of the selection
      traits <- do.call(rbind, lapply(seq_along(taxa), function(i) {
        data.frame(taxa = taxa[i],
                   trait = rownames(res$est),
                   label = trait_label(rownames(res$est)),
                   unit = trait_unit(rownames(res$est)),
                   est = unname(res$est[, i]),
                   sd = unname(sqrt(diag(res$cov[, , i]))))
      }))
      write.csv(traits, file.path(tmp, "traits.csv"), row.names = FALSE)
      write.csv(derived_est(), file.path(tmp, "derived_quantities.csv"),
                row.names = FALSE)
      for (i in seq_along(taxa)) {
        name <- gsub("[^A-Za-z0-9._-]+", "_", taxa[i])
        write.csv(res$cov[, , i],
                  file.path(tmp, "covariance", paste0(name, ".csv")))
      }

      ## figures: selected traits, same size as in the app (72 pixels per inch)
      save_pdf <- function(name, height, draw) {
        grDevices::pdf(file.path(tmp, "figures", name), width = 1200 / 72,
                       height = height / 72)
        on.exit(grDevices::dev.off(), add = TRUE)
        draw()
      }
      if (length(sel_traits()) >= 1) {
        save_pdf("univariate.pdf", fig_height(length(sel_traits()), length(input$taxa)),
                 function() draw_uni(res, sel_traits()))
        if (length(sel_traits_bi()) >= 2) {
          save_pdf("bivariate.pdf",
                   fig_height(choose(length(sel_traits_bi()), 2), length(input$taxa)),
                   function() draw_bi(res, sel_traits_bi()))
        }
      }
      save_pdf("derived_quantities.pdf",
               fig_height(nrow(derived_info), length(taxa), 2),
               function() draw_derived(derived(), derived_info))

      writeLines(readme_text(taxa, version_info(input$record_id)),
                 file.path(tmp, "README.txt"), useBytes = TRUE)

      ## relative paths, to keep the folders in the zip file
      old_wd <- setwd(tmp)
      on.exit(setwd(old_wd), add = TRUE, after = FALSE)
      utils::zip(zipfile = file, files = list.files("."), flags = "-r9Xq")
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
