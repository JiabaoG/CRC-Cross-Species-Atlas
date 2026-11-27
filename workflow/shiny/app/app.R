library(shiny)

options(shiny.host = "127.0.0.1", shiny.sanitize.errors = TRUE)

# Keep all program identifiers, score strings and record counts in their frozen form.
coverage_fields <- c("model", "lineage", "n_source", "n_eligible", "n_calibrated", "composition_n")
program_fields <- c("lineage", "program", "scale", "version", "cell_layer_version")
score_version <- "fixed_human_reference_rZ_all30_20261126"
score_fields <- c("model", "lineage", "program", "score", "scale", "n_records", "missing_reason", "version")
lineages <- c("TAM", "Fibroblast", "Epithelial", "T", "B", "Endothelial")
required_files <- c("coverage.tsv", "programs.tsv", "figure6.tsv", "figure3_program_info.json",
                    "model_sources.tsv", "homepage_about.json")

check_data <- function(ok, message) {
  if (!isTRUE(ok)) stop(message, call. = FALSE)
}

one_string <- function(value) {
  is.character(value) && length(value) == 1L && !is.na(value) && nzchar(value)
}

verify_data_manifest <- function() {
  path <- file.path(payload_dir, "DEV_DATA_MANIFEST.json")
  check_data(file.exists(path), "The internal development data manifest is missing.")
  manifest <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  check_data(is.list(manifest) && isTRUE(manifest$format == 1L) &&
               is.list(manifest$files) && !anyDuplicated(names(manifest$files)) &&
               setequal(names(manifest$files), required_files),
             "The development data manifest does not match the application schema.")
  for (filename in required_files) {
    file <- file.path(payload_dir, filename)
    expected <- manifest$files[[filename]]
    check_data(file_test("-f", file) && one_string(expected) && grepl("^[0-9a-f]{64}$", expected),
               paste("A required data file or checksum is missing:", filename))
    check_data(identical(digest::digest(file = file, algo = "sha256", serialize = FALSE), expected),
               paste("A development input failed its checksum:", filename))
  }
}

read_summary <- function(filename, columns) {
  tab <- read.delim(file.path(payload_dir, filename), sep = "\t", quote = "", colClasses = "character",
                    comment.char = "", check.names = FALSE, na.strings = character(),
                    fileEncoding = "UTF-8", stringsAsFactors = FALSE)
  check_data(identical(names(tab), columns), "The frozen summary fields do not match the application schema.")
  check_data(!any(grepl("\\p{Han}", unlist(tab, use.names = FALSE), perl = TRUE)),
             "A frozen summary has unexpected non-English text.")
  tab
}

integers <- function(x, allow_missing = FALSE) {
  missing <- is.na(x) | x %in% c("", "NA")
  value <- suppressWarnings(as.numeric(x))
  valid <- is.finite(value) & value >= 0 & value <= .Machine$integer.max & value == floor(value)
  check_data(all((allow_missing & missing) | (!missing & valid)), "A sample-record count is invalid.")
  result <- as.integer(value)
  result[missing] <- NA_integer_
  result
}

check_keys <- function(data, fields) {
  key <- data[fields]
  check_data(!anyNA(key) && all(vapply(key, function(x) all(nzchar(x)), logical(1))) &&
               !anyDuplicated(key), "A model, lineage or program identifier is missing or duplicated.")
}

rows_for_json <- function(data) {
  unname(lapply(seq_len(nrow(data)), function(i) {
    lapply(data, function(column) {
      value <- column[[i]]
      if (is.na(value)) return(NULL)
      value
    })
  }))
}

read_program_info <- function(programs) {
  info <- jsonlite::fromJSON(file.path(payload_dir, "figure3_program_info.json"), simplifyVector = FALSE)
  check_data(is.list(info) && setequal(names(info), c("version", "programs")) &&
               one_string(info$version) && is.list(info$programs) && length(info$programs) == nrow(programs),
             "Program information does not match the release schema.")
  each <- function(row) {
    is.list(row) && setequal(names(row), c("lineage", "program", "genes", "supported", "testedNoSupport", "unassessed")) &&
      all(vapply(row[c("lineage", "program", "genes")], one_string, logical(1))) &&
      is.list(row$supported) &&
      all(vapply(row$supported, function(item) {
        is.list(item) && setequal(names(item), c("category", "type")) &&
          all(vapply(item, one_string, logical(1)))
      }, logical(1))) &&
      all(vapply(row[c("testedNoSupport", "unassessed")], function(number) {
        is.numeric(number) && length(number) == 1L && is.finite(number) && number >= 0 && number == floor(number)
      }, logical(1))) &&
      length(row$supported) + row$testedNoSupport + row$unassessed == 10L
  }
  check_data(all(vapply(info$programs, each, logical(1))), "A program information entry is invalid.")
  keys <- vapply(info$programs, function(row) paste(row$lineage, row$program, sep = "\t"), character(1))
  check_data(!anyDuplicated(keys) && setequal(keys, paste(programs$lineage, programs$program, sep = "\t")) &&
               !any(grepl("\\p{Han}", unlist(info, use.names = FALSE), perl = TRUE)),
             "Program information has unexpected keys or non-English text.")
  info
}

read_payload <- function() {
  coverage <- read_summary("coverage.tsv", coverage_fields)
  check_keys(coverage, c("model", "lineage"))
  for (field in c("n_source", "n_eligible", "n_calibrated", "composition_n")) {
    coverage[[field]] <- integers(coverage[[field]])
  }
  check_data(nrow(coverage) == 102L && length(unique(coverage$model)) == 17L &&
               setequal(unique(coverage$lineage), lineages) &&
               all(coverage$n_calibrated <= coverage$n_eligible &
                     coverage$n_eligible <= coverage$n_source &
                     coverage$n_source <= coverage$composition_n),
             "Record coverage differs from the frozen Figure 6 design.")

  programs <- read_summary("programs.tsv", program_fields)
  check_keys(programs, c("lineage", "program"))
  program_numbers <- table(factor(programs$lineage, levels = lineages))
  check_data(nrow(programs) == 30L && all(as.integer(program_numbers) == c(9L, 5L, 4L, 6L, 3L, 3L)) &&
               all(programs$scale == "rZ" & programs$version == score_version & nzchar(programs$cell_layer_version)), "The program catalog differs from the frozen Figure 6 design.")

  scores <- read_summary("figure6.tsv", score_fields)
  check_keys(scores, c("model", "lineage", "program"))
  scores$n_records <- integers(scores$n_records)
  coverage_index <- match(paste(scores$model, scores$lineage, sep = "\t"),
                          paste(coverage$model, coverage$lineage, sep = "\t"))
  program_index <- match(paste(scores$lineage, scores$program, sep = "\t"),
                         paste(programs$lineage, programs$program, sep = "\t"))
  check_data(!anyNA(coverage_index) && !anyNA(program_index), "A score key is absent from the coverage or program catalog.")
  missing <- is.na(scores$score) | scores$score %in% c("", "NA")
  check_data(all(scores$scale == programs$scale[program_index] &
                 scores$version == programs$version[program_index]),
             "Score scales or calibration versions differ from the frozen program catalog.")

  score_value <- suppressWarnings(as.numeric(scores$score))
  score_count <- coverage$n_calibrated[coverage_index]
  check_data(all(missing | is.finite(score_value)) &&
               all(missing == (score_count == 0L)) &&
               all(scores$n_records == score_count), "A score or count differs from the frozen coverage table.")
  check_data(nrow(scores) == 510L && sum(!missing) == 486L && sum(missing) == 24L &&
               identical(nzchar(scores$missing_reason), missing),
             "Figure 6c requires 510 entries with 486 finite scores and 24 annotated missing positions.")

  scores$score[missing] <- NA_character_
  program_info <- read_program_info(programs)
  model_sources <- read_summary("model_sources.tsv", c("model", "dataset"))
  check_keys(model_sources, "model")
  check_data(setequal(coverage$model, model_sources$model) && all(nzchar(model_sources$dataset)),
             "Model provenance keys differ from the frozen model catalog.")
  source_labels <- c(CT26 = "GSE306871", MC38_Sham = "In-house data. Public accession pending.")
  has_source_label <- model_sources$dataset %in% names(source_labels)
  model_sources$dataset[has_source_label] <- unname(source_labels[model_sources$dataset[has_source_label]])
  about_fields <- c("analysis_visualization", "research_guidance", "research_unit")
  about <- jsonlite::fromJSON(file.path(payload_dir, "homepage_about.json"), simplifyVector = FALSE)
  check_data(is.list(about) && setequal(names(about), about_fields) &&
               all(vapply(about, function(value) is.character(value) && length(value) == 1L,
                          logical(1))) && !any(grepl("\\p{Han}", unlist(about), perl = TRUE)),
             "The About metadata must use the existing English display fields.")
  list(coverage = rows_for_json(coverage), programs = rows_for_json(programs),
       scores = rows_for_json(scores), full = TRUE, programInfo = program_info,
       modelSources = rows_for_json(model_sources), about = about)
}

# Use only an explicitly configured, reviewed aggregate payload directory.
# Keep the payload outside the browser-served directory.
configured_payload <- trimws(Sys.getenv("CRC_SHINY_PAYLOAD_DIR", unset = ""))
if (nzchar(configured_payload)) {
  check_data(dir.exists(configured_payload), "CRC_SHINY_PAYLOAD_DIR is missing.")
  payload_dir <- normalizePath(configured_payload, mustWork = TRUE)
  web_root <- normalizePath("www", mustWork = TRUE)
  check_data(!identical(payload_dir, web_root) &&
               !startsWith(payload_dir, paste0(web_root, "/")),
             "CRC_SHINY_PAYLOAD_DIR must be outside the served www directory.")
  verify_data_manifest()
  payload <- read_payload()
} else {
  payload <- list(full = FALSE, state = "approved_payload_required")
}
shell <- paste(readLines(file.path("www", "shell.html"), encoding = "UTF-8", warn = FALSE), collapse = "\n")

ui <- bootstrapPage(
  title = "CRC Cross-Species Single-Cell Atlas",
  tags$head(
    tags$link(rel = "icon", type = "image/svg+xml",
              href = paste0("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E",
                            "%3Crect width='32' height='32' rx='7' fill='%236a5686'/%3E",
                            "%3Cpath d='M8 10h16M8 16h16M8 22h16M10 8v16M16 8v16M22 8v16' stroke='%23ede7f6' stroke-width='2'/%3E%3C/svg%3E")),
    tags$link(rel = "stylesheet", href = "style.css?v=frozen-ui-v5"),
    tags$link(rel = "stylesheet", href = "program_matrix/matrix.css?v=frozen-ui-v5"),
    tags$link(rel = "stylesheet", href = "i18n/language.css?v=frozen-ui-v5"),
    tags$script(src = "i18n/mode.js"),
    tags$script(src = "i18n/messages.js?v=frozen-ui-v5"),
    tags$script(src = "i18n/i18n.js?v=frozen-ui-v5"),
    tags$script(src = "model.js?v=frozen-ui-v5"),
    tags$script(src = "program_matrix/matrix.js?v=frozen-ui-v5"),
    tags$script(src = "umap/assets/atlas-release.js?v=frozen-ui-v5"),
    tags$script(src = "primary-gep-notes.js?v=frozen-ui-v5"),
    tags$script(src = "viewer.js?v=frozen-ui-v5"),
    tags$script(src = "umap/bridge.js?v=frozen-ui-v5"),
    tags$script(src = "umap/nav.js?v=frozen-ui-v5"),
    tags$script(src = "umap/gep-entry.js?v=frozen-ui-v5"),
    tags$link(rel = "stylesheet", href = "umap/human-nav.css?v=frozen-ui-v5"),
    tags$script(src = "umap/human-nav.js?v=frozen-ui-v5"),
    tags$script(src = "resource-pages.js?v=frozen-ui-v5")
  ),
  htmltools::HTML(shell)
)

development_loopback_session <- function(request) {
  isTRUE(request$REMOTE_ADDR %in% c("127.0.0.1", "::1", "::ffff:127.0.0.1")) &&
    one_string(request$HTTP_HOST) &&
    grepl("^(127\\.0\\.0\\.1|localhost|\\[::1\\])(:[0-9]+)?$", request$HTTP_HOST) &&
    is.null(request$HTTP_X_FORWARDED_FOR) && is.null(request$HTTP_FORWARDED)
}

server <- function(input, output, session) {
  observeEvent(input$request_atlas, {
    body <- if (development_loopback_session(session$request)) payload else
      list(full = FALSE, state = "local_connection_required")
    session$sendCustomMessage("atlas_data", body)
  }, ignoreNULL = TRUE)
}

# The same non-cached UI setting is used by the main page and both standalone maps.
language_mode <- Sys.getenv("ATLAS_LANGUAGE_MODE", unset = "public-en")
if (!language_mode %in% c("public-en", "bilingual")) {
  stop("ATLAS_LANGUAGE_MODE must be public-en or bilingual.", call. = FALSE)
}
atlas_app <- shinyApp(ui, server)
ui_handler <- atlas_app$httpHandler
atlas_app$httpHandler <- function(request) {
  if (identical(request$PATH_INFO, "/i18n/mode.js")) {
    return(shiny::httpResponse(
      content_type = "application/javascript; charset=UTF-8",
      content = paste0("window.AtlasLanguageMode = ", jsonlite::toJSON(language_mode, auto_unbox = TRUE), ";"),
      headers = list(`Cache-Control` = "no-store")
    ))
  }
  ui_handler(request)
}
atlas_app
