args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript launch.R [test-port]", call. = FALSE)
arg <- if (length(args)) args[[1]] else "7104"
port <- suppressWarnings(as.integer(arg))
if (is.na(port) || as.character(port) != arg || port < 1024L || port > 65535L ||
    port %in% c(7098L, 7100L)) {
  stop("Choose an unprivileged test port other than 7098 or 7100.", call. = FALSE)
}
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this launcher with Rscript.", call. = FALSE)
root <- dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE))
app <- file.path(root, "app")
if (!file.exists(file.path(app, "app.R"))) stop("The bundled application is missing.", call. = FALSE)
for (pkg in c("shiny", "jsonlite", "digest", "htmltools", "httpuv")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop(paste("Missing required R package:", pkg), call. = FALSE)
}
if (!nzchar(Sys.getenv("ATLAS_LANGUAGE_MODE"))) Sys.setenv(ATLAS_LANGUAGE_MODE = "public-en")
shiny::runApp(appDir = app, host = "127.0.0.1", port = port, launch.browser = FALSE)
