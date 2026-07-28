suppressPackageStartupMessages({
  library(yaml)
})

load_config <- function(path = "config.yaml", root = NULL) {
  if (!file.exists(path) && !is.null(root)) path <- file.path(root, "config.yaml")
  if (!file.exists(path)) stop("config.yaml not found at ", path)
  cfg <- yaml::read_yaml(path)
  proj_root <- cfg$project$root
  resolve_paths <- function(x) {
    if (is.list(x)) {
      lapply(x, resolve_paths)
    } else if (is.character(x) && length(x) == 1 &&
               grepl("^(data|results|scripts|logs|docs)/", x)) {
      file.path(proj_root, x)
    } else {
      x
    }
  }
  cfg$data     <- resolve_paths(cfg$data)
  cfg$processed <- resolve_paths(cfg$processed)
  cfg
}
