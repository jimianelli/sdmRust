# Run from the repository root. An optional argument supplies a local copy of the RDA.
library(dplyr)
library(sf)

pollock_age_rows <- function(source_file = NULL) {
  revision <- "1226c3d8fc42d40b4ef93525f455e9ce1e1f6d7b"
  filename <- "bering_sea_pollock_ages.rda"
  if (is.null(source_file)) {
    source_file <- tempfile(fileext = ".rda")
    url <- paste("https://raw.githubusercontent.com/vast-lib/tinyVAST", revision,
                 "data", filename, sep = "/")
    download.file(url, source_file, mode = "wb")
  }
  stopifnot(digest::digest(file = source_file, algo = "sha256") ==
              "f0519069140d7e112e190190f9a6897fd495b347479b47a50acdea860647d770")
  input <- new.env(parent = emptyenv())
  load(source_file, envir = input)
  input$bering_sea_pollock_ages
}

pollock_sites <- function(source_file = NULL) {
  survey <- filter(pollock_age_rows(source_file), Year == 2023L)
  stopifnot(nrow(survey) > 0L, all(is.finite(as.matrix(survey))),
            all(survey$Abundance_per_hectare >= 0), all(survey$Age %in% 1:15),
            !anyDuplicated(survey[c("Lon", "Lat", "Age")]),
            all(count(survey, Lon, Lat)$n == 15L))

  # Table 16, 2023 bottom-trawl survey mean kg per fish at ages 1 to 15+:
  # https://github.com/noaa-afsc/EBS_pollock/blob/27ed5f740310c9fff8ac963e08d9ed4c069af6a0/safe-report/tables/021-tbl-bts-historical-weights.csv
  kg_per_fish <- c(0.015, 0.106, 0.283, 0.416, 0.536, 0.657, 0.812, 0.955,
                   0.968, 1.013, 1.179, 1.200, 1.414, 1.759, 1.487)
  sites <- survey |>
    mutate(kg_ha = Abundance_per_hectare * kg_per_fish[Age]) |>
    summarise(younger = sum(kg_ha[Age <= 3L]),
              older = sum(kg_ha[Age >= 4L]), .by = c(Lon, Lat)) |>
    arrange(Lat, Lon)
  pollock_xy(sites)
}

pollock_xy <- function(sites) {
  crs <- AKsf::proj_aksf()
  xy <- sites |> st_as_sf(coords = c("Lon", "Lat"), crs = 4326) |>
    st_transform(crs) |> st_coordinates()
  mutate(sites, X = xy[, "X"] / 1000, Y = xy[, "Y"] / 1000)
}

pollock_mesh <- function(sites) sdmRust::make_mesh(sites, c("X", "Y"), cutoff = 70)
groups <- c(younger = "Ages 1–3", older = "Ages 4–15")

fit_group <- function(group, sites, mesh) {
  data <- mutate(sites, observed = .data[[group]])
  fit <- sdmRust::sdmRust(observed ~ 1, data = data, mesh = mesh,
                         family = sdmRust::tweedie(link = "log"))
  estimates <- predict(fit)
  inner <- fit$objective$diagnostics(fit$model$par)[["inner_score"]]
  min_eigen <- min(eigen(fit$hessian, symmetric = TRUE, only.values = TRUE)$values)
  stopifnot(fit$model$convergence == 0L, fit$max_gradient < 1e-4,
            inner < 1e-4, fit$pos_def_hessian, min_eigen > 0,
            is.finite(fit$model$objective), length(estimates) == nrow(data),
            all(is.finite(estimates) & estimates > 0))
  peak <- which.max(estimates)
  diagnostics <- tibble(
    age_group = groups[[group]], locations = nrow(data), vertices = ncol(mesh$A_st),
    zeros = sum(data$observed == 0), optimizer_code = fit$model$convergence,
    max_gradient = fit$max_gradient, inner_score = inner, min_hessian_eigenvalue = min_eigen,
    marginal_nll = fit$model$objective, survey_max_kg_ha = max(data$observed),
    fitted_max_kg_ha = estimates[peak], fitted_peak_lat = data$Lat[peak],
    fitted_peak_lon = data$Lon[peak]
  )
  # The spatial-only fit stores vertex modes in solver order. Recover mesh order.
  prepared <- fit$objective$prepared
  field <- numeric(prepared$m)
  field[prepared$perm] <- tail(fit$objective$diagnostics(fit$model$par), prepared$m)
  intercept <- unname(coef(fit)[1])
  at_sites <- exp(intercept + as.numeric(fmesher::fm_basis(
    mesh$mesh, loc = as.matrix(sites[c("X", "Y")])) %*% field))
  error <- max(abs(at_sites / estimates - 1))
  stopifnot(error < 1e-8)
  list(field = field, intercept = intercept,
       diagnostics = mutate(diagnostics, projection_relative_error = error))
}

# Build grids in scratch space. GMT_BIN can select a specific GMT 6 installation.
gmt_bin <- Sys.getenv("GMT_BIN", unset = "gmt")
gmt <- function(..., stdout = "") {
  status <- system2(gmt_bin, shQuote(c(...)), stdout = stdout)
  if (status != 0L) stop("GMT command failed: ", paste(c(...), collapse = " "))
}
write_xyz <- function(x, file) {
  write.table(x, file = file, quote = FALSE, row.names = FALSE, col.names = FALSE)
}

draw_maps <- function(sites, mesh, fits, out) {
  scratch <- tempfile("sdmrust-gmt-")
  dir.create(scratch)
  previous_dir <- setwd(scratch)
  on.exit(setwd(previous_dir))
  Sys.setenv(GMT_USERDIR = scratch, GMT_SESSION_NAME = paste0("sdmrust", Sys.getpid()))
  gmt("--version", stdout = "gmt-version.txt")
  stopifnot(startsWith(readLines("gmt-version.txt"), "6."))
  region <- "-R-180/-156/54/66"
  spacing <- "-I0.10/0.05"
  projection <- "-JB-168/59/55/65/11c"

  # AKsf's GMT export uses longitude/latitude and retains polygon holes.
  # Supplement its Alaska land layer with the opposite shore at Bering Strait.
  shore <- AKsf::get_coast(proj = NULL)
  russia <- maps::map("world", "Russia", fill = TRUE, plot = FALSE, wrap = c(0, 360)) |>
    st_as_sf() |> st_geometry()
  # Cut the unwrapped map at 180 before returning to signed longitudes.
  source_crs <- st_crs(russia)
  russia <- russia |> st_set_crs(NA) |> st_make_valid() |>
    st_crop(xmin = 180, ymin = 53, xmax = 205, ymax = 67)
  russia <- st_set_crs(russia + c(-360, 0), source_crs) |> st_transform(st_crs(shore))
  AKsf::write_gmt(shore, "alaska.gmt")
  AKsf::write_gmt(st_as_sf(russia), "chukotka.gmt")
  for (layer in c("alaska", "chukotka")) {
    gmt("grdmask", paste0(layer, ".gmt"), region, spacing, "-fg",
        "-N1/NaN/NaN", paste0("-G", layer, ".nc"))
  }
  gmt("grdmath", "alaska.nc", "chukotka.nc", "MUL", "=", "ocean.nc")
  # Check two inland points and an open-shelf point in the exported mask.
  writeLines(c("-161.75 60.80", "-165.40 64.60", "-170.0 58.0"), "mask-test.xy")
  gmt("grdtrack", "mask-test.xy", "-Gocean.nc", "-nn", stdout = "mask-test.xyz")
  stopifnot(identical(read.table("mask-test.xyz")[[3]], c(NaN, NaN, 1)))
  write_xyz(transmute(sites, Lon, Lat, present = 1), "stations.xyz")
  neighbor <- c(region, spacing, "-fg", "-S60k", "-N4+m3")
  gmt("nearneighbor", "stations.xyz", neighbor, "-Gcoverage.nc")
  gmt("grdmath", "coverage.nc", "ocean.nc", "MUL", "=", "wet.nc")
  gmt("grd2xyz", "wet.nc", "-s", stdout = "wet.xyz")
  nodes <- read.table("wet.xyz", col.names = c("Lon", "Lat", "wet"))
  node_xy <- nodes |> st_as_sf(coords = c("Lon", "Lat"), crs = 4326) |>
    st_transform(AKsf::proj_aksf()) |> st_coordinates()
  basis <- fmesher::fm_basis(mesh$mesh, loc = node_xy / 1000)
  inside <- abs(Matrix::rowSums(basis) - 1) < 1e-8
  nodes <- nodes[inside, ]
  basis <- basis[inside, , drop = FALSE]
  stopifnot(nrow(nodes) > nrow(sites), all(nodes$wet == 1))
  write_xyz(nodes, "domain.xyz")
  gmt("xyz2grd", "domain.xyz", region, spacing, "-fg", "-Gdomain.nc")
  for (group in names(groups)) {
    write_xyz(transmute(sites, Lon, Lat, rate = .data[[group]]), "catch.xyz")
    gmt("nearneighbor", "catch.xyz", neighbor, "-Gcatch.nc")
    gmt("grdmath", "catch.nc", "domain.nc", "MUL", "=", paste0("observed-", group, ".nc"))
    model <- fits[[group]]
    rate <- exp(model$intercept + as.numeric(basis %*% model$field))
    stopifnot(all(is.finite(rate) & rate > 0))
    write_xyz(transmute(nodes, Lon, Lat, rate = rate), "fit.xyz")
    gmt("xyz2grd", "fit.xyz", region, spacing, "-fg", paste0("-Gfitted-", group, ".nc"))
  }

  # Equal distances on the colorbar represent doublings. The display limits are
  # reciprocal factors of the reference. Model fits and summaries keep raw kg/ha.
  references <- c(younger = 10, older = 100)
  limits <- c(-6, 6)
  # RGB interpolation gives both panels an exact white at log2(factor) = 0.
  knots <- c(-6, -3, -1, 0, 1, 3, 6)
  colors <- c("5/48/97", "33/102/172", "146/197/222", "255/255/255",
              "244/165/130", "178/24/43", "103/0/31")
  writeLines(c(paste(head(knots,-1), head(colors,-1), tail(knots,-1), tail(colors,-1)),
               "B 5/48/97", "F 103/0/31", "N 205/206/206"), "pollock.cpt")
  ticks <- -6:6
  tick_labels <- ifelse(ticks < 0, paste0("1/", 2^abs(ticks)), as.character(2^ticks))
  writeLines(paste(ticks, "a", tick_labels), "factor-ticks.txt")
  writeLines("-159.0 62.0 Alaska", "labels.txt")
  titles <- c(observed = "2023 Bering Sea pollock | Survey-derived biomass",
              fitted = "2023 Bering Sea pollock | Fitted biomass")
  rows <- list()
  for (surface in names(titles)) {
    gmt("begin", surface, "png", "E240,A+m0.15c")
    gmt("set", "MAP_FRAME_TYPE", "plain", "FORMAT_GEO_MAP", "dddF",
        "FONT_TITLE", "13p,Helvetica-Bold", "FONT_HEADING", "17p,Helvetica-Bold",
        "FONT_ANNOT_PRIMARY", "8p", "FONT_LABEL", "10p",
        "MAP_FRAME_PEN", "0.6p,gray40", "MAP_GRID_PEN_PRIMARY", "0.18p,gray81",
        "MAP_TITLE_OFFSET", "5p", "MAP_HEADING_OFFSET", "16p",
        "MAP_TICK_LENGTH_PRIMARY", "2p")
    gmt("subplot", "begin", "1x2", "-Fs11c/0", region, projection,
        "-M0.32c", "-Scb+t", "-Srl", paste0("-T", titles[[surface]]))
    for (i in seq_along(groups)) {
      group <- names(groups)[i]
      reference <- references[[group]]
      writeLines(paste(reference * 2^ticks, "C"), "levels.txt")
      grid <- paste0(surface, "-", group, ".nc")
      gmt("grd2xyz", grid, "-s", stdout = "check.xyz")
      values <- read.table("check.xyz", col.names = c("Lon", "Lat", "rate"))
      stopifnot(isTRUE(all.equal(values[1:2], nodes[1:2], check.attributes = FALSE)),
                all(is.finite(values$rate) & values$rate >= 0))
      rows[[length(rows) + 1L]] <- tibble(surface, age_group = groups[[group]],
        nodes = nrow(values), min_kg_ha = min(values$rate), max_kg_ha = max(values$rate),
        nodes_at_or_above_100 = sum(values$rate >= 100), reference_kg_ha = reference,
        nodes_at_or_above_reference = sum(values$rate >= reference))
      display <- transmute(values, Lon, Lat, z = pmin(limits[2], log2(
        pmax(rate / reference, 2^limits[1]))))
      write_xyz(display, "display.xyz")
      gmt("xyz2grd", "display.xyz", region, spacing, "-fg", "-Gdisplay.nc")
      gmt("subplot", "set", paste0("0,", i - 1))
      gmt("basemap", region, projection, "-Bxa5f1g5", "-Bya2f1g2",
          paste0(c("-BWSne", "-BwSne")[i], "+g205/206/206+t",
                 c("Ages 1-3", "Ages 4-15")[i], "  (1 = ", reference, " kg/ha)"))
      gmt("grdimage", "display.nc", "-Cpollock.cpt", "-Q", "-nl", "-E240")
      gmt("grdcontour", grid, "-Clevels.txt", "-W0.22p,gray28@40")
      if (min(values$rate) < reference && max(values$rate) > reference) {
        gmt("grdcontour", grid, paste0("-C", reference, ","), "-W0.85p,white")
      }
      for (layer in c("alaska.gmt", "chukotka.gmt")) {
        gmt("plot", layer, "-G230/227/217", "-W0.32p,138/135/125")
      }
      gmt("text", "labels.txt", "-F+f9p,Helvetica-Oblique,93/90/81")
    }
    gmt("subplot", "end")
    gmt("colorbar", "-Cpollock.cpt", "-DJBC+w17c/0.34c+h+o0c/0.75c+e",
        "-Bpxcfactor-ticks.txt+lBiomass as a multiple of the age-group reference")
    gmt("end")
    stopifnot(file.copy(paste0(surface, ".png"), out, overwrite = TRUE))
  }
  bind_rows(rows)
}
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L) stop("Supply at most one path to the tinyVAST RDA")
  sites <- pollock_sites(if (length(args)) args[[1L]])
  mesh <- pollock_mesh(sites)
  fits <- lapply(names(groups), fit_group, sites = sites, mesh = mesh)
  names(fits) <- names(groups)
  out <- file.path("results", "bering-pollock-maps")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  out <- normalizePath(out)
  grid_summary <- draw_maps(sites, mesh, fits, out)
  diagnostics <- bind_rows(lapply(fits, "[[", "diagnostics"))
  write.csv(diagnostics, file.path(out, "fit-summary.csv"), row.names = FALSE)
  write.csv(grid_summary, file.path(out, "grid-summary.csv"), row.names = FALSE)
  print(diagnostics, width = Inf)
  print(grid_summary)
}
