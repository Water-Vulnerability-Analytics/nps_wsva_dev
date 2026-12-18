#' @title Storm surge exposure: projected change in the 10-year storm surge
#'
#' @description
#' Scores each water supply that a storm surge can reach by the projected
#' change in the 10-year return period storm surge at the nearest station in
#' the Muis et al. (2023) CMIP6 dataset: future (2021-2050) minus reference
#' (1985-2014), in meters. Our `reference_*` columns are 1985-2014, the
#' product's present-day period; the paper calls 1951-1980 its reference.
#'
#' **Exposure test.** A supply is exposed (`surge_exposed = TRUE`) if a
#' storm surge hazard map floods it:
#' * inside the national NHC SLOSH map (Atlantic and Gulf coasts): the cell
#'   under the supply is wet in the Category 3 map (MOM, high tide), as in the
#'   NPS Coastal Hazards protocol (Peek et al. 2022);
#' * inside the Southern California SLOSH map, which goes up to Category 2:
#'   any cell within 100 m of the supply is wet in the Category 2 map;
#' * outside both maps (the rest of the Pacific coast), or inside the national
#'   map where SLOSH wasn't run (e.g. Dry Tortugas): no map exists, so the
#'   supply is exposed if it is at or below 5 m and within 5 km of the
#'   shoreline (`coast_elev_m` and `coast_dist_m` from
#'   [process_coastal_geometry()]). A supply missing from that table is not
#'   exposed.
#'
#' The national map codes dry and unmodelled cells the same way. A supply is
#' taken as unmodelled if the Category 3 map has no wet or levee cell within
#' about 3 km of it: where the model was run, some ground that close to a low
#' supply near the shore is flooded.
#'
#' Wet means a cell value of 1 to 21 (feet of inundation above ground; 21 is
#' "more than 20 feet"). Levee cells (99) and dry or unmodelled cells (255)
#' are not wet. Which map applies is decided by the map's extent.
#'
#' **Change in surge.** At each station the change is the 75th percentile of
#' the 4 models (CMCC-CM2-VHR4, EC-Earth3P-HR, HadGEM3-GC31-HM and
#' HadGEM3-GC31-HM-SST), taken as the second-highest model's change
#' (`quantile(type = 1)`). This gives a high-end value that the single
#' highest model never sets, so CMCC-CM2-VHR4, which runs high, stays in
#' without driving the result. The change uses each model's best fit
#' (`_mean`); the `_p05` and `_p95` bounds aren't used. Each exposed supply
#' takes its nearest station, at any distance.
#'
#' **Score.** Exposed supplies get the full change, with no distance or
#' elevation weight: the map test has already decided whether surge reaches
#' them. A projected decrease is set to 0 (exposed, but no projected
#' worsening). Supplies that aren't exposed get `NA`.
#'
#' The choices are compared in `Explore/explore_model_combination_muis.Rmd`
#' (how to combine the models), `Explore/explore_surge_spatial_weight.Rmd` and
#' `Explore/explore_lecz_slosh_overlap.Rmd` (the exposure test and the
#' weights); `Explore/explore_updated_storm_surge.Rmd` shows the result.
#'
#' Sources: Muis et al. (2023), "Global Projections of Storm Surges Using
#' High-Resolution CMIP6 Climate Models", Earth's Future. NOAA National
#' Hurricane Center, National Storm Surge Risk Maps (US version 4, June 2026;
#' Southern California version 3), <https://www.nhc.noaa.gov/nationalsurge/>.
#'
#' @param water_supplies sf object. The water supplies, as points with
#'   `wsd_source_id`, `park_unit` and `park_name` columns, e.g. from
#'   [npswavacore::get_wsd()]. Required.
#' @param storm_surge_stations String or sf object. The stations from
#'   [process_storm_surge_data()].
#'   * String: path to `storm_surge_RP10_muis_2023.gpkg`, e.g. in
#'     `rapid/inputs/storm_surge` in the shared data folder. Stops with an
#'     error if the file doesn't exist.
#'   * sf object: the stations, already read.
#'
#'   Required.
#' @param slosh_cat3 String or SpatRaster. The national Category 3 SLOSH map,
#'   `us_Category3_MOM_Inundation_HIGH.tif`, as converted by
#'   [process_slosh_data()] (the published map is LERC-compressed, which
#'   `terra` can't read).
#'   * String: path to the converted map. Stops with an error if the file
#'     doesn't exist.
#'   * SpatRaster: the map, already opened.
#'
#'   Default: `rapid/inputs/storm_surge/slosh/us_Category3_MOM_Inundation_HIGH.tif`
#'   in the shared data folder, see [npswavacore::wava_data_path()].
#' @param slosh_socal_cat2 String or SpatRaster. The Southern California
#'   Category 2 SLOSH map, `scp_Category2_MOM_Inundation_HIGH.tif`, read as
#'   published.
#'   * String: path to the map. Stops with an error if the file doesn't exist.
#'   * SpatRaster: the map, already opened.
#'
#'   Default: `all/coast_comp_data/NHC National Storm Surge Risk Maps/Southern_California_SLOSH_MOM_Inundation_v3/scp_Category2_MOM_Inundation_HIGH.tif`
#'   in the shared data folder.
#' @param coast_geometry String or data frame. The distance to the coast
#'   and elevation of each supply (`coast_dist_m`, `coast_elev_m`), from
#'   [process_coastal_geometry()], joined by `wsd_source_id`, `park_unit`
#'   and `park_name`. Used only for supplies with no SLOSH map: outside both maps,
#'   or where the national one wasn't modelled.
#'   * String: path to `coastal_site_geometry.csv`. Stops with an error if
#'     the file doesn't exist.
#'   * Data frame: the same table, already read.
#'
#'   Default: `rapid/inputs/coast_comp/coastal_site_geometry.csv` in the
#'   shared data folder.
#' @param save Logical. Whether to write the results to a CSV file.
#'   * `TRUE`: writes `storm_surge_exposure_<date>.csv`, named with today's date, to
#'     `output_dir`, creating the folder if needed. Stops with an error if
#'     `output_dir` is `NULL`.
#'   * `FALSE`: writes nothing.
#'
#'   Default: `FALSE`.
#' @param output_dir String or `NULL`. The folder for the CSV file.
#'   * A folder path: where the file is written when `save = TRUE`. Ignored
#'     when `save = FALSE`.
#'   * `NULL`: only allowed with `save = FALSE`.
#'
#'   Default: `NULL`.
#' @param verbose Logical. Whether to print progress.
#'   * `TRUE`: prints each step, the run time and the path of the saved file.
#'   * `FALSE`: runs silently.
#'
#'   Default: `TRUE`.
#'
#' @return A tibble, one row per water supply, with `wsd_source_id`,
#'   `park_unit`, `park_name` and:
#'   * `surge_exposed`: `TRUE` if the exposure test above says surge can reach
#'     the supply, `FALSE` otherwise;
#'   * `raw_surge_change_m`: the 75th-percentile change in the 10-year surge
#'     (meters), floored at 0, for exposed supplies; `NA` for the rest;
#'   * `norm_surge_change_m` and `rank_surge_change_m`, from
#'     [add_standardized_indicators()]. A larger increase gets a higher score.
#' @export
#' @seealso [process_storm_surge_data()], [process_slosh_data()] and
#'   [process_coastal_geometry()], which make the inputs;
#'   [calc_inundation_exposure()] and [calc_swi_exposure()], the other coastal
#'   indicators.
#' @examplesIf file.exists(npswavacore::wava_data_path("rapid", "inputs", "storm_surge", "slosh", "us_Category3_MOM_Inundation_HIGH.tif"))
#' ws <- npswavacore::get_wsd(park = "BISC")
#' surge_exp <- calc_storm_surge_exposure(
#'   ws,
#'   storm_surge_stations = npswavacore::wava_data_path("rapid", "inputs", "storm_surge",
#'                                                   "storm_surge_RP10_muis_2023.gpkg")
#' )
#' surge_exp

calc_storm_surge_exposure <- function(water_supplies,
                                      storm_surge_stations,
                                      slosh_cat3 = npswavacore::wava_data_path("rapid", "inputs",
                                                        "storm_surge", "slosh",
                                                        "us_Category3_MOM_Inundation_HIGH.tif"),
                                      slosh_socal_cat2 = npswavacore::wava_data_path("all",
                                                        "coast_comp_data",
                                                        "NHC National Storm Surge Risk Maps",
                                                        "Southern_California_SLOSH_MOM_Inundation_v3",
                                                        "scp_Category2_MOM_Inundation_HIGH.tif"),
                                      coast_geometry = npswavacore::wava_data_path("rapid",
                                                            "inputs", "coast_comp",
                                                            "coastal_site_geometry.csv"),
                                      save = FALSE,
                                      output_dir = NULL,
                                      verbose = TRUE) {

  # Exposure test where there's no SLOSH map, or the national one wasn't
  # modelled: at or below this elevation and within this distance of the shoreline
  fallback_elev_m <- 5
  fallback_dist_m <- 5000
  # Southern California: a wet Category 2 cell within this distance
  socal_buffer_m <- 100
  # National map: not modelled if there's no wet or levee cell within this distance
  unmodelled_buffer_m <- 3000

  is_raster_input <- function(x) is.character(x) || inherits(x, "SpatRaster")

  # Input validation
  stopifnot(
    "water_supplies must be an sf object" = inherits(water_supplies, "sf"),
    "storm_surge_stations must be a file path or sf object" = is.character(storm_surge_stations) || inherits(storm_surge_stations, "sf"),
    "storm_surge_stations file does not exist — run process_storm_surge_data() first" =
      !is.character(storm_surge_stations) || file.exists(storm_surge_stations),
    "slosh_cat3 must be a file path or SpatRaster" = is_raster_input(slosh_cat3),
    "slosh_cat3 file does not exist — run process_slosh_data() first" =
      !is.character(slosh_cat3) || file.exists(slosh_cat3),
    "slosh_socal_cat2 must be a file path or SpatRaster" = is_raster_input(slosh_socal_cat2),
    "slosh_socal_cat2 file does not exist" =
      !is.character(slosh_socal_cat2) || file.exists(slosh_socal_cat2),
    "coast_geometry must be a file path or data frame" = is.character(coast_geometry) || is.data.frame(coast_geometry),
    "coast geometry file does not exist — run process_coastal_geometry() first" =
      !is.character(coast_geometry) || file.exists(coast_geometry),
    "save is TRUE but output_dir not provided" = !save || !is.null(output_dir)
  )

  if (verbose) {
    start_time <- Sys.time()
  }

  # ---- Exposure test --------------------------------------------------------

  # Open a SLOSH map with its raw cell values (the maps carry a table of
  # category labels, which would replace the codes)
  open_slosh <- function(x) {
    r <- if (is.character(x)) terra::rast(x) else x
    levels(r) <- NULL
    r
  }
  is_wet <- function(value) !is.na(value) & value >= 1 & value <= 21

  # Whether each supply's point lies inside a map's extent
  inside_extent <- function(r, pts) {
    xy <- sf::st_coordinates(sf::st_transform(pts, terra::crs(r)))
    e <- as.vector(terra::ext(r))
    xy[, 1] >= e["xmin"] & xy[, 1] <= e["xmax"] &
      xy[, 2] >= e["ymin"] & xy[, 2] <= e["ymax"]
  }

  if (verbose) {message("Reading the SLOSH maps at ", nrow(water_supplies), " water supplies...")}

  national_map <- open_slosh(slosh_cat3)
  socal_map <- open_slosh(slosh_socal_cat2)

  in_national <- inside_extent(national_map, water_supplies)
  in_socal <- inside_extent(socal_map, water_supplies) & !in_national

  # National map: the cell under the point, Category 3
  wet_national <- rep(FALSE, nrow(water_supplies))
  if (any(in_national)) {
    pts <- terra::vect(sf::st_transform(water_supplies[in_national, ], terra::crs(national_map)))
    wet_national[in_national] <- is_wet(terra::extract(national_map, pts, ID = FALSE)[[1]])
  }

  # Southern California map: any cell within 100 m, Category 2. The buffer is
  # drawn in CONUS Albers, so it doesn't depend on the s2 setting.
  wet_socal <- rep(FALSE, nrow(water_supplies))
  if (any(in_socal)) {
    bufs <- water_supplies[in_socal, ] |>
      sf::st_transform(5070) |>
      sf::st_buffer(socal_buffer_m) |>
      sf::st_transform(terra::crs(socal_map)) |>
      terra::vect()
    cells <- terra::extract(socal_map, bufs)
    wet_by_buffer <- tapply(is_wet(cells[[2]]), cells$ID, any)
    wet_socal[in_socal] <- as.vector(wet_by_buffer[as.character(seq_len(sum(in_socal)))])
    wet_socal[is.na(wet_socal)] <- FALSE
  }

  # Load coastal site geometries if a file path was supplied
  if (is.character(coast_geometry)) {
    if (verbose) {message( "Reading coastal site geometries from: ", coast_geometry)}
    coast_geometry <- readr::read_csv(coast_geometry, show_col_types = FALSE)
  }

  exposure <- water_supplies |>
    sf::st_drop_geometry() |>
    dplyr::select(wsd_source_id, park_unit, park_name) |>
    dplyr::mutate(in_national = in_national, in_socal = in_socal,
                  wet_national = wet_national, wet_socal = wet_socal) |>
    # One row per supply key: coastal_site_geometry.csv has two rows each for
    # GRSA_WS_001_01 and _002_01 (once duplicated in the source database),
    # which the join would multiply
    dplyr::left_join(coast_geometry |>
                       dplyr::select(wsd_source_id, park_unit, park_name,
                                     coast_dist_m, coast_elev_m) |>
                       dplyr::distinct(wsd_source_id, park_unit, park_name,
                                       .keep_all = TRUE),
                     by = c("wsd_source_id", "park_unit", "park_name")) |>
    # Low and near the shoreline. Missing geometry = not exposed.
    dplyr::mutate(low_near_shore = dplyr::coalesce(coast_elev_m <= fallback_elev_m &
                                                     coast_dist_m <= fallback_dist_m, FALSE))

  # National map: dry and unmodelled cells have the same code, so look for any
  # wet or levee cell nearby. Only low supplies near the shoreline are checked;
  # for the rest the answer is "not exposed" either way.
  unmodelled <- rep(FALSE, nrow(water_supplies))
  to_check <- in_national & !wet_national & exposure$low_near_shore
  if (any(to_check)) {
    is_modelled <- function(value) is_wet(value) | (!is.na(value) & value == 99)
    # One small window per supply: the map is too large to read in one go
    windows <- water_supplies[to_check, ] |>
      sf::st_transform(5070) |>
      sf::st_buffer(unmodelled_buffer_m) |>
      sf::st_transform(terra::crs(national_map)) |>
      sf::st_geometry()
    unmodelled[to_check] <- vapply(seq_along(windows), function(i) {
      cells <- terra::crop(national_map, terra::ext(terra::vect(windows[i])))
      !any(is_modelled(terra::values(cells, mat = FALSE)))
    }, logical(1))
  }

  exposure <- exposure |>
    dplyr::mutate(
      surge_exposed = dplyr::case_when(
        in_national & !unmodelled ~ wet_national,
        in_socal ~ wet_socal,
        TRUE ~ low_near_shore
      )
    ) |>
    dplyr::select(wsd_source_id, park_unit, park_name, surge_exposed)

  if (verbose) {
    message(sum(exposure$surge_exposed), " of ", nrow(exposure),
            " water supplies are exposed (national map ", sum(in_national & wet_national),
            ", Southern California ", sum(in_socal & wet_socal), ", no map ",
            sum(exposure$surge_exposed & !in_national & !in_socal),
            ", national map not modelled ", sum(unmodelled), ")")
  }

  # ---- Change in surge ------------------------------------------------------

  # Load storm surge stations if a file path was supplied
  if (is.character(storm_surge_stations)) {
    if (verbose) {message( "Reading storm surge stations from: ", storm_surge_stations)}
    storm_surge_stations <- sf::st_read(storm_surge_stations, quiet = TRUE)
  }

  # 75th-percentile change across the 4 models at each station, in meters.
  # type = 1 returns an actual model value: with 4 models, the second highest.
  station_change <- storm_surge_stations |>
    sf::st_drop_geometry() |>
    dplyr::group_by(station_idx) |>
    dplyr::summarize(raw_surge_change_m = stats::quantile(future_mean - reference_mean,
                                                          probs = 0.75, type = 1,
                                                          names = FALSE),
                     .groups = "drop")

  # One point per station, with its 75th-percentile change, in CONUS Albers
  stations_proj <- storm_surge_stations |>
    dplyr::distinct(station_idx, .keep_all = TRUE) |>
    dplyr::select(station_idx) |>
    dplyr::inner_join(station_change, by = "station_idx") |>
    sf::st_transform(5070)

  # Nearest station for each exposed supply, at any distance
  exposed_proj <- water_supplies[exposure$surge_exposed, ] |>
    sf::st_transform(5070)

  if (verbose) {message("Finding the nearest surge station for ", nrow(exposed_proj), " exposed water supplies...")}

  station_matches <- exposed_proj |>
    sf::st_drop_geometry() |>
    dplyr::select(wsd_source_id, park_unit, park_name) |>
    dplyr::mutate(raw_surge_change_m = stations_proj$raw_surge_change_m[
      sf::st_nearest_feature(exposed_proj, stations_proj)])

  # ---- Score ----------------------------------------------------------------

  # Exposed: the full change, decreases floored at 0. Not exposed: NA.
  results <- exposure |>
    dplyr::left_join(station_matches, by = c("wsd_source_id", "park_unit", "park_name")) |>
    dplyr::mutate(raw_surge_change_m = dplyr::if_else(surge_exposed,
                                                      pmax(raw_surge_change_m, 0),
                                                      NA_real_))

  if (verbose) {message("Standardizing indicators to 0-1...")}

  # Standardize all indicators to 0-1
  final_results <- results |>
    add_standardized_indicators("raw_surge_change_m", invert = FALSE)

  # Save results
  if (save) {

    if (!dir.exists(output_dir)) {dir.create(output_dir,recursive = TRUE)}

    filename <- file.path(output_dir,
                          paste0("storm_surge_exposure_", Sys.Date(), ".csv"))

    readr::write_csv(final_results, filename)

    if (verbose) {message("Results saved to: ", filename)}

  }

  # Report timing
  if (verbose) {
    end_time <- Sys.time()
    total_time <- end_time - start_time

    message("\nStorm surge exposure processing completed in ",
            round(total_time, 2), " ", attr(total_time, "units")
    )
  }

  return(final_results)
}
