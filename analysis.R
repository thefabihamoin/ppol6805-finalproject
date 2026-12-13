# =====================================================================
# DID THE COVID-19 VACCINATION ROLLOUT ADD BIAS TO WHERE SITES WERE PLACED?
# Kenya | health facilities (the "pool") vs. COVID-19 vaccination sites
#
# Hypothesis (first-order): among health facilities of the SAME TYPE
#   (level x ownership), vaccination sites were not a random draw; they sit
#   closer to major towns / in denser, wealthier places than chance allows.
# Hypothesis (second-order): vaccination sites are more clustered (or more
#   dispersed) than a random draw from the same facilities would be.
# Null: "random labelling": the same number of sites is drawn at random from
#   the facilities, separately within each facility type (999 simulations).
#
# Run from the project folder (setwd to it first), then:  source("analysis.R")
# Sections follow the assignment: Step 0 prep | Step 1 initial evidence |
# Step 2 formal tests | Step 3 conclusion | Step 4 roadmap (see README.md)
# =====================================================================

# ---------------------------------------------------------------------
# PACKAGES: installs only what is missing. On Linux servers without a compiler it uses
# ready-built binaries from Posit Package Manager (no compiling needed).
# ---------------------------------------------------------------------
pkgs <- c("sf", "terra", "dplyr", "ggplot2", "viridis", "spatstat", "stringdist", "spdep", "scales")
missing_pkgs <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(missing_pkgs)) {
  repo <- "https://cloud.r-project.org"
  if (Sys.info()[["sysname"]] == "Linux" && file.exists("/etc/os-release")) {
    osr <- readLines("/etc/os-release")
    cn  <- sub("^VERSION_CODENAME=", "", osr[grepl("^VERSION_CODENAME=", osr)])
    if (length(cn) && nzchar(cn[1])) {
      repo <- paste0("https://packagemanager.posit.co/cran/__linux__/", cn[1], "/latest")
      options(HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(),
                paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
    }
  }
  lib <- .libPaths()[1]
  if (file.access(lib, 2) != 0) {                      # shared library is read-only: use a personal one
    lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE)
    .libPaths(c(lib, .libPaths()))
  }
  install.packages(missing_pkgs, repos = repo, lib = lib)
}

suppressPackageStartupMessages({
  library(sf); library(terra); library(dplyr); library(ggplot2); library(viridis)
  library(spatstat); library(stringdist); library(spdep)
})

# ---------------------------------------------------------------------
# CONFIG  <-- edit this block for your real files
# ---------------------------------------------------------------------
cfg <- list(
  facilities_csv = "data/facilities.csv",          # ALL facilities (the pool): KMHFL export
  coords_csv     = "data/facility_coordinates.csv",# facility coordinates (needed: see README)
  sites_csv      = "data/vaccination_sites.csv",   # list of vaccination sites
  counties_file  = "data/kenya_counties.geojson",  # county boundaries (47 polygons)
  pop_raster     = "data/kenya_population.tif",    # WorldPop population counts
  rwi_csv        = "data/rwi_kenya.csv",           # optional: Meta Relative Wealth Index
  manual_matches = "data/manual_matches.csv",      # optional: columns site_row, facility_id
  out_dir        = "outputs",

  # column names in YOUR facility file (KMHFL export). Set fac_lon/fac_lat to NA if the
  # file has no coordinates (yours does not): they are then taken from coords_csv.
  fac_id = "Code", fac_name = "Name", fac_county = "County",
  fac_level = "Keph level", fac_owner = "Owner type", fac_type = "Facility_type_category",
  fac_sub = "Sub county",
  fac_lon = NA, fac_lat = NA,
  # column names in YOUR vaccination-site file
  site_name = "Health Facility Name", site_county = "County", site_sub = "Sub-County",
  # county-name column in the boundary file
  county_col = "county",
  rwi_tol_m  = 3000,          # a facility gets an RWI value if an RWI cell is this close

  crs_m         = 32737,      # UTM 37S: metres, fine for all of Kenya
  nsim          = 999,        # Monte Carlo simulations
  seed          = 2026,
  catchment_km  = 5,          # radius for "population around a facility"
  sigma_km      = 40,         # kernel bandwidth for the site-probability map
  rmax_km       = 100,        # largest distance for the pair correlation function
  rinterval_km  = c(5, 100),  # distance range used for the global PCF tests
  match_max_dist = 0.15,      # name-match tolerance (Jaro-Winkler, 0 = identical)
  min_stratum   = 10          # facility types with fewer facilities are pooled
)

# Major towns used for "distance to nearest major town" (approximate lon/lat).
towns <- data.frame(
  town = c("Nairobi", "Mombasa", "Kisumu", "Nakuru", "Eldoret"),
  lon  = c(36.8172, 39.6682, 34.7680, 36.0800, 35.2698),
  lat  = c(-1.2864, -4.0435, -0.0917, -0.3031, 0.5143)
)

dir.create(cfg$out_dir, showWarnings = FALSE)
set.seed(cfg$seed)
say <- function(...) cat(sprintf(...), "\n")
save_fig <- function(p, name, w = 8, h = 7) {
  ggsave(file.path(cfg$out_dir, name), p, width = w, height = h, dpi = 300, bg = "white")
  if (interactive()) print(p)   # also show it in the Plots pane (RStudio / Positron)
  say("  saved %s", name)
}
theme_map <- theme_void(base_size = 11) + theme(plot.title = element_text(face = "bold"))

for (f in c(cfg$facilities_csv, cfg$sites_csv, cfg$counties_file, cfg$pop_raster))
  if (!file.exists(f)) stop("Missing file: ", f, "  (see README, section 2)")

# =====================================================================
# STEP 0A. LOAD + CLEAN
# =====================================================================
say("== STEP 0: loading data ==")

counties <- st_read(cfg$counties_file, quiet = TRUE) |> st_transform(cfg$crs_m) |> st_make_valid()
counties$cid   <- seq_len(nrow(counties))
counties$cname <- as.character(counties[[cfg$county_col]])
nC <- nrow(counties)

# replace any byte that is not valid UTF-8 (old Excel/Latin-1 files) so text functions never crash
clean_txt <- function(x) iconv(as.character(x), from = "UTF-8", to = "UTF-8", sub = " ")

# ownership groups. Your KMHFL "Owner type" values are: Ministry of Health, Private Practice,
# Faith Based Organization, Non-Governmental Organizations (+ a few blanks -> "Other").
owner_group <- function(x) {
  x <- tolower(clean_txt(x))
  ifelse(grepl("faith|fbo|mission|church|catholic|ngo|non-gov|non gov", x), "Faith/NGO",
  ifelse(grepl("private|clinic|chemist|pharm", x), "Private",
  ifelse(grepl("ministry|public|government|county|moh|state|kdf|prison|police|national", x),
         "Public", "Other")))
}

# name cleaning helpers (used for the coordinate join and for the site matching)
norm_county <- function(x) {
  x <- clean_txt(x)
  x <- tolower(gsub("['`\u2019]", "", x)); x <- gsub("\\bcounty\\b|\\bcity\\b", " ", x)
  trimws(gsub("\\s+", " ", gsub("[^a-z0-9]+", " ", x)))
}
norm_name <- function(x) {
  x <- tolower(clean_txt(x))
  x <- gsub("\\bh\\s*/?\\.?\\s*c\\b\\.?", " health centre ", x)       # H/C  H.C  HC  H C
  x <- gsub("\\bsch\\b|\\bsc hosp\\w*\\b|\\bs/c hosp\\w*\\b", " subcounty hospital ", x)
  x <- gsub("\\bcrh\\b|\\bcounty referral hosp\\w*\\b", " county referral hospital ", x)
  x <- gsub("\\bl\\s*[- ]?\\s*([2-6])\\b", " level \\1 ", x)          # L4 -> level 4
  x <- gsub("cent(er|re)s?\\b", "centre", x)
  x <- gsub("\\bdisp\\b|\\bdispensry\\b|\\bdispesary\\b", " dispensary ", x)
  x <- gsub("\\bhosp\\b|\\bhospt\\b|\\bhospital[s]?\\b", " hospital ", x)
  x <- gsub("\\bref+er+al\\b|\\brefferal\\b|\\breferal\\b", " referral ", x)
  x <- gsub("\\([^)]*\\)", " ", x)                                    # drop "(Kigumo)" style suffixes
  x <- gsub("sub[- ]?county|sub[- ]?district|sub[- ]?c\\b|\\bdistrict\\b", "subcounty", x)  # old name = new name
  x <- gsub("&", " and ", x)
  x <- gsub("['`\u2019]", "", x)
  trimws(gsub("\\s+", " ", gsub("[^a-z0-9]+", " ", x)))
}

raw <- read.csv(cfg$facilities_csv, stringsAsFactors = FALSE, check.names = FALSE,
                na.strings = c("", "NA", "None"))
raw[] <- lapply(raw, function(v) if (is.character(v)) clean_txt(v) else v)
fac <- data.frame(
  id     = as.character(raw[[cfg$fac_id]]), name = as.character(raw[[cfg$fac_name]]),
  county = as.character(raw[[cfg$fac_county]]),
  level  = as.character(raw[[cfg$fac_level]]), owner = as.character(raw[[cfg$fac_owner]]),
  type   = if (cfg$fac_type %in% names(raw)) as.character(raw[[cfg$fac_type]]) else NA_character_,
  sub    = if (cfg$fac_sub %in% names(raw)) as.character(raw[[cfg$fac_sub]]) else NA_character_,
  stringsAsFactors = FALSE)
fac$id[is.na(fac$id)] <- paste0("row", which(is.na(fac$id)))   # some facilities have no code
fac$level[is.na(fac$level)] <- "Unknown"; fac$owner[is.na(fac$owner)] <- "Unknown"
if ("Closed" %in% names(raw)) fac <- fac[!(raw$Closed %in% "Yes"), ]   # drop closed facilities
fac <- fac[!is.na(fac$name) & !duplicated(fac$id), ]
say("Facility list: %d facilities (open, with a name)", nrow(fac))

# --- coordinates -------------------------------------------------------
if (!is.na(cfg$fac_lon) && cfg$fac_lon %in% names(raw)) {
  fac$lon <- suppressWarnings(as.numeric(raw[[cfg$fac_lon]][match(fac$id, raw[[cfg$fac_id]])]))
  fac$lat <- suppressWarnings(as.numeric(raw[[cfg$fac_lat]][match(fac$id, raw[[cfg$fac_id]])]))
} else {
  if (!file.exists(cfg$coords_csv))
    stop("Your facility file has no coordinates, so facilities cannot be mapped.\n",
         "Put a file with facility coordinates at ", cfg$coords_csv, " (see README, 'Coordinates').\n",
         "It needs a latitude column, a longitude column, and a facility code and/or name (+ county).")
  cc <- read.csv(cfg$coords_csv, stringsAsFactors = FALSE, check.names = FALSE)
  cc[] <- lapply(cc, function(v) if (is.character(v)) clean_txt(v) else v)
  names(cc) <- clean_txt(names(cc))
  key <- tolower(gsub("[^A-Za-z]", "", names(cc)))
  pick <- function(opts) { j <- match(opts, key); j <- j[!is.na(j)]; if (length(j)) names(cc)[j[1]] else NA_character_ }
  c_lon  <- pick(c("longitude", "lon", "long", "lng", "x"))
  c_lat  <- pick(c("latitude", "lat", "y"))
  c_code <- pick(c("code", "facilitycode", "mflcode", "mfl", "facilityid", "id", "codes"))
  c_name <- pick(c("name", "facilityname", "facilityn", "fname", "facility", "officialname"))
  c_cty  <- pick(c("county", "countyname"))
  if (is.na(c_lon) || is.na(c_lat)) stop("Could not find latitude/longitude columns in ", cfg$coords_csv,
                                         ". Columns found: ", paste(names(cc), collapse = ", "))
  cc$.lon <- suppressWarnings(as.numeric(cc[[c_lon]])); cc$.lat <- suppressWarnings(as.numeric(cc[[c_lat]]))
  cc <- cc[!is.na(cc$.lon) & !is.na(cc$.lat), ]
  fac$lon <- NA_real_; fac$lat <- NA_real_
  # pass 1: by facility code
  if (!is.na(c_code)) {
    k <- match(fac$id, as.character(cc[[c_code]]))
    fac$lon[!is.na(k)] <- cc$.lon[k[!is.na(k)]]; fac$lat[!is.na(k)] <- cc$.lat[k[!is.na(k)]]
  }
  n_code <- sum(!is.na(fac$lon))
  # pass 2: by normalised name (+ county when the coordinate file has one), unique matches only
  if (!is.na(c_name)) {
    ck <- paste(norm_name(cc[[c_name]]), if (!is.na(c_cty)) norm_county(cc[[c_cty]]) else "")
    ck_dup <- ck %in% ck[duplicated(ck)]
    fk <- paste(norm_name(fac$name), if (!is.na(c_cty)) norm_county(fac$county) else "")
    need <- which(is.na(fac$lon)); k <- match(fk[need], ck); k[!is.na(k) & ck_dup[k]] <- NA
    fac$lon[need[!is.na(k)]] <- cc$.lon[k[!is.na(k)]]; fac$lat[need[!is.na(k)]] <- cc$.lat[k[!is.na(k)]]
  }
  # pass 3: close (fuzzy) name match inside the same county, only when clearly the best candidate
  n_exact <- sum(!is.na(fac$lon))
  if (!is.na(c_name) && !is.na(c_cty)) {
    cc_n <- norm_name(cc[[c_name]]); cc_c <- norm_county(cc[[c_cty]])
    cc_by <- split(seq_len(nrow(cc)), cc_c)
    fn <- norm_name(fac$name); fcn <- norm_county(fac$county)
    for (i in which(is.na(fac$lon))) {
      cand <- cc_by[[fcn[i]]]; if (is.null(cand) || length(cand) < 2) next
      d <- stringdist(fn[i], cc_n[cand], method = "jw", p = 0.1); o <- order(d)
      if (d[o[1]] <= 0.06 && d[o[2]] - d[o[1]] >= 0.03) {
        fac$lon[i] <- cc$.lon[cand[o[1]]]; fac$lat[i] <- cc$.lat[cand[o[1]]]
      }
    }
  }
  say("Coordinates joined: %d by code, %d by exact name, %d by close name; %d of %d facilities have none",
      n_code, n_exact - n_code, sum(!is.na(fac$lon)) - n_exact, sum(is.na(fac$lon)), nrow(fac))
  # Facilities without coordinates are left out of the pool. If coverage differs a lot by
  # ownership or level, the analysis only describes the located facilities: say so in your write-up.
  cov_tab <- fac |> mutate(owner_grp = owner_group(owner), located = !is.na(lon)) |>
    group_by(owner_grp) |> summarise(facilities = n(), with_coordinates = sum(located),
                                     coverage = round(mean(located), 2), .groups = "drop")
  say("Coordinate coverage by ownership group:"); print(as.data.frame(cov_tab), row.names = FALSE)
  write.csv(cov_tab, file.path(cfg$out_dir, "coordinate_coverage.csv"), row.names = FALSE)
}
n0 <- nrow(fac)
fac <- fac[!is.na(fac$lon) & !is.na(fac$lat) &
           fac$lon > 33.5 & fac$lon < 42.2 & fac$lat > -5 & fac$lat < 5.6, ]
fac <- fac[!duplicated(fac$id), ]
say("Facilities: %d rows read, %d kept (dropped missing/implausible coordinates, duplicate ids)", n0, nrow(fac))

fac_sf <- st_as_sf(fac, coords = c("lon", "lat"), crs = 4326, remove = FALSE) |> st_transform(cfg$crs_m)

# which county is each facility in (by location, not by text)
hit <- st_within(fac_sf, counties)
fac$cid <- vapply(hit, function(v) if (length(v)) v[1] else NA_integer_, 1L)

# analysis window (simplified so the point-pattern code stays fast)
kenya   <- st_union(counties)
kenya_w <- st_simplify(st_buffer(kenya, 3000, nQuadSegs = 2), dTolerance = 3000)
W_km    <- as.owin(st_geometry(kenya_w) |> (\(g) { g <- g / 1000; st_crs(g) <- NA; g })())
xy_m    <- st_coordinates(fac_sf)
inside  <- !is.na(fac$cid) & inside.owin(xy_m[, 1] / 1000, xy_m[, 2] / 1000, W_km)
say("Dropped %d facilities that fall outside the county boundaries", sum(!inside))
fac <- fac[inside, ]; fac_sf <- fac_sf[inside, ]; xy_m <- xy_m[inside, , drop = FALSE]
fac$x_km <- xy_m[, 1] / 1000; fac$y_km <- xy_m[, 2] / 1000

# facility "type" strata: level x ownership group (small groups pooled)
fac$owner_grp <- owner_group(fac$owner)
fac$stratum   <- paste(fac$level, fac$owner_grp, sep = " | ")
small <- names(which(table(fac$stratum) < cfg$min_stratum))
fac$stratum[fac$stratum %in% small] <- "Small types (pooled)"
say("Facility types (strata): %d  [check these look sensible]", length(unique(fac$stratum)))

# =====================================================================
# STEP 0B. MATCH VACCINATION SITES (names only) TO FACILITIES (coordinates)
# =====================================================================
say("== STEP 0b: matching vaccination-site names to facilities ==")

sites_raw <- read.csv(cfg$sites_csv, stringsAsFactors = FALSE, check.names = FALSE)
sites_raw[] <- lapply(sites_raw, function(v) if (is.character(v)) clean_txt(v) else v)   # blank extra columns are ignored
sites <- data.frame(site_row = seq_len(nrow(sites_raw)) + 1,   # +1 = row number in the CSV file (header is row 1)
                    name   = trimws(as.character(sites_raw[[cfg$site_name]])),
                    county = trimws(as.character(sites_raw[[cfg$site_county]])),
                    sub    = if (cfg$site_sub %in% names(sites_raw)) as.character(sites_raw[[cfg$site_sub]]) else NA_character_,
                    stringsAsFactors = FALSE)
sites <- sites[!is.na(sites$name) & nchar(sites$name) >= 3, ]   # drop empty / stray rows
sites$name_n <- norm_name(sites$name); sites$county_n <- norm_county(sites$county)
say("Vaccination-site list: %d entries", nrow(sites))
fac$name_n   <- norm_name(fac$name);   fac$county_n   <- norm_county(fac$county)
fac_by_county <- split(seq_len(nrow(fac)), fac$county_n)

# words that say what KIND of facility it is; the "core" is the place name without them
type_words <- "\\b(health|centre|hospital|dispensary|clinic|medical|subcounty|county|referral|level|sub|district|nursing|home|mission|catholic|and|the|of)\\b|\\b[0-9]\\b"
core_of <- function(x) trimws(gsub("\\s+", " ", gsub(type_words, " ", x)))
sites$core <- core_of(sites$name_n); fac$core <- core_of(fac$name_n)
sites$sub_n <- core_of(norm_name(sites$sub)); fac$sub_n <- core_of(norm_name(fac$sub))
sites$kind <- ifelse(grepl("hospital|level [4-6]", sites$name_n), "hospital",
              ifelse(grepl("dispensary", sites$name_n), "dispensary",
              ifelse(grepl("health centre", sites$name_n), "health centre", NA)))
fac$kind <- ifelse(grepl("hospital", fac$type, ignore.case = TRUE), "hospital",
            ifelse(grepl("dispensary", fac$type, ignore.case = TRUE), "dispensary",
            ifelse(grepl("health cent", fac$type, ignore.case = TRUE), "health centre", NA)))

# distance = average of full-name and core-name distance, so "Itete" can match "Itete Dispensary"
# but "Itete Dispensary" prefers "Itete Dispensary" over "Itete Health Centre"
name_dist <- function(i, cand) {
  d_full <- stringdist(sites$name_n[i], fac$name_n[cand], method = "jw", p = 0.1)
  d_core <- if (nchar(sites$core[i]) >= 3)
    stringdist(sites$core[i], fac$core[cand], method = "jw", p = 0.1) else d_full
  # small penalty when the kind of facility disagrees (site says hospital, facility is a dispensary...)
  pen <- ifelse(!is.na(sites$kind[i]) & !is.na(fac$kind[cand]) & sites$kind[i] != fac$kind[cand], 0.05, 0)
  # bonus when the sub-county also agrees (separates facilities that share a name)
  bon <- if (!is.na(sites$sub_n[i]) && nchar(sites$sub_n[i]) >= 3)
    ifelse(!is.na(fac$sub_n[cand]) & stringdist(sites$sub_n[i], fac$sub_n[cand], method = "jw") < 0.1, 0.03, 0) else 0
  0.5 * d_full + 0.5 * d_core + pen - bon
}

match_one <- function(i) {
  cand <- fac_by_county[[sites$county_n[i]]]; tol <- cfg$match_max_dist; pass <- "same county"
  d <- if (!is.null(cand)) name_dist(i, cand) else NULL
  if (is.null(cand) || min(d) > tol) {          # county missing/misspelt, or no good match inside it
    cand <- seq_len(nrow(fac)); tol <- cfg$match_max_dist / 2; pass <- "national (stricter)"
    d <- name_dist(i, cand)
  }
  o <- order(d); best <- d[o[1]]; second <- if (length(d) > 1) d[o[2]] else Inf
  status <- if (best > tol) "unmatched" else if (best > 0 && second - best < 0.02) "ambiguous" else "matched"
  if (best == 0 && second == 0) status <- "ambiguous"   # two facilities with identical names
  data.frame(site_row = sites$site_row[i], site_name = sites$name[i], site_county = sites$county[i],
             best_id = fac$id[cand[o[1]]], best_name = fac$name[cand[o[1]]],
             dist = round(max(best, 0), 3), pass = pass, status = status)
}
mt <- do.call(rbind, lapply(seq_len(nrow(sites)), match_one))

if (!is.na(cfg$manual_matches) && file.exists(cfg$manual_matches)) {
  mm <- read.csv(cfg$manual_matches)
  k  <- match(mm$site_row, mt$site_row)
  mt$best_id[k] <- as.character(mm$facility_id); mt$status[k] <- "manual"
  mt$best_name[k] <- fac$name[match(mm$facility_id, fac$id)]
  say("Applied %d manual matches", length(k))
}
write.csv(mt, file.path(cfg$out_dir, "matching_report.csv"), row.names = FALSE)
# pre-filled review file: best guess for every uncertain site. Keep the rows that are right,
# delete the wrong ones, then save the result as data/manual_matches.csv and re-run.
todo <- mt[mt$status %in% c("ambiguous", "unmatched"), c("site_row", "best_id", "site_name", "site_county", "best_name", "dist", "status")]
names(todo)[2] <- "facility_id"
write.csv(todo, file.path(cfg$out_dir, "manual_matches_to_review.csv"), row.names = FALSE)
print(table(mt$status))
say("To raise the match rate: open outputs/manual_matches_to_review.csv, delete the rows whose best_name is wrong,")
say("save the rest as data/manual_matches.csv and run again.")

ok <- mt$status %in% c("matched", "manual")
fac$is_site <- fac$id %in% mt$best_id[ok]
say("Sites used in the analysis: %d of %d listed (%.0f%% matched)",
    sum(fac$is_site), nrow(sites), 100 * sum(fac$is_site) / nrow(sites))
stopifnot("Too few matched sites to analyse" = sum(fac$is_site) >= 20)

# =====================================================================
# STEP 0C. COVARIATES AT EACH FACILITY (no DHS, no travel-time raster needed)
# =====================================================================
say("== STEP 0c: covariates ==")

pop <- rast(cfg$pop_raster)
res_m <- if (is.lonlat(pop)) res(pop)[1] * 111320 else res(pop)[1]
fact  <- max(1, round(1000 / res_m))
pop1  <- if (fact > 1) aggregate(pop, fact = fact, fun = "sum", na.rm = TRUE) else pop
res1_m <- res_m * fact

# population living within catchment_km of each facility
buf <- st_buffer(fac_sf, cfg$catchment_km * 1000) |> st_transform(crs(pop1)) |> vect()
fac$pop_catch <- terra::extract(pop1, buf, fun = sum, na.rm = TRUE)[[2]]
fac_sf$pop_catch <- fac$pop_catch

# distance to nearest major town and to Nairobi (km)
towns_sf <- st_as_sf(towns, coords = c("lon", "lat"), crs = 4326) |> st_transform(cfg$crs_m)
dmat <- matrix(as.numeric(st_distance(fac_sf, towns_sf)), nrow = nrow(fac_sf)) / 1000
fac$dist_town    <- apply(dmat, 1, min)
fac$dist_nairobi <- dmat[, 1]

# wealth proxy (optional)
has_rwi <- !is.na(cfg$rwi_csv) && file.exists(cfg$rwi_csv)
if (has_rwi) {
  r <- read.csv(cfg$rwi_csv)
  r_sf <- st_as_sf(r, coords = c("longitude", "latitude"), crs = 4326) |> st_transform(cfg$crs_m)
  nn <- st_nearest_feature(fac_sf, r_sf)
  dd <- as.numeric(st_distance(fac_sf, r_sf[nn, ], by_element = TRUE))
  fac$rwi <- ifelse(dd <= cfg$rwi_tol_m, r_sf$rwi[nn], NA)
  say("RWI attached to %d of %d facilities (within %.1f km of an RWI cell)", sum(!is.na(fac$rwi)), nrow(fac), cfg$rwi_tol_m / 1000)
} else say("No RWI file found: running without a wealth variable")

fac_sf$is_site <- fac$is_site
write.csv(fac[, c("id", "name", "county", "level", "owner_grp", "stratum", "is_site",
                  "pop_catch", "dist_town", "dist_nairobi", if (has_rwi) "rwi")],
          file.path(cfg$out_dir, "facility_table.csv"), row.names = FALSE)

# =====================================================================
# STEP 1. INITIAL EVIDENCE: maps + Moran's I
# =====================================================================
say("== STEP 1: initial evidence ==")

# --- county table -----------------------------------------------------
cpop <- terra::extract(pop1, vect(st_transform(counties, crs(pop1))), fun = sum, na.rm = TRUE)[[2]]
counties$pop       <- cpop
counties$n_fac     <- tabulate(fac$cid, nC)
counties$n_site    <- tabulate(fac$cid[fac$is_site], nC)
counties$site_per100k <- 1e5 * counties$n_site / counties$pop
counties$fac_per100k  <- 1e5 * counties$n_fac / counties$pop

# --- Fig 1: the pool and the sites over population -----------------------
pop_bg <- project(aggregate(pop1, fact = max(1, round(5000 / res1_m)), fun = "sum"),
                  paste0("EPSG:", cfg$crs_m))
pop_df <- as.data.frame(pop_bg, xy = TRUE); names(pop_df)[3] <- "pop"
fac_sf$group <- factor(ifelse(fac$is_site, "Vaccination site", "Other facility"),
                       levels = c("Other facility", "Vaccination site"))
p1 <- ggplot() +
  geom_raster(data = pop_df, aes(x, y, fill = log10(pmax(pop, 0) + 1))) +
  scale_fill_gradient(low = "grey98", high = "grey55", guide = "none") +
  geom_sf(data = counties, fill = NA, colour = "grey65", linewidth = 0.2) +
  geom_sf(data = fac_sf[order(fac_sf$group), ], aes(colour = group, size = group, alpha = group)) +
  scale_colour_manual(values = c("Other facility" = "#2c7fb8", "Vaccination site" = "#d7301f"), name = NULL) +
  scale_size_manual(values = c("Other facility" = 0.2, "Vaccination site" = 1.1), name = NULL) +
  scale_alpha_manual(values = c("Other facility" = 0.5, "Vaccination site" = 1), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(title = "Health facilities and COVID-19 vaccination sites", subtitle = "Background: population density") +
  theme_map + coord_sf(datum = NA)
save_fig(p1, "fig1_facilities_and_sites.png")

# --- Fig 2: composition by facility level (why we stratify) ------------
lv <- bind_rows(
  fac |> count(level) |> mutate(share = n / sum(n), who = "All facilities"),
  fac |> filter(is_site) |> count(level) |> mutate(share = n / sum(n), who = "Vaccination sites"))
p2 <- ggplot(lv, aes(level, share, fill = who)) + geom_col(position = "dodge") +
  scale_fill_manual(values = c("All facilities" = "#2c7fb8", "Vaccination sites" = "#d7301f"), name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Sites are not a cross-section of facility types", x = NULL, y = "Share") +
  theme_minimal(base_size = 11) + theme(plot.title = element_text(face = "bold"))
save_fig(p2, "fig2_level_composition.png", 7, 4.5)

# --- Fig 3: smoothed probability that a facility is a site (intensity ratio) ----
mk_marked <- ppp(fac$x_km, fac$y_km, window = W_km, check = FALSE,
                 marks = factor(ifelse(fac$is_site, "site", "other"), levels = c("other", "site")))
rr <- relrisk(mk_marked, sigma = cfg$sigma_km, eps = 5, casecontrol = TRUE, case = "site")
p0 <- mean(fac$is_site)
rr_df <- as.data.frame(rr); names(rr_df)[3] <- "p"
rr_df$x <- rr_df$x * 1000; rr_df$y <- rr_df$y * 1000
rr_df$lr <- log2(pmax(rr_df$p, 1e-6) / p0)
lim <- 3
p3 <- ggplot() +
  geom_raster(data = rr_df, aes(x, y, fill = pmax(pmin(lr, lim), -lim))) +
  scale_fill_gradient2(low = "#2166ac", mid = "grey96", high = "#b2182b", midpoint = 0,
                       limits = c(-lim, lim), name = "log2 ratio\nvs. average") +
  geom_sf(data = counties, fill = NA, colour = "grey40", linewidth = 0.2) +
  labs(title = "Where are facilities more (red) or less (blue) likely to be vaccination sites?",
       subtitle = sprintf("Kernel-smoothed share of facilities that are sites (bandwidth %d km); average = %.0f%%",
                          cfg$sigma_km, 100 * p0)) +
  theme_map + coord_sf(datum = NA)
save_fig(p3, "fig3_site_probability_surface.png")

# --- Fig 4 + global/local Moran's I on sites per 100k people ----------------
p4 <- ggplot(counties) + geom_sf(aes(fill = site_per100k), colour = "white", linewidth = 0.2) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Sites per\n100,000 people") +
  labs(title = "Vaccination sites per 100,000 people, by county") + theme_map + coord_sf(datum = NA)
save_fig(p4, "fig4_sites_per_100k.png")

nb <- poly2nb(counties, queen = TRUE)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
rate <- counties$site_per100k
gm <- moran.mc(rate, lw, nsim = cfg$nsim, zero.policy = TRUE, na.action = na.omit)
say("Global Moran's I (sites per 100k, %d permutations): I = %.3f, p = %.3f", cfg$nsim, gm$statistic, gm$p.value)

lm_ <- localmoran_perm(rate, lw, nsim = cfg$nsim, zero.policy = TRUE)
pcol <- grep("Sim", colnames(lm_), value = TRUE)[1]
z <- as.numeric(scale(rate)); lz <- lag.listw(lw, z, zero.policy = TRUE)
counties$lisa <- factor(ifelse(lm_[, pcol] >= 0.05, "Not significant",
                        ifelse(z > 0 & lz > 0, "High-High", ifelse(z < 0 & lz < 0, "Low-Low",
                        ifelse(z > 0 & lz < 0, "High-Low", "Low-High")))),
                        levels = c("High-High", "Low-Low", "High-Low", "Low-High", "Not significant"))
p5 <- ggplot(counties) + geom_sf(aes(fill = lisa), colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = c("High-High" = "#b2182b", "Low-Low" = "#2166ac", "High-Low" = "#ef8a62",
                               "Low-High" = "#67a9cf", "Not significant" = "grey88"),
                    name = NULL, drop = FALSE) +
  labs(title = "Local Moran's I: clusters of high / low site density",
       subtitle = sprintf("Global I = %.2f (p = %.3f)", gm$statistic, gm$p.value)) +
  theme_map + coord_sf(datum = NA)
save_fig(p5, "fig5_local_moran.png")

# =====================================================================
# STEP 2A. FORMAL TEST, FIRST-ORDER: random labelling within facility types
# =====================================================================
say("== STEP 2a: first-order Monte Carlo (%d simulations) ==", cfg$nsim)

idx_by_stratum <- split(seq_len(nrow(fac)), fac$stratum)
k_by_stratum   <- vapply(idx_by_stratum, function(ix) sum(fac$is_site[ix]), numeric(1))
n_site <- sum(k_by_stratum)

# each column = one simulated set of sites (same number per facility type, random facilities)
sim_idx <- vapply(seq_len(cfg$nsim), function(b) {
  unlist(Map(function(ix, k) if (k > 0) ix[sample.int(length(ix), k)] else integer(0),
             idx_by_stratum, k_by_stratum), use.names = FALSE)
}, integer(n_site))
obs_idx <- which(fac$is_site)

stats <- list(
  "Mean distance to nearest major town (km)" = function(ix) mean(fac$dist_town[ix]),
  "Mean distance to Nairobi (km)"            = function(ix) mean(fac$dist_nairobi[ix]),
  "Median population within catchment"       = function(ix) median(fac$pop_catch[ix], na.rm = TRUE)
)
if (has_rwi) stats[["Mean relative wealth index"]] <- function(ix) mean(fac$rwi[ix], na.rm = TRUE)

res <- do.call(rbind, lapply(names(stats), function(nm) {
  f <- stats[[nm]]; obs <- f(obs_idx); sims <- apply(sim_idx, 2, f)
  data.frame(statistic = nm, observed = obs, null_mean = mean(sims),
             null_lo95 = unname(quantile(sims, 0.025)), null_hi95 = unname(quantile(sims, 0.975)),
             z = (obs - mean(sims)) / sd(sims),
             p_two_sided = (1 + sum(abs(sims - mean(sims)) >= abs(obs - mean(sims)))) / (cfg$nsim + 1))
}))
write.csv(res, file.path(cfg$out_dir, "mc_results_first_order.csv"), row.names = FALSE)
print(format(res, digits = 3), row.names = FALSE)

long <- do.call(rbind, lapply(names(stats), function(nm)
  data.frame(statistic = nm, sim = apply(sim_idx, 2, stats[[nm]]), obs = stats[[nm]](obs_idx))))
long$statistic <- factor(long$statistic, levels = names(stats))
ann <- res; ann$statistic <- factor(ann$statistic, levels = names(stats))
ann$lab  <- sprintf("p = %.3f", ann$p_two_sided)
ann$xpos <- ifelse(ann$observed > ann$null_mean, -Inf, Inf)   # put label on the side away from the red line
ann$hj   <- ifelse(ann$observed > ann$null_mean, -0.1, 1.1)
p6 <- ggplot(long, aes(sim)) +
  geom_histogram(bins = 40, fill = "grey75", colour = "white") +
  geom_vline(aes(xintercept = obs), colour = "#d7301f", linewidth = 1) +
  geom_text(data = ann, aes(x = xpos, y = Inf, label = lab, hjust = hj), vjust = 1.5, size = 3.5, inherit.aes = FALSE) +
  facet_wrap(~statistic, scales = "free", ncol = 2) +
  labs(title = "Observed sites (red) vs. 999 random draws from the same facility types",
       x = NULL, y = "Simulations") +
  theme_minimal(base_size = 10) + theme(plot.title = element_text(face = "bold"))
save_fig(p6, "fig6_first_order_montecarlo.png", 9, 6)

# --- which counties got more / fewer sites than their facility mix predicts -------
cid_f <- fac$cid
obs_c <- tabulate(cid_f[obs_idx], nC)
sim_c <- vapply(seq_len(cfg$nsim), function(b) tabulate(cid_f[sim_idx[, b]], nC), numeric(nC))
mu <- rowMeans(sim_c); sdv <- apply(sim_c, 1, sd)
counties$obs_sites <- obs_c; counties$exp_sites <- mu
counties$z_resid <- ifelse(sdv > 0, (obs_c - mu) / sdv, NA)
counties$p_resid <- vapply(seq_len(nC), function(i)
  (1 + sum(abs(sim_c[i, ] - mu[i]) >= abs(obs_c[i] - mu[i]))) / (cfg$nsim + 1), numeric(1))
p7 <- ggplot(counties) + geom_sf(aes(fill = pmax(pmin(z_resid, 3), -3)), colour = "white", linewidth = 0.2) +
  scale_fill_gradient2(low = "#2166ac", mid = "grey96", high = "#b2182b", midpoint = 0,
                       limits = c(-3, 3), name = "z (observed vs\nexpected sites)", na.value = "grey85") +
  labs(title = "Counties with more (red) or fewer (blue) sites than chance",
       subtitle = "Expected = random draw from facilities of the same type") +
  theme_map + coord_sf(datum = NA)
save_fig(p7, "fig7_county_residuals.png")
st_drop_geometry(counties) |>
  select(cname, pop, n_fac, n_site, site_per100k, fac_per100k, exp_sites, z_resid, p_resid) |>
  write.csv(file.path(cfg$out_dir, "county_table.csv"), row.names = FALSE)

# =====================================================================
# STEP 2C. INHERITED vs ADDED BIAS
#   (a) Is the facility network itself skewed? (facilities per person, by wealth and by
#       distance to the nearest major town)
#   (b) Did sites follow, amplify or correct that skew? The comparison is the same random
#       draws as step 2a: what the facility network alone would give for sites.
# Everything is an index relative to the national average (1 = average per person), so a
# uniform shortfall in coordinate coverage does not distort it; uneven coverage still would.
# =====================================================================
say("== STEP 2c: inherited vs added bias ==")

pop5 <- aggregate(pop1, fact = max(1, round(5000 / res1_m)), fun = "sum", na.rm = TRUE)
pp <- as.data.frame(pop5, xy = TRUE); names(pp)[3] <- "pop"
pp <- pp[!is.na(pp$pop) & pp$pop > 0, ]
pp_sf <- st_as_sf(pp, coords = c("x", "y"), crs = crs(pop5)) |> st_transform(cfg$crs_m)
dm <- matrix(as.numeric(st_distance(pp_sf, towns_sf)), nrow = nrow(pp_sf)) / 1000
pp$dist_town <- apply(dm, 1, min)
if (has_rwi) {
  nn5 <- st_nearest_feature(pp_sf, r_sf)
  d5  <- as.numeric(st_distance(pp_sf, r_sf[nn5, ], by_element = TRUE))
  pp$rwi <- ifelse(d5 <= 5000, r_sf$rwi[nn5], NA)
}

# population-weighted cut points (so each wealth group holds 20% of the people)
wq_breaks <- function(x, w, probs) {
  o <- order(x); x <- x[o]; w <- w[o]; cw <- cumsum(w) / sum(w)
  vapply(probs, function(p) x[which(cw >= p)[1]], numeric(1))
}

bias_table <- function(x_fac, x_pop, w_pop, breaks, labels) {
  k  <- length(labels)
  gf <- cut(x_fac, breaks, labels = FALSE, include.lowest = TRUE)
  gp <- cut(x_pop, breaks, labels = FALSE, include.lowest = TRUE)
  pop_g <- vapply(seq_len(k), function(j) sum(w_pop[!is.na(gp) & gp == j]), numeric(1))
  cnt <- function(ix) { g <- gf[ix]; tabulate(g[!is.na(g)], k) }
  idx <- function(n) (n / pop_g) / (sum(n) / sum(pop_g))     # per-person index, national average = 1
  fac_n <- cnt(seq_along(gf)); site_n <- cnt(obs_idx)
  sims  <- apply(sim_idx, 2, function(ix) idx(cnt(ix)))         # k x nsim
  mu    <- rowMeans(sims)
  out <- data.frame(group = factor(labels, levels = labels),
                    pop_share = pop_g / sum(pop_g), fac_share = fac_n / sum(fac_n),
                    site_share = site_n / sum(site_n),
                    fac_index = idx(fac_n), site_index = idx(site_n),
                    null_mean = mu, null_lo = apply(sims, 1, quantile, 0.025),
                    null_hi = apply(sims, 1, quantile, 0.975))
  out$p <- vapply(seq_len(k), function(j) (1 + sum(abs(sims[j, ] - mu[j]) >= abs(out$site_index[j] - mu[j]))) / (cfg$nsim + 1), numeric(1))
  g_null <- sims[k, ] - sims[1, ]
  grad <- data.frame(first = labels[1], last = labels[k],
                     facilities = out$fac_index[k] - out$fac_index[1],
                     sites = out$site_index[k] - out$site_index[1],
                     random_draw = mean(g_null),
                     added = (out$site_index[k] - out$site_index[1]) - mean(g_null),
                     added_lo = (out$site_index[k] - out$site_index[1]) - unname(quantile(g_null, 0.975)),
                     added_hi = (out$site_index[k] - out$site_index[1]) - unname(quantile(g_null, 0.025)),
                     p_added = (1 + sum(abs(g_null - mean(g_null)) >= abs((out$site_index[k] - out$site_index[1]) - mean(g_null)))) / (cfg$nsim + 1))
  list(table = out, grad = grad)
}

tabs <- list()
if (has_rwi) {
  okp <- !is.na(pp$rwi)
  b_w <- wq_breaks(pp$rwi[okp], pp$pop[okp], c(0.2, 0.4, 0.6, 0.8))
  tabs[["Wealth fifth of the population"]] <-
    bias_table(fac$rwi, pp$rwi, pp$pop, c(-Inf, b_w, Inf), c("Poorest", "2nd", "3rd", "4th", "Richest"))
}
tabs[["Km to nearest major town"]] <-
  bias_table(fac$dist_town, pp$dist_town, pp$pop, c(-Inf, 25, 50, 100, 200, Inf),
             c("<25", "25-50", "50-100", "100-200", ">200"))

bt <- do.call(rbind, lapply(names(tabs), function(nm) cbind(panel = nm, tabs[[nm]]$table)))
bg <- do.call(rbind, lapply(names(tabs), function(nm) cbind(panel = nm, tabs[[nm]]$grad)))
write.csv(bt, file.path(cfg$out_dir, "bias_decomposition_table.csv"), row.names = FALSE)
write.csv(bg, file.path(cfg$out_dir, "bias_decomposition_gradients.csv"), row.names = FALSE)
for (i in seq_len(nrow(bg)))
  say("%s\n   %s vs %s, per-person index: facilities %.2f -> gradient %+.2f | sites gradient %+.2f | random draw would give %+.2f | ADDED %+.2f (95%% %+.2f to %+.2f), p = %.3f",
      bg$panel[i], bg$last[i], bg$first[i], tabs[[i]]$table$fac_index[nrow(tabs[[i]]$table)], bg$facilities[i], bg$sites[i],
      bg$random_draw[i], bg$added[i], bg$added_lo[i], bg$added_hi[i], bg$p_added[i])

bars <- rbind(
  data.frame(panel = bt$panel, group = bt$group, series = "Facilities (inherited network)", val = bt$fac_index, lo = NA, hi = NA),
  data.frame(panel = bt$panel, group = bt$group, series = "Vaccination sites (observed)", val = bt$site_index, lo = NA, hi = NA),
  data.frame(panel = bt$panel, group = bt$group, series = "Sites expected if drawn at random from facilities (95% band)",
             val = bt$null_mean, lo = bt$null_lo, hi = bt$null_hi))
bars$series <- factor(bars$series, levels = unique(bars$series))
bars$group  <- factor(bars$group, levels = unique(as.character(bt$group)))
p9 <- ggplot(bars, aes(group, val, fill = series)) +
  geom_hline(yintercept = 1, colour = "grey50", linewidth = 0.3) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.85), width = 0.3, na.rm = TRUE) +
  facet_wrap(~panel, scales = "free_x", ncol = 2) +
  scale_fill_manual(values = c("#2c7fb8", "#d7301f", "#b0b0b0"), name = NULL) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(title = "Inherited bias (blue) vs. what the rollout added (red vs. grey)",
       subtitle = "Per-person index, national average = 1. Grey = what a random draw from the same facility types would give.",
       x = NULL, y = "Per-person index") +
  theme_minimal(base_size = 15) + theme(plot.title = element_text(face = "bold", size = 17), legend.position = "bottom",
                                        legend.text = element_text(size = 12), plot.subtitle = element_text(size = 12),
                                        strip.text = element_text(face = "bold"))
save_fig(p9, "fig9_inherited_vs_added_bias.png", 12, 6)

# =====================================================================
# STEP 2B. FORMAL TEST, SECOND-ORDER: pair correlation function (PCF)
# =====================================================================
say("== STEP 2b: second-order PCF envelope (%d simulations) ==", cfg$nsim)
mk <- function(ix) ppp(fac$x_km[ix], fac$y_km[ix], window = W_km, check = FALSE)
obs_ppp  <- mk(obs_idx)
sim_list <- lapply(seq_len(cfg$nsim), function(b) mk(sim_idx[, b]))
r_grid   <- seq(0, cfg$rmax_km, length.out = 201)

t0 <- Sys.time()
env <- envelope(obs_ppp, fun = pcf, nsim = cfg$nsim, simulate = sim_list, savefuns = TRUE,
                nrank = 25, r = r_grid, divisor = "d", verbose = FALSE)   # 25/1000 each tail = 95% band
say("PCF envelope done in %.1f minutes", as.numeric(difftime(Sys.time(), t0, units = "mins")))

mad <- mad.test(env, rinterval = cfg$rinterval_km, verbose = FALSE)
dcl <- dclf.test(env, rinterval = cfg$rinterval_km, verbose = FALSE)
say("Global PCF tests over %d-%d km: MAD p = %.3f | DCLF p = %.3f",
    cfg$rinterval_km[1], cfg$rinterval_km[2], mad$p.value, dcl$p.value)
write.csv(data.frame(test = c("MAD", "DCLF"), p_value = c(mad$p.value, dcl$p.value),
                     r_min_km = cfg$rinterval_km[1], r_max_km = cfg$rinterval_km[2]),
          file.path(cfg$out_dir, "pcf_global_tests.csv"), row.names = FALSE)

d <- as.data.frame(env)
d <- d[d$r > 0 & is.finite(d$obs) & d$obs > 0 & d$lo > 0, ]   # log axis needs positive values
p8 <- ggplot(d, aes(r)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
  geom_line(aes(y = mmean), linetype = "dashed", colour = "grey35") +
  geom_line(aes(y = obs), colour = "#d7301f", linewidth = 1) +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) +
  scale_y_log10() +
  labs(title = "Pair correlation function of vaccination sites",
       subtitle = sprintf("Red = observed; grey band = 95%% envelope of %d random draws from the same facility types.  MAD p = %.3f, DCLF p = %.3f",
                          cfg$nsim, mad$p.value, dcl$p.value),
       x = "Distance between sites (km)", y = "g(r)  (log scale)") +
  theme_minimal(base_size = 11) + theme(plot.title = element_text(face = "bold"),
                                        plot.subtitle = element_text(size = 8.5))
save_fig(p8, "fig8_pcf_envelope.png", 8, 5)

# =====================================================================
# STEP 3. CONCLUSION: printed helper (write your own words in the report)
# =====================================================================
say("\n== STEP 3: summary to base your conclusion on ==")
say("Sites analysed: %d of %d facilities; %d facility types", n_site, nrow(fac), length(idx_by_stratum))
for (i in seq_len(nrow(res)))
  say(" - %s: observed %.2f vs null mean %.2f (95%% %.2f to %.2f), p = %.3f",
      res$statistic[i], res$observed[i], res$null_mean[i], res$null_lo95[i], res$null_hi95[i], res$p_two_sided[i])
say(" - PCF global tests: MAD p = %.3f, DCLF p = %.3f", mad$p.value, dcl$p.value)
for (i in seq_len(nrow(bg)))
  say(" - %s: facility gradient %+.2f; sites %+.2f; added by the rollout %+.2f (95%% %+.2f to %+.2f), p = %.3f",
      bg$panel[i], bg$facilities[i], bg$sites[i], bg$added[i], bg$added_lo[i], bg$added_hi[i], bg$p_added[i])
say("All outputs are in ./%s/", cfg$out_dir)
