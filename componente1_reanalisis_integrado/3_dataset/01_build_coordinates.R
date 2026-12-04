# Builds 3_dataset/coordinates/coords_manual_overrides.csv from the hand-filled lat_lon column of
# coordinates/S*_Metadata.xlsx (coordinates taken from each paper). Only needed when an Excel file changes.
# Accepted lat_lon formats: decimal, degrees-minutes-seconds, or a lat/lon range (its centre is used).
source("R/helpers.R"); source("R/srr_to_sample.R")
suppressPackageStartupMessages({ library(readxl); library(dplyr) })

COORD_DIR <- file.path("3_dataset", "coordinates")
RESOLUTION <- c(S4  = "locality in the paper (icipe meliponary, Nairobi)",
                S5  = "prefecture (centre of the range in the paper)",
                S9  = "locality in the paper",
                S11 = "locality in the paper (Table S1: Wat Umong / Chiang Mai University)")

parse_coord_text <- function(s) {
  na <- list(lat = NA_real_, lon = NA_real_, type = NA_character_)
  if (is.na(s) || !nzchar(trimws(s))) return(na)
  x <- gsub("[′’´`]", "'", as.character(s))
  x <- gsub("[″”]", "\"", x)
  x <- gsub("[−–—]", "-", x)
  x <- gsub("''", "\"", x, fixed = TRUE)
  x <- gsub("(?<=[0-9'\"°])\\s*-\\s*(?=[0-9])", " ~ ", x, perl = TRUE)     # dash between values = range
  pat <- "(-?[0-9]+(?:\\.[0-9]+)?)\\s*°\\s*(?:([0-9]+(?:\\.[0-9]+)?)\\s*')?\\s*(?:([0-9]+(?:\\.[0-9]+)?)\\s*\")?\\s*([NSEWnsew])?"
  groups <- function(txt) {
    m <- gregexpr(pat, txt, perl = TRUE)[[1]]
    if (m[1] == -1) return(NULL)
    st <- attr(m, "capture.start"); ln <- attr(m, "capture.length")
    lapply(seq_along(m), function(i) {
      g <- function(k) if (ln[i, k] > 0) substr(txt, st[i, k], st[i, k] + ln[i, k] - 1) else NA_character_
      d <- as.numeric(g(1)); mi <- as.numeric(g(2)); se <- as.numeric(g(3)); h <- toupper(g(4))
      v <- abs(d) + ifelse(is.na(mi), 0, mi / 60) + ifelse(is.na(se), 0, se / 3600)
      list(v = v * ifelse(d < 0 || (!is.na(h) && h %in% c("S", "W")), -1, 1), h = h)
    })
  }
  parts <- trimws(strsplit(x, ",")[[1]])
  if (length(parts) == 2) {                                                     # range: "lat1-lat2, lon1-lon2"
    g1 <- groups(parts[1]); g2 <- groups(parts[2])
    if (length(g1) == 2 && length(g2) == 2)
      return(list(lat = mean(c(g1[[1]]$v, g1[[2]]$v)), lon = mean(c(g2[[1]]$v, g2[[2]]$v)), type = "range_centre"))
  }
  g <- groups(x)
  if (length(g) == 2) {                                                         # degrees-minutes-seconds
    v <- sapply(g, `[[`, "v"); if (!is.na(g[[1]]$h) && g[[1]]$h %in% c("E", "W")) v <- rev(v)
    if (abs(v[1]) <= 90 && abs(v[2]) <= 180) return(list(lat = v[1], lon = v[2], type = "dms"))
  }
  if (!grepl("°|'", x)) {                                                  # decimal
    ll <- parse_latlon(x)
    if (!is.na(ll$lat[1])) return(list(lat = ll$lat[1], lon = ll$lon[1], type = "decimal"))
  }
  na
}

files <- list.files(COORD_DIR, pattern = "^S[0-9]+.*Metadata.*\\.xlsx$", full.names = TRUE)
x <- bind_rows(lapply(files, function(f) {
  d <- as.data.frame(read_excel(f, col_types = "text"))
  p <- lapply(d$lat_lon, parse_coord_text)
  data.frame(run = d$Run, sample_id = unname(SRR_TO_SAMPLE[d$Run]), study = d$Study_id,
             site = if ("site_table_S1" %in% names(d)) d$site_table_S1 else NA_character_,
             text = d$lat_lon, lat = sapply(p, `[[`, "lat"), lon = sapply(p, `[[`, "lon"),
             type = sapply(p, `[[`, "type"), stringsAsFactors = FALSE)
}))
cat(sprintf("Rows: %d | runs without sample_id: %d | unreadable coordinates: %d\n",
            nrow(x), sum(is.na(x$sample_id)), sum(is.na(x$lat))))
if (anyDuplicated(na.omit(x$sample_id))) stop("Duplicated sample_id across Excel files.")
x <- x[!is.na(x$sample_id) & !is.na(x$lat), ]
x$resolution <- unname(RESOLUTION[x$study])
x$note <- paste0("text in Excel: ", x$text, ifelse(is.na(x$site), "", paste0("; site: ", x$site)))
print(x %>% group_by(study, type) %>% summarise(n = n(), points = n_distinct(paste(lat, lon)), .groups = "drop") %>% as.data.frame(),
      row.names = FALSE)
out <- x %>% transmute(sample_id, lat = round(lat, 5), lon = round(lon, 5), study, run, type, resolution, note)
write.csv(out, file.path(COORD_DIR, "coords_manual_overrides.csv"), row.names = FALSE)
cat("Written:", file.path(COORD_DIR, "coords_manual_overrides.csv"), "\n")
