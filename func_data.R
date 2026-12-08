# Data of the applications, read from data/data.csv. The file has one row per quarter and one column
# per series; the column `path` marks the sample ("historical") and the two scenarios of the Federal
# Reserve's 2026 stress test ("baseline", "adverse"), whose rows hold the published paths in the
# units of the series and are empty elsewhere.
#   data_cf()    Yraw (quarterly mts, 23 series), scen_mat (scenario x quarter x series; the three
#                series restricted in every stress-test scenario, NA elsewhere), scen_add (house and
#                equity prices, restricted in the five-variable scenarios), scen_fed (the Fed's paths
#                of output growth, income growth and the mortgage rate, used for comparison only)
#   data_girf()  Yraw (quarterly mts, 11 series in the recursive ordering of the financial-shock
#                application)
VARS_CF <- c("GDPC1", "PCECC96", "PRFIx", "GCEC1", "RDI", "INDPRO", "CPIAUCSL", "CPILFESL", "PCECTPI",
             "PCEPILFE", "HPI", "HOUST", "MR", "PAYEMS", "UNRATE", "FEDFUNDS", "GS1", "GS10", "EBP",
             "NFCI", "EXUSUKx", "OILPRICEx", "SP500")
VARS_GIRF <- c("GDPC1", "CPIAUCSL", "PAYEMS", "EARGDP", "UKRGDP", "EBP", "FEDFUNDS", "GS10", "SP500",
               "USDEUR", "EXUSUKx")

# Decimal strings to doubles, exactly and in the same way on every platform (the built-in conversion
# can be off by one unit in the last place for 16 or 17 significant digits). A plain decimal with at
# most 15 digits is the ratio of an integer and a power of ten, both exact, so one division gives the
# nearest double. Longer strings carry 17 significant digits, which identify one double: it is found
# among the neighbours of the built-in conversion as the one that prints back to the same string.
num_exact <- function(s) {
  x <- rep(NA_real_, length(s)); s <- trimws(s); ok <- nzchar(s) & !is.na(s)
  short <- ok & grepl("^-?[0-9]+(\\.[0-9]+)?$", s) & nchar(gsub("[-.]", "", s)) <= 15
  dec <- ifelse(grepl(".", s[short], fixed = TRUE), nchar(sub("^[^.]*\\.?", "", s[short])), 0)
  x[short] <- as.numeric(sub(".", "", s[short], fixed = TRUE)) / 10^dec
  for (i in which(ok & !short)) {
    x0 <- as.numeric(s[i]); cand <- x0 + (-3:3) * 2^(floor(log2(abs(x0))) - 52)
    hit <- cand[sprintf("%.17g", cand) == s[i]]
    if (length(hit) != 1) stop("data value not identified: ", s[i])
    x[i] <- hit
  }
  x
}

read_data <- function(file = "data/data.csv") {
  d <- read.csv(file, check.names = FALSE, colClasses = "character")
  num <- setdiff(names(d), c("date", "path")); d[num] <- lapply(d[num], num_exact); d
}

data_hist <- function(vars, file = "data/data.csv") {
  d <- read_data(file); d <- d[d$path == "historical", ]
  first <- as.POSIXlt(as.Date(d$date[1]))
  Y <- ts(matrix(unlist(d[vars], use.names = FALSE), nrow(d), dimnames = list(NULL, vars)),
          start = c(first$year + 1900, first$mon %/% 3 + 1), frequency = 4)
  dimnames(Y) <- list(d$date, vars)                    # ts() drops the dates
  Y
}

data_scen <- function(vars, all_vars = vars, file = "data/data.csv") {
  d <- read_data(file); sc <- c("baseline", "adverse"); dates <- d$date[d$path == sc[1]]
  A <- array(NA_real_, c(2, length(dates), length(all_vars)),
             dimnames = list(scenario = sc, date = dates, variable = all_vars))
  for (s in sc) for (v in vars) A[s, , v] <- d[d$path == s, v]
  A
}

data_cf <- function(file = "data/data.csv")
  list(Yraw = data_hist(VARS_CF, file),
       scen_mat = data_scen(c("CPIAUCSL", "UNRATE", "GS10"), VARS_CF, file),
       scen_add = data_scen(c("HPI", "SP500"), file = file),
       scen_fed = data_scen(c("GDPC1", "RDI", "MR"), file = file))

data_girf <- function(file = "data/data.csv") list(Yraw = data_hist(VARS_GIRF, file))
