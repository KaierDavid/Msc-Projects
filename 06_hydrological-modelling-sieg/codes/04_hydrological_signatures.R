###################################################################################################
#### Characterizing catchment response and streamflow dynamics: hydrological signatures ###########
###################################################################################################

# Load libraries
library(sf)
library(ggplot2)
library(ggspatial)
library(lfstat)

# setwd("~/Studium/Master/04_Semester/Hydrological Modelling/hydrological-modelling/")  # run scripts from the project folder instead

# Set locale to English for month names
Sys.setlocale("LC_TIME", "C")

utm_crs <- 25832  # ETRS89 / UTM zone 32N

dir.create("Figures", showWarnings = FALSE)

# ------------------------------------------------------------------------
# Shared publication theme, used for every figure in this script
# ------------------------------------------------------------------------
theme_pub <- theme_bw(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 13, hjust = 0),
    plot.subtitle    = element_text(size = 10, colour = "grey30"),
    axis.title       = element_text(size = 11),
    axis.text        = element_text(size = 9, colour = "black"),
    legend.title     = element_text(size = 10, face = "bold"),
    legend.text      = element_text(size = 9),
    legend.position  = "right",
    panel.grid.major = element_line(colour = "grey85", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.4),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

add_map_furniture <- function(p) {
  p + annotation_scale(location = "bl", width_hint = 0.3, style = "ticks") +
    annotation_north_arrow(location = "tr", which_north = "true",
                           style = north_arrow_fancy_orienteering(),
                           height = unit(1.1, "cm"), width = unit(1.1, "cm"))
}

# Read data
ts <- read.csv('data/Sieg_upload.csv')
ts$date <- as.Date(ts$date)

catchments <- st_read("Data/catchment_sieg/catchment_sieg.shp")
catchments_utm <- st_transform(catchments, utm_crs)
area_m2 <- as.numeric(st_area(catchments))

# Convert discharge from m3/s to mm/day
ts$discharge_mm_d <- ts$discharge_m3_s * 1000 * 24 * 3600 / area_m2

# Check data
head(ts)
summary(ts$discharge_mm_d)

# ------------------------------------------------------------------------
# Monthly aggregation
# ------------------------------------------------------------------------
order_months <- c("January", "February", "March", "April", "May", "June",
                  "July", "August", "September", "October", "November", "December")

ts$month <- factor(format(ts$date, "%m"), 
                   levels = sprintf("%02d", 1:12), 
                   labels = order_months)

years <- as.numeric(difftime(max(ts$date), min(ts$date), units = "days")) / 365.25

monthlyQ <- aggregate(discharge_mm_d ~ month, data = ts, FUN = mean, na.rm = TRUE, drop = FALSE)
monthlyP <- aggregate(precipitation_mm ~ month, data = ts, FUN = mean, na.rm = TRUE, drop = FALSE)
monthlyPET <- aggregate(pet_mm ~ month, data = ts, FUN = mean, na.rm = TRUE, drop = FALSE)
monthlyT <- aggregate(temperature_mean ~ month, data = ts, FUN = mean, na.rm = TRUE, drop = FALSE)

# ---- Monthly mean discharge ----
p_monthlyQ <- ggplot(monthlyQ, aes(x = month, y = discharge_mm_d)) +
  geom_col(fill = "steelblue") +
  labs(title = "Monthly Mean Discharge", x = NULL, y = "Q (mm/day)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_monthlyQ)
ggsave("Figures/07_monthly_discharge.png", p_monthlyQ, width = 7, height = 5, dpi = 300)

# ---- Monthly P, PET, Q combined ----
monthly_combo <- data.frame(
  month           = monthlyP$month,
  precipitation_mm = monthlyP$precipitation_mm,
  discharge_mm_d   = monthlyQ$discharge_mm_d,
  pet_mm           = monthlyPET$pet_mm
)

p_monthly_combo <- ggplot(monthly_combo, aes(x = month)) +
  geom_col(aes(y = precipitation_mm, fill = "Precipitation"), alpha = 0.7) +
  geom_line(aes(y = discharge_mm_d, colour = "Discharge", group = 1), linewidth = 0.9) +
  geom_point(aes(y = discharge_mm_d, colour = "Discharge"), size = 1.8) +
  geom_line(aes(y = pet_mm, colour = "PET", group = 1), linewidth = 0.9) +
  geom_point(aes(y = pet_mm, colour = "PET"), size = 1.8) +
  scale_fill_manual(name = NULL, values = c("Precipitation" = "steelblue")) +
  scale_colour_manual(name = NULL, values = c("Discharge" = "black", "PET" = "darkorange")) +
  labs(title = "Monthly Water Balance Components", x = NULL, y = "Flux (mm)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_monthly_combo)
ggsave("Figures/08_monthly_water_balance.png", p_monthly_combo, width = 7.5, height = 5, dpi = 300)

# ---- Monthly temperature ----
p_monthlyT <- ggplot(monthlyT, aes(x = month, y = temperature_mean)) +
  geom_col(aes(fill = temperature_mean > 0)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c("TRUE" = "tomato", "FALSE" = "steelblue"), guide = "none") +
  labs(title = "Monthly Mean Temperature", x = NULL, y = "Temperature (\u00b0C)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_monthlyT)
ggsave("Figures/09_monthly_temperature.png", p_monthlyT, width = 7, height = 5, dpi = 300)

# ------------------------------------------------------------------------
# Annual scale
# ------------------------------------------------------------------------
annualQ <- aggregate(discharge_mm_d ~ format(date, "%Y"), data = ts, FUN = sum)
annualP <- aggregate(precipitation_mm ~ format(date, "%Y"), data = ts, FUN = sum)
names(annualQ) <- c("year", "discharge_mm_d")
names(annualP) <- c("year", "precipitation_mm")
annualQ$year <- as.integer(annualQ$year)
annualP$year <- as.integer(annualP$year)

# ---- Annual discharge ----
p_annualQ <- ggplot(annualQ, aes(x = year, y = discharge_mm_d)) +
  geom_col(fill = "steelblue") +
  labs(title = "Annual Total Discharge", x = "Year", y = "Q (mm/yr)") +
  theme_pub

print(p_annualQ)
ggsave("Figures/10_annual_discharge.png", p_annualQ, width = 7, height = 5, dpi = 300)

# ---- Annual precipitation vs. discharge ----
annual_combo <- merge(annualP, annualQ, by = "year")
r_annual <- cor(annual_combo$precipitation_mm, annual_combo$discharge_mm_d)

p_annual_scatter <- ggplot(annual_combo, aes(x = precipitation_mm, y = discharge_mm_d)) +
  geom_point(size = 2.5, colour = "steelblue") +
  geom_smooth(method = "lm", se = FALSE, colour = "black", linetype = "dashed", linewidth = 0.6) +
  labs(title = "Annual Precipitation vs. Discharge",
       subtitle = paste0("r = ", round(r_annual, 2)),
       x = "Annual precipitation (mm)", y = "Annual discharge (mm)") +
  theme_pub

print(p_annual_scatter)
ggsave("Figures/11_annual_precip_vs_discharge.png", p_annual_scatter, width = 6, height = 5.5, dpi = 300)

# ------------------------------------------------------------------------
# Temperature indicators
# ------------------------------------------------------------------------
min(ts$temperature_mean)
freeze_days <- length(which(ts$temperature_mean < 0))
percent_freeze_days <- freeze_days / nrow(ts) * 100

# ------------------------------------------------------------------------
# Water balance signatures
# ------------------------------------------------------------------------
dryness_index <- sum(ts$pet_mm) / sum(ts$precipitation_mm)  # PET/P
AET <- (sum(ts$precipitation_mm) - sum(ts$discharge_mm_d)) / years
aridity_index <- sum(ts$precipitation_mm) / sum(ts$pet_mm)   # P/PET
runoff_ratio <- sum(ts$discharge_mm_d) / sum(ts$precipitation_mm)

# ------------------------------------------------------------------------
# Flow duration curve
# ------------------------------------------------------------------------
Qsort <- sort(ts$discharge_mm_d, decreasing = TRUE)
df_fdc <- data.frame(x = 100 / length(Qsort) * 1:length(Qsort), y = Qsort)

# Slope of FDC between Q33 and Q66
Q33 <- quantile(ts$discharge_mm_d, 0.33, na.rm = TRUE)
Q66 <- quantile(ts$discharge_mm_d, 0.66, na.rm = TRUE)
slope_FDC <- (Q33 - Q66) / (0.66 - 0.33) * 100

p_fdc <- ggplot(df_fdc, aes(x = x, y = y)) +
  geom_line(colour = "steelblue", linewidth = 0.8) +
  geom_vline(xintercept = c(33, 66), linetype = "dotted", colour = "grey40") +
  scale_y_log10() +
  labs(title = "Flow Duration Curve",
       subtitle = paste0("Slope (Q33\u2013Q66) = ", round(slope_FDC, 1), "%"),
       x = "Percentage of time flow is exceeded (%)", y = "Discharge (mm/d, log scale)") +
  theme_pub

print(p_fdc)
ggsave("Figures/12_flow_duration_curve.png", p_fdc, width = 6.5, height = 5, dpi = 300)

# Coefficient of variation
cvQ <- var(ts$discharge_mm_d, na.rm = TRUE) / mean(ts$discharge_mm_d, na.rm = TRUE)

# ------------------------------------------------------------------------
# Aquifer type map (ggplot2)
# ------------------------------------------------------------------------
aquifer_type <- st_read("Descriptors/aquifer_type.shp") |> st_transform(utm_crs)

catchments_aquifer_type <- st_crop(x = aquifer_type["had16_hydr"], 
                                   catchments_utm[1], snap = "out")
catchments_aquifer_type <- st_intersection(catchments_aquifer_type, catchments_utm[1])

catchments_aquifer_type$area_m2 <- st_area(catchments_aquifer_type)
total_area <- sum(catchments_aquifer_type$area_m2)

aquifer_names <- c("1" = "Water bodies", "2" = "Porous", "3" = "Fractured",
                   "4" = "Karstic", "5" = "Aquitard")
aquifer_colors <- c("1" = "dodgerblue", "2" = "khaki", "3" = "darkorange",
                    "4" = "mediumpurple", "5" = "grey60")

aquifer_fractions <- sapply(names(aquifer_names), function(id) {
  sum(catchments_aquifer_type$area_m2[catchments_aquifer_type$had16_hydr == as.numeric(id)]) / total_area
})

aquifer_legend_labels <- setNames(
  paste0(aquifer_names, " (", sprintf("%.1f", aquifer_fractions * 100), "%)"),
  names(aquifer_names)
)

p_aquifer <- ggplot() +
  geom_sf(data = catchments_aquifer_type, aes(fill = factor(had16_hydr)), colour = NA) +
  geom_sf(data = catchments_utm, fill = NA, colour = "black", linewidth = 0.5) +
  coord_sf(crs = utm_crs, datum = st_crs(utm_crs)) +
  scale_fill_manual(name = "Aquifer type", values = aquifer_colors, labels = aquifer_legend_labels) +
  labs(title = "Aquifer Type in the Catchment", x = "Easting (m)", y = "Northing (m)") +
  theme_pub
p_aquifer <- add_map_furniture(p_aquifer)

print(p_aquifer)
ggsave("Figures/06_aquifer_type.png", p_aquifer, width = 8, height = 6.5, dpi = 300)

# Individual fractions
water_portion <- aquifer_fractions["1"]
porous_portion <- aquifer_fractions["2"]
fractured_portion <- aquifer_fractions["3"]
karstic_portion <- aquifer_fractions["4"]
aquitard_portion <- aquifer_fractions["5"]

# ------------------------------------------------------------------------
# Baseflow separation
# ------------------------------------------------------------------------
Qbase <- baseflow(ts$discharge_mm_d, tp.factor = 0.9, block.len = 5)

baseflow_df <- data.frame(
  date       = ts$date[1:365],
  Streamflow = ts$discharge_mm_d[1:365],
  Baseflow   = Qbase[1:365]
)

p_baseflow <- ggplot(baseflow_df, aes(x = date)) +
  geom_line(aes(y = Streamflow, colour = "Streamflow"), linewidth = 0.5) +
  geom_line(aes(y = Baseflow, colour = "Baseflow"), linewidth = 0.9) +
  scale_colour_manual(name = NULL, values = c("Streamflow" = "grey50", "Baseflow" = "steelblue")) +
  scale_x_date(date_labels = "%b", date_breaks = "1 month") +
  labs(title = "Baseflow Separation (Year 1)", x = NULL, y = "Streamflow (mm/d)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_baseflow)
ggsave("Figures/13_baseflow_separation.png", p_baseflow, width = 8, height = 5, dpi = 300)

# Compare filter parameters
Qbase2 <- baseflow(ts$discharge_mm_d, tp.factor = 0.9, block.len = 7)
Qbase3 <- baseflow(ts$discharge_mm_d, tp.factor = 0.7, block.len = 7)

baseflow_compare_long <- do.call(rbind, list(
  data.frame(date = ts$date[1:365], flow = ts$discharge_mm_d[1:365], series = "Streamflow"),
  data.frame(date = ts$date[1:365], flow = Qbase[1:365],  series = "tp=0.9, block=5"),
  data.frame(date = ts$date[1:365], flow = Qbase2[1:365], series = "tp=0.9, block=7"),
  data.frame(date = ts$date[1:365], flow = Qbase3[1:365], series = "tp=0.7, block=7")
))
baseflow_compare_long$series <- factor(
  baseflow_compare_long$series,
  levels = c("Streamflow", "tp=0.9, block=5", "tp=0.9, block=7", "tp=0.7, block=7")
)

p_baseflow_compare <- ggplot(baseflow_compare_long, aes(x = date, y = flow, colour = series)) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(name = NULL, values = c(
    "Streamflow"       = "grey60",
    "tp=0.9, block=5"  = "steelblue",
    "tp=0.9, block=7"  = "tomato",
    "tp=0.7, block=7"  = "goldenrod"
  )) +
  scale_x_date(date_labels = "%b", date_breaks = "1 month") +
  labs(title = "Baseflow Filter Comparison (Year 1)", x = NULL, y = "Streamflow (mm/d)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_baseflow_compare)
ggsave("Figures/14_baseflow_filter_comparison.png", p_baseflow_compare, width = 8, height = 5, dpi = 300)

# Baseflow indices
BFI <- sum(Qbase, na.rm = TRUE) / sum(ts$discharge_mm_d, na.rm = TRUE)
BFI2 <- sum(Qbase2, na.rm = TRUE) / sum(ts$discharge_mm_d, na.rm = TRUE)
BFI3 <- sum(Qbase3, na.rm = TRUE) / sum(ts$discharge_mm_d, na.rm = TRUE)

# ------------------------------------------------------------------------
# Recession constant K
# ------------------------------------------------------------------------
Qlow_df <- createlfobj(ts(ts$discharge_mm_d), startdate = ts$date[1], baseflow = FALSE)

# Test different thresholds
recession(Qlow_df, method = "MRC", seglen = 7, threshold = 70)  # low flows
recession(Qlow_df, method = "MRC", seglen = 7, threshold = 50)  # medium flows
recession(Qlow_df, method = "MRC", seglen = 7, threshold = 10)  # all flows

# Test different segment lengths
recession(Qlow_df, method = "MRC", seglen = 10, threshold = 70)
recession(Qlow_df, method = "MRC", seglen = 8, threshold = 70)
recession(Qlow_df, method = "MRC", seglen = 5, threshold = 70)
recession(Qlow_df, method = "MRC", seglen = 2, threshold = 70)

K <- exp(-1 / recession(Qlow_df, method = "MRC", seglen = 7, threshold = 70))

# ------------------------------------------------------------------------
# Summary of hydrological signatures
# ------------------------------------------------------------------------
cat("\n===== HYDROLOGICAL SIGNATURES =====\n")
cat("Mean annual precipitation:", sum(ts$precipitation_mm)/years, "mm/yr\n")
cat("Mean annual discharge:", sum(ts$discharge_mm_d)/years, "mm/yr\n")
cat("Mean annual PET:", sum(ts$pet_mm)/years, "mm/yr\n")
cat("AET (P-Q):", AET, "mm/yr\n")
cat("Runoff ratio:", runoff_ratio, "\n")
cat("Aridity index (P/PET):", aridity_index, "\n")
cat("Dryness index (PET/P):", dryness_index, "\n")
cat("Freeze days:", freeze_days, "(", percent_freeze_days, "%)\n")
cat("BFI:", BFI, "\n")
cat("Recession constant K:", K, "\n")
cat("CV of Q:", cvQ, "\n")
cat("FDC slope (Q33-Q66):", slope_FDC, "%\n")
cat("\nAquifer fractions:\n")
cat("  Water:", water_portion * 100, "%\n")
cat("  Porous:", porous_portion * 100, "%\n")
cat("  Fractured:", fractured_portion * 100, "%\n")
cat("  Karstic:", karstic_portion * 100, "%\n")
cat("  Aquitard:", aquitard_portion * 100, "%\n")