# ============================================================================
# Catchment descriptor plots --  ggplot2 versions
# All maps are displayed in UTM zone 32N (EPSG:25832, ETRS89-based),
# ============================================================================

library(ggplot2)
library(sf)
library(raster)
library(ggspatial)
library(cowplot)
library(rnaturalearth)
library(rnaturalearthdata)
library(viridis)
library(colorspace)  # for the hypsometric "Terrain" palette used in the DEM plot

# setwd("~/Studium/Master/04_Semester/Hydrological Modelling/hydrological-modelling/")  # run scripts from the project folder instead

utm_crs <- 25832  # ETRS89 / UTM zone 32N

dir.create("Figures", showWarnings = FALSE)

# ----------------------------------------------------------------------------
# Shared  theme
# ----------------------------------------------------------------------------
theme_pub <- theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 13, hjust = 0),
    plot.subtitle   = element_text(size = 10, colour = "grey30"),
    axis.title      = element_text(size = 11),
    axis.text       = element_text(size = 9, colour = "black"),
    axis.text.x     = element_text(angle = 0),
    legend.title    = element_text(size = 10, face = "bold"),
    legend.text     = element_text(size = 9),
    legend.position = "right",
    panel.grid.major = element_line(colour = "grey85", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.4),
    plot.background = element_rect(fill = "white", colour = NA)
  )

# a small helper to add the standard scale bar + north arrow to any UTM map
add_map_furniture <- function(p) {
  p +
    annotation_scale(location = "bl", width_hint = 0.3, style = "ticks") +
    annotation_north_arrow(
      location = "tr", which_north = "true",
      style = north_arrow_fancy_orienteering(),
      height = unit(1.1, "cm"), width = unit(1.1, "cm")
    )
}

# ----------------------------------------------------------------------------
# Read + reproject catchment boundary to UTM32N (used by every plot below)
# ----------------------------------------------------------------------------
catchments <- st_read("Data/catchment_sieg/catchment_sieg.shp") |> st_transform(utm_crs)

catchment_area <- st_area(catchments[1])  # m2

# ============================================================================
# PLOT 1 -- Catchment boundary
# ============================================================================
p_catchment <- ggplot() +
  geom_sf(data = catchments, fill = "lightblue", colour = "black", linewidth = 0.4) +
  coord_sf(crs = utm_crs, datum = st_crs(utm_crs)) +
  labs(title = "Sieg Catchment", x = "Easting (m)", y = "Northing (m)") +
  theme_pub
p_catchment <- add_map_furniture(p_catchment)

print(p_catchment)
ggsave("Figures/01_catchment_boundary.png", p_catchment, width = 7, height = 6, dpi = 300)


# ============================================================================
# PLOT 2 -- Mean elevation (DEM) with a Germany locator inset
# ============================================================================
dem <- raster("Data/dem_100m_temp_etrs89_clipped_snapped.tif")

# crop/mask in the DEM's native CRS first (as in the original workflow),
# then reproject the masked raster to UTM32N purely for display
catchments_dem_native <- crop(dem, catchments |> st_transform(crs(dem)), snap = "out")
catchments_dem_native <- mask(catchments_dem_native, catchments |> st_transform(crs(dem)))

dem_mean <- cellStats(catchments_dem_native, "mean")

catchments_dem <- projectRaster(catchments_dem_native, crs = paste0("EPSG:", utm_crs))

dem_df <- as.data.frame(catchments_dem, xy = TRUE)
names(dem_df)[3] <- "elevation"
dem_df <- na.omit(dem_df)

library(dplyr)  # for group_by/summarise used to dissolve river segments by name

# --- major rivers within the catchment (official GSK3C dataset) ---
rivers_official <- st_read(
  "data/gsk3c_EPSG25832_Shape/gsk3c_gew_kanal_plm.shp",
  options = "ENCODING=WINDOWS-1252"
) |>
  st_zm(drop = TRUE) |>   # remove M dimension for GEOS operations
  st_transform(utm_crs)

target_rivers <- c(
  "Sieg",
  "Agger",
  "Bröl",
  "Wahnbach",
  "Heller",
  "Nister"
)

rivers_selected <- rivers_official[
  rivers_official$GEWNAME %in% target_rivers,
]

rivers_catchment <- st_intersection(
  rivers_selected,
  catchments
)

table(rivers_catchment$GEWNAME)

# flag the main river vs. tributaries for a differentiated line width
rivers_catchment$river_class <- ifelse(rivers_catchment$GEWNAME == "Sieg",
                                       "Main river (Sieg)", "Tributary")

# one label point per named river, placed directly on its flowline within
# the catchment (st_point_on_surface guarantees the point actually lies on
# the line, unlike a plain centroid/bounding-box midpoint)
rivers_dissolved <- rivers_catchment |>
  group_by(GEWNAME) |>
  summarise(.groups = "drop")

river_label_pts <- st_point_on_surface(rivers_dissolved)

p_dem_main <- ggplot() +
  geom_raster(data = dem_df, aes(x = x, y = y, fill = elevation)) +
  geom_sf(data = catchments, aes(colour = "Catchment boundary"), fill = NA, linewidth = 0.5, inherit.aes = FALSE) +
  geom_sf(data = rivers_catchment, aes(linewidth = river_class), colour = "steelblue4", inherit.aes = FALSE) +
  geom_sf_text(
    data = river_label_pts,
    aes(label = GEWNAME, fontface = ifelse(GEWNAME == "Sieg", "bold", "italic")),
    colour = "midnightblue", size = 3, nudge_y = 800
  ) +
  coord_sf(crs = utm_crs, datum = st_crs(utm_crs), expand = FALSE) +
  scale_fill_continuous_sequential(name = "Elevation\n(m a.s.l.)", palette = "Terrain") +
  scale_colour_manual(name = NULL, values = c("Catchment boundary" = "black")) +
  scale_linewidth_manual(name = "River", values = c("Main river (Sieg)" = 1.0, "Tributary" = 0.5)) +
  labs(
    title    = "Mean Catchment Elevation",
    subtitle = paste0("Mean = ", round(dem_mean, 1), " m a.s.l."),
    x = "Easting (m)", y = "Northing (m)"
  ) +
  theme_pub
p_dem_main <- add_map_furniture(p_dem_main)

# --- locator inset: Germany outline + catchment centroid ---
germany <- ne_countries(scale = "medium", country = "Germany", returnclass = "sf") |>
  st_transform(utm_crs)

catchment_outline <- st_union(catchments)

p_locator <- ggplot() +
  geom_sf(data = germany, fill = "grey90", colour = "grey40", linewidth = 0.3) +
  geom_sf(data = catchment_outline, colour = "red", fill = "red", linewidth = 0.6) +
  theme_void() +
  theme(
    panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    plot.background = element_rect(fill = "white", colour = "black")
  )

# Inset position/size: x, y = bottom-left corner of the inset, on a 0-1 scale
# of the whole canvas (0,0 = bottom-left of figure, 1,1 = top-right).
# Examples: top-left = (0.02, 0.62) | bottom-right = (0.66, 0.02)
inset_x <- 0.72
inset_y <- 0.19
inset_w <- 0.30
inset_h <- 0.30

p_dem_with_locator <- ggdraw() +
  draw_plot(p_dem_main) +
  draw_plot(p_locator, x = inset_x, y = inset_y, width = inset_w, height = inset_h)

print(p_dem_with_locator)
ggsave("Figures/02_dem_with_locator.png", p_dem_with_locator, width = 8, height = 6.5, dpi = 300)


# ============================================================================
# PLOT 3 -- Mean slope
# ============================================================================
# slope is computed from the native-CRS, masked DEM (terrain() needs metric
# units), then reprojected to UTM32N for display only
catchments_slope_native <- terrain(catchments_dem_native, opt = "slope", units = "radians")
catchments_slope_native <- catchments_slope_native * 57.29578  # rad -> deg

slope_mean <- cellStats(catchments_slope_native, "mean")

catchments_slope <- projectRaster(catchments_slope_native, crs = paste0("EPSG:", utm_crs))

slope_df <- as.data.frame(catchments_slope, xy = TRUE)
names(slope_df)[3] <- "slope_deg"
slope_df <- na.omit(slope_df)

p_slope <- ggplot() +
  geom_raster(data = slope_df, aes(x = x, y = y, fill = slope_deg)) +
  geom_sf(data = catchments, fill = NA, colour = "black", linewidth = 0.5, inherit.aes = FALSE) +
  coord_sf(crs = utm_crs, datum = st_crs(utm_crs), expand = FALSE) +
  scale_fill_viridis_c(name = "Slope (\u00b0)", option = "magma") +
  labs(
    title    = "Mean Catchment Slope",
    subtitle = paste0("Mean = ", round(slope_mean, 1), "\u00b0"),
    x = "Easting (m)", y = "Northing (m)"
  ) +
  theme_pub
p_slope <- add_map_furniture(p_slope)

print(p_slope)
ggsave("Figures/03_slope.png", p_slope, width = 8, height = 6.5, dpi = 300)


# ============================================================================
# PLOT 4 -- Land use classes
# ============================================================================
land_use <- st_read("Descriptors/CLC_germany_etrs89.shp")

catchments_t <- st_transform(catchments, st_crs(land_use))

catchments_land_use <- st_crop(x = land_use["code06"], catchments_t, snap = "out")
catchments_land_use <- st_intersection(catchments_land_use, catchments_t)
catchments_land_use <- catchments_land_use[, -c(2:3)]

# reproject to UTM32N for consistent display with the other plots
catchments_land_use <- st_transform(catchments_land_use, utm_crs)

# re-classify land use
catchments_land_use$code06[catchments_land_use$code06 > 500] <- 5  # water
catchments_land_use$code06[catchments_land_use$code06 > 320] <- 4  # shrub
catchments_land_use$code06[catchments_land_use$code06 > 310] <- 3  # forest
catchments_land_use$code06[catchments_land_use$code06 > 200] <- 2  # agriculture
catchments_land_use$code06[catchments_land_use$code06 > 100] <- 1  # artificial

# compute area fractions dynamically (no hardcoded percentages)
catchments_land_use$area_m2 <- st_area(catchments_land_use)
total_area <- sum(catchments_land_use$area_m2)

class_names <- c("1" = "Urban", "2" = "Agriculture", "3" = "Forest",
                 "4" = "Shrub", "5" = "Water")
landuse_colors <- c("1" = "grey60", "2" = "khaki", "3" = "darkgreen",
                    "4" = "lightgreen", "5" = "dodgerblue")

class_fractions <- sapply(names(class_names), function(cls) {
  as.numeric(sum(catchments_land_use$area_m2[catchments_land_use$code06 == as.numeric(cls)]) / total_area)
})

legend_labels <- setNames(
  paste0(class_names, " (", sprintf("%.1f", class_fractions * 100), "%)"),
  names(class_names)
)

p_landuse <- ggplot() +
  geom_sf(data = catchments_land_use, aes(fill = factor(code06)), colour = NA) +
  geom_sf(data = catchments, fill = NA, colour = "black", linewidth = 0.5) +
  coord_sf(crs = utm_crs, datum = st_crs(utm_crs)) +
  scale_fill_manual(name = "Land use", values = landuse_colors, labels = legend_labels) +
  labs(title = "Land Use Classes in the Catchment", x = "Easting (m)", y = "Northing (m)") +
  theme_pub
p_landuse <- add_map_furniture(p_landuse)

print(p_landuse)
ggsave("Figures/04_land_use.png", p_landuse, width = 8, height = 6.5, dpi = 300)


# ============================================================================
# PLOT 5 -- Soil depth
# ============================================================================
soil_depth <- raster("Descriptors/soil_depth_m.tif")

catchments_reproj_native <- st_transform(catchments, crs(soil_depth))
catchment_soil_depth_native <- crop(soil_depth, catchments_reproj_native, snap = "out")
catchment_soil_depth_native <- mask(catchment_soil_depth_native, catchments_reproj_native)

soil_mean  <- cellStats(catchment_soil_depth_native, "mean")
soil_range <- cellStats(catchment_soil_depth_native, "range")

catchment_soil_depth <- projectRaster(catchment_soil_depth_native, crs = paste0("EPSG:", utm_crs))

soil_df <- as.data.frame(catchment_soil_depth, xy = TRUE)
names(soil_df)[3] <- "soil_depth_m"
soil_df <- na.omit(soil_df)

p_soil <- ggplot() +
  geom_raster(data = soil_df, aes(x = x, y = y, fill = soil_depth_m)) +
  geom_sf(data = catchments, fill = NA, colour = "black", linewidth = 0.5, inherit.aes = FALSE) +
  coord_sf(crs = utm_crs, datum = st_crs(utm_crs), expand = FALSE) +
  scale_fill_gradientn(name = "Soil depth\n(m)",
                       colours = c("tan", "peru", "chocolate", "darkred")) +
  labs(
    title    = "Soil Depth",
    subtitle = paste0("Mean = ", round(soil_mean, 2), " m  |  Range = ",
                      round(soil_range[1], 2), "\u2013", round(soil_range[2], 2), " m"),
    x = "Easting (m)", y = "Northing (m)"
  ) +
  theme_pub
p_soil <- add_map_furniture(p_soil)

print(p_soil)
ggsave("Figures/05_soil_depth.png", p_soil, width = 8, height = 6.5, dpi = 300)


# ============================================================================
# All figures saved to ./Figures/ at 300 dpi, ready to drop into the report
# ============================================================================