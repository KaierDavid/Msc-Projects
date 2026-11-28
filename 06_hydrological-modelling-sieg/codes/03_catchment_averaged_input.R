###################################################################################################
#### Preparing hydrometeorological time series: input variables for any hydrological model ########
###################################################################################################

#install.packages () # in case you do not have them installed
library(raster)
library(sf)
library(ncdf4)

# setwd("~/Studium/Master/04_Semester/Hydrological Modelling/hydrological-modelling/")  # run scripts from the project folder instead

############ Calculation of daily catchment averaged precipitation #############
###############  The effect of different interpolation methods  ################


####HYRAS dataset of German Weather Center (regression-based method) ############
#load nc file 
nc_file=nc_open("data/DWD_precipitation/pr_hyras_1_2002_v6-1_de.nc") # from https://opendata.dwd.de/climate_environment/CDC/grids_germany/daily/hyras_de/precipitation/

#nc attributes
print(nc_file)

#extrat precip
precip_array <- ncvar_get(nc_file, "pr") 

fillvalue <- ncatt_get(nc_file, "pr", "_FillValue")

precip_array[precip_array==fillvalue$value] <- NA

#check dimensions
dim(precip_array)


time <- ncvar_get(nc_file, "time")
head(time)

#convert time: hours since
P_time_DWD <- as.Date(as.POSIXct(time*3600, origin = "1931-01-01",  tz="UTC")) #as.POSIXct works in seconds

head(P_time_DWD)

#extract coordinates
x=ncvar_get(nc_file, "x")

y=ncvar_get(nc_file, "y")

image(precip_array[,,1])

#make a brick of rasters
P_brick_DWD <- brick(precip_array, xmn=min(x), xmx=max(x), ymn=min(y), ymx=max(y), crs=crs("+proj=laea +lat_0=52 +lon_0=10 +x_0=4321000 +y_0=3210000 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs"))

plot(P_brick_DWD[[1]]) #looks weird...

#usually always have to flip because of difference in indexing cols and rows in nc and raster packages
P_brick_DWD <- flip(t(P_brick_DWD))

#reassign the extent
extent(P_brick_DWD)<-extent(min(x),max(x),min(y), max(y))

plot(P_brick_DWD[[1]]) # now this looks better

#read shapefile of the Sieg catchment
Sieg<-st_read("data/catchment_sieg/catchment_sieg.shp")

#crop germany-wide raster to the extent of our shp file
Sieg_P_brick_DWD <- crop( x=P_brick_DWD, Sieg[1], snap="out" )
Sieg_P_brick_DWD <-mask( x= Sieg_P_brick_DWD, Sieg[1], snap="out" )

#plot raster for one of the days
plot(Sieg_P_brick_DWD[[1]])

#daily time series of areal precipitation for the whole catchment
Sieg_P_ts_DWD=cellStats(Sieg_P_brick_DWD, stat='mean', na.rm=TRUE)

#annual sum in mm
sum(Sieg_P_ts_DWD)

#plot of catchment-averaged precipitation
barplot(Sieg_P_ts_DWD, names=P_time_DWD)

####################### External Drift Kriging #################################

#Now let's compare it with the precip and temperature obtained with external drift kriging
nc_file=nc_open("data/EDK/pre.nc") 

#nc attributes
print(nc_file)

#extract precip: I recommend to take a break while running the next nine lines
precip_array <- ncvar_get(nc_file, "pre") 

fillvalue <- ncatt_get(nc_file, "pre", "_FillValue")

precip_array[precip_array==fillvalue$value] <- NA

#check dimensions
dim(precip_array)

time <- ncvar_get(nc_file, "time")
head(time)

#convert time: hours since
P_time_EDK <- as.Date(time, origin = "1949-12-31")

#extract coordinates
lat=ncvar_get(nc_file, "lat")

lon=ncvar_get(nc_file, "lon")


#make a brick of rasters
P_brick_EDK <- brick(precip_array, xmn=min(lat), xmx=max(lat), ymn=min(lon), ymx=max(lon), crs=crs("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs+ towgs84=0,0,0"))

#notice that it is not the same time step as for DWD
plot(P_brick_EDK[[1]]) #looks funny again...


#subset year 2002 first
P_brick_EDK<- subset(P_brick_EDK, which(P_time_EDK >= '2002-01-01' & (P_time_EDK <= '2002-12-31')))

#..and then transpose because it might take a while otherwise
P_brick_EDK <- t(P_brick_EDK)

plot(P_brick_EDK[[1]]) #should look like DE now 

#Do you remember how the plot from DWD looked like?

#plot them side by side
par(mfrow=c(1,2))
plot(P_brick_EDK[[1]], main="EDK") 
plot(P_brick_DWD[[1]], main="DWD") # now this looks better


#crop germany-wide raster to the extent of our shp file
#remember that nc file had a different projection
Sieg_wgs84 <- st_transform(Sieg, crs("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs+ towgs84=0,0,0"))
Sieg_P_brick_EDK <- crop( x=P_brick_EDK, Sieg_wgs84[1], snap="out" )
Sieg_P_brick_EDK <-mask( x= Sieg_P_brick_EDK, Sieg_wgs84[1], snap="out" )


#now this should be the same day as for the DWD
plot(Sieg_P_brick_EDK[[1]])
plot(Sieg_P_brick_DWD[[1]])



#daily time series of areal precipitation for the whole catchment
Sieg_P_ts_EDK=cellStats(Sieg_P_brick_EDK, stat='mean', na.rm=TRUE)

#annual sum in mm
sum(Sieg_P_ts_EDK)
sum(Sieg_P_ts_DWD)

#compare precip for 2002
plot(Sieg_P_ts_EDK, Sieg_P_ts_DWD, pch=16)
cor(Sieg_P_ts_EDK, Sieg_P_ts_DWD)

####################################################################################################
###"do it yourself task" for later: we will need these input variables for our hydrological model ##
####################################################################################################

## Basic inputs needed to run the model for the whole training+test period 19XX-2020
## 1. compute catchment-averaged precipitation for the period 19XX-2020 from DWD for you catchment X 
## from https://opendata.dwd.de/climate_environment/CDC/grids_germany/daily/hyras_de/precipitation/

###############################################################################
## 1. Precipitation DWD (1965-2020)
###############################################################################

dir.create("data/DWD_precipitation", showWarnings = FALSE)

base_url <- "https://opendata.dwd.de/climate_environment/CDC/grids_germany/daily/hyras_de/precipitation/"

for (yr in 1965:2020) {
  file_name <- paste0("pr_hyras_1_", yr, "_v6-1_de.nc")
  url  <- paste0(base_url, file_name)
  dest <- file.path("data/DWD_precipitation", file_name)
  
  if (!file.exists(dest)) {
    download.file(url, destfile = dest, mode = "wb")
  } else {
    message("Skipping ", file_name, " (already exists)")
  }
}

# Process precipitation across all years
ts_all_P   <- c()
time_all_P <- as.Date(character(0))

for (yr in 1965:2020) {
  file_name <- paste0("pr_hyras_1_", yr, "_v6-1_de.nc")
  f <- file.path("data/DWD_precipitation", file_name)
  
  nc  <- nc_open(f)
  arr <- ncvar_get(nc, "pr")
  fv  <- ncatt_get(nc, "pr", "_FillValue")
  arr[arr == fv$value] <- NA
  
  time_raw <- ncvar_get(nc, "time")
  dates    <- as.Date(as.POSIXct(time_raw * 3600, origin = "1931-01-01", tz = "UTC"))
  
  x <- ncvar_get(nc, "x")
  y <- ncvar_get(nc, "y")
  nc_close(nc)
  
  brick_raw <- brick(arr,
                     xmn = min(x), xmx = max(x),
                     ymn = min(y), ymx = max(y),
                     crs = crs("+proj=laea +lat_0=52 +lon_0=10 +x_0=4321000 +y_0=3210000 +ellps=GRS80 +units=m +no_defs"))
  brick_raw <- flip(t(brick_raw))
  extent(brick_raw) <- extent(min(x), max(x), min(y), max(y))
  
  brick_sieg <- crop(brick_raw, Sieg[1], snap = "out")
  brick_sieg <- mask(brick_sieg, Sieg[1])
  
  ts_all_P   <- c(ts_all_P,   cellStats(brick_sieg, stat = "mean", na.rm = TRUE))
  time_all_P <- c(time_all_P, dates)
  
  message("Precip done: ", yr)
}

Sieg_P_ts_DWD  <- ts_all_P
Sieg_P_time_DWD <- time_all_P

###############################################################################
## 2. Temperature DWD (1965-2020)
###############################################################################

dir.create("data/DWD_temperature", showWarnings = FALSE)

temp_vars <- list(
  list(folder = "air_temperature_mean", prefix = "tas",    var_name = "tas"),
  list(folder = "air_temperature_max",  prefix = "tasmax", var_name = "tasmax"),
  list(folder = "air_temperature_min",  prefix = "tasmin", var_name = "tasmin")
)

base_url_temp <- "https://opendata.dwd.de/climate_environment/CDC/grids_germany/daily/hyras_de/"

for (tv in temp_vars) {
  for (yr in 1965:2020) {
    file_name <- paste0(tv$prefix, "_hyras_1_", yr, "_v6-1_de.nc")
    url  <- paste0(base_url_temp, tv$folder, "/", file_name)
    dest <- file.path("data/DWD_temperature", file_name)
    
    if (!file.exists(dest)) {
      download.file(url, destfile = dest, mode = "wb")
    } else {
      message("Skipping ", file_name, " (already exists)")
    }
  }
}

# Process each temperature variable across all years
process_temp <- function(var_prefix, var_name) {
  files <- list.files("DWD_temperature",
                      pattern = paste0("^", var_prefix, "_hyras_1_.*\\.nc$"),
                      full.names = TRUE)
  
  message("Found ", length(files), " files for ", var_prefix)
  
  ts_all   <- c()
  time_all <- as.Date(character(0))
  
  for (f in files) {
    nc  <- nc_open(f)
    arr <- ncvar_get(nc, var_name)
    fv  <- ncatt_get(nc, var_name, "_FillValue")
    arr[arr == fv$value] <- NA
    
    time_raw <- ncvar_get(nc, "time")
    dates    <- as.Date(as.POSIXct(time_raw * 3600, origin = "1881-01-01", tz = "UTC"))
    
    x <- ncvar_get(nc, "x")
    y <- ncvar_get(nc, "y")
    nc_close(nc)
    
    brick_raw <- brick(arr,
                       xmn = min(x), xmx = max(x),
                       ymn = min(y), ymx = max(y),
                       crs = crs("+proj=laea +lat_0=52 +lon_0=10 +x_0=4321000 +y_0=3210000 +ellps=GRS80 +units=m +no_defs"))
    brick_raw <- flip(t(brick_raw))
    extent(brick_raw) <- extent(min(x), max(x), min(y), max(y))
    
    brick_sieg <- crop(brick_raw, Sieg[1], snap = "out")
    brick_sieg <- mask(brick_sieg, Sieg[1])
    
    ts_all   <- c(ts_all,   cellStats(brick_sieg, stat = "mean", na.rm = TRUE))
    time_all <- c(time_all, dates)
    
    message("Done: ", basename(f))
  }
  
  list(dates = time_all, values = ts_all)
}

Sieg_Tmean_DWD <- process_temp("tas",    "tas")
Sieg_Tmax_DWD  <- process_temp("tasmax", "tasmax")
Sieg_Tmin_DWD  <- process_temp("tasmin", "tasmin")

###############################################################################
## 3. PET via Hargreaves-Samani (1965-2020)
###############################################################################

compute_Ra <- function(doy, lat_deg) {
  lat   <- lat_deg * pi / 180
  dr    <- 1 + 0.033 * cos(2 * pi * doy / 365)
  delta <- 0.409 * sin(2 * pi * doy / 365 - 1.39)
  ws    <- acos(-tan(lat) * tan(delta))
  Ra    <- (24 * 60 / pi) * 0.0820 * dr *
    (ws * sin(lat) * sin(delta) + cos(lat) * cos(delta) * sin(ws))
  Ra * 0.408  # MJ/m2/day -> mm/day
}

sieg_lat <- 50.8  # Sieg catchment centroid latitude

doy <- as.integer(format(Sieg_Tmean_DWD$dates, "%j"))
Ra  <- compute_Ra(doy, sieg_lat)

Sieg_PET_HS <- 0.0023 * Ra *
  (Sieg_Tmean_DWD$values + 17.8) *
  (Sieg_Tmax_DWD$values - Sieg_Tmin_DWD$values)^0.5
Sieg_PET_HS <- pmax(Sieg_PET_HS, 0)  # no negative PET

###############################################################################
## 4. Precipitation EDK (1965-2010)
###############################################################################

nc_file_edk_p <- nc_open("EDK/pre.nc")

precip_array_EDK <- ncvar_get(nc_file_edk_p, "pre")
fv_edk_p <- ncatt_get(nc_file_edk_p, "pre", "_FillValue")
precip_array_EDK[precip_array_EDK == fv_edk_p$value] <- NA

time_edk   <- ncvar_get(nc_file_edk_p, "time")
P_time_EDK <- as.Date(time_edk, origin = "1949-12-31")

lat_edk <- ncvar_get(nc_file_edk_p, "lat")
lon_edk <- ncvar_get(nc_file_edk_p, "lon")
nc_close(nc_file_edk_p)

P_brick_EDK_full <- brick(precip_array_EDK,
                          xmn = min(lat_edk), xmx = max(lat_edk),
                          ymn = min(lon_edk), ymx = max(lon_edk),
                          crs = crs("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs"))

idx_p          <- which(P_time_EDK >= "1965-01-01" & P_time_EDK <= "2010-12-31")
P_brick_EDK_sub <- subset(P_brick_EDK_full, idx_p)
P_time_EDK_sub  <- P_time_EDK[idx_p]
P_brick_EDK_sub <- t(P_brick_EDK_sub)

Sieg_wgs84       <- st_transform(Sieg, crs("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs"))
Sieg_P_brick_EDK <- crop(P_brick_EDK_sub, Sieg_wgs84[1], snap = "out")
Sieg_P_brick_EDK <- mask(Sieg_P_brick_EDK, Sieg_wgs84[1])

Sieg_P_ts_EDK <- cellStats(Sieg_P_brick_EDK, stat = "mean", na.rm = TRUE)

###############################################################################
## 5. Temperature EDK (1965-2010)
###############################################################################

nc_file_edk_t <- nc_open("EDK/tavg.nc")

temp_array_EDK <- ncvar_get(nc_file_edk_t, "tavg")
fv_edk_t <- ncatt_get(nc_file_edk_t, "tavg", "_FillValue")
temp_array_EDK[temp_array_EDK == fv_edk_t$value] <- NA

time_edk_t <- ncvar_get(nc_file_edk_t, "time")
T_time_EDK <- as.Date(time_edk_t, origin = "1949-12-31")

lat_edk_t <- ncvar_get(nc_file_edk_t, "lat")
lon_edk_t <- ncvar_get(nc_file_edk_t, "lon")
nc_close(nc_file_edk_t)

T_brick_EDK_full <- brick(temp_array_EDK,
                          xmn = min(lat_edk_t), xmx = max(lat_edk_t),
                          ymn = min(lon_edk_t), ymx = max(lon_edk_t),
                          crs = crs("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs"))

idx_t           <- which(T_time_EDK >= "1965-01-01" & T_time_EDK <= "2010-12-31")
T_brick_EDK_sub <- subset(T_brick_EDK_full, idx_t)
T_time_EDK_sub  <- T_time_EDK[idx_t]
T_brick_EDK_sub <- t(T_brick_EDK_sub)

Sieg_T_brick_EDK <- crop(T_brick_EDK_sub, Sieg_wgs84[1], snap = "out")
Sieg_T_brick_EDK <- mask(Sieg_T_brick_EDK, Sieg_wgs84[1])

Sieg_T_ts_EDK <- cellStats(Sieg_T_brick_EDK, stat = "mean", na.rm = TRUE)

###############################################################################
## Plots to check results
###############################################################################

par(mfrow = c(2, 2))
barplot(Sieg_P_ts_EDK,  main = "Sieg Precip EDK 1965-2010")
plot(Sieg_P_ts_EDK, Sieg_P_ts_DWD[1:length(Sieg_P_ts_EDK)],
     pch = 16, main = "EDK vs DWD precip", xlab = "EDK", ylab = "DWD")
barplot(Sieg_T_ts_EDK,  main = "Sieg Tmean EDK 1965-2010")
plot(Sieg_PET_HS, main = "Sieg PET Hargreaves-Samani", type = "l")

###############################################################################
## Save results
###############################################################################

dir.create("results", showWarnings = FALSE)

df_DWD <- data.frame(
  date       = Sieg_Tmean_DWD$dates,
  precip_mm  = Sieg_P_ts_DWD,
  tmean_degC = Sieg_Tmean_DWD$values,
  tmax_degC  = Sieg_Tmax_DWD$values,
  tmin_degC  = Sieg_Tmin_DWD$values,
  pet_mm     = Sieg_PET_HS
)

write.csv(df_DWD, "results/Sieg_DWD_1965_2020.csv", row.names = FALSE)
saveRDS(df_DWD,   "results/Sieg_DWD_1965_2020.rds")

df_EDK <- data.frame(
  date       = P_time_EDK_sub,
  precip_mm  = Sieg_P_ts_EDK,
  tmean_degC = Sieg_T_ts_EDK
)

write.csv(df_EDK, "results/Sieg_EDK_1965_2010.csv", row.names = FALSE)
saveRDS(df_EDK,   "results/Sieg_EDK_1965_2010.rds")


## Start year for different catchments (due to streamflow data availability)
## Sieg at Menden1 1965
## Treene at Treia 1985
## Sieber at Hattorf 1951
## Kammel at Remshart 1983
## Unstrut at Laucha 1951
## Zschopau at Tannenberg 1961