#### Navarre Carbon stock mapping #######

### install packages ####

install.packages("ggplot2")
library("sf")
options(stringsAsFactors = FALSE)
library(tidyverse)
library(sf)
library(dplyr)
library(ggplot2)
library(terra)  # For raster operations
library(exactextractr)  # For zonal statistics
library(tidyterra)  # For ggplot integration with terra
library(viridis) 
library(patchwork)
library(raster)

###### load data ######

#### load the land cover dataset and table 

NCaseStudy_LC <- read_sf("C:/Users/megan.critchley/Documents/PYRENEES4CLIMA/Data/Landcover/Case_study_navarre/Land_cover.shp")
carbonRanges_WUR <- read.csv("C:/Users/megan.critchley/Documents/PYRENEES4CLIMA/Data/Carbon/LandcoverCarbonWUR_classesValues.csv", 
                        encoding = "UTF-8")


### load the global carbon distribution raster 
carbonGlobal_2010 <- rast("C:/Users/megan.critchley/Documents/PYRENEES4CLIMA/Data/Carbon/Data/SpawnGibbs_2020_carbonNavarre.tif")
AGBbiomass_2020_EUR_WGS84 <- rast("C:/Users/megan.critchley/Documents/PYRENEES4CLIMA/Data/Carbon/Data/FCM_Europe_demo_2020_AGB.tif")
BGBbiomass_2020_EUR_WGS84 <- rast("C:/Users/megan.critchley/Documents/PYRENEES4CLIMA/Data/Carbon/Data/FCM_Europe_demo_2020_BGB.tif")
biomass_2020_EUR_WGS84 <- AGBbiomass_2020_EUR_WGS84 + BGBbiomass_2020_EUR_WGS84
### check projections and transform if needed to "ETRS89 / UTM zone 30N\"
#cat("Carbon Global CRS:", as.character(crs(carbonGlobal_2010)), "\n")
#cat("Biomass EUR CRS:", as.character(crs(biomass_2020_EUR_WGS84)), "\n")

# reproject to the local UTM
biomass_2020_EUR <- project(biomass_2020_EUR_WGS84, carbonGlobal_2010)


####### Add columns for the landcover code and carbon values #######
NCaseStudy_LC_carbon <- NCaseStudy_LC %>%
  left_join(carbonRanges_WUR, by = "COBERTURAP")

##### write polygon with the land cover codes added 
# Export shapefile
#st_write(NCaseStudy_LC_carbon, "C:/Users/megan.critchley/Documents/PYRENEES4CLIMA/Data/Landcover/Case_study_navarre/Land_cover_codeAdded.shp")

#calculate the mean carbon value from the WUR study
NCaseStudy_LC_carbon <- NCaseStudy_LC_carbon %>%
  mutate(carbonWUR_mean = ifelse(is.na(Min.total.carbon..WUR.) | is.na(Max.total.carbon..WUR.), 
                              0, 
                              (Min.total.carbon..WUR. + Max.total.carbon..WUR.) / 2))


### calculate statistics of min, max mean Spawn and gibbs within classes
# This gets statistics (mean, min, max, etc.) for pixels within each polygon
extract_ornl_stats <- function(polygons, ornl_raster) {
ornl_stats <- exact_extract(ornl_raster, polygons, 
                            c('mean', 'min', 'max', 'stdev', 'quantile'),
                            quantiles = c(0.1, 0.25, 0.5, 0.75, 0.9))


# Add the statistics to the polygon data
polygons$ornl_mean <- ornl_stats$mean
polygons$ornl_min <- ornl_stats$min
polygons$ornl_max <- ornl_stats$max
polygons$ornl_stdev <- ornl_stats$stdev
polygons$ornl_q10 <- ornl_stats$q10
polygons$ornl_q25 <- ornl_stats$q25
polygons$ornl_median <- ornl_stats$q50
polygons$ornl_q75 <- ornl_stats$q75
polygons$ornl_q90 <- ornl_stats$q90

return(polygons)
}

landcoverCarbon_poly <- extract_ornl_stats(NCaseStudy_LC_carbon, carbonGlobal_2010)

### calculate statistics of min, max mean Spawn and gibbs within classes
# This gets statistics (mean, min, max, etc.) for pixels within each polygon
extract_biomassEUR_stats <- function(polygons, biomassEUR_raster) {
  biomassEUR_stats <- exact_extract(biomassEUR_raster, polygons, 
                              c('mean', 'min', 'max', 'stdev', 'quantile'),
                              quantiles = c(0.1, 0.25, 0.5, 0.75, 0.9))
  
  
  # Add the statistics to the polygon data
  polygons$biomassEUR_mean <- biomassEUR_stats$mean
  polygons$biomassEUR_min <- biomassEUR_stats$min
  polygons$biomassEUR_max <- biomassEUR_stats$max
  polygons$biomassEUR_stdev <- biomassEUR_stats$stdev
  polygons$biomassEUR_q10 <- biomassEUR_stats$q10
  polygons$biomassEUR_q25 <- biomassEUR_stats$q25
  polygons$biomassEUR_median <- biomassEUR_stats$q50
  polygons$biomassEUR_q75 <- biomassEUR_stats$q75
  polygons$biomassEUR_q90 <- biomassEUR_stats$q90
  
  return(polygons)
}

landcoverCarbon_polyv2 <- extract_biomassEUR_stats(landcoverCarbon_poly, biomass_2020_EUR)

###### carbon calibration ###########

##### Percentile-based calibration within land cover classes #######
calibrate_by_landcover_percentiles <- function(polygons, landcover_col, min_col, max_col) {
  
  polygons <- polygons %>%
    group_by(!!sym(landcover_col)) %>%
    mutate(
      # Calculate percentiles of ORNL data within each land cover class
      biomassEUR_class_min = quantile(biomassEUR_mean, 0.1, na.rm = TRUE),
      biomassEUR_class_max = quantile(biomassEUR_mean, 0.9, na.rm = TRUE),
      
      # Normalize ORNL value within the land cover class (0-1)
      biomassEUR_normalized = pmax(0, pmin(1, 
                                     (biomassEUR_mean - biomassEUR_class_min) / (biomassEUR_class_max - biomassEUR_class_min)
      )),
      
      # Apply to EEA carbon range
      calibrated_carbon = !!sym(min_col) + 
        biomassEUR_normalized * (!!sym(max_col) - !!sym(min_col))
    ) %>%
    ungroup()
  
  return(polygons)
}

landcoverCarbon_poly_calibrated <- calibrate_by_landcover_percentiles(
  landcoverCarbon_polyv2,
  landcover_col = "Code",
   min_col= "Min.total.carbon..WUR.",
   max_col = "Max.total.carbon..WUR."
 )
print(landcoverCarbon_poly_calibrated)

###### rasterize polygons ######
create_carbon_raster <- function(calibrated_polygons, 
                                 resolution = 100,  # 100m resolution
                                 carbon_field = "calibrated_carbon",
                                 crs_target = NULL) {
  
  print("Creating 100m carbon density raster...")
  
  # Set CRS if not provided (use polygon CRS)
  if(is.null(crs_target)) {
    crs_target <- st_crs(calibrated_polygons)
  }
  
  # Ensure polygons are in projected CRS for accurate resolution
  if(st_is_longlat(calibrated_polygons)) {
    print("Converting to projected CRS for accurate 100m resolution...")
    # Use UTM zone appropriate for your area (adjust EPSG code)
    calibrated_polygons <- st_transform(calibrated_polygons, crs = 3042) # Example: UTM 30N for northern Spain
  }
  
  # Create raster template
  bbox <- st_bbox(calibrated_polygons)
  
  # Calculate raster dimensions
  ncols <- ceiling((bbox$xmax - bbox$xmin) / resolution)
  nrows <- ceiling((bbox$ymax - bbox$ymin) / resolution)
  
  print(paste("Creating raster:", ncols, "x", nrows, "pixels at", resolution, "m resolution"))
  
  # Create empty raster
  raster_template <- rast(
    xmin = bbox$xmin, 
    xmax = bbox$xmin + ncols * resolution,
    ymin = bbox$ymin, 
    ymax = bbox$ymin + nrows * resolution,
    ncols = ncols, 
    nrows = nrows,
    crs = st_crs(calibrated_polygons)$wkt
  )
  
  # Convert sf to SpatVector for terra
  polygons_vect <- vect(calibrated_polygons)
  
  # Rasterize the carbon density values 
  carbon_raster <- rasterize(polygons_vect, raster_template, 
                             field = carbon_field,
                             fun = "mean")  # Use mean if multiple polygons overlap
  
  # Set names
  names(carbon_raster) <- "carbon_density_tCha"
  
  return(carbon_raster)
}

calibrated_carbon_raster <- create_carbon_raster(landcoverCarbon_poly_calibrated)

###### check the spatial maps #######

ggplot(landcoverCarbon_poly) +
  geom_sf(aes(fill = factor(Carbon.range.category..WUR.)), color = NA, size = 0) +  # No borders = faster!
  scale_fill_manual(values = c("I" = "darkgreen", "I-II" = "green",
                               "II" = "lightgreen", "II-III" = "yellow", "III" = "orange", "II-IV" = "red","III-IV"="maroon", "II-V"="darkred" )) +
  theme_void() +  # Lighter theme
  coord_sf(datum = NA) + # Avoid unnecessary transformations 
  labs(title = "Spatial Map of carbon density Level",
       # subtitle = "Categorized into 5 classes",
       fill = "Level") +
  theme(legend.position = "right")

### plot the carbon raster for comparison
plot_carbon_raster <- function(carbon_raster, title = "Total carbon (tC/ha)") {
  
  ggplot() +
    geom_spatraster(data = carbon_raster) +
    scale_fill_viridis_c(name = "tC/ha", 
                         option = "plasma",
                         na.value = "transparent") +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      legend.position = "bottom",
      legend.key.width = unit(1.5, "cm")
    ) +
    labs(title = title)
}
# Dissolve all polygons into one overall boundary
dissolved_polygon <- st_union(NCaseStudy_LC)

# Convert to terra SpatVector if needed
dissolved_polygon_terra <- vect(dissolved_polygon)

# Clip the raster using the dissolved polygon
clipped_raster <- crop(biomass_2020_EUR, dissolved_polygon_terra)
clipped_biomass_2020_EUR <- mask(clipped_raster, dissolved_polygon_terra)
plot_carbon_raster(clipped_biomass_2020_EUR)

calibrated_carbon_raster[is.na(calibrated_carbon_raster)] <- 0
# Clip the raster using the dissolved polygon
clipped_raster <- crop(calibrated_carbon_raster, dissolved_polygon_terra)
calibrated_carbon_raster <- mask(clipped_raster, dissolved_polygon_terra)

plot_carbon_raster(calibrated_carbon_raster)

plot_carbon_polygons <- function(polygon_data, 
                                 variable = "carbonWUR_mean",
                                 title = "Mean Carbon Stock (WUR Range)") {
  
  ggplot(polygon_data) +
    geom_sf(aes(fill = .data[[variable]]), 
            color = "white", 
            size = 0.1) +
    scale_fill_viridis_c(name = "tC/ha",
                         option = "plasma") +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      legend.position = "bottom",
      legend.key.width = unit(1.5, "cm")
    ) +
    labs(title = title)
}
plot_carbon_polygons(NCaseStudy_LC_carbon)

plot_carbon_polygons <- function(polygon_data, 
                                 variable = "carbonWUR_mean",
                                 title = "Mean Carbon Stock (WUR Range)") {
  
  ggplot(polygon_data) +
    geom_sf(aes(fill = .data[[variable]]), 
            #color = "white", 
            size = 0.1) +
    scale_fill_viridis_c(name = "tC/ha",
                         option = "plasma") +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      legend.position = "bottom",
      legend.key.width = unit(1.5, "cm")
    ) +
    labs(title = title)
}
plot_carbon_polygons(NCaseStudy_LC_carbon)

# Diagnose the issue
summary(NCaseStudy_LC_carbon$carbonWUR_mean)
table(is.na(NCaseStudy_LC_carbon$carbonWUR_mean))
sum(NCaseStudy_LC_carbon$carbonWUR_mean == 0, na.rm = TRUE)

##### plot callibrated carbon
plot_carbon_polygons <- function(polygon_data, 
                                 variable = "calibrated_carbon",
                                 title = "Calibrated Carbon by Polygon") {
  
  ggplot(polygon_data) +
    geom_sf(aes(fill = .data[[variable]]), 
            color = "white", 
            size = 0.1) +
    scale_fill_viridis_c(name = "tC/ha",
                         option = "plasma") +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      legend.position = "bottom",
      legend.key.width = unit(1.5, "cm")
    ) +
    labs(title = title)
}
plot_carbon_polygons(landcoverCarbon_poly_calibrated)


###### rasterise the landcover classes 

create_LC_raster <- function(NCaseStudy_LC_carbon, 
                                 resolution = 100,  # 100m resolution
                                 LC_field = "carbonWUR_mean",
                                 crs_target = NULL) {
  
  print("Creating 30m LC raster...")
  
  # Set CRS if not provided (use polygon CRS)
  if(is.null(crs_target)) {
    crs_target <- st_crs(NCaseStudy_LC_carbon)
  }
  
  # Ensure polygons are in projected CRS for accurate resolution
  if(st_is_longlat(NCaseStudy_LC_carbon)) {
    print("Converting to projected CRS for accurate 100m resolution...")
    # Use UTM zone appropriate for your area (adjust EPSG code)
    cNCaseStudy_LC_carbon <- st_transform(NCaseStudy_LC_carbon, crs = 3042) # Example: UTM 30N for northern Spain
  }
  
  # Create raster template
  bbox <- st_bbox(NCaseStudy_LC_carbon)
  
  # Calculate raster dimensions
  ncols <- ceiling((bbox$xmax - bbox$xmin) / resolution)
  nrows <- ceiling((bbox$ymax - bbox$ymin) / resolution)
  
  print(paste("Creating raster:", ncols, "x", nrows, "pixels at", resolution, "m resolution"))
  
  # Create empty raster
  raster_template <- rast(
    xmin = bbox$xmin, 
    xmax = bbox$xmin + ncols * resolution,
    ymin = bbox$ymin, 
    ymax = bbox$ymin + nrows * resolution,
    ncols = ncols, 
    nrows = nrows,
    crs = st_crs(NCaseStudy_LC_carbon)$wkt
  )
  
  # Convert sf to SpatVector for terra
  polygons_vect <- vect(NCaseStudy_LC_carbon)
  
  # Rasterize the carbon density values 
  LC_raster <- rasterize(polygons_vect, raster_template, 
                             field = LC_field)  # Use mean if multiple polygons overlap
  
  # Set names
  names(LC_raster) <- "LC_code"
  
  return(LC_raster)
}

LC_raster <- create_LC_raster(NCaseStudy_LC_carbon)

### plot the carbon raster for comparison ###
plot_LC_raster <- function(LC_raster, title = "Mean Carbon Stock (WUR ranges)") {
  
  ggplot() +
    geom_spatraster(data = LC_raster) +
    scale_fill_viridis_c(name = "tC/ha",
                         option = "plasma",
                         na.value="white") +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      legend.position = "bottom",
      legend.key.width = unit(1.5, "cm")
    ) +
    labs(title = title)
}

plot_LC_raster(LC_raster)
writeRaster(LC_raster, 'C:/Users/megan.critchley/Documents/PYRENEES4CLIMA/Data/Landcover/Case_study_navarre/Land_cover.tif', datatype = 'INT2S')

######## extra code, data checking #######

####### print stats of carbon density by land cover type ########
### mean, min, max 

statsCHECK <- landcoverCarbon_polyv2 %>%
  group_by(COBERTURAP) %>%
  summarise(
    mean_CARBON2010 = mean(ornl_mean),
    min_CARBON2010 = min(ornl_min),
    max_CARBON2010 = max(ornl_max)
  )

statsCHECK_catWUR <- landcoverCarbon_poly %>%
  group_by(Carbon.range.category..WUR.) %>%
  summarise(
    mean_CARBON2010 = mean(ornl_mean),
    min_CARBON2010 = min(ornl_min),
    max_CARBON2010 = max(ornl_max)
  )

print(statsCHECK, n=150)
statsCHECK_catWUR### doesn't show much difference between classes, but mean def higher in highest class


unmatched_polygons <- NCaseStudy_LC_carbon %>%
  filter(is.na(Code)) 
# See which COBERTURAP values are missing from your CSV
missing_coberturas <- unmatched_polygons %>%
  st_drop_geometry() %>%  # Remove geometry for easier viewing
  distinct(COBERTURAP) %>%
  arrange(COBERTURAP)

print("COBERTURAP values that are missing from your carbon CSV:")
print(missing_coberturas, n=26)