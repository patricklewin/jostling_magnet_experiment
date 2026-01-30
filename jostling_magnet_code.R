### code for processing and analysis of GPS data in jostling magnet experiment ###

rm(list = ls())

#### load packages ####
library(geosphere);library(suncalc);library(dplyr);library(raster);library(sf);library(ggplot2);library(circular);library(data.table);library(mixtools);library(lme4);library(betareg);library(glmmTMB);library(rnaturalearth);library(rnaturalearthhires);library(rnaturalearthdata);library(ggspatial);library(grid);library(gridExtra);library(cowplot);library(effects);library(emmeans);library(lmtest)

#### read initial data ####
#load a shapefile of British Isles with 30km buffer to find fixes wihtin 30km of land
buffer_bi <- st_read(dsn = "")
st_crs(buffer_bi)
#change the crs to lon lat and unify the features
buffer_bi <- st_transform(buffer_bi, crs = "+proj=longlat +datum=WGS84 +ellps=WGS84 +towgs84=0,0,0")
buffer_bi <- st_union(buffer_bi)
#load raster of steradians around UK
load("")


directory <- ""
files <- dir(path = directory, pattern = ".csv", full.names = F)

#load metadata
metadata <- read.csv("")

#record colony info for Skomer and Copeland, including location and the maximum distance at which they are visible
colony_coords <- data.frame(colony = c("cp", "sk"),
                            lon = c(-5.525269, -5.287829),
                            lat = c(54.695274, 51.737449),
                            lon_min = c(-5.533334, -5.300001),
                            lon_max = c(-5.516666, -5.283333),
                            lat_min = c(54.616666, 51.733333),
                            lat_max = c(54.683334, 51.750001),
                            max_elevation_m = c(24, 79),
                            max_visibility_km = c(sqrt(13*c(24, 79))))

#### GPS read in and initial processing ####
all_tracks <- data.frame()

for(i in 1:length(files)){
  #read in a single track file
  current_track <- read.csv(paste(directory, files[i], sep = ""))
  
  #get the metadata from the filename
  current_track$track_id <- i
  splits <- strsplit(files[i], "_")
  current_track$colony <- splits[[1]][1]
  current_track$ring <- splits[[1]][3]
  current_track$burrow <- splits[[1]][2]
  current_track$device <- splits[[1]][4]
  treatment <- splits[[1]][6]
  current_track$treatment <- ifelse(treatment == "manxmag", "magnet", "control")
  current_track$filename <- files[i]
  
  #remove fixes without confidence
  current_track <- current_track[!is.na(current_track$confidence),]
  #make datetime column a character string to remove the letters
  current_track$datetime <- as.character(current_track$datetime)
  current_track$datetime <- as.character(unlist(strsplit(current_track$datetime, "Z")))
  date_time <- as.character(unlist(strsplit(current_track$datetime, "T")))
  #paste components of datetime back together and make POSIXct object
  current_track$datetime <- paste(date_time[seq(1,(length(date_time)-1), 2)], date_time[seq(2, length(date_time), 2)], sep = " ")
  current_track$datetime <- as.POSIXct(current_track$datetime, format = "%Y-%m-%d %H:%M:%S", tz = "GMT")
  current_track$date <- as.Date(current_track$datetime)
  
  #get the additional metadata (including deployment date) corresponding to this bird
  current_metadata <- metadata[metadata$ring == current_track$ring[1],]
  
  #filter to only fixes inside the deployment window
  current_track <- current_track[current_track$datetime < current_metadata$retrieval_datetime & current_track$datetime > current_metadata$departure_datetime,]
  
  #and include necessary metadata
  current_track$deployment_date <- as.Date(current_metadata$deployment_date, format = "%d/%m/%Y")
  ##check that treatments match between filename and metadata file
  #if(current_track$treatment[1] != current_metadata$treatment){
  #  print(paste(splits[[1]][2], "treatment mismatch!!!", ", "))
  #  break
  #}
  
  #add columns for colony location
  current_track$colony_lon <- colony_coords$lon[match(current_track$colony, colony_coords$colony)]
  current_track$colony_lat <- colony_coords$lat[match(current_track$colony, colony_coords$colony)]
  
  #calculate distance from home, beeline to home bearing, distance travelled since last point, time since last point and speed
  current_track$distance_from_home_km <- distHaversine(current_track[,c("longitude","latitude")], current_track[,c("colony_lon","colony_lat")])/1000
  current_track$distance_from_last_point_km <- c(NA, distHaversine(current_track[1:(nrow(current_track)-1),c("longitude","latitude")], current_track[2:nrow(current_track),c("longitude","latitude")])/1000)
  current_track$time_diff_h <- c(NA, (as.numeric(current_track$datetime[2:nrow(current_track)])-as.numeric(current_track$datetime[1:(nrow(current_track)-1)]))/3600)
  current_track$speed_kmph <- current_track$distance_from_last_point_km/current_track$time_diff_h
  
  #iteratively filter based on speed
  while(any(na.omit(current_track$speed_kmph[-1]) > 80)){
    #get continuous sections above and below speed threshold
    filtered_sections <- rle(current_track$speed_kmph[-1] > 80)
    #split into the values (logical)
    filter <- filtered_sections$values
    #and lengths of each each section
    filter_positions <- filtered_sections$lengths
    #get the index for the last value of each section by cumulatively summing the lengths
    filter_first_positions <- cumsum(filter_positions)+1
    #get just the first index of each section faster than the threshold by adding one to the last indices of each section below the threshold
    filter_first_positions <- filter_first_positions[which(filter == FALSE)]+1
    #if the first speed value (associated with the second fix) is over threshold this is most likely because the first fix is erroneous
    #so add 1 to the filter_first_positions
    if(filter[1]){
      filter_first_positions <- c(1, filter_first_positions)
    }
    #remove these indices from the current track
    current_track <- current_track[-filter_first_positions,]
    
    #recalculate distance, time elapsed and speed
    #if any speeds are still above threshold, the loop will run again
    current_track$distance_from_last_point_km <- c(NA, distHaversine(current_track[1:(nrow(current_track)-1),c("longitude","latitude")], current_track[2:nrow(current_track),c("longitude","latitude")])/1000)
    current_track$time_diff_h <- c(NA, (as.numeric(current_track$datetime[2:nrow(current_track)])-as.numeric(current_track$datetime[1:(nrow(current_track)-1)]))/3600)
    current_track$speed_kmph <- current_track$distance_from_last_point_km/current_track$time_diff_h
  }
  
  #calculate bearing from fix to fix
  current_track$instantaneous_bearing <- c(bearing(current_track[1:(nrow(current_track)-1),c("longitude","latitude")], current_track[2:nrow(current_track),c("longitude","latitude")]), NA)
  
  #get local sunrise and sunset times and sun azimuth at each fix
  #get the sunrise and sunset times for each fix
  current_track$current_location_sunrise_time <- getSunlightTimes(data = data.frame(date = current_track$date, lon = current_track$longitude, lat = current_track$latitude), keep = "sunrise")[,4]
  current_track$current_location_sunset_time <- getSunlightTimes(data = data.frame(date = current_track$date, lon = current_track$longitude, lat = current_track$latitude), keep = "sunset")[,4]
  #use this to establish whether the fix occurs during local daytime
  current_track$diurnal <- FALSE
  current_track$diurnal[which(current_track$datetime > current_track$current_location_sunrise_time & current_track$datetime < current_track$current_location_sunset_time)] <- TRUE
  
  #identify when the bird experienced sunrise on each day using transitions from diurnal = FALSE to diurnal = TRUE
  transitions <- diff(current_track$diurnal)
  current_track$observed_sunrise_time <- current_track$current_location_sunrise_time[transitions == 1][match(current_track$date, current_track$date[transitions == 1])]
  
  #create logical vector of whether more than 3km from home
  trips <- rle(current_track$distance_from_home > 3)
  
  #ignore trips shorter than 6 hours
  trips$values[trips$values & trips$lengths < 180] <- FALSE
  
  #record remaining trips
  trip_ids <- trips$values
  #give each case where this is TRUE a numerical ID (0 if FALSE)
  trip_ids[trip_ids] <- 1:length(which(trip_ids))
  #expand by the length of each trip
  trip_ids <- rep(trip_ids, trips$lengths)
  #create column of whether the bird is >3km from home
  current_track$out <- ifelse(trip_ids == 0, FALSE, TRUE)
  trip_ids[trip_ids == 0] <- NA
  #and assign the trip IDs
  current_track$trip_id <- trip_ids
  current_track$track_trip_id <- paste(current_track$track_id, current_track$trip_id)
  
  #bind tracks together
  all_tracks <- rbind(all_tracks, current_track)
  print(i)
}

#remove any fixes without datetime
all_tracks <- all_tracks[which(!is.na(all_tracks$datetime)),]

#check whether the home colony is visible from each fix
all_tracks$home_visible <- ifelse(all_tracks$distance_from_home_km < colony_coords$max_visibility_km[match(all_tracks$colony, colony_coords$colony)], T, F)

#make an sf object from the fix coordinates
coords <- st_as_sf(all_tracks[,c("longitude","latitude")], coords = c("longitude", "latitude"), crs = "+proj=longlat +datum=WGS84 +ellps=WGS84 +towgs84=0,0,0")
#find whether each fix intersects any features of buffer_bi
#meaning that it's within 30km of the coast
coastal <- lengths(st_intersects(coords, buffer_bi))

#get the steradians value under each fix from the raster
in_sight <- extract(r5, coords)
#those with 0 steradians or an NA value are out of sight of land (UK & Ireland)
all_tracks$in_sight <- ifelse(in_sight > 0, TRUE, FALSE)
#identify fixes which do or do not intersect with any features of the 30km buffered BI
all_tracks$coastal <- ifelse(coastal > 0, TRUE, FALSE)
#use the in_land to make sure that any identified as being out of sight of land are not within 30km of the coast
all_tracks$in_sight <- ifelse(all_tracks$coastal == FALSE, all_tracks$in_sight, TRUE)
#and any fixes outside the raster must be out of sight of land
all_tracks$in_sight[which(is.na(all_tracks$in_sight))] <- FALSE

#find the amount of time before sunset at each fix
all_tracks$time_before_local_sunset_h <- (as.numeric(all_tracks$current_location_sunset_time)-as.numeric(all_tracks$datetime))/3600


#### calculating observed and predicted orientation error ####

#get the true sun azimuth the bird would have experienced at each fix
all_tracks$current_location_azimuth <- getSunlightPosition(data = data.frame(date = all_tracks$datetime, lat = all_tracks$latitude, lon = all_tracks$longitude), keep = "azimuth")[,4]*180/pi
all_tracks$current_location_azimuth <- 360-(180-all_tracks$current_location_azimuth)

#find the sunrise time at the colony on the day of deployment (when the bird last had access to magnetic compass information)
#this function requires date and coordinates in columns called date, lat and lon
all_tracks$deployment_sunrise_time <- getSunlightTimes(data = data.frame(date = all_tracks$deployment_date, lon = all_tracks$colony_lon, lat = all_tracks$colony_lat), keep = "sunrise")[,4]

#### we're predicting that shearwaters' expectation of the sun's movement is as they last experienced at their colony
#### i.e. for a given time after sunrise, their expectation of the sun's azimuth matches that time after sunrise
#### but at the colony on the day the device was deployed

#calculate time elapsed since the bird experienced sunrise
all_tracks$time_since_observed_sunrise_s <- as.numeric(all_tracks$datetime)-as.numeric(all_tracks$observed_sunrise_time)
#if the bird relies on magnetic compass information to account for changes in the sun's azimuth at dawn
#it will perceive sunrise as occurring at the same time as at the colony on the day of deployment, when it last had magnetic information
#so perceived time is the time of that sunrise plus time elapsed since it last observed sunrise
all_tracks$perceived_time <- all_tracks$deployment_sunrise_time+all_tracks$time_since_observed_sunrise_s

#find what the solar azimuth would be at the colony at the perceived time
all_tracks$perceived_azimuth <- getSunlightPosition(data = data.frame(date = all_tracks$perceived_time, lon = all_tracks$colony_lon, lat = all_tracks$colony_lat), keep = "azimuth")[,4]*180/pi
all_tracks$perceived_azimuth <- 360-(180-all_tracks$perceived_azimuth)

#the predicted error is just the difference in sunrise azimuth experienced on a given day and the sunrise azimuth experienced on the last day at the colony before deployment
all_tracks$predicted_error <- all_tracks$current_location_azimuth-all_tracks$perceived_azimuth
all_tracks$predicted_error <- ifelse(all_tracks$predicted_error < -180, 360+all_tracks$predicted_error, all_tracks$predicted_error)
all_tracks$predicted_error <- ifelse(all_tracks$predicted_error > 180, all_tracks$predicted_error-360, all_tracks$predicted_error)

#calculate instantaneous bearing from point to point in filtered track
all_tracks$bearing_to_home <- bearing(all_tracks[,c("longitude","latitude")], all_tracks[,c("colony_lon","colony_lat")])

#calculate the difference between the bearing to home and the instantaneous bearing
#this represents the orientation error or angular deflection
all_tracks$instantaneous_deflection <- all_tracks$instantaneous_bearing-all_tracks$bearing_to_home
all_tracks$instantaneous_deflection <- ifelse(all_tracks$instantaneous_deflection < -180, 360+all_tracks$instantaneous_deflection, all_tracks$instantaneous_deflection)
all_tracks$instantaneous_deflection <- ifelse(all_tracks$instantaneous_deflection > 180, all_tracks$instantaneous_deflection-360, all_tracks$instantaneous_deflection)

#visualise the speeds of shearwaters whilst away from the colony
hist(log(all_tracks$speed_kmph[all_tracks$out & all_tracks$speed_kmph != 0 & all_tracks$speed_kmph != 1 & !is.na(all_tracks$speed_kmph)]))
#fit a mixture model to split speeds into fast and slow (flying and not flying)
#the mixture model doesn't fit well 100% of the time so use a while loop to make sure it falls within the range expected from visual inspection
threshold <- 0
while(abs(2.96-threshold) > 0.5){
  mix <- normalmixEM(log(all_tracks$speed_kmph[all_tracks$out & all_tracks$speed_kmph != 0 & all_tracks$speed_kmph != 1 & !is.na(all_tracks$speed_kmph)]))
  plot(mix,2)
  #threshold should be ~2.96
  threshold <- log(all_tracks$speed_kmph[all_tracks$out & all_tracks$speed_kmph != 0 & all_tracks$speed_kmph != 1 & !is.na(all_tracks$speed_kmph)])[which.min(abs(mix$posterior[,1]-mix$posterior[,2]))]
}


#identify continuous sections of flight within each trip
unique_trips <- unique(all_tracks$track_trip_id[!is.na(all_tracks$trip_id)])


#crate columns for whether homing and homing id
all_tracks$homing <- FALSE
all_tracks$homing_id <- NA
all_tracks$track_trip_homing_id  <- paste(all_tracks$track_trip_id, NA)

#create a list to be filled with data about commuting flights
homing_distribution <- list()
#create a counter with which to fill the list
a <- 0
for(i in 1:length(unique_trips)){
  #if the data include an actual trip away from the colony
  #record a vector of when the bird is travelling fast
  homing <- all_tracks$speed_kmph[all_tracks$track_trip_id == unique_trips[i]] > exp(threshold)
  #any NA values are not commuting
  homing[is.na(homing)] <- FALSE
  
  #get continuous sections of commuting
  sections <- rle(homing)
  values <- sections$values
  lengths <- sections$lengths
  
  #if a section of non-commuting is shorter than 30 mins make it part of surrounding homing
  #if a section of commuting is shorter than 10 minutes, make it part of surrounding non-homing
  while(any(lengths[which(values)] < 5) | any(lengths[which(values == FALSE)] < 15)){
    #find which sections are below threshold
    below <- which((lengths < 5 & values) | (lengths < 15 & !values))
    #get indices for section before or after
    neighbours <- lapply(below, function(index){c(index-1, index+1)})
    #unless it's the last or first section
    #in which case, just use the penultimate or second section, respectively
    if(below[length(below)] == length(lengths)){neighbours[[length(neighbours)]] <- length(lengths)-1}
    if(below[1] == 1){neighbours[[1]] <- 2}
    #if sections neighbouring those which are below threshold are themselves above threshold
    #reassign the value of those which are below threshold
    new_values <- sapply(1:length(neighbours), function(index){if(any(lengths[neighbours[[index]]] >= 15) & !values[neighbours[[index]][1]]){FALSE}else{if(any(lengths[neighbours[[index]]] >= 5) & values[neighbours[[index]][1]]){TRUE}else{values[index]}}})
    #and add to the values vector
    values[below] <- new_values
    
    #generate the newly corrected sections to start the while loop again if necessary
    sections <- rle(rep(values, lengths))
    lengths <- sections$lengths
    values <- sections$values
  }
  
  #once all the sections have been corrected, reassign corrected values to the dataframe
  all_tracks$homing[all_tracks$track_trip_id == unique_trips[i]] <- rep(values, lengths)
  #create a unique ID for each section of commuting
  values[values] <- 1:length(which(values))
  values[values == 0] <- NA
  all_tracks$homing_id[all_tracks$track_trip_id == unique_trips[i]] <- rep(values,lengths)
  all_tracks$track_trip_homing_id[all_tracks$track_trip_id == unique_trips[i]]  <- paste(all_tracks$track_trip_id[all_tracks$track_trip_id == unique_trips[i]], all_tracks$homing_id[all_tracks$track_trip_id == unique_trips[i]])
  
  #for each bout of commuting
  unique_homing <- unique(all_tracks$track_trip_homing_id[all_tracks$track_trip_id == unique_trips[i] & !is.na(all_tracks$homing_id)])
  if(length(unique_homing > 0)){
    for(j in 1:length(unique_homing)){
      id <- unique_homing[j]
      #record the location at the start of the bout
      start_location <- all_tracks[all_tracks$track_trip_homing_id == id,c("longitude","latitude")][1,]
      #record the bearing from the start to the end of the bout
      bearing <- bearing(start_location, all_tracks[all_tracks$track_trip_homing_id == id,c("longitude","latitude")][length(which(all_tracks$track_trip_homing_id == id)),])
      #and from the start of the bout to home
      homeward_bearing <- bearing(start_location, all_tracks[all_tracks$track_trip_homing_id == id,c("colony_lon","colony_lat")][1,])
      #record the absolute difference between these bearings
      #as a measure of how directed the bout is towards home
      deflection_from_home <- bearing-homeward_bearing
      deflection_from_home <- ifelse(deflection_from_home < -180, 360+deflection_from_home, deflection_from_home)
      deflection_from_home <- ifelse(deflection_from_home > 180, deflection_from_home-360, deflection_from_home)
      abs_deflection <- abs(deflection_from_home)
      #record the distance from the colony at the start of the bout
      start_dist_home <- all_tracks$distance_from_home_km[all_tracks$track_trip_homing_id == id][1]
      #and at the end
      end_dist_home <- all_tracks$distance_from_home_km[all_tracks$track_trip_homing_id == id][length(which(all_tracks$track_trip_homing_id == id))]
      #and record the relative movement towards the colony from the start to the end of the bout
      proportional_movement_home <- (start_dist_home-end_dist_home)/start_dist_home
      #add one to the counter
      a <- a+1
      #and add these variables to the list
      homing_distribution[[a]] <- data.frame(id, abs_deflection, start_dist_home, proportional_movement_home)
    }
  }
  print(i)
}

#bind the list of data together
homing_distribution <- rbindlist(homing_distribution)
#visualise the distribution of absolute angular deflections from the colony
hist(homing_distribution$abs_deflection)
#starting distances
hist(homing_distribution$start_dist_home[homing_distribution$start_dist_home < 100])
#and relative changes in distance from the colony
hist(homing_distribution$proportional_movement_home[homing_distribution$proportional_movement_home > 0])

#use this histograms to set thresholds and  identify which bouts of commuting represent homing
homing_distribution$homing <- ifelse(homing_distribution$abs_deflection < 75 &
                                       homing_distribution$start_dist_home > 10 &
                                       homing_distribution$proportional_movement_home > 0.5, T, F)

#assign the identified homing bouts to the overall dataframe
all_tracks$homing <- homing_distribution$homing[match(all_tracks$track_trip_homing_id, homing_distribution$id)]
#make sure all fixes not part of commuting bouts are set as FALSE
all_tracks$homing[is.na(all_tracks$homing)] <- F
#and remove the homing_id from any bouts no longer identified as homing
all_tracks$homing_id[!all_tracks$homing] <- NA
#within bouts, any fixes which are not in flight should not be classified as homing
all_tracks$homing[all_tracks$speed_kmph < exp(threshold)] <- F


#### checking whether the beeline from each fix to the colony is clear of obstacles ####
#generate lines of 400 points along a great circle from each homing fix within this section to the colony
lines <- gcIntermediate(all_tracks[all_tracks$homing,c("longitude","latitude")],all_tracks[all_tracks$homing,c("colony_lon","colony_lat")], n = 400)

#define an area around the colony which will be removed (because the last point of each line from a fix to home must be at home)
#so unless points over home are ignored, every fix will be assigned no clear beeline
colony_xmin <- colony_coords$lon_min[match(all_tracks$colony[all_tracks$homing], colony_coords$colony)]
colony_xmax <- colony_coords$lon_max[match(all_tracks$colony[all_tracks$homing], colony_coords$colony)]
colony_ymin <- colony_coords$lat_min[match(all_tracks$colony[all_tracks$homing], colony_coords$colony)]
colony_ymax <- colony_coords$lat_max[match(all_tracks$colony[all_tracks$homing], colony_coords$colony)]

#and for Skomer, remove points that are around St David's Head, otherwise all points to the north are no clear beeline despite tiny obstacle
colony_xmin2 <- ifelse(all_tracks$colony[all_tracks$homing] == "sk", -5.350000, colony_xmin)
colony_xmax2 <- ifelse(all_tracks$colony[all_tracks$homing] == "sk", -5.100000, colony_xmax)
colony_ymin2 <- ifelse(all_tracks$colony[all_tracks$homing] == "sk", 51.866667, colony_ymin)
colony_ymax2 <- ifelse(all_tracks$colony[all_tracks$homing] == "sk", 51.966667, colony_ymax)

#now, excluding points that are at home or St David's Head
#find whether any points over land (i.e. NA on the r5 raster)
#if so, there is no clear beeline
unique_tracks <- unique(all_tracks$track_id[all_tracks$homing])
all_tracks$clear_beeline <- NA
all_tracks$clear_beeline[all_tracks$homing] <- sapply(1:length(which(all_tracks$homing)), function(i){x <- lines[[i]];clear <- !any(is.na(raster::extract(r5,x[!((colony_xmin[i] < x[,1]) & (x[,1] < colony_xmax[i]) & (colony_ymin[i] < x[,2]) & (x[,2] < colony_ymax[i])) & !((colony_xmin2[i] < x[,1]) & (x[,1] < colony_xmax2[i]) & (colony_ymin2[i] < x[,2]) & (x[,2] < colony_ymax2[i])),])));return(clear)})

#### calculating metrics for analysis ####
#loop through each trip and extract metrics of predicted and observed homing performance from homing during daylight
#and where birds were either more than 30km from land or had a clear beeline to the colony but were not within sight of it

#create empty vectors
trip <- c()
colony <- c()
ring <- c()
treatment <- c()
duration <- c()
dist <- c()
homing_day <- c()
predicted <- c()
observed <- c()
abs_observed <- c()
night_abs_observed <- c()
close_abs_observed <- c()
first_homing_dist <- c()
last_homing_dist <- c()
homing_dist_travelled <- c()
time_for_first_homing <- c()
prop_time_coastal <- c()
prop_night_active <- c()

#get a vector of all trips that are actual trips away from the colony
unique_trips <- unique(all_tracks$track_trip_id[!is.na(all_tracks$trip_id)])
#for each trip
for(i in 1:length(unique_trips)){
  #assign values to vector for:
  #trip_id
  this_trip <- unique_trips[i]
  trip[i] <- this_trip
  #which colony the bird is from
  colony[i] <- all_tracks$colony[all_tracks$track_trip_id == this_trip][1]
  #the bird's ring number
  ring[i] <- all_tracks$ring[all_tracks$track_trip_id == this_trip][1]
  #which treatment group the bird was in
  treatment[i] <- all_tracks$treatment[all_tracks$track_trip_id == this_trip][1]
  #the duration of the trip (in hours)
  duration[i] <- (as.numeric(all_tracks$datetime[max(which(all_tracks$track_trip_id == this_trip))])-as.numeric(all_tracks$datetime[all_tracks$track_trip_id == this_trip][1]))/3600
  #the maximum displacement from the colony during the trip
  dist[i] <- max(all_tracks$distance_from_home_km[all_tracks$track_trip_id == this_trip], na.rm = T)
  #proportion of the trip spent within 30km of land
  prop_time_coastal[i] <- length(which(all_tracks$track_trip_id == this_trip & all_tracks$coastal))/length(which(all_tracks$track_trip_id == this_trip))
  #proportion of nighttime during the trip where the bird was flying
  prop_night_active[i] <- length(which(all_tracks$track_trip_id == this_trip & !all_tracks$diurnal & all_tracks$speed_kmph > exp(threshold)))/length(which(all_tracks$track_trip_id == this_trip & !all_tracks$diurnal))
  #get indices of first and last homing fixes
  first <- c(min(which(all_tracks$track_trip_id == this_trip & all_tracks$homing), na.rm = T))
  last <- c(max(which(all_tracks$track_trip_id == this_trip & all_tracks$homing), na.rm = T))
  #use these to get distance from home at the start of homing
  first_homing_dist[i] <- all_tracks$distance_from_home_km[first]
  #and distance from home at the end of homing
  last_homing_dist[i] <- all_tracks$distance_from_home_km[last]
  #cumulative distance travelled between the start and end of homing
  homing_dist_travelled[i] <- ifelse(!is.infinite(first), sum(all_tracks$distance_from_last_point_km[min(which(all_tracks$track_trip_id == this_trip & all_tracks$homing), na.rm = T):max(which(all_tracks$track_trip_id == this_trip & all_tracks$homing), na.rm = T)], na.rm = T), NA)
  #time between the start of homing and local sunset
  time_for_first_homing[i] <- all_tracks$time_before_local_sunset_h[min(which(all_tracks$track_trip_id == this_trip & all_tracks$homing))]
  #if there are a sufficient number of homing fixes during the day and either beyond 30km of land or with a clear beeline and beyond sight of the colony
  if(length(which(all_tracks$track_trip_id == this_trip & (!all_tracks$coastal | (all_tracks$clear_beeline & !all_tracks$home_visible)) & all_tracks$homing & all_tracks$diurnal)) >= 5){
    #add additional metrics for homing day, expected and observed orientation performance and performance close to the colony
    #how long after deployment the bird homed
    homing_day[i] <- all_tracks$date[all_tracks$track_trip_id == this_trip & (!all_tracks$coastal | (all_tracks$clear_beeline & !all_tracks$home_visible)) & all_tracks$homing & all_tracks$diurnal][1]-all_tracks$deployment_date[all_tracks$track_trip_id == this_trip][1]
    #predicted error if shearwaters use a magnetic compass to calibrate their sun compass
    predicted[i] <- mean(all_tracks$predicted_error[all_tracks$track_trip_id == this_trip & (!all_tracks$coastal | (all_tracks$clear_beeline & !all_tracks$home_visible)) & all_tracks$homing & all_tracks$diurnal], na.rm = T)
    #observed orientation error
    observed[i] <- mean.circular(circular(all_tracks$instantaneous_deflection[all_tracks$track_trip_id == this_trip & (!all_tracks$coastal | (all_tracks$clear_beeline & !all_tracks$home_visible)) & all_tracks$homing & all_tracks$diurnal], units = "degrees"), na.rm = T)
    #mean absolute orientation error
    abs_observed[i] <- exp(mean(log(abs(all_tracks$instantaneous_deflection[all_tracks$track_trip_id == this_trip & (!all_tracks$coastal | (all_tracks$clear_beeline & !all_tracks$home_visible)) & all_tracks$homing]))))
  }else{
    #if an insufficient number of fixes meet the criteria, return NAs
    homing_day[i] <- NA
    predicted[i] <- NA
    observed[i] <- NA
    abs_observed[i] <- NA
  }
  if(length(which(all_tracks$track_trip_id == this_trip & all_tracks$distance_from_home_km < 30 & all_tracks$homing)) >= 3){
    #mean absolute orientation error within 30km of the colony
    close_abs_observed[i] <- exp(mean(log(abs(all_tracks$instantaneous_deflection[all_tracks$track_trip_id == this_trip & all_tracks$distance_from_home_km < 30 & all_tracks$homing]))))
  }else{
    close_abs_observed[i] <- NA
  }
  if(length(which(all_tracks$track_trip_id == this_trip & !all_tracks$diurnal & all_tracks$homing)) >= 3){
    #mean absolute orientation error within 30km of the colony
    night_abs_observed[i] <- exp(mean(log(abs(all_tracks$instantaneous_deflection[all_tracks$track_trip_id == this_trip & all_tracks$distance_from_home_km < 30 & all_tracks$homing]))))
  }else{
    night_abs_observed[i] <- NA
  }
}

#bind vectors into a dataframe for analysis
analysis_df <- data.frame(trip, colony, ring, treatment, duration,
                          dist, homing_day, predicted, observed, abs_observed, night_abs_observed,
                          close_abs_observed, first_homing_dist, last_homing_dist,
                          homing_dist_travelled, time_for_first_homing,
                          prop_time_coastal, prop_night_active)

#subset the data to those required for each analysis
analysis_orientation_subset <- analysis_df[!is.na(analysis_df$observed),]
analysis_distance_subset <- analysis_df[!is.na(analysis_df$homing_dist_travelled),]


#### models 1-3: trip metrics ####

## --------------- model 1: trip duration ------------------- ##

#compare trip duration between treatments using a linear mixed model with individual ID as a random intercept term
boxplot(log(duration)~treatment, analysis_df)
#construct a linear mixed effect model with square-root transformed duration as the response and individual as a random intercept
duration_mod <- lmer(log(duration)~treatment+colony+(1|ring), analysis_df, REML = F)
#check model fit
plot(duration_mod)
residuals <- resid(duration_mod)
qqnorm(residuals, main = NULL)
qqline(residuals)
#conduct likelihood ratio tests on full and restricted models for each fixed term
duration_null_treatment <- lmer(log(duration)~colony+(1|ring), analysis_df, REML = F)
duration_null_colony <- lmer(log(duration)~treatment+(1|ring), analysis_df, REML = F)
anova(duration_null_treatment, duration_mod)
anova(duration_null_colony, duration_mod)
summary(duration_mod)

## --------------- model 2: maximum displacement ------------------- ##

#compare maximum displacement from the colony between treatments using a linear mixed model with individual ID as a random intercept term
boxplot(log(dist)~treatment, analysis_df)
#construct a linear mixed effect model with log transformed maximum displacement as the response and individual as a random intercept
dist_mod <- lmer(log(dist)~treatment+colony+(1|ring), analysis_df, REML = F)
#check model fit
plot(dist_mod)
residuals <- resid(dist_mod)
qqnorm(residuals, main = NULL)
qqline(residuals)
#conduct likelihood ratio tests on full and restricted models for each fixed term
dist_null_treatment <- lmer(log(dist)~colony+(1|ring), analysis_df, REML = F)
dist_null_colony <- lmer(log(dist)~treatment+(1|ring), analysis_df, REML = F)
anova(dist_null_treatment, dist_mod)
anova(dist_null_colony, dist_mod)
#extract model coefficients
summary(dist_mod)


## --------------- model 3: mass change ------------------- ##

#calculate mass change over the course of the GPS deployment
metadata$mass_change <- metadata$retrieval_mass-metadata$deployment_mass
#compare between treatment groups using a linear model
boxplot(mass_change~treatment, metadata)
#construct a linear model with mass change over the deployment as the response
mass_mod <- lm(mass_change~treatment+island, metadata)
#check model fit
par(mfrow = c(2,2))
plot(mass_mod, ask = F)
par(mfrow = c(1,1))
#conduct F tests
car::Anova(mass_mod, type = "II")

#### models 4-7: general navigational impacts ####

## --------------- model 4: absolute deflection ------------------- ##

#compare the change in absolute deflection over the course of the deployment between treatments
ggplot(analysis_orientation_subset, aes(x = homing_day, y = abs_observed, colour = treatment))+scale_y_log10()+geom_point()+geom_smooth(method = "lm")
#construct a linear mixed effect model with absolute deflection as the response and individual as a random intercept
day_deflection_mod <- lmer(log(abs_observed)~treatment*homing_day+first_homing_dist+colony+(1|ring), analysis_orientation_subset, REML = F)
#check model fit
plot(day_deflection_mod)
residuals <- resid(day_deflection_mod)
qqnorm(residuals, main = NULL)
qqline(residuals)
#conduct likelihood ratio tests on full and restricted models for each fixed term
day_null_interaction <- lmer(log(abs_observed)~treatment+homing_day+first_homing_dist+colony+(1|ring), analysis_orientation_subset, REML = F)
day_null_treatment <- lmer(log(abs_observed)~homing_day+first_homing_dist+colony+(1|ring), analysis_orientation_subset, REML = F)
day_null_day <- lmer(log(abs_observed)~treatment+first_homing_dist+colony+(1|ring), analysis_orientation_subset, REML = F)
day_null_colony <- lmer(log(abs_observed)~treatment*homing_day+first_homing_dist+(1|ring), analysis_orientation_subset, REML = F)
day_null_dist <- lmer(log(abs_observed)~treatment*homing_day+colony+(1|ring), analysis_orientation_subset, REML = F)
anova(day_null_interaction, day_deflection_mod)
anova(day_null_treatment, day_null_interaction)
anova(day_null_day, day_null_interaction)
anova(day_null_colony, day_deflection_mod)
anova(day_null_dist, day_deflection_mod)

## --------------- model 5: homing efficiency ------------------- ##

#calculate the homing efficiency index of each trip based on the ratio of change in displacement from home from the start to the end of homing
#to the cumulative distance travelled in the same time
analysis_distance_subset$hei <- (analysis_distance_subset$first_homing_dist-analysis_distance_subset$last_homing_dist)/analysis_distance_subset$homing_dist_travelled
#compare between treatments using a linear mixed model with individual as a random intercept
boxplot(hei~treatment, analysis_distance_subset)
#construct a linear mixed effect model with angular transformed homing efficiency index as the response and individual as a random intercept
hei_mod <- glmmTMB(hei ~ treatment+colony + (1 | ring),
                   data = analysis_distance_subset,
                   family = beta_family(link = "logit"))
summary(hei_mod)
#almost zero variance explained by random term
#so refit as a simple beta regression
hei_mod <- betareg(hei ~ treatment+colony,
                   data = analysis_distance_subset,
                   link = "logit")
#check model fit
par(mfrow = c(2,2))
plot(hei_mod, ask = F)
par(mfrow = c(1,1))
#conduct likelihood ratio tests on full and restricted models for each term
hei_mod_null_treatment <-  betareg(hei ~ colony,
                                   data = analysis_distance_subset,
                                   link = "logit")
hei_mod_null_colony <-  betareg(hei ~ treatment,
                                data = analysis_distance_subset,
                                link = "logit")
lrtest(hei_mod, hei_mod_null_treatment)
lrtest(hei_mod, hei_mod_null_colony)
#extract model coefficients
summary(hei_mod)

## --------------- model 6: absolute deflection close to the colony ------------------- ##

#compare absolute deflection within 30km of the colony
ggplot(analysis_orientation_subset, aes(x = treatment, y = close_abs_observed, colour = treatment))+scale_y_log10()+
  geom_boxplot()
#construct a linear mixed effect model with absolute deflection within 30km of the colony as the response and individual as a random intercept
close_mod <- lmer(log(close_abs_observed)~treatment+colony+(1|ring), analysis_orientation_subset, REML = F)
#singular fit as individual explains no variation so refit as simple linear model
close_mod <- lm(log(close_abs_observed)~treatment+colony, analysis_orientation_subset)
#check model fit
par(mfrow = c(2,2))
plot(close_mod, ask = F)
par(mfrow = c(1,1))
#conduct likelihood ratio tests on full and restricted models for each fixed term
car::Anova(close_mod, type = "II")
summary(close_mod)

## --------------- model 7: absolute deflection close to the colony ------------------- ##

#compare absolute deflection at night between treatments
ggplot(analysis_orientation_subset, aes(x = treatment, y = night_abs_observed, colour = treatment))+scale_y_log10()+geom_point()+geom_boxplot()

night_orientation_mod <- lmer(log(night_abs_observed)~treatment+colony+first_homing_dist+(1|ring), analysis_orientation_subset, REML = F)
#singular fit due to low variance explained by random term
#so refit as a simple linear model
night_orientation_mod <- lm(log(night_abs_observed)~treatment+colony+first_homing_dist, analysis_orientation_subset)
#check model fit
par(mfrow = c(2,2))
plot(night_orientation_mod, ask = F)
par(mfrow = c(1,1))
#conduct likelihood ratio tests on full and restricted models for each fixed term
car::Anova(night_orientation_mod, type = "II")
summary(night_orientation_mod)

#### ------------------ model 8: distance estimation --------------------- ####

#compare the relationship between distance required to reach home and the time allocated to homing
ggplot(analysis_distance_subset, aes(first_homing_dist, time_for_first_homing, colour = treatment))+scale_x_log10()+scale_y_log10()+geom_point()+geom_smooth(method = "lm")
#construct a linear mixed effect model with log transformed time for homing as the response and individual as a random intercept
distance_estimation_mod <- lmer(log(time_for_first_homing)~log(first_homing_dist)*treatment+colony+(1|ring), analysis_distance_subset[!is.na(log(analysis_distance_subset$time_for_first_homing)),], REML = F)
#check model fit
plot(distance_estimation_mod)
residuals <- resid(distance_estimation_mod)
qqnorm(residuals, main = NULL)
qqline(residuals)
#conduct likelihood ratio tests on full and restricted models for each fixed term
estimation_null_interaction <- lmer(log(time_for_first_homing)~log(first_homing_dist)+treatment+colony+(1|ring), analysis_distance_subset[!is.na(log(analysis_distance_subset$time_for_first_homing)),], REML = F)
estimation_null_treatment <- lmer(log(time_for_first_homing)~log(first_homing_dist)+colony+(1|ring), analysis_distance_subset[!is.na(log(analysis_distance_subset$time_for_first_homing)),], REML = F)
estimation_null_distance <- lmer(log(time_for_first_homing)~treatment+colony+(1|ring), analysis_distance_subset[!is.na(log(analysis_distance_subset$time_for_first_homing)),], REML = F)
estimation_null_colony <- lmer(log(time_for_first_homing)~log(first_homing_dist)*treatment+(1|ring), analysis_distance_subset[!is.na(log(analysis_distance_subset$time_for_first_homing)),], REML = F)
anova(estimation_null_interaction, distance_estimation_mod)
anova(estimation_null_treatment, estimation_null_interaction)
anova(estimation_null_distance, estimation_null_interaction)
anova(estimation_null_colony, distance_estimation_mod)
#extract model coefficients
summary(distance_estimation_mod)

#### models 9-10: general movement parameters ####

## --------------- model 9: proportion of time near land ------------------- ##

#compare the proportion of time spent within 30km of the coast between treatments
#using a logit-linked binomial generalised linear mixed model with individual as a random intercept
boxplot(prop_time_coastal~treatment, analysis_df)
#construct a logistic mixed effect model with proportion of time within 30km of land as the response and individual as a random intercept
coast_mod <- glmer(prop_time_coastal~treatment+colony+(1|ring), family = binomial(), analysis_df)
#check model fit
plot(coast_mod)
#likelihood ratio tests#
coast_null_treatment <- glmer(prop_time_coastal~colony+(1|ring), family = binomial(), analysis_df)
coast_null_colony <- glmer(prop_time_coastal~treatment+(1|ring), family = binomial(), analysis_df)
lrtest(coast_mod, coast_null_treatment)
lrtest(coast_mod, coast_null_colony)
#extract model coefficients
summary(coast_mod)

## --------------- model 10: activity at night ------------------- ##

#compare the proportion of time flying at night between treatments
#using a logit-linked binomial generalised linear mixed model with individual as a random intercept
boxplot(prop_night_active~treatment, analysis_df)
#construct a logistic mixed effect model with proportion of time at night in flight as the response and individual as a random intercept
night_mod <- glmer(prop_night_active~treatment+colony+(1|ring), family = binomial(), analysis_df)
#singular fit due to low variance explained by random term
#so refit as a generalised linear model
night_mod <- glm(prop_night_active~treatment+colony, family = binomial(), analysis_df)
#check model fit
par(mfrow = c(2,2))
plot(night_mod, ask = F)
par(mfrow = c(1,1))
#likelihood ratio tests#
night_null_treatment <- glm(prop_night_active~colony, family = binomial(), analysis_df)
night_null_colony <- glm(prop_night_active~treatment, family = binomial(), analysis_df)
lrtest(night_mod, night_null_treatment)
lrtest(night_mod, night_null_colony)
#extract model coefficients
summary(night_mod)

#### ------------------- model 11: compass calibration ---------------------- ####

#compare the response to predicted orientation error
#if shearwaters rely on a magnetic compass for calibration of their sun compass time-compensation
ggplot(analysis_df, aes(predicted, observed, colour = treatment))+geom_point()+geom_smooth(method = "lm")
#construct a linear mixed effect model with observed deflection as the response and individual as a random intercept
calibration_mod <- lmer(observed~predicted*treatment+colony+(1|ring), analysis_orientation_subset, REML = F)
#check model fit
plot(calibration_mod)
residuals <- resid(calibration_mod)
qqnorm(residuals, main = NULL)
qqline(residuals)
#conduct likelihood ratio tests on full and restricted models for each fixed term
calibration_null_interaction <- lmer(observed~predicted+treatment+colony+(1|ring), analysis_orientation_subset, REML = F)
calibration_null_treatment <- lmer(observed~predicted+colony+(1|ring), analysis_orientation_subset, REML = F)
calibration_null_predicted <- lmer(observed~treatment+colony+(1|ring), analysis_orientation_subset, REML = F)
calibration_null_colony <- lmer(observed~predicted*treatment+(1|ring), analysis_orientation_subset, REML = F)
anova(calibration_null_interaction, calibration_mod)
anova(calibration_null_treatment, calibration_null_interaction)
anova(calibration_null_predicted, calibration_null_interaction)
anova(calibration_null_colony, calibration_mod)
#extract model coefficients
summary(calibration_mod)

