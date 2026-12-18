# Calculate the total area of 1x1 deg grid cells, based on slicing the globe

# examples for latitude
# Uses the latitude of the midpoint of a cell, e.g. 55.5 for a cell with Denmark in it
cellsurfarea <- function(latitude, cellsize.lat = 1, cellsize.long = cellsize.lat) {
  degtorad <- function(deg) 
    return(deg*pi/180)
  surfarea <- function(R,lambda1, lambda2,phi1, phi2) 
    return(R^2 * (lambda2-lambda1) * (sin(phi2) - sin(phi1)))
  R <- 6378.16 #in principle it should be possible to correct for the smaller polar radius, but it will not make any real difference
  return(surfarea(R, degtorad(1 * cellsize.long), degtorad(0), degtorad(latitude + 0.5 * cellsize.lat), degtorad(latitude - 0.5 * cellsize.lat))) 
}


# An example giving the area of all 0.01x1 degree grid cell bands, and then summing up:
latareas <- function(cellsize.lat = 0.01){
  midpoints <- seq(0, 90, by = cellsize.lat)
  midpoints <- midpoints[- 9001] + 0.5 * cellsize.lat
  
  areas <- sapply(midpoints, cellsurfarea, cellsize.lat = cellsize.lat, cellsize.long = 1)
  cellareas <- tapply(areas, rep(0:89 + 0.5, each = 1/cellsize.lat), sum)
  cellareas
}


