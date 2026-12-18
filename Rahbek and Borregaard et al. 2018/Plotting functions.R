library(rgdal)
load("Mountain polygons/plotting_polygons.RData")

create.cols <- function(vec, n = 64, alpha = 1, col = pal("parula", 64,1), ...){
  nodiv:::create.cols(vec, col, ...)
}

plot_mount_color <- function(vec, col = "parula", zlim, n = 64, alpha = 1, background = "grey82", coastcolor = NA, bordercolor = "grey92", ...){
  oldpar <- par()
  par(mar = c(5,4,4,6) + 0.1)
  
  if(missing(zlim))
    zlim <- c(min(vec,na.rm = T),max(vec,na.rm = T))
  
  if(is.character(col) && length(col) == 1)
    col = pal(col, n, alpha)
  
  plot(coastplot, border = coastcolor, lwd = 0.2, col = background)
  plot(mountplot, col = create.cols(vec, col = col, zlim = zlim), border = bordercolor, lwd = 0.2, add = T)
  
  par <- oldpar
  add_legend(col = col, zlim = zlim)
}

add_legend <- function (zlim, smallplot=c(.85,.866, .38,.65), col)
{
  old.par <- par()
  if ((smallplot[2] < smallplot[1]) | (smallplot[4] < smallplot[3])) {
    stop("plot region too small to add legend\n")
  }
  
  ix <- 1
  minz <- zlim[1]
  maxz <- zlim[2]
  nlevel <- length(col)
  binwidth <- (maxz - minz)/nlevel
  midpoints <- seq(minz + binwidth/2, maxz - binwidth/2, by = binwidth)
  iy <- midpoints
  iz <- matrix(iy, nrow = 1, ncol = length(iy))
  
  par(new = TRUE, pty = "m", plt = smallplot, err = -1)
  
  axis.args <- list(side =  4, mgp = c(3, 1, 0), las = 2)
  image(ix, iy, iz, xaxt = "n", yaxt = "n", xlab = "", ylab = "", col = col)
  
  do.call("axis", axis.args)
  box()
  par(new = FALSE, pty = old.par$pty, plt = old.par$plt, err = old.par$err)
  invisible()
}

# a transparent grey color scale, for the hillshade graphic
trans_greys <- function(n, alpha = 0.5) {
  sapply(grey.colors(n), 
         function(col){
           k <- col2rgb(col)
           rgb(k[1],k[2],k[3], alpha, maxColorValue = 255)
         }
  )  
}

pal <- nodiv:::custom_palette


# Not working yet
trend_line <-
  function(x_data, model, lwd = 2, ...)
  {
    ord <- order(x_data)
    lines(x_data[ord], predict(model)[ord], lwd = lwd, ...)
  }

mods <- function(var1, var2, colvar, cols){
  i <- 0
  for(l in levels(as.factor(colvar))){
    mod <- lm(var2[colvar == l] ~ var1[colvar == l])
    trend_line(var1, mod, 1, col = cols[i <- i + 1])
  }
}


trendline <- function(xdata, ydata, family = gaussian, col = "red", lwd = 1.5, logx = FALSE, logy = FALSE){
  kk <- !(is.na(xdata + ydata))
  xdata <- xdata[kk]
  ydata <- ydata[kk]
  if(logx)
    xdata <- log10(xdata)
  if(logy)
    ydata <- log10(ydata)
  model <- glm(ydata ~ xdata, family = family)
  yplot <- fitted.values(model)
  if(logx)
    xdata <- 10^xdata
  if(logy)
    yplot <- 10^yplot
  trendline_fs(xdata, yplot, col)
}

trendline_fs <- function(xdata, preds, col, lwd = 1.5, ...){
  yplot <- preds[order(xdata)]
  xdata <- sort(xdata)
  lines(xdata, yplot, col = col, lwd = lwd)
  invisible(model)
}

trendlines_fs <- function(xdata, preds, sorting_factor, cols, lwd = 1.5, ...){
  colind <- 0
  for(l in levels(as.factor(sorting_factor))){
    inds <- which(fact == l)
    trendline_fs(xdata[inds], preds[inds], col = cols[colind <- colind + 1], lwd = lwd, ...)
  }
}

trendlines <- function(xdata, ydata, sorting_factor, family = gaussian, lwd = 1.5, cols, logx = FALSE, logy = FALSE){
  sorting_factor <- as.factor(sorting_factor)
  if(missing(cols))
    cols <- "black"
  if(length(cols) == 1)
    cols <- rep(cols, length(levels(sorting_factor)))
  
  if(! length(cols) == length(levels(sorting_factor)))
    stop("Wrong number of colors")
  for(i in seq_along(levels(sorting_factor))){
    fact = levels(sorting_factor)[i]
    trendline(xdata[sorting_factor == fact], ydata[sorting_factor == fact], family, cols[i], lwd, logx = logx, logy = logy)
  }
}




#Color palettes for plotting
jet.colors <- function(n = 64, alpha = 1) nodiv:::custom_palette("jet", n = n, alpha = alpha)
parula.colors <- function(n = 64, alpha = 1) nodiv:::custom_palette("parula", n = n, alpha = alpha)
blackbody.colors <- function(n = 64, alpha = 1) nodiv:::custom_palette("blackbody", n = n, alpha = alpha)
HMrainbow.colors <- function(n = 64, alpha = 1) nodiv:::custom_palette("HMrainbow", n = n, alpha = alpha)
cubeyf1.colors <- function(n = 64, alpha = 1) nodiv:::custom_palette("cubeyf1", n = n, alpha = alpha)
redblue.colors <- function(n = 64, alpha = 1) nodiv:::custom_palette("redblue", n = n, alpha = alpha)
latitude.colors <- function() c("blue", "orange", "red")



makefigures <- function(var, name, col = "jet", ...){
  hist(var, main = "", xlab = name)
  
  pdf(paste("Figures/",name,".pdf", sep = ""), width = 8, height = 5)
  hist(var, main = "", xlab = name)
  dev.off()
  
  pdf(paste("Figures/",name,"_map.pdf", sep = ""), width = 16, height = 7)
  plot_mount_color(var, col = col, ...)
  dev.off()
  
}


figtwocolor <- function(vec1, vec2, name, ...){
  pdf(paste("Figures/",name,".pdf", sep = ""), width = 8, height = 5)
  plot_mount_twocolor(vec1, vec2,...)
  dev.off()
}

plot_mount_twocolor <- function(vec1, vec2, res = 10, colorgradient = "green_purple", samelims = FALSE, ...){
  col <- nodiv:::assign_col(vec1, vec2, res, colour = colorgradient, samelims = samelims)
  plot(coastplot, border = NA, lwd = 0.2, col = "grey82")
  plot(mountplot, col = col, border = "grey92", lwd = 0.2, add = T)
  oldpar <- par()
  par(new = TRUE, pty = "s", plt = c(0.2, 0.26, 0.36, 0.44), cex.axis = 0.4, las = 2)
  ret <- nodiv:::plot_legend(vec1, vec2, res, colour = colorgradient, samelims = samelims)
  par(oldpar)
}





