
DFgroup <- function(sp, cutoff = 0.5){
  sapply(1:130, function(mt) {
    cat(mt)
    cat("\n")
    specs <- sp$MT[mt,]
    specoccs <- sp$PA[,specs == 1]
    if(!is.matrix(specoccs))
      return(rep(0, nrow(sp$PA)))
    DF <- rowSums(specoccs)
    DF <- DF - max(DF) * cutoff
    DF <- ifelse(DF > 0, 1, 0)
    DF
  })
}

mammalsDF <- DFgroup(mammals)
birdsDF <- DFgroup(birds)
amphibiansDF <- DFgroup(amphibians)

showmountsource <- function(id, DFs = mammalsDF){
  cols <- rep(NA, 130)
  cols[id] <- "blue"
  plot(gridplot, col = create.cols(DFs[,id], col = c("grey", "red")), border = NA)
  plot(mountplot, col = cols, add = T, border = NA)
}



