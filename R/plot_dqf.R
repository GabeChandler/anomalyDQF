#' Helper Function for dqf.explore
#' 
#' Plots the various functionals of the DQF (standard, normalized and derivative)
#' @param dqf A dqf.outlier object
#' @param angle The angle used to compute the dqf
#' @param click.points The observations to highlight
#' @param colors Non-anomalous and anomalous colors for plotting
#' @export
plot.dqf <- function(dqf, angle, click.points, colors=c("grey60", "black")) {
  ## Dependency for dqf.explore
  ## Creates 3 versions of DQF information
  n.qs <- ncol(dqf)
  y.hat <- matrix(0, nrow=nrow(dqf), ncol=99)
  for (i in 1:nrow(dqf)) {
    y <- dqf[i,]/ max(dqf[i,])
    x <- seq(0,1,length.out=length(y))
    y.hat[i,] <- diff(ksmooth(x,y,kernel="normal", band=.05, n.points=100)$y)
  }
  dqf.norm <- dqf/apply(dqf,1,max)
  plot(c(0,1), c(0,1), t='n', ylab="", xaxt="n", yaxt="n")
  for (i in 1:nrow(dqf)) {
    lines(seq(0,1,length.out=n.qs), dqf.norm[i,], lwd=.3,  col=colors[1])
  } 
  if (length(click.points)>0) {
    for (j in 1:length(click.points)) {
      i <- click.points[j] 
      lines(seq(0,1,length.out=n.qs), dqf.norm[i,], lwd=1,  col=colors[2])
    }  
  }
  legend(.8,.3,angle, bty="n")
  plot(c(0,1), c(0,max(dqf/(nrow(dqf)/2) )), t='n', ylab="", xaxt="n", yaxt="n")
  for (i in 1:nrow(dqf)) {
    lines(seq(0,1,length.out=n.qs), dqf[i,]/ (nrow(dqf)/2), lwd=.3, col=colors[1])
  } 
  if (length(click.points)>0) {
    for (j in 1:length(click.points)) {
      i <- click.points[j] 
      lines(seq(0,1,length.out=n.qs), dqf[i,]/ (nrow(dqf)/2), lwd=1,  col=colors[2])
    }  
  }
  plot(c(0,1), c(0,max(y.hat)), t='n', ylab="", xaxt="n", yaxt="n")
  for (i in 1:nrow(dqf)) {
    lines(seq(0.0,1,length.out=99), y.hat[i,], lwd=.3, col=colors[1])
  }
  if (length(click.points)>0) {
    for (j in 1:length(click.points)) {
      i <- click.points[j] 
      lines(seq(0,1,length.out=99), y.hat[i,], lwd=1,  col=colors[2])
    } 
  }
}


#' Interactive Visualization of DQF information
#'
#' Creates 3 interactive plots of DQFs with summarization on a 4th
#' @title Explore Depth Quantile Functions interactively
#' @param dqfs a dqf.outlier object
#' @param show vector of preselected observation indicies to highlight
#' @param colors a 2-vector of colors for non-anomalous and anomalous obs respectively
#' @examples 
#' fit.dqf <- dqf.outlier(iris[51:102,1:4], g.scale=6)
#' dqf.explore(fit.dqf, c(51,52))
#' @export
dqf.explore <- function (dqfs, show = c(), colors = c("grey60", "black")) 
{
  dqfs$dqf <- dqfs$dqf2
  click.points <- show
  n.qs <- ncol(dqfs$dqf)
  par(mfrow = c(1, 1))
  y.hat <- matrix(0, nrow = nrow(dqfs$dqf), ncol = 99)
  for (i in 1:nrow(dqfs$dqf)) {
    y <- dqfs$dqf[i, ]/max(dqfs$dqf[i, ])
    x <- seq(0, 1, length.out = length(y))
    y.hat[i, ] <- diff(ksmooth(x, y, kernel = "normal", band = 0.05, 
                               n.points = 100)$y)
  }
  plot(c(0, 1), c(0, max(dqfs$dqf)/(nrow(dqfs$dqf)/2)), 
       t="n", main = "Select Observations - Press ESC when done", 
       xlab = "1 of 3", ylab = "")
  #plot(c(0, 1), c(0, 1), t = "n", 
  #    main = "Select Observations - Press ESC when done", xlab = "1 of 3", 
  #    ylab = "")
  for (i in 1:nrow(dqfs$dqf)) {
    lines(seq(0, 1, length.out = 100), dqfs$dqf[i, ]/(nrow(dqfs$dqf)/2), 
          lwd = 0.3 + i %in% click.points, col = colors[1 + 
                                                          i %in% click.points])
  }
  points(cbind(seq(0, 1, length.out = 100), as.vector(t(dqfs$dqf/(nrow(dqfs$dqf)/2)))), 
         t = "n")
  click.points2 <- identify(cbind(seq(0, 1, length.out = 100), 
                                  as.vector(t(dqfs$dqf/(nrow(dqfs$dqf)/2)))))
  click.points2 <- ceiling(click.points2/100)
  click.points <- c(click.points, click.points2)
  plot(c(0, 1), c(0, max(y.hat)), t = "n", main = "Select Observations - Press ESC when done", 
       xlab = "2 of 3", ylab = "")
  for (i in 1:nrow(dqfs$dqf)) {
    lines(seq(0, 1, length.out = 99), y.hat[i, ], lwd = 0.3, 
          col = colors[1])
  }
  if (length(click.points) > 0) {
    for (j in 1:length(click.points)) {
      i <- click.points[j]
      lines(seq(0, 1, length.out = 99), y.hat[i, ], lwd = 1, 
            col = colors[2])
    }
  }
  points(cbind(seq(0, 1, length.out = 99), as.vector(t(y.hat))), 
         t = "n")
  click.points2 <- identify(cbind(seq(0, 1, length.out = 99), 
                                  as.vector(t(y.hat))))
  click.points <- c(click.points, ceiling(click.points2/99))
  dqf.norm <- dqfs$dqf/apply(dqfs$dqf, 1, max)
  plot(c(0, 1), c(0, 1), t = "n", ylab = "", main = "Select Observations - Press ESC when done", 
       xlab = "3 of 3")
  for (i in 1:nrow(dqfs$dqf)) {
    lines(seq(0, 1, length.out = n.qs), dqf.norm[i, ], lwd = 0.3 + 
            (sum(i == click.points) > 0), col = colors[1 + 
                                                         i %in% click.points])
  }
  points(cbind(seq(0, 1, length.out = 100), as.vector(t(dqf.norm))), 
         t = "n")
  click.points2 <- identify(cbind(seq(0, 1, length.out = 100), 
                                  as.vector(t(dqf.norm))))
  click.points2 <- ceiling(click.points2/100)
  click.points <- unique(c(click.points, click.points2))
  par(mfrow = c(3, 3))
  par(mar = c(0, 0, 0, 0))
  plot.dqf(dqfs$dqf1, dqfs$angle[1], click.points, colors)
  plot.dqf(dqfs$dqf2, dqfs$angle[2], click.points, colors)
  plot.dqf(dqfs$dqf3, dqfs$angle[3], click.points, colors)
  return(click.points)
}

#' Computes the Windsorized Standard Devation
#' 
#' Called by dqf.anomaly for adaptive DQF
#' @param k number of observations at each extreme to alter
#' @param x numeric data values
#' @export
sd.w <- function(x, k) {
  k <- floor(k)
  if (k == 0) {  #corresponds to non-robust adaptive DQF
    return(sd(x))
  } else {
    x <- sort(x)
    n <- length(x)
    x[1:k] <- x[k]
    x[(n-k+1):n] <- x[n-k+1]
    return(sd(x))
  }
}

#' Helper Function for dqf.anomaly
#' 
#' Randomly samples a subset of pairwise comparisons
#' @export
subsamp.dqf <- function(n.obs, subsample) {
  # called by dqf.outlier, computes random subset of pairs
  pairs <- c()
  subsample <- floor(subsample/2)*2
  for (i in 1:n.obs) {
    for (j in (i+1):(i+subsample/2)) {
      pairs <- rbind(pairs, c(i,j*(j <= n.obs) + (j-n.obs)*(j > n.obs)))
    }
  }
  return(pairs)
}



#' DQF computation for data frame
#' 
#' Computes the averaged DQFs for a given data set
#' @title Generate Depth Quantile Functions for a Data Set or Gram Matrix
#' @param data data frame or matrix
#' @param gram.mat alternatively, the precompute Gram matrix
#' @param g.scale scales the base distribution G
#' @param angle 3-vector of angles (must be between 0 and 90)
#' @param kernel of form "linear", "rbf" or "poly", or a user defined function
#' @param p1 first parameter for kernel (if required)
#' @param p2 second parameter for kernel (if required)
#' @param n.splits integer number of base points to compute DQF at
#' @param subsample integer number of random pairs to base averaged DQF on
#' @param z.scale logical to z-scale data prior to analysis
#' @param k.w integer number of points to windsorize at each extreme of data
#' @param adaptive logical to use adaptive DQF (windsorized st dev)
#' @param G base distribution: "norm" or "unif"
#' @param angles of cone from midline, must live between 0 and 90
#' @examples 
#' fit.dqf <- dqf.outlier(iris[51:102,1:4], g.scale=6)
#' @return angle - vector of angles used, same as inputted
#' @return qf1, dqf2, dqf3 - matrices of depth quantile functions, rows are observations
#' @export
dqf.outlier <- function(data = NULL, gram.mat = NULL, g.scale=2, angle=c(30,45,60), kernel="linear", p1=1, p2=0, n.splits=100, subsample=50, z.scale=TRUE, k.w=3, adaptive=TRUE, G="norm") {
  if (G=="norm") {
    param1 <- 0; param2 <- 1 }
  if (G=="unif") {
    param1 <- -1; param2 <- 1 }
  if (is.null(data) & is.null(gram.mat)) 
    stop("Either a data set or Gram matrix must be provided")
  if (min(angle) <= 0 | max(angle) >= 90) 
    stop("Angles must be between 0 and 90")
  if (is.null(data))
    n.obs <- nrow(gram.mat)
  if (is.null(gram.mat))
    n.obs <- nrow(data)
  scram <- sample(n.obs)
  pairs <- subsamp.dqf(n.obs, subsample)
  if (is.null(gram.mat)) {  
    if (z.scale==TRUE)
      data <- apply(data, 2, scale) #z-scale data
    if (is.function(kernel)==TRUE)
      kern <- kernel
    if (kernel == "linear") {
      kern <- function(x,y)
        return(sum(x*y))
    }
    if (kernel == "rbf") {
      kern <- function(x,y)
        return(exp(-sum((x-y)^2)/p1))
    }             
    if (kernel == "poly") {
      kern <- function(x,y)
        return((sum(x*y)+p2)^p1)
    }
    data <- data[scram,]
    gram <- matrix(0,n.obs, n.obs)
    for (i in 1:n.obs) {
      for (j in i:n.obs) {
        gram[i,j] <- kern(data[i,], data[j,])
        gram[j,i] <- gram[i,j]
      }
    }
  } else {
    if (diff(dim(gram.mat))!=0)
      stop("Gram matrix must be square")
    if (isSymmetric(gram.mat) == FALSE)
      stop("Gram matrix must be symmetric")
    gram <- gram.mat
    gram <- gram[scram,]
    gram <- gram[,scram]
  }
  splits <- get(paste("q", G, sep=""))((1:n.splits)/(n.splits+1),param1, param2) * g.scale
  depthity1 <- depthity2 <- depthity3 <- rep(0,length(splits))
  norm.k2 <- error.k <- k.to.mid <- rep(0, n.obs)
  dep1 <- dep2 <- dep3 <- matrix(0, nrow=nrow(pairs), ncol=n.splits)
  qfs1 <- qfs2 <- qfs3 <- matrix(0, nrow=nrow(pairs), ncol=100)
  for (i.subs in 1:nrow(pairs)) {
    i <- pairs[i.subs,1];  j <- pairs[i.subs,2]
    for (k in 1:n.obs) {
      norm.k2[k] <- gram[k,k] + 1/4*(gram[i,i]+gram[j,j]) + 1/2*gram[i,j]-gram[k,i]-gram[k,j]
      k.to.mid[k] <- (gram[k,i]-gram[k,j]+1/2*(gram[j,j]-gram[i,i]))/sqrt(gram[i,i]+gram[j,j]-2*gram[i,j])
      error.k[k] <- sqrt(abs(norm.k2[k] - k.to.mid[k]^2))
    }
    for (c in 1:length(splits)) {
      good <- rep(1, n.obs)
      s <- splits[c] * (sd.w(k.to.mid, k.w)*adaptive + (adaptive==FALSE)) 
      good[k.to.mid/s > 1] <- 0  #points on other side of cone tip removed
      d.to.tip <- abs(k.to.mid - s)
      good1 <- good * (abs(atan(error.k / d.to.tip)) < (angle[1]/360*2*pi))  #points outside of cone removed
      good1 <- good1 * (1 - 2*(sign(k.to.mid)==sign(s)))  #which side of midpoint are they on
      depthity1[c] <- min(c(sum(good1==-1), sum(good1==1)))
      good2 <- good * (abs(atan(error.k / d.to.tip)) < (angle[2]/360*2*pi))  #points outside of cone removed
      good2 <- good2 * (1 - 2*(sign(k.to.mid)==sign(s)))  #which side of midpoint are they on
      depthity2[c] <- min(c(sum(good2==-1), sum(good2==1)))
      good3 <- good * (abs(atan(error.k / d.to.tip)) < (angle[3]/360*2*pi))  #points outside of cone removed
      good3 <- good3 * (1 - 2*(sign(k.to.mid)==sign(s)))  #which side of midpoint are they on
      depthity3[c] <- min(c(sum(good3==-1), sum(good3==1)))
    }
    qfs1[i.subs,] <- quantile(depthity1, seq(0,1,length=100), na.rm=TRUE)
    qfs2[i.subs,] <- quantile(depthity2, seq(0,1,length=100), na.rm=TRUE)
    qfs3[i.subs,] <- quantile(depthity3, seq(0,1,length=100), na.rm=TRUE)
  }
  dqf1 <- dqf2 <- dqf3 <- matrix(0,n.obs, 100)
  for (i in 1:n.obs) {
    dqf1[i,] <- apply(qfs1[which(pairs[,1]==i | pairs[,2]==i),],2,mean, na.rm=TRUE)
    dqf2[i,] <- apply(qfs2[which(pairs[,1]==i | pairs[,2]==i),],2,mean, na.rm=TRUE)
    dqf3[i,] <- apply(qfs3[which(pairs[,1]==i | pairs[,2]==i),],2,mean, na.rm=TRUE)
  }
  dqf1 <- dqf1[order(scram),]  #map back to original indicies
  dqf2 <- dqf2[order(scram),]
  dqf3 <- dqf3[order(scram),]
  
  return(list(angle=angle, dqf1=dqf1, dqf2=dqf2, dqf3=dqf3))
}