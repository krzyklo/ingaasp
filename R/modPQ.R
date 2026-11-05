
#' Transform vectors of PL in nm into Eg in eV
#'
#'
#'@param PL Ga molar fraction
#'@export
modPQ_PL2Eg<-function(PL) {
  mapply( function(a) {ingaasp2rcpp::PL2Eg_f1(a)}, PL )
}

#'Data.frame for plotting Eg vs Strain for InGaAsP
#'
#'Combining output of eps_xy and PQ_Eg_XY functions
#'@param x Ga molar fraction
#'@param y As molar fraction
#'@export
modPQ_EgStrain<-function(x,y) {
  cbind(mapply( function(a, b) {ingaasp2rcpp::PQ_eps_xy_f1(a,b)}, x,y ),
        mapply( function(a, b) {ingaasp2rcpp::PQ_Eg_XY(a,b)}, x,y ))
}

#'Vectorized Eg from X and Y for InGaAsP
#'
#'Using mapply to \code{PQ_Eg_XY}
#'@param x Ga molar fraction
#'@param y As molar fraction
#'@export
modPQ_Eg_XY<-function(x,y) {
  mapply( function(a, b) {ingaasp2rcpp::PQ_Eg_XY(a,b)}, x, y)
}

#'Vectorized Eg from X and Y for InGaAsP
#'
#'Using mapply to \code{PQ_Eg_XY}
#'@param x Ga molar fraction
#'@param y As molar fraction
#'@export
modPQ_eps_xy_f1<-function(x,y) {
  mapply( function(a, b) {ingaasp2rcpp::PQ_eps_xy_f1(a,b)}, x, y)
}

#'Vectorized Eg from X and Y for InGaAsP
#'
#'Using mapply to \code{PQ_X_EgStrain}
#'@param Eg bandgap Eg in eV
#'@param Strain Strain of layer
#'@export
modPQ_X_EgStrain<-function(Eg,Strain) {
  mapply( function(a, b) {ingaasp2rcpp::PQ_X_EgStrain(a,b)}, Eg, Strain)
}

#'Data.frame for plotting X vs Y for InGaAsP
#'
#'Combining output of \code{PQ_X_EgStrain} and PQ_Y_XStrain functions0
#'@param Eg bandgap Eg in eV
#'@param Strain Strain of layer
#'@export
modPQ_XY_EgStrain<-function(Eg,Strain) {
  X=mapply( function(a, b) {ingaasp2rcpp::PQ_X_EgStrain(a,b)}, Eg,Strain )
  Y=mapply( function(a, b) {ingaasp2rcpp::PQ_Y_XStrain(a,b)}, X, Strain )
  cbind(X,Y)
}

#'Vectorized PQ_Y_EgStrain
#'
#'Vectorized function \code{PQ_Y_EgStrain}
#'@param x Ga molar fraction
#'@param Strain Strain of layer
#'@export
modPQ_Y_EgStrain<-function(x, Strain) {
  mapply( function(a, b) {ingaasp2rcpp::PQ_Y_XStrain(a,b)}, x, Strain)
}

#PQ_X_EgStrain(1239.85/1300,0)
#PQ_Y_XStrain(0.2609568,0)
#1239.85/PQ_Eg_XY(0.2609568,0.5654559)

#'Interactive flow correction calculator
#'
#'Provide PL, and Mismatch, and Ga, As flows used to obtain the PL and Mismatch,
#'then type in Target PL and Mismatch, and see suggested flows to get target
#'
#'@param PL PL wavelength of last run in nm
#'@param mismatch Mismatch of the layer in percents eg. 0.1%=1000/1e6
#'@param Ga_flow Ga source flow in sccm
#'@param As_flow As source flow in sccm
#'@export
PQfc_PLMism<-function(PL, mismatch, Ga_flow, As_flow) {
  x0=modPQ_XY_EgStrain(1239.85/PL,mismatch/1e4)[1]
  y0=modPQ_XY_EgStrain(1239.85/PL,mismatch/1e4)[2]

  target_pl=as.numeric(readline("Type in target PL: "))
  target_mismatch=as.numeric(readline("Type in target mismatch in percent units, -CS, +TS: "))
  cat(x0, y0)
  x1=modPQ_XY_EgStrain(1239.85/target_pl,target_mismatch/1e4)[1]
  y1=modPQ_XY_EgStrain(1239.85/target_pl,target_mismatch/1e4)[2]

  ga_new=Ga_flow*(1-x1)/x1*x0/(1-x0)
  as_new=As_flow*(1-y1)/y1*y0/(1-y0)

  return(c(ga_new,as_new))
}

#'Interactive flow correction calculator
#'
#'Provide PL, and Mismatch, and Ga, As flows used to obtain the PL and Mismatch,
#'then type in Target PL and Mismatch, and see suggested flows to get target
#'
#'@param PL PL wavelength of last run in nm
#'@param mismatch Mismatch of the layer in percents eg. 0.1%=1000/1e6
#'@param Ga_flow Ga source flow in sccm
#'@param As_flow As source flow in sccm
#'@param target_PL Desired PL wavelength in nm
#'@param target_mismatch Desired Mismatch in percents eg. 0.1%=1000/1e6
#'@export
PQflows_PLMism<-function(PL, mismatch, Ga_flow, As_flow,target_pl,target_mismatch) {
  x0=modPQ_XY_EgStrain(1239.85/PL,mismatch/1e2)[1]
  y0=modPQ_XY_EgStrain(1239.85/PL,mismatch/1e2)[2]

  #target_pl=as.numeric(readline("Type in target PL: "))
  #target_mismatch=as.numerPQflows_PLMismic(readline("Type in target mismatch in percent units, -CS, +TS: "))
  cat(c(x0,y0),"\n")

  x1=modPQ_XY_EgStrain(1239.85/target_pl,target_mismatch/1e2)[1]
  y1=modPQ_XY_EgStrain(1239.85/target_pl,target_mismatch/1e2)[2]

  cat(c(x1,y1),"\n Ga_new, As_new \n")
  #ga_new=Ga_flow*(1-x1)/x1*x0/(1-x0)
  ga_new=Ga_flow*x1*(1-x0)/x0/(1-x1)
  as_new=As_flow*y1*(1-y0)/y0/(1-y1)

  return(c(round(ga_new,2),round(as_new,2)))
}



#'Vectorized PL, Strain -> X, Y for InGaAsP on InP
#'
#'Reverse of \code{PQ_Eg_XY} and \code{PQ_eps_xy_f1}. Uses \code{PQ_X_EgStrain},
#'which only limits x to 0..1 and fails when there is no root, so y is checked
#'here. The x=0 and x=1 edges are checked directly, because bisection can not
#'see a root located exactly at the end of its interval.
#'
#'@param PL PL wavelength in nm
#'@param strain Strain in absolute units, + tensile, - compressive
#'@return Matrix with columns X and Y, one row per input. Row is NA when no
#'composition with x and y in 0..1 has this PL and strain.
#'@export
#'@examples
#'modPQ_XY_PLStrain(1300, 0)
modPQ_XY_PLStrain<-function(PL, strain) {
  y_tol<-1e-5 # bisection accuracy, for compositions on y=0 or y=1 edge
  Eg_tol<-1e-8
  in_range<-function(y) {y >= -y_tol && y <= 1 + y_tol}

  solve_one<-function(p, s) {
    if(is.na(p) || is.na(s) || p <= 0) return(c(NA_real_, NA_real_))
    Eg<-ingaasp2rcpp::PL2Eg_f1(p)
    x<-tryCatch(ingaasp2rcpp::PQ_X_EgStrain(Eg, s), error=function(e) NA_real_)
    if(!is.na(x)) {
      y<-ingaasp2rcpp::PQ_Y_XStrain(x, s)
      if(in_range(y)) return(c(x, min(max(y, 0), 1)))
    }
    for(x_edge in c(0, 1)) {
      y<-ingaasp2rcpp::PQ_Y_XStrain(x_edge, s)
      if(in_range(y) && abs(ingaasp2rcpp::PQ_Eg_XY(x_edge, y) - Eg) < Eg_tol) {
        return(c(x_edge, min(max(y, 0), 1)))
      }
    }
    c(NA_real_, NA_real_)
  }

  matrix(mapply(solve_one, PL, strain), ncol=2, byrow=TRUE,
         dimnames=list(NULL, c("X", "Y")))
}
