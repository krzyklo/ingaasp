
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


