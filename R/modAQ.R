#'Vectorized Eg from X and Z for AlInGaAs
#'
#'Using mapply to \code{AQ_Eg_XZ}, In(1-x-z)Ga(x)Al(z)As on InP
#'@param x Ga molar fraction
#'@param z Al molar fraction
#'@export
modAQ_Eg_XZ<-function(x,z) {
  mapply( function(a, b) {ingaasp2rcpp::AQ_Eg_XZ(a,b)}, x, z)
}

#'Vectorized strain from X and Z for AlInGaAs
#'
#'Using mapply to \code{AQ_eps_xz_f1}, In(1-x-z)Ga(x)Al(z)As on InP
#'@param x Ga molar fraction
#'@param z Al molar fraction
#'@export
modAQ_eps_xz_f1<-function(x,z) {
  mapply( function(a, b) {ingaasp2rcpp::AQ_eps_xz_f1(a,b)}, x, z)
}

#'Strain and Eg for plotting AlInGaAs
#'
#'Matrix of strain and Eg, as \code{modPQ_EgStrain} for InGaAsP
#'@param x Ga molar fraction
#'@param z Al molar fraction
#'@export
modAQ_EgStrain<-function(x,z) {
  cbind(modAQ_eps_xz_f1(x,z), modAQ_Eg_XZ(x,z))
}

#'Vectorized PL, Strain -> X, Z for AlInGaAs on InP
#'
#'Reverse of \code{AQ_Eg_XZ} and \code{AQ_eps_xz_f1}, using \code{AQ_X_EgStrain}.
#'
#'@param PL PL wavelength in nm
#'@param strain Strain in absolute units, + tensile, - compressive
#'@return Matrix with columns X (Ga) and Z (Al), one row per input. Row is NA
#'when no composition with x, z >= 0 and x + z <= 1 has this PL and strain.
#'@export
#'@examples
#'modAQ_XZ_PLStrain(1300, 0)
modAQ_XZ_PLStrain<-function(PL, strain) {
  solve_one<-function(p, s) {
    if(is.na(p) || is.na(s) || p <= 0) return(c(NA_real_, NA_real_))
    x<-ingaasp2rcpp::AQ_X_EgStrain(ingaasp2rcpp::PL2Eg_f1(p), s)
    if(is.na(x)) return(c(NA_real_, NA_real_))
    z<-ingaasp2rcpp::AQ_Z_XStrain(x, s)
    c(x, min(max(z, 0), 1 - x))
  }

  matrix(mapply(solve_one, PL, strain), ncol=2, byrow=TRUE,
         dimnames=list(NULL, c("X", "Z")))
}
