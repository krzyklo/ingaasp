#' AlInGaAs Strain vs Bandgap Eg
#'
#' Relation between AlInGaAs bandgap and strain digitized from Fig. 2(b).
#' The figure is a scan, curves were traced from the bitmap, see data-raw/.
#'
#' Solid lines are constant Ga, curve "constant Ga" with its Ga value. The
#' figure labels them y, swapped against the paper's text; only the constant
#' Ga reading fits eq. (4). Dashed lines are constant Al, curve "constant Al",
#' traced in pieces without their Al value.
#'
#' @docType data
#'
#' @format \code{"data.frame"} with columns curve, line, Ga, strain (absolute
#' units, + tensile) and Eg (eV)
#'
#' @keywords datasets
#'
#' @references "Theory and experiment of InGaAsP and AlInGaAs long-wavelength strained quantum-well lasers" J.Minch, S.H. Park, T. Keating and S.L. Chuang: IEEE JQE vol. 35 no. 5, 1999
#' (\href{http://ieeexplore.ieee.org/document/760325/}{IEEE})
#'
#' @source J.Minch, S.H. Park, T. Keating and S.L. Chuang: IEEE JQE vol. 35 no. 5, 1999
#'
#' @examples
#' data("fig2b")
#' head(fig2b)
"fig2b"
