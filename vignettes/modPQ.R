

PQ_EVLH<-function(dblX, dblY) {

  dblDO = DO_GaInAsP(dblX, dblY)
  dblE_PARA = PQ_E_PARA(dblX, dblY)
  dblE_PERP = PQ_E_PERP(dblX, dblY)
  dblESH = 2 * PQ_B(dblX, dblY) * (dblE_PERP - dblE_PARA)

  PQ_EVLH = EVAV_GaInAsP(dblX, dblY) + dblDO / 3 + PQ_AV(dblX, dblY) * (2 * dblE_PARA + dblE_PERP) - dblDO / 2 + dblESH / 4 + Sqr(dblDO * dblDO + dblDO * dblESH + 9 * dblESH * dblESH / 4) / 2
}

PQ_EVHH<-function(dblX , dblY ) {
  dblE_PARA = PQ_E_PARA(dblX, dblY)
  dblE_PERP = PQ_E_PERP(dblX, dblY)

  PQ_EVHH = EVAV_GaInAsP(dblX, dblY) + DO_GaInAsP(dblX, dblY) / 3 + PQ_AV(dblX, dblY) * (2 * dblE_PARA + dblE_PERP) - PQ_B(dblX, dblY) * (dblE_PERP - dblE_PARA)
}

PQ_EC<-function(dblX , dblY ) {
  PQ_EC = EVAV_GaInAsP(dblX, dblY) + DO_GaInAsP(dblX, dblY) / 3 + EG_GaInAsP(dblX, dblY) + PQ_AC(dblX, dblY) * (2 * PQ_E_PARA(dblX, dblY) + PQ_E_PERP(dblX, dblY))
}

PQ_Mismatch<-function(dblX , dblY ) {
  PQ_Mismatch = (PQ_LatticeConst(dblX, dblY) - dblA_InP) / dblA_InP
}

PQ_Bandgap<-function(dblX , dblY ) {

  if (dblX == 0 & dblY == 0) {
    PQ_Bandgap = dblEG_InP
  }
  else{
    If (dblX == 1) {
      dblX = 1 - 0.000001
    }
    else if (dblX == 0){
      dblX = 0.000001
    }
  }


  if (dblY == 1) {
    dblY = 1 - 0.000001
  }
  else if (dblY = 0) {
    dblY = 0.000001
  }

  dblDO = DO_GaInAsP(dblX, dblY)
  dblE_PARA = PQ_E_PARA(dblX, dblY)
  dblE_PERP = PQ_E_PERP(dblX, dblY)
  dblDEsh = PQ_B(dblX, dblY) * (dblE_PERP - dblE_PARA)
  dblDElhsh = -dblDO / 2 + dblDEsh / 2 + Sqr(dblDO * dblDO + 2 * dblDO * dblDEsh + 9 * dblDEsh * dblDEsh) / 2

  dblCompBG = EG_GaInAsP(dblX, dblY) + (2 * dblE_PARA + dblE_PERP) * (PQ_AC(dblX, dblY) - PQ_AV(dblX, dblY)) + dblDEsh
  dblTensBG = EG_GaInAsP(dblX, dblY) + (2 * dblE_PARA + dblE_PERP) * (PQ_AC(dblX, dblY) - PQ_AV(dblX, dblY)) - dblDElhsh

  if (dblCompBG < dblTensBG){
    PQ_Bandgap = dblCompBG
  }
  else {
    PQ_Bandgap = dblTensBG
  }

}

PQ_X_YStrain<-function(dblY , dblM ) {
PQ_X_YStrain = (dblM * dblA_InP + dblA_InP - PQ_LERP(dblY, dblA_InP, dblA_InAs, 0)) / (PQ_LERP(dblY, dblA_GaP, dblA_GaAs, 0) - PQ_LERP(dblY, dblA_InP, dblA_InAs, 0))
}

PQ_Y_XStrain(dblX, dblM ) {
PQ_Y_XStrain = (dblM * dblA_InP + dblA_InP - PQ_LERP(dblX, dblA_InP, dblA_GaP, 0)) / (PQ_LERP(dblX, dblA_InAs, dblA_GaAs, 0) - PQ_LERP(dblX, dblA_InP, dblA_GaP, 0))
}

PQ_X_YEg<-function(dblY , dblEg ) {

dblXMin = 0
dblXMax = 1
dblX = (dblXMax + dblXMin) / 2
nIter = 0
dblEE = PQ_Bandgap(dblX, dblY)

Do
If dblEE < dblEg Then
dblXMin = dblX
Else
dblXMax = dblX
End If

dblX = (dblXMax + dblXMin) / 2
dblEE = PQ_Bandgap(dblX, dblY)

nIter = nIter + 1
Loop While dblEE <> dblEg And (nIter < 20)

PQ_X_YEg = dblX
}

PQ_Y_XEg(dblX , dblEg )
Dim dblY , _
dblYMin , _
dblYMax , _
nIter As Integer, _
dblEE

dblYMin = 0: dblYMax = 1
dblY = (dblYMax + dblYMin) / 2
nIter = 0
dblEE = PQ_Bandgap(dblX, dblY)

Do
If dblEE < dblEg Then
dblYMax = dblY
Else
dblYMin = dblY
End If

dblY = (dblYMax + dblYMin) / 2
dblEE = PQ_Bandgap(dblX, dblY)

nIter = nIter + 1
Loop While dblEE <> dblEg And (nIter < 20)

PQ_Y_XEg = dblY
}

PQ_X_EgStrain(dblEg , dblM )    'Bandgap in eV, mismatch in absolute
                                                                                                                                                                                      Dim dblX , _
                                                                                                                                                                                      dblXMin , _
                                                                                                                                                                                      dblXMax , _
                                                                                                                                                                                      nIter As Integer, _
                                                                                                                                                                                      dblEE

                                                                                                                                                                                      dblXMin = 0: dblXMax = 1
                                                                                                                                                                                      dblX = (dblXMax + dblXMin) / 2
                                                                                                                                                                                      nIter = 0
                                                                                                                                                                                      dblEE = PQ_Bandgap(dblX, PQ_Y_XStrain(dblX, dblM))

                                                                                                                                                                                      Do
                                                                                                                                                                                      If dblEE < dblEg Then
                                                                                                                                                                                      dblXMax = dblX
                                                                                                                                                                                      Else
                                                                                                                                                                                      dblXMin = dblX
                                                                                                                                                                                      End If

                                                                                                                                                                                      dblX = (dblXMax + dblXMin) / 2
                                                                                                                                                                                      dblEE = PQ_Bandgap(dblX, PQ_Y_XStrain(dblX, dblM))

                                                                                                                                                                                      nIter = nIter + 1
                                                                                                                                                                                      Loop While dblEE <> dblEg And (nIter < 20)

                                                                                                                                                                                      PQ_X_EgStrain = dblX
                                                                                                                                                                                      }

                                                                                                                                                                                      PQ_Y_EgStrain(dblEg , dblM )    'Bandgap in eV, mismatch in absolute
PQ_Y_EgStrain = PQ_Y_XStrain(PQ_X_EgStrain(dblEg, dblM), dblM)
}



