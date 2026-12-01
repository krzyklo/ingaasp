# ingaasp2rcpp is installed outside the app, not at start-up:
# remotes::install_github("krzyklo/ingaasp")
# shinyapps.io installs it from GitHub as recorded by rsconnect at deploy.
library(ingaasp2rcpp)
#library(tibble)
data("fig1b")
data("fig1a")
data("fig2b")

# Table row: x(Ga), y(As), z(Al), PL [nm], strain [ppm]
# z > 0 is In(1-x-z)Ga(x)Al(z)As with y = 1, z = 0 is InGaAsP
PQ_row<-function(x,y) c(x,y,0,Eg2PL_f1(modPQ_Eg_XY(x,y)),modPQ_eps_xy_f1(x,y)*1e6)
AQ_row<-function(x,z) c(x,1,z,Eg2PL_f1(modAQ_Eg_XZ(x,z)),modAQ_eps_xz_f1(x,z)*1e6)

# Lattice matched to InP, from the package's lattice constants:
# InGaAsP  y = A x / (1 + B x), AlInGaAs z = z0 - k x, both for x = 0..x_LM
LM_y<-function(x) modPQ_Y_EgStrain(x,0)
LM_A<-1/(1/LM_y(0.5)-1/LM_y(1))
LM_B<-LM_A/LM_y(1)-1
LM_x<-uniroot(function(x) LM_y(x)-1,c(0,1),tol=1e-12)$root
LM_z0<-AQ_Z_XStrain(0,0)
LM_k<-LM_z0-AQ_Z_XStrain(1,0)
LM_text_PQ<-sprintf("InGaAsP LM: y = %.4f x / (1 + %.4f x), x = 0..%.3f",LM_A,LM_B,LM_x)
LM_text_AQ<-sprintf("AlInGaAs LM: z = %.4f - %.4f x, x = 0..%.3f",LM_z0,LM_k,LM_z0/LM_k)

indf<-data.frame(x=c(0),y=c(0),z=c(0),PL=c(Eg2PL_f1(modPQ_Eg_XY(0,0))),strain=c(modPQ_eps_xy_f1(0,0)*1e6))

function(input, output, session) {


  values<-reactiveValues()
  values$df<-indf

  observe({
    if(input$AddButton>0) {
      isolate({
        x<-input$Ga_x
        y<-input$As_y
        z<-input$Al_z
        if(is.na(z)) z<-0
        if(anyNA(c(x,y)) || x<0 || y<0 || y>1 || z<0 || x+z>1) {
          showNotification("Need x, y, z >= 0, y <= 1 and x + z <= 1.",type="error")
        } else if(z>0) {
          values$df<-rbind(values$df,AQ_row(x,z))
        } else {
          values$df<-rbind(values$df,PQ_row(x,y))
        }
      })
    }
  })

  observeEvent(input$AddPLButton, {
    xy<-modPQ_XY_PLStrain(input$PL_in,input$Strain_in/1e6)
    if(anyNA(xy)) {
      showNotification("No InGaAsP composition on InP has this PL and strain.",type="error")
    } else {
      values$df<-rbind(values$df,PQ_row(xy[[1,"X"]],xy[[1,"Y"]]))
    }
  })

  observeEvent(input$AddPLAQButton, {
    xz<-modAQ_XZ_PLStrain(input$PL_in,input$Strain_in/1e6)
    if(anyNA(xz)) {
      showNotification("No AlInGaAs composition on InP has this PL and strain.",type="error")
    } else {
      values$df<-rbind(values$df,AQ_row(xz[[1,"X"]],xz[[1,"Z"]]))
    }
  })

  observe({
    if(input$CutLast>0) {
      isolate({
        if(nrow(values$df)>1) {
          values$df<-values$df[ {-nrow(values$df)},]
        }
      })
    }
  })

  output$table <- renderTable({
    #unlist(values$df)
    values$df
  },digits=4
  )

  output$plot <- renderPlot({
    input$AddButton

    par(mar=c(3,3,1.5,0))
    plot(fig1b$x,fig1b$y10,t="p",xlim=c(-0.02,0.02),ylim=c(0.4,1.4),main="InGaAsP, (x,y) -> (Eg,Strain)") #x=0..1, y=1
    grid()
    lines(ingaasp2rcpp::modPQ_EgStrain(seq(0,1,0.05),1)) #x=0..1, y=1
    points(fig1b$x,fig1b$x01,col="blue") #x=0.1, y=0..1
    lines(ingaasp2rcpp::modPQ_EgStrain(0.1,seq(0,1,0.05)),col="blue") #x=0.1, y=0..1
    points(fig1b$x,fig1b$x0,col="magenta")
    lines(ingaasp2rcpp::modPQ_EgStrain(0,seq(0,1,0.05)),col="magenta") #x=0, y=0..1
    points(fig1b$x,fig1b$y0,col="brown")
    lines(ingaasp2rcpp::modPQ_EgStrain(seq(0,1,0.05),0),col="brown") #x=0..1, y=0
    points(fig1b$x,fig1b$y07,col="green")
    lines(ingaasp2rcpp::modPQ_EgStrain(seq(0,1,0.05),0.7),col="green") #x=0..1, y=0.7
    points(fig1b$x,fig1b$y09,col="orange")
    lines(ingaasp2rcpp::modPQ_EgStrain(seq(0,1,0.05),0.9),col="orange") #x=0..1, y=0.9
    legend("topleft",col=c("black","blue","magenta","brown","green","orange"),
           lty=1,
           legend=c("x=0..1 y=1","x=0.1  y=0..1","x=0     y=0..1","x=0..1 y=0","x=0..1 y=0.7","x=0..1 y=0.9"),
           lwd=1.5,cex=1.1,bty="n")
    pq<-values$df[values$df$z==0,]
    points(modPQ_eps_xy_f1(pq$x,pq$y),modPQ_Eg_XY(pq$x,pq$y),lwd=4,pch=8,col="red")
    title(xlab="Strain [absolute units]",ylab="Eg [eV]", line=2, cex.lab=1.1, family="Calibri Light")
  })

  # Fig. 2(b) of the paper. Its labels name the solid lines y; they are constant Ga.
  output$plot2 <- renderPlot({
    par(mar=c(3,3,1.5,0))
    plot(NA,xlim=c(-0.02,0.02),ylim=c(0.5,2),xlab="",ylab="",
         main="AlInGaAs, (x,z) -> (Eg,Strain)")
    grid()
    for(ga in seq(0,0.7,0.1)) lines(modAQ_EgStrain(ga,seq(0,1-ga,0.01)),col="blue")
    for(al in seq(0,0.7,0.1)) lines(modAQ_EgStrain(seq(0,1-al,0.01),al),col="darkgreen",lty=2)
    points(fig2b$strain,fig2b$Eg,pch=16,cex=0.4,col="grey30")
    legend("topleft",col=c("blue","darkgreen","grey40"),lty=c(1,2,NA),pch=c(NA,NA,16),
           legend=c("x(Ga)=0..0.7, z=0..1","z(Al)=0..0.7, x=0..1","Fig. 2(b) digitized"),
           lwd=1.5,cex=1.1,bty="n")
    aq<-values$df[values$df$z>0,]
    points(modAQ_eps_xz_f1(aq$x,aq$z),modAQ_Eg_XZ(aq$x,aq$z),lwd=4,pch=8,col="magenta")
    title(xlab="Strain [absolute units]",ylab="Eg [eV]", line=2, cex.lab=1.1)
  })


  output$plot1 <- renderPlot({
    input$AddButton

    par(mar=c(3,3,1.5,0))
    plot(fig1a$x,fig1a$Eg01,t="p",xlim=c(0,1),ylim=c(0,1.3),main="InGaAsP, (Eg,Strain) -> (x,y)")
    grid()
    points(fig1a$x,fig1a$Str0,col="blue") # 0% strain line, y=ax+b - linear relation between them to get 0
    lines(modPQ_XY_EgStrain(seq(0.72,1.35,0.05),0),col="blue",lwd=2)
    lines(modPQ_XY_EgStrain(seq(0.72,1.35,0.05),0.005),col="orange",lwd=1.5) #0.5% strain line
    lines(modPQ_XY_EgStrain(seq(0.705,1.2,0.05),-0.005),col="red",lwd=1.5) #-0.5% strain line

    points(fig1a$x,fig1a$Str0,col="blue") # 0 strain line, y=ax+b - linear relation between them to get 0 strain
    points(fig1a$x,fig1a$Eg4,col="brown") #
    points(fig1a$x,fig1a$Eg02,col="yellow") #
    lines(modPQ_XY_EgStrain(1.3,seq(0,0.055,0.001)),col="green",lwd=1.5) #constant Eg=1.3eV, nonlinear function
    lines(modPQ_XY_EgStrain(1,seq(-0.01,0.035,0.001)),col="green",lwd=1.5) #constant Eg=1eV, nonlinear relation in X, Y coordinates
    lines(modPQ_XY_EgStrain(1.2,seq(-0.003,0.045,0.001)),col="green",lwd=1.5) #constant Eg=1.2eV,
    legend("topleft",col=c("black","yellow","brown","blue","orange","red","green"),
           lty=1,
           legend=c("Eg=1.3eV","Eg=1.2eV","Eg=1.0eV","0% strain","0.5% strain","-0.5% strain", "Eg fitting"),
           lwd=2,cex=1.1,bty="n")
    title(xlab="X (Ga molar fraction)", ylab="yAl (AlInGaAs) or yAs (InGaAsP) molar fraction", line=2, cex.lab=1.1)

    xs<-seq(0,LM_x,length.out=100)
    lines(xs,LM_A*xs/(1+LM_B*xs),col="navy",lwd=3)
    xa<-seq(0,LM_z0/LM_k,length.out=100)
    lines(xa,LM_z0-LM_k*xa,col="magenta",lwd=3)

    pq<-values$df[values$df$z==0,]
    points(pq$x,pq$y,lwd=4,pch=8,col="red")
    aq<-values$df[values$df$z>0,]
    points(aq$x,aq$z,lwd=4,pch=8,col="magenta")
    legend("topright",col=c("navy","magenta","red","magenta"),pch=c(NA,NA,8,8),lwd=c(3,3,4,4),lty=c(1,1,NA,NA),
           legend=c(LM_text_PQ,LM_text_AQ,"InGaAsP point, y = As","AlInGaAs point, y = Al"),
           cex=0.9,bty="o",box.col="grey80",bg="white")
  })


  #output$indf <- renderTable(indf)

  output$constants <- renderPrint({
    cnst
  })

  session$onSessionEnded(stopApp)
}

