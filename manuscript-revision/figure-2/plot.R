# Vector output and high-resolution raster. All layout dimensions are in points.
stopifnot(capabilities("cairo"))
W <- 600
ink <- "#122C3F"; muted <- "#415B6B"; grid <- "#DCE5EA"; border <- "#8298A3"
pal <- c(epa="#162733",old="#3267AB",ap="#BF5418",new="#00786C")
lin <- c(epa="solid", old="63", ap="13", new="solid")
sym <- c(epa=21, old=24, ap=22, new=23)
canvas <- function(h){
  par(mar=rep(0,4),bg="white",xaxs="i",yaxs="i",xpd=NA,family="Liberation Sans",
      fg=ink,col=ink,lend="round",ljoin="round")
  plot.new();plot.window(c(0,W),c(h,0))
}
txt <- function(x,y,label,size=10,col=ink,bold=FALSE,align=0,rot=0){
  text(x,y,label,cex=size/10,col=col,font=if(bold)2 else 1,adj=c(align,.5),srt=rot)
}
rule <- function(x1,y1,x2,y2,col=grid,lwd=.85)segments(x1,y1,x2,y2,col=col,lwd=lwd)
mark <- function(x,y,k,big=FALSE,open=FALSE) {
  points(x,y,pch=sym[k],lwd=if(open)1.45 else if(k=="epa")1.28 else .8,
         bg=if(open||k=="epa")"white" else pal[k],col=if(open||k=="epa")pal[k] else "white",
         cex=(if(big)1.08 else 0.92)*c(epa=1.07,old=1.03,ap=.93,new=1.12)[k])
}
stroke <- function(x,y,k)lines(x,y,lty=lin[k],col=pal[k],lwd=if(k=="new")2.45 else 2)
leg <- function(x,y,k,label){
  stroke(c(x,x+27),c(y,y),k);mark(x+13.5,y,k,TRUE)
  txt(x+34,y,label,10)
}
section <- function(y,letter,label,info=""){
  txt(15,y,letter,13,ink,TRUE);txt(40,y,label,13,ink,TRUE)
  if(nzchar(info))txt(585,y,info,9.5,muted,FALSE,1)
}
strip <- function(l,r,t,name){
  rect(l,t-20,r,t-1,col="#EDF2F5",border=NA)
  txt((l+r)/2,t-10.5,name,11,ink,TRUE,.5)
}
# Inputs are US short tons. Gas SO2 uses a different divisor, labeled explicitly.
chart <- function(l,r,t,b,ticks,series,showyears=TRUE,large=FALSE,methods=NULL,divisor=1e6) {
  X <- seq(l+10,r-10,length.out=6)
  Y <- function(v)b-4-(b-t-10)*v/max(ticks)
  for(v in ticks){
    rule(l,Y(v),r,Y(v),if(v==0)border else grid,if(v==0).90 else .75)
    txt(l-6,Y(v),format(v,trim=TRUE,scientific=FALSE),9,muted,FALSE,1)
  }
  rule(l,t+1,l,Y(0),border,.9)
  rule(X,Y(0),X,Y(0)+2.8,border,.9)
  if(showyears)txt(X,b+7.7,years,if(large)9.2 else 8.55,muted,FALSE,.5)
  for(k in names(series)){
    y <- series[[k]]/divisor
    stopifnot(all(y>=0),max(y)<=max(ticks))
    n <- seq_along(y)
    stroke(X[n],Y(y),k)
  }
  # Plot the two 1990 NOx alternatives independently without averaging or joining them.
  for(k in names(series)){
    y <- series[[k]]/divisor; mark(X[seq_along(y)],Y(y),k,large)
  }
  if(!is.null(methods)){
    yy <- Y(methods/divisor)
    # One alternative for each 1990 coal calculation. Both start at the common 1980 value.
    stopifnot(length(series$new)==5)
    y80 <- Y(series$new[5]/divisor)
    segments(X[5],y80,X[6],yy[1],col=pal["new"],lwd=2)
    segments(X[5],y80,X[6],yy[2],col=pal["new"],lwd=1.75,lty="33")
    mark(X[5],y80,"new",large)
    mark(X[6],yy[1],"new",FALSE)
    mark(X[6],yy[2],"new",FALSE,TRUE)
  }
}
render <- function(stem,height,draw){
  cairo_pdf(file.path("output",paste0(stem,".pdf")),width=W/72,height=height/72,pointsize=10,
            family="Liberation Sans",bg="white")
  draw();invisible(dev.off())
  png(file.path("output",paste0(stem,".png")),width=W/72,height=height/72,units="in",res=360,
      type="cairo",pointsize=10,bg="white")
  draw();invisible(dev.off())
}
national_panel <- function(tab,util=FALSE,prior=FALSE){
  n <- tab$a
  if(prior){
    leg(30,17,"epa","EPA inventory");leg(143,17,"old","Prior model (CF = 0.95)")
    leg(303,17,"ap","AP-42 benchmark");leg(446,17,"new","Reconstruction")
  } else {
    leg(63,17,"epa","EPA inventory");leg(222,17,"new","Reconstruction");leg(379,17,"ap","AP-42 scenario (fixed sulfur)")
  }
  rule(15,34,585,34,border)
  section(51,"(a)","U.S. power plant emissions",if(util)"Utility scope in 1990" else "Coal, natural gas and fuel oil")
  strip(53,298,86,"NOₓ");strip(340,585,86,"SO₂")
  txt(13,158,"Million short tons per year",10,ink,FALSE,.5,90)
  no <- list(epa=n$EPA_NOx,ap=n$AP42_NOx);so <- list(epa=n$EPA_SO2,ap=n$AP42_SO2)
  if(prior){no$old <- n$CF095_NOx;so$old <- n$CF095_SO2}
  no$new <- n$NOx_coal1992[1:5];so$new <- n$SO2
  chart(53,298,86,235,if(prior)seq(0,10,2) else seq(0,9,1.5),no,large=TRUE,
        methods=c(n$NOx_coal1992[6],n$NOx_coal2003[6]))
  chart(340,585,86,235,seq(0,35,5),so,large=TRUE)
}
notes <- function(y,util){
  rule(15,y,585,y,border)
  txt(15,y+13,"Gas and oil use continental totals through 1960 and plant reports from 1970. Early coal coverage is incomplete.",9.3,muted)
  txt(15,y+27,if(util)"The reconstruction excludes nonutilities in 1990. The EPA and AP-42 benchmarks are unchanged across versions." else
        "The 1990 reconstruction adds nonutility plants, including fuel for useful heat at cogeneration facilities.",9.3,muted)
  txt(15,y+42,"1990 coal NOₓ method",9.6,muted,TRUE)
  mark(137,y+42,"new");txt(146,y+42,"1992 yearbook",9.5,muted)
  mark(233,y+42,"new",open=TRUE);txt(242,y+42,"2003 yearbook",9.5,muted)
}
full_figure <- function(tab,util=FALSE,prior=FALSE){
  canvas(690)
  national_panel(tab,util,prior)
  section(274,"(b)","Emissions by fuel",if(prior)"Million short tons per year" else "Million short tons per year, except natural gas SO₂")
  cols <- c(53,240,427)
  for(j in 1:3)strip(cols[j],cols[j]+158,310,c("Coal","Natural gas","Fuel oil")[j])
  txt(13,370,"NOₓ",11.5,ink,TRUE,.5,90)
  txt(13,528,"SO₂",11.5,ink,TRUE,.5,90)
  if(!prior)txt(319,467,"Thousand short tons per year",9,muted,TRUE,.5)
  for(j in 1:3){
    z <- tab$b[tab$b$fuel==fuels[j],]
    no <- list(ap=z$AP42_NOx);so <- list(ap=z$AP42_SO2)
    if(prior){no$old <- z$CF095_NOx;so$old <- z$CF095_SO2}
    no$new <- z$NOx_coal1992; so$new <- z$SO2
    ends <- NULL
    if(j==1){
      no$new <- no$new[1:5]
      ends <- c(z$NOx_coal1992[6],z$NOx_coal2003[6])
    }
    nt <- list(if(prior)seq(0,8,2) else 0:7,if(prior)seq(0,2,.5) else seq(0,.6,.1),
               if(prior)seq(0,.8,.2) else seq(0,.5,.1))
    st <- list(seq(0,35,5),if(prior)seq(0,2,.5) else seq(0,40,10),seq(0,3,.5))
    chart(cols[j],cols[j]+158,310,435,nt[[j]],no,methods=ends)
    chart(cols[j],cols[j]+158,477,591,st[[j]],so,divisor=if(j==2&&!prior)1e3 else 1e6)
  }
  txt(300,618,"Year",10,ink,FALSE,.5)
  notes(632,util)
}
panel_a <- function(){
  canvas(319)
  national_panel(main)
  notes(260,FALSE)
}
render("Figure1_Revised",690,function() full_figure(main))
render("Figure1a_National",319,panel_a)
render("Figure1_Utility_1990",690,function() full_figure(utility,TRUE))
render("Figure1_Prior_Comparison",690,function() full_figure(main,FALSE,TRUE))
