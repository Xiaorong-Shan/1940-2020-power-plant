# Reproduce the three training contrasts without carrying forward population weights.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
args=commandArgs(trailingOnly=TRUE)
setwd(args[1])
wx=c("temp","rhum","vwnd","uwnd","wspd")
label_3=c("Lucas","MM","GAM")
rt=function(x) fread(x,na.strings=c("","NA"))
d5=rt("census_fit_2005.csv");d6=rt("census_fit_2006.csv")
both=rbind(d5,d6);g=rt("paired.csv")
g[,hyads:=H*1e9];g[,pw:=weight]
fit=lm(log(cmaq.ddm)~poly(hyads,2)+hyads:(temp+rhum+vwnd+uwnd+wspd),data=d5)
compare=function(a,b)length(a)==length(b)&&all(is.finite(a))&&all(is.finite(b))&&max(abs(a-b)/(1+abs(b)))<1e-9
lp=function(f,d,H){z=as.data.frame(d);z$hyads=H*1e9;as.numeric(predict(f,newdata=z))}
# Orthogonal polynomial coefficients are NOT coefficients on raw H. Evaluate at H=0,1,2 to recover monomial form.
quadratic=function(f,d){
 h=d$hyads/1e9
 m0=lp(f,d,0);m1=lp(f,d,1);m2=lp(f,d,2)
 c2=(m2-2*m1+m0)/2;c1=m1-m0-c2
 stopifnot(diff(range(m0))<1e-9,diff(range(c2))<1e-9,all(c2<0),
        compare(m0+c1*h+c2*h^2,lp(f,d,h)))
 vertex=-c1/(2*c2)
 slope=c1+2*c2*h
 pred=function(t)exp(m0+c1*t+c2*t^2)
 data.table(alpha=m0,b=c1,c=c2,H=h,vertex=vertex,slope=slope,
   post=slope<0,lo=d$hyads<min(f$model$hyads),hi=d$hyads>max(f$model$hyads),
   raw=pred(h),base=pred(0),net=pred(h)-pred(0),
   plateau=pred(pmin(h,pmax(0,vertex)))-pred(0),upper=pred(pmin(h,max(f$model$hyads)/1e9))-pred(0))
}
# All fits use log(cmaq.ddm) and the same five weather features. H = HyADS/1e9.
# Smooth candidate: log(Y)=intercept+exp(X gamma)*H/(K+H), K>0.
# Fitted only on the supplied calibration fold. Derivative is positive for any finite X.
fit_sat=function(train,fixed=NULL){
 y=log(train$cmaq.ddm);h=train$hyads/1e9
 zz=scale(as.matrix(train[,..wx]));cen=attr(zz,"scaled:center");sc=attr(zz,"scaled:scale")
 z=cbind(1,zz);n=nrow(z);a0=if(is.null(fixed))-.9 else fixed
 fn=function(par,grad=FALSE){
   alpha=par[1];g=par[2:7];K=exp(par[8]);r=h/(K+h);v=exp(drop(z%*%g))*r
   resid=alpha+v-y
   if(!grad)return(mean(resid^2))
   as.numeric(2*c(sum(resid),crossprod(z,resid*v),-sum(resid*v*(1-r)))/n)
 }
 # Box bounds only prevent unstable trial steps. Check that the fit is interior.
 lower=c(if(is.null(fixed))-5 else a0, -5,rep(-2,5),log(.005))
 upper=c(if(is.null(fixed))2 else a0,5,rep(2,5),log(100))
 fits=lapply(c(.5,3,12),function(k)optim(c(a0,log(2+0.6*k),rep(0,5),log(k)),fn,function(p)fn(p,TRUE),
     method="L-BFGS-B",lower=lower,upper=upper,control=list(maxit=800,factr=50,pgtol=1e-8)))
 m=fits[[which.min(vapply(fits,function(x)x$value,numeric(1)))]]
 active=if(is.null(fixed))1:8 else 2:8
 stopifnot(m$convergence==0,all(m$par[active]>lower[active]+1e-6),all(m$par[active]<upper[active]-1e-6))
 list(par=m$par,center=cen,scale=sc,loss=m$value,start_loss=vapply(fits,function(x)x$value,numeric(1)))
}
sat_pred=function(m,z){
 a=m$par[1];h=z$hyads/1e9;k=exp(m$par[8]);U=cbind(1,scale(as.matrix(z[,..wx]),center=m$center,scale=m$scale))
 u=exp(drop(U%*%m$par[2:7]));g=u*h/(k+h)
 list(total=exp(a+g),base=exp(a),slope=u*k/(k+h)^2)
}
suppressPackageStartupMessages(library(scam))
# Define the mean of log(CMAQ)-alpha with a Gaussian log link. Negative
# observed residuals are retained, since only the conditional mean is constrained.
# Z contains the same standardized weather variables as the MM model.
# log(E[log(C)-alpha | H,Z]) = intercept + mpi(log(H)) + beta' Z.
# Changes of H at fixed Z are nondecreasing. Training and prediction use H>0.
# At H=0 the fitted log concentration is alpha. We check the left slope.
gdata=function(d,cent,scale0){
 z=as.data.frame(scale(as.matrix(d[,..wx]),center=cent,scale=scale0))
 stopifnot(all(d$hyads>0))
 z$lh=log(d$hyads/1e9)
 z
}
ginc=function(g,d){
 ans=numeric(nrow(d));keep=which(d$hyads>0)
 stopifnot(all(d$hyads>=0))
 if(length(keep))ans[keep]=as.numeric(predict(g$model,newdata=gdata(d[keep],g$center,g$scale),type="response"))
 ans
}
gnet=function(g,d)exp(g$alpha)*expm1(ginc(g,d))
# For each training fold, compare a grid of basis sizes and smoothing parameters
# using GCV on that fold alone. Predictors/response of the test set are excluded.
fit_gam=function(d,m,tag){
 D=gdata(d,m$center,m$scale);alpha=m$par[1]
 D$Y=log(d$cmaq.ddm)-alpha
 trials=as.data.table(expand.grid(k=c(12L,18L,24L),penalty=c(.005,.05,.5,5)))
 candidate=NULL;bestscore=Inf;sel=0L;info=list()
 for(i in seq_len(nrow(trials))){
  k=trials$k[i];lam=trials$penalty[i]
  ff=as.formula(sprintf("Y ~ s(lh,bs='mpi',k=%d) + temp + rhum + vwnd + uwnd + wspd",k),env=.GlobalEnv)
  mod=try(scam::scam(ff,data=D,family=gaussian(link='log'),sp=lam,
          control=list(maxit=700,devtol.fit=1e-6,steptol.fit=1e-6)),silent=TRUE)
  edf=gcv=NA_real_;ok=FALSE;it=NA_integer_;msg=""
  if(!inherits(mod,"try-error")){
   edf=sum(mod$edf);it=mod$iter
   gcv=mean((D$Y-as.numeric(mod$fitted.values))^2)/(1-edf/nrow(d))^2
   ok=isTRUE(mod$conv)&&is.finite(gcv)&&abs(sum((D$Y-mod$fitted.values)^2)-mod$deviance)<1e-6
   if(!ok) msg="convergence or residual check failed"
  }else msg=substr(as.character(mod),1,180)
  info[[i]]=data.table(run=tag,n=nrow(d),k=k,lambda=lam,converged=ok,iterations=it,
                       edf=edf,GCV=gcv,comment=msg)
  if(ok&&gcv<bestscore){
   candidate=list(model=mod,center=m$center,scale=m$scale,alpha=alpha,log_range=range(D$lh))
   bestscore=gcv;sel=i
  }
 }
 stopifnot(!is.null(candidate),isTRUE(candidate$model$conv))
 tab=rbindlist(info);tab[,chosen:=seq_len(.N)==sel]
 limits=candidate$log_range
 xx=D[rep(1,6),];xx$lh=c(limits[1]+c(-.01,0,.01),limits[2]+c(-.01,0,.01))
 slope=diff(as.numeric(predict(candidate$model,newdata=xx,type="link")))/.01
 stopifnot(slope[1]>0,slope[5]> -1e-9)
 tab[chosen==TRUE,":="(left_slope=slope[1],right_slope=slope[5])]
 candidate$grid=tab
 message(tag,": k=",tab$k[sel],", sp=",tab$lambda[sel],", train GCV=",signif(bestscore,5))
 candidate
}
fit3=function(d,tag){
 qf=lm(log(cmaq.ddm)~poly(hyads,2)+hyads:(temp+rhum+vwnd+uwnd+wspd),data=d)
 if(tag=="2005"){
  stopifnot(compare(coef(qf),coef(fit)),compare(lp(qf,d6,d6$hyads/1e9),lp(fit,d6,d6$hyads/1e9)))
  qf=fit
 }
 a=lp(qf,d[1],0)[1]
 mm=fit_sat(d,a)
 gam=fit_gam(d,mm,tag)
 list(quad=qf,alpha=a,mm=mm,gam=gam,maxH=max(d$hyads)/1e9,p95=quantile(d$hyads,.95,names=FALSE),tag=tag)
}
predict3=function(z,d){
 q=quadratic(z$quad,d)
 tmp=sat_pred(z$mm,d)
 b=exp(z$alpha)
 g=gnet(z$gam,d)
 res=data.table(cell=d$cell,x=d$x,y=d$y,year=d$year,H=q$H,post=q$post,high=d$hyads>=z$p95,
       over=q$hi,baseline=b,Lucas=q$net,MM=tmp$total-b,GAM=g)
 if("pw"%in%names(d))res[,weight:=d$pw]
 if("cmaq.ddm"%in%names(d))res[,ref:=d$cmaq.ddm]
 stopifnot(compare(q$base,rep(b,nrow(d))),all(is.finite(as.matrix(res[,..label_3]))),
      all(res$MM>=0),all(res$GAM>=0))
 res
}
tags=c('2005','2006','pooled')
tune=rt('chosen.csv')
old=rt('archive.csv')
run=function(tag){
  train=switch(tag,'2005'=d5,'2006'=d6,'pooled'=both)
  mod=fit3(train,tag)
  fitrow=mod$gam$grid[chosen==TRUE]
  stopifnot(fitrow$k==tune[run==tag,k],fitrow$lambda==tune[run==tag,lambda])
  calc=predict3(mod,g)
  if(tag=='2005')for(nm in label_3) stopifnot(max(abs(calc[[nm]]-g[[nm]]))<1e-5)
  for(nm in label_3){
   aa=calc[,.(prefit=sum(get(nm)*weight)),by=year]
   bb=merge(aa,old[trained==tag & model==nm],by='year')
   message(tag," ",nm," delta from archive ",max(abs(bb$pwe-bb$prefit)))
   stopifnot(nrow(bb)==2,max(abs(bb$pwe-bb$prefit))<1e-5)
  }
  fwrite(calc[,.(year,cell,Lucas,MM,GAM,trained=tag)],paste0("calibrated_",tag,".csv"))
  TRUE
}
ok=parallel::mclapply(tags,run,mc.cores=3L)
stopifnot(all(vapply(ok,isTRUE,logical(1))))
