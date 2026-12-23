# Optional audit against the saved Henneman 2005 model, separate from the refit.
args=commandArgs(trailingOnly=TRUE)
obj=new.env()
load(args[1],envir=obj)
m=obj$preds.ann.hyads06w05$model.lm.cv_single_poly
a=read.csv(file.path(args[2],"census_fit_2005.csv"))
b=read.csv(file.path(args[2],"census_fit_2006.csv"))
fit=lm(log(cmaq.ddm)~poly(hyads,2)+hyads:(temp+rhum+vwnd+uwnd+wspd),data=a)
res=list()
for(d in list(a,b)){
  z=transform(d,hyads=0)
  ref=exp(predict(m,d))-exp(predict(m,z))
  pred=exp(predict(fit,d))-exp(predict(fit,z))
  stopifnot(length(ref)==6371,max(abs(ref-pred))<1e-8)
  res[[length(res)+1]]=data.frame(year=d$year[1],cells=length(ref),max_delta=max(abs(ref-pred)))
}
print(do.call(rbind,res))
write.csv(do.call(rbind,res),args[3],row.names=FALSE)
