# Inputs: Form 759 consumption, Form 867 all-use fuel, with separate 423 and 767 quality/design lookups.
# Common physical units are MMcf of gas and thousands of barrels of fuel oil.
fpc <- read_data("fpc_fuel_totals")
seds <- read_data("seds_checks")
sedsval <- function(code,yr,conus=FALSE) {
  z <- seds[seds$MSN==code,]
  v <- setNames(z[[as.character(yr)]],z$State)
  unname(v["US"]-if(conus) sum(v[c("AK","HI")]) else 0)
}
# 1960 split is based on continental SEDS activity shares. Preserve the FPC total exactly.
f1960 <- sedsval("DFEIP",1960,TRUE) / (sedsval("DFEIP",1960,TRUE)+sedsval("RFEIP",1960,TRUE))
stopifnot(abs(sedsval("RFEIP",1960,TRUE)+sedsval("DFEIP",1960,TRUE)-fpc$oil_thousand_42gal_bbl[3])<=1)
early_fuel <- do.call(rbind,lapply(1:3,function(j){
  frac <- if(j==3) f1960 else 0
  d <- data.frame(year=fpc$Year[j],source="FPC",row_id=paste0("FPC",1:3),sector="utility",
       state="US48",plant=NA_integer_,name="Continental aggregate",raw=c("gas","oil","oil"),
       grade=c("NG","RFO","DFO"),pm="proxy",qty=c(fpc$gas_million_cuft[j],
                    fpc$oil_thousand_42gal_bbl[j]*c(1-frac,frac)),power_fraction=1)
  d[d$qty>0,]
}))
# Form 759 records are fuel/prime-mover observations. Do not join or deduplicate on plant ID alone.
act759 <- function(yr){
  a <- read_data(paste0("form759_",yr))
  k <- sprintf("CON%02d",1:12)
  stopifnot(!anyNA(a[k]),all(a[k]>=0),!anyDuplicated(a$row_id),all(a$PMDESC%in%c("GT","IC","ST","CC","CT")))
  grade <- ifelse(a$FUELDESC=="NG","NG",ifelse(a$FUELDESC=="OIL",
    ifelse(a$PMDESC=="ST","RFO","DFO"), ifelse(a$FUELDESC=="FO6","RFO","DFO")))
  data.frame(year=yr,source="759",row_id=as.character(a$row_id),sector="utility",state=a$state,
      plant=a$plant,name=a$name,raw=a$FUELDESC,grade=grade,pm=a$PMDESC,qty=rowSums(a[k])/1000,power_fraction=1)
}
util <- do.call(rbind,lapply(years[4:6],act759))
n <- read_data("form867_1990")
stopifnot(all(trimws(n$unit)==ifelse(n$code=="NG","Million Cubic Feet","1000 barrels")),
          !anyDuplicated(n$row_id),!anyDuplicated(n[c("plant","raw","code")]),
          !any(n$plant%in%util$plant[util$year==1990]),all(n$input_mmbtu>0))
non <- data.frame(year=1990,source="867",row_id=as.character(n$row_id),sector="nonutility",state=n$state,
                  plant=n$plant,name=n$name,raw=n$raw,grade=n$code,pm="proxy",qty=n$amount,
                  power_fraction=pmin(1,pmax(0,n$elec_mmbtu/n$input_mmbtu)))
d <- rbind(early_fuel,util,non)
d$fuel <- ifelse(d$grade=="NG","Gas","Oil")
d$unit <- ifelse(d$grade=="NG","MMcf","1000 barrels")
stopifnot(!anyDuplicated(d[c("source","year","row_id")]),all(d$qty>0),
  all(d$grade%in%c("DFO","RFO","NG")),all(is.finite(d$power_fraction)))
# Check physical activity in the utility workbooks against independently published SEDS.
qc <- aggregate(qty~year+grade,util,sum)
qc$SEDS_series <- ifelse(qc$grade=="NG","NGEIP",ifelse(qc$grade=="RFO","RFEIP","DKEIP"))
qc$SEDS <- mapply(sedsval,qc$SEDS_series,qc$year)
qc$difference <- qc$qty-qc$SEDS
# The 1990 SEDS sector differs and is shown for comparison only.
stopifnot(max(abs(qc$difference[qc$year<1990]))<=.501)
save_data(qc,"activity_checks")
# Form 767: use boiler fuel in the archive year only for within-plant design proportions.
# Form 759 remains the basis for mass. No linked boiler fuel is added to it.
d$tf <- 0
d$design <- ifelse(d$pm=="proxy","ordinary boiler proxy",ifelse(d$pm=="ST","unmatched boiler",d$pm))
d$so2_s_pct <- NA_real_
d$quality <- ifelse(d$fuel=="Gas","gas factor",NA_character_)
valid <- function(x)!is.na(x)&!(x%in%c(0,8888,9999))
for(yr in years[4:6]){
  yy <- if(yr==1990)1990 else 1985
  b <- read_data(paste0("form767_",yy))
  b <- b[valid(b$PLANT_CODE)&(b$FUEL_CODE%in%c("GAS","PET")),,drop=FALSE]
  if(yy==1985)b <- b[!is.na(b$start_year)&b$start_year<=yr,]
  b$grade <- ifelse(b$FUEL_CODE=="GAS","NG","RFO")
  b$tfwt <- b$qty*(b$fire%in%"TF")
  t <- aggregate(cbind(tfwt,qty)~PLANT_CODE+grade,b,sum)
  idx <- match(paste(d$plant,d$grade),paste(t$PLANT_CODE,t$grade))
  ok <- d$year==yr & d$source=="759" & d$pm=="ST" & valid(d$plant) & !is.na(idx)
  d$tf[ok] <- (t$tfwt/t$qty)[idx[ok]]
  d$design[ok] <- paste("767",yy)
  if(yr==1990){
    v <- aggregate(cbind(valid_oil_qty,s_weighted)~PLANT_CODE,subset(b,grade=="RFO"&valid_oil_qty>0),sum)
    pet90 <- setNames(v$s_weighted/v$valid_oil_qty,v$PLANT_CODE)
  }
}
# Sulfur in percent by weight. All 423 averages are receipt-quantity weighted, not sums of deliveries.
# Ambiguous 1970 plant IDs are not matched across years.
for(yr in c(1972,1980,1990)){
  r <- read_data(paste0("form423_",yr))
  r <- subset(r,QUANTITY_RECEIVED>0&SULFUR_CONTENT>0&SULFUR_CONTENT<=6&valid(plant))
  r$grade <- ifelse(r$FUEL_TYPE_CODE=="FO6","RFO","DFO")
  r$sw <- r$SULFUR_CONTENT*r$QUANTITY_RECEIVED
  assigned <- if(yr==1972)1970 else yr
  candidates <- d$year==assigned & d$fuel=="Oil"
  for(lvl in c("plant","state","national")){
    key <- switch(lvl,plant=c("plant","state","grade"),state=c("state","grade"),national="grade")
    if(yr==1972 && lvl=="plant")next
    tab <- aggregate(r[c("sw","QUANTITY_RECEIVED")],r[key],sum)
    ix <- match(do.call(paste,d[key]),do.call(paste,tab[key]))
    use <- candidates & is.na(d$so2_s_pct) & !is.na(ix)
    if(lvl=="plant")use <- use & d$source=="759" & valid(d$plant)
    d$so2_s_pct[use] <- (tab$sw/tab$QUANTITY_RECEIVED)[ix[use]]
    d$quality[use] <- paste(yr,"423",lvl)
    if(yr==1990 && lvl=="plant"){
      # Second choice for steam residual, where the plant has no 423 RFO average.
      ss <- pet90[as.character(d$plant)]
      use <- candidates & d$source=="759" & d$pm=="ST" & d$grade=="RFO" &
            is.na(d$so2_s_pct) & !is.na(ss)
      d$so2_s_pct[use] <- ss[use]
      d$quality[use] <- "1990 767 plant PET proxy"
    }
  }
  if(yr==1972){
    proxy_DFO <- sum(r$sw[r$grade=="DFO"])/sum(r$QUANTITY_RECEIVED[r$grade=="DFO"])
  }
}
# FPC Form 67, Table 1-A, page 17 of the project scan. Use legible state entries
# and division means where individual entries are unclear. These replace 1972 backfills.
f67 <- read_data("form67_oil_1970")
idx <- match(d$state,f67$state)
use <- d$year==1970 & d$grade=="RFO" & !is.na(idx)
d$so2_s_pct[use] <- f67$sulfur_pct[idx[use]]
d$quality[use] <- paste("1970 Form67",f67$level[idx[use]])
i <- d$year<=1960 & d$grade=="RFO"
d$so2_s_pct[i] <- 2; d$quality[i] <- "early RFO assumption"
i <- d$year<=1960 & d$grade=="DFO"
d$so2_s_pct[i] <- proxy_DFO;d$quality[i] <- "1972 423 national"
stopifnot(all(is.finite(d$so2_s_pct[d$fuel=="Oil"])),all(d$tf>=0&d$tf<=1),!anyNA(d$quality))
# EIA Electric Power Annual, A.1 and A.2. All oil factors per 1,000 US gallons.
# The oil SO2 coefficient multiplies sulfur percent, not a fraction.
d$unit_EF <- ifelse(d$fuel=="Gas","lb/MMcf","lb/1000 US gal")
d$ef_activity <- d$qty*ifelse(d$fuel=="Gas",1,42)
ct <- d$pm%in%c("GT","CT","CC");ic <- d$pm=="IC"
d$NOx_rate <- ifelse(d$grade=="NG",ifelse(ct,328,ifelse(ic,2768,280-110*d$tf)),
              ifelse(d$grade=="RFO",ifelse(ct,131.7,ifelse(ic,479,47-15*d$tf)),
                                    ifelse(ct,122,ifelse(ic,443.8,24))))
d$SO2_rate <- ifelse(d$grade=="NG",0.60,
                    d$so2_s_pct*ifelse(ct|ic,140,ifelse(d$grade=="RFO",157,142)))
d$NOx <- d$NOx_rate*d$ef_activity/2000
d$SO2 <- d$SO2_rate*d$ef_activity/2000
stopifnot(all(is.finite(d$NOx)&d$NOx>0),all(is.finite(d$SO2)&d$SO2>0))
save_data(d,"gas_oil_ledger")
save_data(aggregate(cbind(qty,NOx,SO2)~year+sector+grade+unit+quality,d,sum),"oil_and_gas_quality")
save_data(aggregate(cbind(qty,NOx,SO2)~year+sector+grade+unit+design,d,sum),"combustion_design")
save_data(aggregate(cbind(qty,NOx,SO2)~year+sector+state+grade+unit,d,sum),"state_estimates")
gas_oil <- aggregate(cbind(SO2,NOx)~year+fuel+sector,d,sum)
save_data(gas_oil,"gas_oil_sector_short_tons")
print(gas_oil,digits=7)
