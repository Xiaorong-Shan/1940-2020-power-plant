# Match each source from the revised coal inventory to its HyADS inclusion flag.
# Retain available unlocated records in the inventory. Use no national expansion.
join <- function(x,y,keys,all_keys=TRUE){
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]),!anyNA(x[keys]),!anyNA(y[keys]))
  z <- merge(x,y,by=keys,all=TRUE)
  stopifnot(nrow(z)==nrow(x))
  if (all_keys) stopifnot(nrow(x)==nrow(y))
  z
}
records <- function(year,id,state,name,sector,so2,nox,flag,alt=nox){
  data.frame(year=year,record=id,state=state,name=name,sector=sector,SO2=so2,
             NOx_scenario_1992=nox, NOx_scenario_2003=alt,applied=flag)
}
f <- read_data("fpc_audit")
m <- read_data("fpc_matches")
key <- c("year","state","plant")
m <- m[!as.logical(m$ohio_only),]
f <- join(f,m,key)
check50 <- join(f[f$year==1950,],read_data("review_1950"),key)
stopifnot(nrow(check50)==180,max(abs(check50$so2_low_t-check50$so2_short_tons))<1e-5,
          max(abs(check50$nox_low_t-check50$nox_short_tons))<1e-5, max(abs(f$lo-f$so2_low_t))<1e-5)
early <- with(f,records(year,paste0("FPC",Plant_ID),state,plant,"archival",so2_low_t,nox_low_t,
                        transport_status=="applied"))
# 1970: Form 67 sulfur revision. Check all original fuel matches by row and fuel.
a <- read_data("fuel_1970")
b <- read_data("nox_1970")
a <- join(a,b,c("ExcelRow","State","PLTNAME","fuel","coal_t"),FALSE)
added <- is.na(a$NOx_t)
stopifnot(sum(added)==2, setequal(a$ExcelRow[added],c(-563,-564)),
          all(a$fuel[added] %in% c("BIT","SUB")), sum(a$coal_t[added])==5090)
# Only two new returns lack the older boiler proxy. Apply the inherited BIT/SUB dry rate.
a$NOx_rate[added] <- 22
a$NOx_t[added] <- a$coal_t[added]*a$NOx_rate[added]/2000
stopifnot(max(abs(a$NOx_t-a$coal_t*a$NOx_rate/2000))<1e-5)
save_data(a[added,],"added_1970_returns")
a <- aggregate(cbind(corrected,NOx_t)~site_id+State+PLTNAME,a,sum)
a <- join(a,read_data("match_1970"),c("site_id","State"))
s70 <- with(a,records(1970,paste0("S",site_id),State,PLTNAME,"utility",corrected,NOx_t,!is.na(uID_src)))
x <- join(read_data("plants_1980"),read_data("match_1980"),c("State","Plant_ID"))
stopifnot(max(abs(x$SO2_monthly_t.x-x$SO2_monthly_t.y))<1e-5)
s80 <- with(x,records(1980,paste0("E",Plant_ID),State,plant_name,"utility",SO2_monthly_t.x,NOx_t,
                      transport_status=="applied"))
y <- join(read_data("plants_1990"),read_data("match_1990"),c("Plant_State","Plant_ID"),FALSE)
stopifnot(sum(is.na(y$status))==13, sum(y$status=="over_300_km",na.rm=TRUE)==8,
          max(abs(y$tons-y$SO2_B_unchanged),na.rm=TRUE)<1e-5,sum(y$sector=="utility")==461)
s90 <- with(y,records(1990,paste0("P",Plant_ID),Plant_State,plant_name,sector,SO2_B_unchanged,
                      NOx_1992_method,status %in% "applied",NOx_2003_method))
inv <- rbind(early,s70,s80,s90)
key <- c("year","record","state")
stopifnot(!anyNA(inv), !anyDuplicated(inv[key]), all(inv$SO2>=0),all(inv$NOx_scenario_1992>=0),
          all(inv$NOx_scenario_2003>=0), all(table(inv$year)==c(127,180,324,564,456,698)))
# Separate record-level and six-year reconciliations to the independently archived Figure 3/5 runs.
check <- join(inv[inv$applied,],read_data("hyads_applied"),key)
stopifnot(nrow(check)==2103,max(abs(check$SO2-check$tons))<1e-5)
ref <- read_data("hyads_totals")
stats <- function(z){
  data.frame(year=z$year[1],records=nrow(z),applied_records=sum(z$applied),
      inventory_SO2=sum(z$SO2),hyads_SO2=sum(z$SO2[z$applied]),
      excluded_SO2=sum(z$SO2[!z$applied]),pct_applied=100*sum(z$SO2[z$applied])/sum(z$SO2),
      NOx_1992=sum(z$NOx_scenario_1992),NOx_2003=sum(z$NOx_scenario_2003))
}
coal <- do.call(rbind,lapply(split(inv,inv$year),stats))
stopifnot(all(coal$year==ref$year),all(coal$applied_records==ref$records),
          max(abs(coal$hyads_SO2-ref$tons))<1e-5,
          max(abs(coal$inventory_SO2-coal$excluded_SO2-coal$hyads_SO2))<1e-5)
coal$HyADS_reference_SO2 <- ref$tons
coal$abs_error_tons <- abs(coal$hyads_SO2-ref$tons)
save_data(coal,"coal_inventory_vs_hyads")
save_data(inv,"coal_records")
scope <- do.call(rbind,lapply(split(s90,s90$sector),stats))
scope$sector <- rownames(scope)
save_data(scope,"sector_1990")
i <- byfuel$fuel=="Coal"
byfuel$revised_SO2 <- byfuel$revised_NOx_1992 <- byfuel$revised_NOx_2003 <- NA_real_
byfuel$revised_SO2[i] <- coal$inventory_SO2
byfuel$revised_NOx_1992[i] <- coal$NOx_1992
byfuel$revised_NOx_2003[i] <- coal$NOx_2003

# A separate coal-specific comparison uses the later EPA electric utility tables.
refcoal <- read_data("epa_utility_coal")
stopifnot(all(refcoal$Year==years))
comparison <- data.frame(year=years, EPA_utility_SO2=refcoal$SO2_1000_short_tons*1000,
   EPA_utility_NOx=refcoal$NOx_1000_short_tons*1000,CF095_SO2=byfuel$CF095_SO2[i],
   CF095_NOx=byfuel$CF095_NOx[i],SO2=coal$inventory_SO2,NOx_1992=coal$NOx_1992,NOx_2003=coal$NOx_2003)
u <- subset(scope,sector=="utility")
comparison[6,c("SO2","NOx_1992","NOx_2003")] <- list(u$inventory_SO2,u$NOx_1992,u$NOx_2003)
save_data(comparison,"coal_comparison_utility_1990")
print(coal,row.names=FALSE,digits=8)
