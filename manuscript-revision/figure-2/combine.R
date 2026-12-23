# All-available inventory is the default, including 1990 nonutilities. Never add sector subtotals twice.
# NOx scenario names refer to the coal method only. Oil and gas use the same factors in both.
make_series <- function(only_util=FALSE){
  go <- if(only_util) subset(d,sector=="utility") else d
  csrc <- if(only_util) subset(inv,sector!="nonutility") else inv
  cc <- aggregate(cbind(SO2,NOx_scenario_1992,NOx_scenario_2003)~year,csrc,sum)
  ff <- aggregate(cbind(SO2,NOx)~year+fuel,go,sum)
  z <- byfuel[,c("year","fuel","AP42_NOx","AP42_SO2","CF095_NOx","CF095_SO2")]
  i <- z$fuel=="Coal"
  idx <- match(paste(z$year[!i],z$fuel[!i]),paste(ff$year,ff$fuel))
  stopifnot(!anyNA(idx),length(idx)==12,all(cc$year==years),all(z$year[i]==years))
  z$SO2[i] <- cc$SO2
  z$NOx_coal1992[i] <- cc$NOx_scenario_1992
  z$NOx_coal2003[i] <- cc$NOx_scenario_2003
  z$SO2[!i] <- ff$SO2[idx]
  z$NOx_coal1992[!i] <- z$NOx_coal2003[!i] <- ff$NOx[idx]
  stopifnot(!anyNA(z),nrow(z)==18,all(table(z$year,z$fuel)==1))
  n <- aggregate(cbind(SO2,NOx_coal1992,NOx_coal2003)~year,z,sum)
  a <- join(n,nat,"year")
  # Check the plotted sums against direct, row-by-row totals rather than the fuel summary.
  direct <- do.call(rbind,lapply(years,function(yr){
    g <- go[go$year==yr,];c <- csrc[csrc$year==yr,]
    data.frame(year=yr,SO2=sum(c$SO2,g$SO2),NOx_coal1992=sum(c$NOx_scenario_1992,g$NOx),
               NOx_coal2003=sum(c$NOx_scenario_2003,g$NOx))
  }))
  err <- max(abs(direct-n))
  stopifnot(err<1e-5,all(a$NOx_coal1992[1:5]==a$NOx_coal2003[1:5]))
  list(a=a,b=z,error=err)
}
main <- make_series()
utility <- make_series(TRUE)
stopifnot(max(abs(main$a$SO2[1:5]-utility$a$SO2[1:5]))<1e-6,
          abs(main$a$SO2[6]-utility$a$SO2[6]-sum(d$SO2[d$sector=="nonutility"],
            s90$SO2[s90$sector=="nonutility"]))<1e-5)
save_data(main$a,"Figure2a_national_short_tons")
save_data(main$b,"Figure2b_by_fuel_short_tons")
save_data(utility$a,"utility_only_national_short_tons")
save_data(utility$b,"utility_only_by_fuel_short_tons")
eia90 <- read_data("eia_annual_emissions_1990")
eia90$fuel <- c("Coal"="Coal","Natural Gas"="Gas","Petroleum"="Oil")[eia90$fuel]
eia90$EIA_SO2 <- eia90$so2_mt/0.90718474
eia90$EIA_NOx <- eia90$nox_mt/0.90718474
eia90$note <- ifelse(eia90$fuel=="Oil","Broader EIA petroleum category","Fuel reference")
compare <- do.call(rbind,lapply(unique(eia90$producer),function(p){
  t <- if(p=="Electric Utility") utility else main
  merge(eia90[eia90$producer==p,],t$b[t$b$year==1990,c("fuel","SO2","NOx_coal1992","NOx_coal2003")],by="fuel")
}))
save_data(compare,"independent_EIA_reference_1990")
# One-at-a-time alternatives. These are methodological comparisons, not confidence intervals.
sens <- function(z,variable,field,base,alt){
 v <- data.frame(year=z$year,fuel=z$fuel,scenario=variable,pollutant=field,base,alternative=alt)
 aggregate(cbind(base,alternative)~year+fuel+scenario+pollutant,v,sum)
}
oil <- subset(d,year<=1960&fuel=="Oil")
gas <- subset(d,year<=1980&fuel=="Gas")
ng90 <- subset(d,sector=="nonutility")
oh <- subset(d,year>=1970&fuel=="Oil")
a <- rbind(
  sens(oil,"Early residual 1.5 percent sulfur","SO2",oil$SO2,oil$SO2*ifelse(oil$grade=="RFO",.75,1)),
  sens(oil,"Early residual 2.5 percent sulfur","SO2",oil$SO2,oil$SO2*ifelse(oil$grade=="RFO",1.25,1)),
  sens(oil,"Apply 1960 distillate share to 1940 and 1950","SO2",oil$SO2,
       oil$ef_activity*((1-f1960)*157*2+f1960*142*proxy_DFO)/2000),
  sens(gas,"EPA historical boiler NOx rates 550 and 275","NOx",gas$NOx,
       ifelse(gas$pm%in%c("ST","proxy"),gas$ef_activity*(550-275*gas$tf)/2000,gas$NOx)),
  sens(ng90,"Form 867 electric share only, gas and oil","SO2",ng90$SO2,ng90$SO2*ng90$power_fraction),
  sens(ng90,"Form 867 electric share only, gas and oil","NOx",ng90$NOx,ng90$NOx*ng90$power_fraction),
  sens(ng90,"Form 867 turbine proxy","NOx",ng90$NOx,
       ng90$ef_activity*ifelse(ng90$grade=="NG",328,ifelse(ng90$grade=="RFO",131.7,122))/2000),
  sens(oh,"All residual at two percent sulfur","SO2",oh$SO2,oh$SO2*ifelse(oh$grade=="RFO",2/oh$so2_s_pct,1)))
a$change <- a$alternative-a$base
save_data(a,"sensitivity_short_tons")
message("Maximum differences between panel sums and input ledgers in short tons: ",
        signif(main$error,4)," (full), ",signif(utility$error,4)," (utility)")
print(main$a[,1:4],digits=9,row.names=FALSE)
# Human-readable combined table, including a 1990 utility alternative with like-for-like fuels.
compact <- function(tab,yr,scen,field){
  z <- tab$b[tab$b$year==yr,]
  n <- tab$a[tab$a$year==yr,]
  pol <- if(field=="SO2")"SO2" else "NOx"
  vals <- setNames(z[[field]],z$fuel)
  data.frame(year=yr,scope=scen,pollutant=pol,coal_NOx_method=if(yr==1990 && pol=="NOx")sub("NOx_coal","",field) else "",
    unit="US short tons/year",Coal=vals[["Coal"]],Natural_gas=vals[["Gas"]],Fuel_oil=vals[["Oil"]],
    Reconstructed=n[[field]],EPA_as_published=n[[paste0("EPA_",pol)]],Fixed_sulfur_benchmark=n[[paste0("AP42_",pol)]],
    Prior_CF095=n[[paste0("CF095_",pol)]])
}
sheet <- do.call(rbind,lapply(years,function(y) {
  scope <- if(y==1990)"Available utility and nonutility" else if(y<=1960)"Archival coal and continental gas/oil" else "Utility"
  rows <- rbind(compact(main,y,scope,"SO2"),compact(main,y,scope,"NOx_coal1992"))
  if(y==1990) rows <- rbind(rows,compact(main,y,scope,"NOx_coal2003"),
    compact(utility,y,"Utility only","SO2"),compact(utility,y,"Utility only","NOx_coal1992"),compact(utility,y,"Utility only","NOx_coal2003"))
  rows
}))
stopifnot(max(abs(sheet$Reconstructed-rowSums(sheet[c("Coal","Natural_gas","Fuel_oil")])))<1e-5)
save_data(sheet,"Figure2_Emissions")
