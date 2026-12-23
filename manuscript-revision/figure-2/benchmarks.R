# Reference calculations retained from the project's Figure 2 GitHub script.
# All outputs are annual US short tons. Biomass is not one of the three fossil fuels.
old <- read_data("historical_year_fuel_summary_CF095")
old <- old[old$convert_fuel %in% fuels,]
stopifnot(nrow(old)==18, all(old$capacity_factor==0.95), !anyNA(old),
          all(old$Year %in% years), all(table(old$Year,old$convert_fuel)==1),
          all(old$SO2_tons>=0 & old$NOx_tons>=0))
old <- data.frame(year=old$Year,fuel=old$convert_fuel,SO2=old$SO2_tons,NOx=old$NOx_tons)
old <- old[order(old$year,match(old$fuel,fuels)),]
kg_per_ton <- 907.18474
# 1940 FPC. Oil corrected to 16,325 thousand barrels from the Statistical Abstract.
# 1950-1990 EIA Annual Energy Review 2011, Table 8.4a, trillion Btu.
tbtu <- data.frame(year=years[-1],
    Coal=c(2199,4228,7227,12123,16477),
    Gas=c(651,1785,4054,3810,3791), Oil=c(472,553,2117,2634,1366))
gj <- rbind(c(Coal=51474*1e3*0.90718474*26, Gas=180096*1e6*0.001055,
              Oil=16325*1e3*6.287), as.matrix(tbtu[,fuels])*1055.05585262*1e3)
ap <- old[,c("year","fuel")]
ap$activity_GJ <- as.vector(t(gj))
ap$HHV_GJ_per_metric_ton <- as.vector(rbind(c(26,26,26,25,24,24),rep(50,6),rep(42,6)))
ap$sulfur_fraction <- c(Coal=0.02,Gas=0.0002,Oil=0.02)[ap$fuel]
ap$NOx_lb_per_MMBtu <- c(Coal=0.50,Gas=0.15,Oil=0.35)[ap$fuel]
ap$SO2 <- ap$activity_GJ*2000*ap$sulfur_fraction/ap$HHV_GJ_per_metric_ton/kg_per_ton
ap$NOx <- ap$activity_GJ*ap$NOx_lb_per_MMBtu*0.45359237/1.05505585262/kg_per_ton
stopifnot(!anyNA(ap),all(ap$SO2>0),all(ap$NOx>0),
          abs(ap$NOx[ap$year==1990 & ap$fuel=="Coal"]-4119250)<1e-5)
save_data(ap,"ap42_calculation")
# EPA-450/4-91-026 (1991), Tables 4 and 5 (ref. 33). Annual totals in Tg.
epa <- data.frame(year=years,SO2=c(2.2,4.1,8.4,15.8,15.5,14.2)*1e9/kg_per_ton,
                   NOx=c(0.6,1.2,2.3,4.4,6.4,7.3)*1e9/kg_per_ton)
total <- function(z) aggregate(cbind(SO2,NOx)~year,z,sum)
legacy <- total(old)
bench <- total(ap)
nat <- data.frame(year=years, CF095_NOx=legacy$NOx,EPA_NOx=epa$NOx,AP42_NOx=bench$NOx,
                  CF095_SO2=legacy$SO2,EPA_SO2=epa$SO2,AP42_SO2=bench$SO2)
stopifnot(all(legacy$year==years),all(bench$year==years),
          round(legacy$NOx[6]/1e6,2)==9.74,round(legacy$SO2[6]/1e6,2)==16.29)

byfuel <- data.frame(year=old$year, fuel=old$fuel,CF095_NOx=old$NOx,
                     AP42_NOx=ap$NOx, CF095_SO2=old$SO2, AP42_SO2=ap$SO2)
