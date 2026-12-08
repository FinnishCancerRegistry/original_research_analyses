######################################################################################################################################
#
# R code for a manuscript entitled "Increased cervical cancer incidence in the target age of screening – variation by mode of detection"
# Jenna Snellman¹, ², Maiju Pankakoski², Sirpa Heinävaara¹,², Veli-Matti Partanen², Maija Vahteristo²
#
# ¹ University of Helsinki, Faculty of Medicine, Finland
# ² Finnish Cancer Registry, Finland
#
# Link to publication: https://onlinelibrary.wiley.com/doi/10.1002/ijc.70371
#
#####################################################################################################################################

# Analysis 1.
# An example of how incidence rates within different population groups were obtained

# Install and load required packages

# install.packages("fcrgp", repos = ...) 
# install.packages("fcr", repos = ...) 

# Note: `fcrgp` and `fcr` are internal R-package maintained by the Finnish Cancer Registry 
## `fcrgp` contains tools to retrieve general population datasets
## `fcr` contains tools to use Finnish Cancer Registry cancer data


library(data.table)
library(popEpi)

# Get cancer data
dmdata <- fread("dmdata.csv")

# Get population data
pop_data <- fcrgp::fcr_gp_dataset(
  output.specs = c(
    sex = "binary", 
    time = "year_end", 
    agegroup = "18of5",
    value = "size"
    ),
  subset.dt = data.table::data.table(
    sex = 1L, 
    time = 1996:2022,
    key = c("sex", "time")
    )
)
data.table::setnames(
  pop_data, 
  c("time", "agegroup", "value"), 
  c("dg_y", "fcr_age", "pop")
)

##########################################
# Age-standardized incidence rates by year
##########################################

# Tabulate cancer data and combine with population data

dmtab <- popEpi::ltable(data = dmdata, by.vars = c("dg_y", "fcr_age"))

dmtab <- dmtab[
  i = pop_data,
  on = c("dg_y", "fcr_age")
]
dmtab[is.na(obs), obs := 0]


# Calculate crude and age-standardized cancer incidence rates for the female population

rates_all <- fcr::fcr_rate(
  data = dmtab, var.obs = "obs", var.pyrs = "pop", var.agegroup = "fcr_age",
  strata = c("dg_y"), 
  std.population = "finland_2015_18of5")
rates_all[, group := "Cervical cancer"]


# Save rate table

fwrite(rates_all, file = "rates_all.csv")

rm(list = ls())

#####################################################################################################################################
#####################################################################################################################################

# Analysis 2.
# An example of how the segmented regression analysis was done, for the overall cervical cancer incidence through-out the study period

#Load required libraries
library(data.table)
library(segmented)
library(ggplot2)
library(splines)
library(ggsci)

#Load cancer rate data
rates_all <- fread("rates_all.csv")

#Prepare data for modeling
rates_y_std <- rates_all[, .(dg_y, std.rate)]

#Fit linear model
m1.lm <- lm(std.rate ~ dg_y, data = rates_y_std)

#Fit segmented regression model to find optimal breakpoints
m1.seg <- selgmented(m1.lm, seg.Z = ~ dg_y)

#Display model summary
summary(m1.seg)

#Extract fitted values for plotting
m1.fitted <- fitted(m1.seg)
m1.model_all <- data.frame(Years = rates_y_std$dg_y, Rate = m1.fitted)

#Plot observed data and fitted segmented trend
p1 <- ggplot(rates_all, aes(x = dg_y, y = std.rate, color = group)) +
  stat_smooth(se = FALSE, method = "lm", formula = y ~ splines::bs(x, 10), linewidth = 0.8) +
  geom_line(data = m1.model_all, aes(x = Years, y = Rate, linetype = "Trend line"), color = "black", show.legend = TRUE) +
  geom_point(data = rates_y_std, aes(x = dg_y, y = std.rate), size = 1) +
  labs(color = " ") +
  ylim(2, 7) +
  scale_color_manual(values = pal_jco()(1)) +
  scale_linetype_manual(name = NULL, values = 'longdash', guide = "legend") +
  xlab("Diagnosis year") +
  ylab("ASR per 100,000 (spline-smoothed)") +
  guides(color = guide_legend(override.aes = list(color = pal_jco()(1)))) +
  guides(linetype = guide_legend(override.aes = list(color = "black"))) +
  theme_minimal()

#Display plot
print(p1)

#---------------------------------------------------------------------------------------------------------------------------------

#Segmented annual percentage change for a model with one breakpoint

#Get fitted values
fitted_vals <- fitted(m1.seg)

#Breakpoint is the first non-zero value
breakpoint <- which(m1.seg$model$U1 != 0)[1]  

#Split fitted values based on breakpoint
avg_y_1 <- mean(fitted_vals[1:breakpoint])
avg_y_2 <- mean(fitted_vals[(breakpoint + 1):length(fitted_vals)])

#Get slopes and confidence intervals
slopes_df <- as.data.frame(slope(m1.seg))

#Segment 1
slope_1     <- slopes_df[1, 1]
slope_1_low <- slopes_df[1, 4]
slope_1_upp <- slopes_df[1, 5]

#Segment 2
slope_2     <- slopes_df[2, 1]
slope_2_low <- slopes_df[2, 4]
slope_2_upp <- slopes_df[2, 5]

#sAPC calculations
change_1     <- (slope_1 / avg_y_1) * 100
change_1_low <- (slope_1_low / avg_y_1) * 100
change_1_upp <- (slope_1_upp / avg_y_1) * 100

change_2     <- (slope_2 / avg_y_2) * 100
change_2_low <- (slope_2_low / avg_y_2) * 100
change_2_upp <- (slope_2_upp / avg_y_2) * 100

rm(list = ls())

#####################################################################################################################################
#####################################################################################################################################

# Analysis 3.
# Effect of the screening test method on the risk of screen-detected and interval cancers

library(data.table)
library(popEpi)
library(ggplot2)
library(ggsci)
library(Epi)

# Get screening data: invitations and screens max 6 years before cancer diagnosis
scr_dt <- fread("scr_dt.csv")

# Get cancer data including detection mode
load("rdata/dmdata_jenna.Rdata")

####################################################
# Number of tested/cancers by HPV/cytology 2003-2022
####################################################

# Five-year periods
###################

interv <- 5

tab_tests <- scr_dt[
  primary_attended == 1 & scr_year>=2003,
  .N,
  keyby = list(
    cut(
      scr_year, breaks = seq(2003, 2023, interv), right = FALSE),
    primary_method = as.integer(primary_method)
  )
]

tab_cancers <- dmdata[
  dmode < 3 & dg_y>=2003, 
  .N, 
  keyby = list(
    cut(
      dg_y, breaks = seq(2003, 2023, interv), right = FALSE),
    primary_method,
    dmode
  )
]
tab_cancers <- dcast(tab_cancers, "...~dmode")

# merge number of tests and cancers and calculate proportions
tab <- merge(tab_tests, tab_cancers, by = c("cut", "primary_method"))
setnames(tab, c("cut", "1", "2"), c("period", "cancers_screen", "cancers_interval"))
tab[, cancers_screen_prop := cancers_screen/N*100]
tab[, cancers_interval_prop := cancers_interval/N*100]
tab[, time := paste0(substr(period, 2, 5), "-", as.integer(substr(period, 7, 10))-1)]

# poisson-confidence intervals
mdls <- list()
for(i in 1:nrow(tab)) {
  m1 <- glm(cancers_screen~offset(log(N)), family = poisson, data = tab[i])
  m2 <- glm(cancers_interval~offset(log(N)), family = poisson, data = tab[i])
  mdls[[i]] <- data.table(
    prop_scr = exp(coef(m1))[[1]], 
    ll_scr = exp(confint(m1))[[1]], ul_scr = exp(confint(m1))[[2]],
    prop_int = exp(coef(m2))[[1]],
    ll_int = exp(confint(m2))[[1]], ul_int = exp(confint(m2))[[2]]
  )
}
mdls <- rbindlist(mdls)*100

tab <- cbind(tab, mdls)


# Graphs
########

outcome <- "_prop" # % of tested
lbs <- labs(y = "", x = "", fill = "Primary method")
thm <- theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),  panel.grid.major.x = element_blank())
scl <- scale_fill_jco(labels = c("Cytology", "HPV")) 
scl_y <- scale_y_continuous(limits = c(0, 0.038))

p1 <- ggplot(tab, 
       aes(x = time, 
           y = eval(parse(text = paste0("cancers_screen", outcome))), 
           group = factor(primary_method), 
           fill = factor(primary_method))) + 
  geom_bar(stat = "identity", position = "dodge2") +
  geom_errorbar(
    aes(ymin = ll_scr, ymax = ul_scr) ,
    position = position_dodge2(width = 0.5, padding = 0.5)
  ) + 
  theme_minimal() + 
  scl +  scl_y + lbs + thm 
p1
  
p2 <- ggplot(tab, 
       aes(x = time, 
           y = eval(parse(text = paste0("cancers_interval", outcome))), 
           group = factor(primary_method), 
           fill = factor(primary_method))) + 
  geom_bar(stat = "identity", position = "dodge2") +
  geom_errorbar(
    aes(ymin = ll_int, ymax = ul_int) ,
    position = position_dodge2(width = 0.5, padding = 0.5)
  ) + 
  theme_minimal() + 
  scl + scl_y + lbs + thm
p2


# Poisson-models for effects
############################

# variable scr_year as continuous
tab <- merge(
  scr_dt[
    primary_attended == 1 & scr_year>=2003,
    .N,
    keyby = list(
      dg_y = scr_year, primary_method = as.integer(primary_method)
    )
  ],
  dmdata[
    dmode < 3 & dg_y>=2003, 
    .N, 
    keyby = list(
      dg_y, primary_method, dmode
    )
  ],
  by = c("dg_y", "primary_method")
)
setnames(tab, c("N.x", "N.y"), c("tests", "cancers"))

####

model_scr <- glm(
  cancers ~ primary_method + dg_y + offset(log(tests)), 
  family = poisson, 
  data = tab[dmode == 1]
)

model_int <- glm(
  cancers ~ primary_method + dg_y + offset(log(tests)), 
  family = poisson, 
  data = tab[dmode == 2]
)

ci.exp(model_scr)
ci.exp(model_int)


