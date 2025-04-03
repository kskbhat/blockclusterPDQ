# install.packages("WDI")
# install.packages("tidyverse")

library(WDI)
library(tidyverse)


# Define country codes
countries <- c("US", "DE", "CN", "IN", "BR", "ZA", "JP", "RU", "MX", "ID", "GB", "TR", "AR", "KR", "VN")

# Define the time range
start_year <- 2000
end_year <- 2023


# Fetch GDP growth data
gdp_growth_data <- WDI(country = countries, indicator = "NY.GDP.MKTP.KD.ZG", start = start_year, end = end_year)

# Rename columns for clarity
gdp_growth_data <- gdp_growth_data %>%
  rename(Country = country, Year = year, GDP_Growth = NY.GDP.MKTP.KD.ZG)
# Transform data to wide format
gdp_growth_wide <- gdp_growth_data %>%
  pivot_wider(names_from = Year, values_from = GDP_Growth)

# View the transformed data
print(gdp_growth_wide)

# Identify missing values
missing_data <- gdp_growth_wide %>%
  summarise_all(~sum(is.na(.)))

print(missing_data)

# You can choose to remove rows with missing data or impute them
# For example, removing rows with any missing values:
gdp_growth_wide <- na.omit(gdp_growth_wide)


# Save to CSV
write.csv(gdp_growth_wide, "GDP_Growth_Data.csv", row.names = FALSE)











data = as.matrix(gdp_growth_wide[,c(-1,-2,-3)])

o =blockcluster::coclusterContinuous(data,nbcocluster = c(2,2))
plot(o)
o =blockcluster::coclusterContinuous(data,nbcocluster = c(2,3))
plot(o)
resulte <- BPDQ(data, K = 2, L = 2,std = F,blockdist = "gaussianpd")
resulte$center_obj_list
plot.BPDQ(resulte,grayscale = FALSE)
plot.BPDQ(resulte,type = "distribution")
resulte$params
colnames(data)[resulte$col_mem==1]
colnames(data)[resulte$col_mem==2]
as.vector(gdp_growth_wide[1])$Country[resulte$row_mem==2]
as.vector(gdp_growth_wide[1])$Country[resulte$row_mem==1]


# > colnames(data)[resulte$col_mem==1]
# [1] "2023" "2022" "2021" "2019" "2018" "2017" "2016" "2015" "2014" "2013" "2012" "2011" "2010"
# [14] "2008" "2007" "2006" "2005" "2004" "2003" "2002" "2001" "2000"
# > colnames(data)[resulte$col_mem==2]
# [1] "2020" "2009"
# > as.vector(gdp_growth_wide[1])$Country[resulte$row_mem==2]
# [1] "Germany"        "United Kingdom" "Japan"          "Mexico"         "United States"
# [6] "South Africa"
# > as.vector(gdp_growth_wide[1])$Country[resulte$row_mem==1]
# [1] "Argentina"          "Brazil"             "China"              "Indonesia"
# [5] "India"              "Korea, Rep."        "Russian Federation" "Turkiye"
# [9] "Viet Nam"

resulte$params

#
# > resulte$params
# $mu_kl
# [,1]        [,2]
# [1,] 5.537767  0.01914286
# [2,] 2.279876 -4.35692544
#
# $sigma2_kl
# [,1]     [,2]
# [1,] 17.003207 71.02193
# [2,]  5.466309 21.25541
