# Install necessary packages if not already installed
install.packages(c("Kendall", "pracma", "infotheo", "TSEntropies"))

# Load libraries
library(Kendall)        # Mann-Kendall Test
library(pracma)         # CV and Shannon entropy
library(infotheo)       # Entropy estimation
library(TSEntropies)    # Permutation Entropy

# Create time series object
# Example: monthly data from September 1997
# Adjust start and frequency if needed
myts = ts(PT_Kutch, start = c(1997,9), frequency = 12)
myts

## check for the missing values that is NA values

summary(myts)
plot(myts)

### missing data handling ## fill the missing data by na.interp()

#library(zoo)
library(forecast)
myts1 = na.interp(myts) ### fill the NA values by interpolation
myts1
summary(myts1)

plot(myts1)

# 1. Mann-Kendall Trend Test
mk_test <- MannKendall(myts1)
print(mk_test)

# 2. Coefficient of Variation
cv <- sd(myts1, na.rm = TRUE) / mean(myts1, na.rm = TRUE)
cat("Coefficient of Variation:", round(cv, 3), "\n")


# Convert ts object to numeric vector
myts1 <- as.numeric(myts1)




#install.packages("statcomp")
library(statcomp)


opd = ordinal_pattern_distribution(x = myts1, ndemb = 6)

## Compute the permutation entropy
permutation_entropy(opd)






