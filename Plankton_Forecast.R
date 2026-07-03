### convert the set into simple ts object 

myts = ts(PT_Sundarban, start = c(1997,9), frequency = 12)
myts

## check for the missing values that is NA values

summary(myts)
plot(myts)

### missing data handling ## fill the missing data by na.interp()

library(forecast)
myts1 = na.interp(myts) ### fill the NA values by interpolation
myts1
summary(myts1)
plot(myts1)

## check for stationarity
library(tseries)

adf.test(myts1) 

library(forecast)
library(ggplot2)
library(forecastHybrid)

# Hybrid model (already fitted)
hybrid_model3 <- hybridModel(myts1,
                             weights = "insample.errors",
                             errorMethod = "MASE",
                             models = "aefns")

# Forecast 24 steps ahead
hm3_forecast <- forecast(hybrid_model3, h = 24)
plot(hm3_forecast)

# Extract fitted and forecast values
fitted_vals <- fitted(hybrid_model3)
forecast_vals <- hm3_forecast$mean
time_vals <- time(myts1)

# Combine observed and fitted data into one dataframe
df <- data.frame(
  Time = c(time_vals, time(hm3_forecast$mean)),
  Observed = c(as.numeric(myts1), rep(NA, length(hm3_forecast$mean))),
  Fitted = c(as.numeric(fitted_vals), rep(NA, length(hm3_forecast$mean))),
  Forecast = c(rep(NA, length(myts1)), as.numeric(hm3_forecast$mean)),
  Lo80 = c(rep(NA, length(myts1)), as.numeric(hm3_forecast$lower[, 1])),
  Hi80 = c(rep(NA, length(myts1)), as.numeric(hm3_forecast$upper[, 1])),
  Lo95 = c(rep(NA, length(myts1)), as.numeric(hm3_forecast$lower[, 2])),
  Hi95 = c(rep(NA, length(myts1)), as.numeric(hm3_forecast$upper[, 2]))
)

# Plot observed, fitted, and forecast with confidence intervals
#x_min <- 1997
#x_max <- 2025 + 29/12


ggplot(df, aes(x = Time)) +
  geom_line(aes(y = Observed, color = "Observed"), linewidth = 0.8) +
  geom_line(aes(y = Fitted, color = "Fitted"), linewidth = 0.8, linetype = "dashed") +
  geom_line(aes(y = Forecast, color = "Forecast"), linewidth = 1) +
  geom_ribbon(aes(ymin = Lo95, ymax = Hi95, fill = "95% CI"), alpha = 0.2) +
  geom_ribbon(aes(ymin = Lo80, ymax = Hi80, fill = "80% CI"), alpha = 0.3) +
  #scale_x_continuous(limits = c(x_min, x_max), breaks = seq(1997, 2025, by = 2)) +
  labs(
    title = "Plankton Biomass Forecast in Vembanad Estuary",
    subtitle = "Forecast with 80% and 95% Confidence Intervals",
    x = "Time",
    y = "Plankton Biomass",
    color = "Series",
    fill = "Confidence Intervals"
  ) +
  scale_color_manual(values = c(
    "Observed" = "green",
    "Fitted"   = "blue",
    "Forecast" = "red"
  )) +
  scale_fill_manual(values = c(
    "80% CI" = "skyblue",
    "95% CI" = "yellow"
  )) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  )








