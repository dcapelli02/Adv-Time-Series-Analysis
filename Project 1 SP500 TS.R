### Libraries ###
library(CADFtest)
library(zoo)
library(forecast)
library(vars)
library(fGarch)
library(urca)


#### 0. Data Preparation ####

## Data for the prices
## see the Python file on the GitHub repo

data <- read.csv("C:/Users/Daniele/Desktop/2025 - 26 Primo Semestre/Advanced Time Series Analysis/AAPL_SP500_NASDAQ_last10years.csv")

## Filter for 2014-2020 (more or less)
data_rist <- data[144:427, ]
sp500_ts <- ts(data_rist$SP500, frequency = 52, start = c(2014, 1))
nasdaq_ts <- ts(data_rist$NASDAQ, frequency = 52, start = c(2014, 1))
djones_ts <- ts(data_rist$DOWJONES, frequency = 52, start = c(2014, 1))

#### 1. Data Visualization ####

## Initial plot
ts.plot(sp500_ts, main = "S&P500 Price", ylab = "", xlab = "Year")
acf(sp500_ts, main = "Correlogram of S&P500")
pacf(sp500_ts, main = "Partial Correlogram of S&P500")

## So clearly from the plot the series is not I(0)
## But let us test it formally 

max.lag <- round(sqrt(length(sp500_ts)))
CADFtest(sp500_ts, type= "drift", criterion= "BIC", max.lag.y=max.lag)
## --> clearly not stationary
CADFtest(sp500_ts, type= "trend", criterion= "BIC", max.lag.y=max.lag)
## There seems not to be a proper trend neither let us try with log differences
## It could make sense to go into differences

## Also it seems that it does not make sense to take into consideration seasonality effects

lsp500_ts <- diff(log(sp500_ts))
ts.plot(lsp500_ts, main = "Log-Diff of S&P 500", ylab = "", xlab = "Year")
## Seems really good
acf(lsp500_ts, main = "ACF of log-difference")
pacf(lsp500_ts, main = "PACF of log-difference")

CADFtest(lsp500_ts, type= "drift", criterion= "BIC", max.lag.y=max.lag)
CADFtest(lsp500_ts, type= "trend", criterion= "BIC", max.lag.y=max.lag)
## Yes logdiff is stationary

Box.test(lsp500_ts, lag = max.lag, type = "Ljung-Box")
## Actually it seems a white noise --> quite common in financial stock values

#### 2. UNIVARIATE ANALYSIS ####

acf(lsp500_ts, main = "ACF Log-Diff")
pacf(lsp500_ts, main = "PACF Log-Diff")

## It seems a good idea to start from an ARIMA(0,1,0)

model0 <- arima(log(sp500_ts),
                order = c(0, 1, 0),
                #seasonal = list(order = c(1, 0, 1), period = 7)
)

## Then try an ARMA(1,1) on differences

model1 <- arima(log(sp500_ts),
                order = c(1, 1, 1),
                #seasonal = list(order = c(1, 0, 1), period = 7)
)

model1$coef
diag(sqrt(model1$var.coef))

## Significance
model1$coef / diag(sqrt(model1$var.coef))  ##ok

## Now study the residuals
plot(model1$residuals)
acf(model1$residuals)
pacf(model1$residuals)

Box.test(model1$residuals, lag = max.lag, type = "Ljung-Box")
## White noise --> ok

### Let us see if it makes sense to improve the results
## First of all it doesn't seem that we have seasonality
## So just consider different orders in the AR and the MA part

model2 <- arima(log(sp500_ts),
                order = c(1, 1, 2),
                #seasonal = list(order = c(1, 0, 1), period = 7)
)

model2$coef
diag(sqrt(model2$var.coef))

## Significance
model2$coef / diag(sqrt(model2$var.coef))  ## no term MA2

### Another tentative
model2 <- arima(log(sp500_ts),
                order = c(2, 1, 1),
                #seasonal = list(order = c(1, 0, 1), period = 7)
)

model2$coef
diag(sqrt(model2$var.coef))

## Significance
model2$coef / diag(sqrt(model2$var.coef))  ## NO

### So model0 and model1 seem reasonable
### Compare them via Diebold Mariano test

y <- sp500_ts
S = round(0.75*length(y))
h=1
error1.h<-c()
for (i in S:(length(y)-h))
{
  mymodel.sub <- arima(log(y[1:i]), order = c(0,1,0), seasonal=c(0,0,0))
  predict.h<-predict(mymodel.sub, n.ahead=h)$pred[h]
  error1.h<-c(error1.h,y[i+h]-predict.h)
}
error2.h<-c()
for (i in S:(length(y)-h))
{
  mymodel.sub <- arima(log(y[1:i]), order = c(1,1,1), seasonal=c(0,0,0))
  predict.h<-predict(mymodel.sub,n.ahead=h)$pred[h]
  error2.h<-c(error2.h,y[i+h]-predict.h)
}

MAE1 <- mean(abs(error1.h))
MAE2 <- mean(abs(error2.h))

dm.test(error1.h,error2.h,h=h,power=1)

## No statistical predictive difference --> use ARIMA(0,1,0) as more parsimonious

### Go back to model1

## Let us look at the squared residuals
ts.plot(model0$residuals)
ts.plot(model0$residuals^2, main = "Squared Residuals")
par(mfrow = c(1, 2), mar = c(3, 2, 3, 1))
acf(model0$residuals, main = "Residuals", ylab = "")
acf(model0$residuals^2, main = "Residuals^2", ylab = "")
dev.off()
pacf(model0$residuals^2, main = "Partial Correlogram of Squared Residuals")

## Not many correlations (maybe at lag 1 both in the ACF and PACF)

### Try (G)ARCH approach since financial time series

## Start with ARCH
fit_garch <- garchFit(~garch(1, 0), data = lsp500_ts, cond.dist = "QMLE")
summary(fit_garch)
## Box tests are ok, but it seems parameters not significant
plot(fit_garch)

## Try GARCH(1,1) --> more classical model in financial context
fit_garch1 <- garchFit(~garch(1, 1), data = lsp500_ts)
summary(fit_garch1)
plot(fit_garch1)

## Ljung-Box test ok
## Normality assumption not (usual) --> QMLE

## Try GARCH(1,1) but with QMLE
fit_garch2 <- garchFit(~garch(1, 1), data = lsp500_ts, cond.dist = "QMLE")
summary(fit_garch2)
## Still parameter seem not to be significant, but ACF of squared residuals look good
plot(fit_garch2)

## Try GARCH(1,2) but with QMLE (just out of curiosity) --> we can stop before
fit_garch3 <- garchFit(~garch(1, 2), data = lsp500_ts, cond.dist = "QMLE")
summary(fit_garch3)
## Coefficients not significant


#### PREDICTION ARMA
myforecastARMA <- predict(model1,n.ahead=26) # sei mesi
expected<-myforecastARMA$pred
lower<-myforecastARMA$pred-qnorm(0.975)*myforecastARMA$se
upper<-myforecastARMA$pred+qnorm(0.975)*myforecastARMA$se
plot.ts(log(sp500_ts), xlim = c(2015, 2020), ylab = "",
        ylim = c(2.5, 5.5),
        xlab = "Year", main = "Forecast with ARIMA(1,1,1)")
time_fc <- time(expected)
abline(v = min(time_fc), lty = 2, col = "gray")
lines(expected,col="red")
lines(lower,col="blue")
lines(upper,col="blue")

### Prediction model0
myforecastARMA <- predict(model0,n.ahead=26) # sei mesi
expected<-myforecastARMA$pred
lower<-myforecastARMA$pred-qnorm(0.975)*myforecastARMA$se
upper<-myforecastARMA$pred+qnorm(0.975)*myforecastARMA$se
plot.ts(log(sp500_ts), xlim = c(2017, 2020), ylab = "",
        ylim = c(3.5, 5.5),
        xlab = "Year", main = "Forecast with ARIMA(0,1,0)")
time_fc <- time(expected)
abline(v = min(time_fc), lty = 2, col = "gray")
lines(expected,col="red")
lines(lower,col="blue")
lines(upper,col="blue")

## Prediction garch

myforecast <- predict(fit_garch2, n.ahead = 26)
expected_garch <- myforecast$meanForecast
lower_garch <- expected_garch - qnorm(0.975)*myforecast$standardDeviation
upper_garch <- expected_garch + qnorm(0.975)*myforecast$standardDeviation
T0 <- end(lsp500_ts)
plot.ts(lsp500_ts, xlim = c(2019, 2021))
lines(ts(expected_garch, start = T0, frequency = 52),col="red")
lines(ts(lower_garch, start = T0, frequency = 52),col="blue")
lines(ts(upper_garch, start = T0, frequency = 52),col="blue")


#### 3. Multivariate Model ####

## Cross-Correlograms
ccf(sp500_ts, nasdaq_ts)
ccf(sp500_ts, djones_ts)

## They seem highly correlated

## Now look at the series

ts.plot(djones_ts, ylab = "", xlab = "Year", main = "Dow Jones")
ts.plot(nasdaq_ts, ylab = "", xlab = "Year", main = "Nasdaq")

## Clearly not stationary --> work in log-differences

ljones_ts <- diff(log(djones_ts))
lnasdaq_ts <- diff(log(nasdaq_ts))

ts.plot(ljones_ts, ylab = "", xlab = "Year", main = "Dow Jones")
ts.plot(lnasdaq_ts, ylab = "", xlab = "Year", main = "Nasdaq")

CADFtest(ljones_ts, type= "drift", criterion= "BIC", max.lag.y=max.lag)
CADFtest(lnasdaq_ts, type= "drift", criterion= "BIC", max.lag.y=max.lag)

## Stationarity --> ok


#### 3a. ADL and Granger Causality ####

mod1 <- lm(lsp500_ts ~ lnasdaq_ts + ljones_ts)
summary(mod1)
## R^2 relatively small, we can do better
ts.plot(mod1$residuals)
acf(mod1$residuals)
pacf(mod1$residuals)
Box.test(mod1$residuals, lag = max.lag, type = "Ljung-Box") 
## not bad but still the R^2 is not high, maybe we can do better?
## residual white noise --> no ARMAX model needed

## ADL Model (lag is chosen randomly at the beginning just to try)
lag <- 3
n <- length(lsp500_ts)
sp.0 <- lsp500_ts[(lag+1):n]
sp.1 <- lsp500_ts[lag:(n-1)]
sp.2 <- lsp500_ts[(lag-1):(n-2)]
sp.3 <- lsp500_ts[(lag-2):(n-3)]


dj.0 <- ljones_ts[(lag+1):n]
dj.1 <- ljones_ts[lag:(n-1)]
dj.2 <- ljones_ts[(lag-1):(n-2)]
dj.3 <- ljones_ts[(lag-2):(n-3)]

nas.0 <- lnasdaq_ts[(lag+1):n]
nas.1 <- lnasdaq_ts[lag:(n-1)]
nas.2 <- lnasdaq_ts[(lag-1):(n-2)]
nas.3 <- lnasdaq_ts[(lag-2):(n-3)]


fit_dlm1 <- lm(sp.0 ~ dj.0 + dj.1 + nas.0 + nas.1)
fit_dlm2 <- lm(sp.0 ~ dj.0 + dj.1 + dj.2 + nas.0 + nas.1 + nas.2)
fit_dlm3 <- lm(sp.0 ~ dj.0 + dj.1 + dj.2 + dj.3 + nas.0 + nas.1 + nas.2 + nas.3)

BIC(fit_dlm1, fit_dlm2, fit_dlm3)

## Take the model 1
summary(fit_dlm1)  ## not significant terms except for dj.0...
acf(fit_dlm1$residuals)
pacf(fit_dlm1$residuals)
Box.test(fit_dlm1$residuals, lag = max.lag, type = "Ljung-Box")
## Not a bad result, but still R^2 not really high

## ADLM Model
fit_adlm1 <- lm(sp.0 ~ dj.0 + dj.1 + sp.1 + nas.0 + nas.1)
fit_adlm2 <- lm(sp.0 ~ dj.0 + dj.1 + dj.2 + sp.1 + sp.2 + nas.0 + nas.1 + nas.2)
fit_adlm3 <- lm(sp.0 ~ dj.0 + dj.1 + dj.2 + dj.3 + sp.1 + sp.2 + sp.3 + nas.0 + nas.1 + nas.2 + nas.3)

BIC(fit_adlm1, fit_adlm2, fit_adlm3)

## Take the model 1
summary(fit_adlm1)  ## still coefficients not significant only dj.0

## Check for Granger causality
fit_adlm_1 <- lm(sp.0 ~ sp.1 + dj.1 + nas.1)
fit_adlm_nox <- lm(sp.0 ~ sp.1)
anova(fit_adlm_1, fit_adlm_nox)

## p-value almost 0.8 --> reject null hypothesis
## --> no Granger causality


#### 3a. VAR Model ####

## First of all we need stationary series to get a VAR model
## We can use log-differences

VARselect(data.frame(lsp500_ts, ljones_ts, lnasdaq_ts),
          lag.max=10,type="const") 
## From BIC criterion take order 1

fit_var1 <- VAR(data.frame(lsp500_ts, ljones_ts, lnasdaq_ts),
                type="const", p=1)
summary(fit_var1)

var1_residuals<-resid(fit_var1)
acf(var1_residuals[,1])
acf(var1_residuals[,2])
acf(var1_residuals[, 3])
ccf(var1_residuals[,1],var1_residuals[,2])
ccf(var1_residuals[,1],var1_residuals[,3])
ccf(var1_residuals[,2],var1_residuals[,3])
## Result seems ok

## Impulse - Response Function
irf_var <- irf(fit_var1,ortho=FALSE,boot=TRUE)
plot(irf_var)


#### 3b. Cointegration and ECM ####

ts.plot(ts(scale(sp500_ts)), ts(scale(nasdaq_ts)), ts(scale(djones_ts)),
        col=c("black","red","blue"))

## Cointegration seems reasonable from a graphical point of view but still
## need to test it formally

fit_coint <- lm(log(sp500_ts) ~ log(djones_ts) + log(nasdaq_ts))
res_fit_coint <- fit_coint$residuals
CADFtest(res_fit_coint,type="drift",criterion="BIC",max.lag.y=max.lag)
## No cointegration

## --> so also no ECM model


#### 3c. VECM ####

logdata <- data.frame(log(sp500_ts), log(nasdaq_ts), log(djones_ts))
VARselect(logdata,lag.max=10,type="const")
## --> select lag 1, which corresponds to K = 1+1 = 2 in the johansen test

## Test for cointegrating equations --> trace test
trace_test<-ca.jo(logdata,type="trace",K=2,ecdet="const",spec="transitory")
summary(trace_test)
## 1 ce

## Test with max eigenvalue test
trace_test1 <- ca.jo(logdata,type="eigen",K=2,ecdet="const",spec="transitory")
summary(trace_test1)
## --> again 1 ce

## Fit the VECM model with 1 ce
fit_vecm<-cajorls(trace_test,r=1)
fit_vecm
