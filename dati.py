import yfinance as yf
import pandas as pd
from datetime import datetime, timedelta

# Take observations in the last 15 years
end = datetime.today()
start = end - timedelta(days=365*15)

# Tickers (I took more series to try different data)
tickers = ["AAPL", "^GSPC", "^IXIC", "XLK", "VGT", "FTEC", "AMZN", "MSFT", "^DJI"]

# Download data
data = yf.download(tickers, start=start, end=end, interval="1d")["Close"]
data = data[data.index.weekday == 0]

data.columns = ["AAPL", "SP500", "NASDAQ", "XLK", "VGT", "FTEC", "AMZN", "MSFT", "DOWJONES"]

print(data.head())

# Save
data.to_csv("AAPL_SP500_NASDAQ_last10years.csv")
print("File salvato: AAPL_SP500_NASDAQ_last10years.csv")