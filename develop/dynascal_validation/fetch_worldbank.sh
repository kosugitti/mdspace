#!/bin/sh
# 世界銀行 WDI の指標を API から取る(worldbank.R の入力・data/ はリポジトリに入れない)
cd "$(dirname "$0")" && mkdir -p data && cd data
for ind in SP.DYN.LE00.IN SP.DYN.TFRT.IN SP.DYN.IMRT.IN SP.URB.TOTL.IN.ZS NY.GDP.PCAP.PP.KD; do
  curl -s -m 60 -o "wb_${ind}.json" "https://api.worldbank.org/v2/country/all/indicator/${ind}?date=1990:2020&format=json&per_page=20000"
done
curl -s -m 60 -o wb_countries.json "https://api.worldbank.org/v2/country?format=json&per_page=400"
