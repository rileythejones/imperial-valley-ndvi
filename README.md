# Alfalfa greenness near Brawley, 2008–2025

[Read the portfolio post](https://rileythejones.github.io/2026-12-07-brawley-alfalfa/) · [Open the analysis notebook](imperial-valley-ndvi.ipynb)

Near Brawley, median alfalfa greenness fell from 0.503 to 0.334 before the first scheduled irrigation shutoff on August 13, 2024. That was the largest decline between these July satellite periods in 18 years. Using each year’s USDA crop map, greenness was below all 16 pre-program summers by the second observation.

[Browse all seven portfolio figures](figures/).

The notebook shows the satellite observations, crop-selection rules, July and autumn matched-cell checks, and local temperature comparison. The [companion script](portfolio_analysis.py) generates the portfolio figures. To reproduce them, install the packages in `requirements.txt` and run the notebook from the local analysis folder containing the MODIS rasters, USDA crop maps, district schedule summary and NOAA station extract. The notebook and post link to the original data providers.
