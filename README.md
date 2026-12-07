# Alfalfa greenness near Brawley, 2008–2025

[Read the portfolio post](https://rileythejones.github.io/2026-12-07-brawley-alfalfa/) · [Open the analysis notebook](imperial-valley-ndvi.ipynb)

Near Brawley, median alfalfa greenness fell from 0.503 to 0.334 before the first scheduled irrigation shutoff on August 13, 2024. That was the largest decline between these July satellite periods in 18 years. Using each year’s USDA crop map, greenness was below all 16 pre-program summers by the second observation.

[Browse all seven portfolio figures](figures/).

The notebook builds the study-area map and both seasonal charts (figures 1–3 in the repository). Its final code cell calls the [companion script](portfolio_analysis.py) to build figures 4–7 and write the crop-history, spatial, and weather checks to `tables/`.

## Running the notebook

The saved notebook and figures can be viewed directly on GitHub. A fresh clone also needs the prepared local inputs below to rerun the analysis. The Sources section at the end of the [notebook](imperial-valley-ndvi.ipynb) links to the original records.

| Path from the repository root | Expected contents |
| --- | --- |
| `data/modis/{year}-ndvi.tif` and `data/modis/{year}-pixel_reliability.tif` | Two GeoTIFFs per year, 2008–2025, on the same 157 × 157 Brawley grid. Each has 23 bands tagged `DOY`, from 1 through 353 in steps of 16. |
| `data/cdl-{year}.tif` | One single-band USDA crop-class raster per year, 2008–2025, covering the MODIS grid, with a `crop_year` tag. |
| `data/iid-2024-schedules.csv` | The district register grouped by crop and scheduled dates. Columns are `crop`, `start`, `end`, `entries`, and `acres`. |
| `data/imperial-airport-july-tmax.dly` | The 18 original fixed-width July `TMAX` lines for 2008–2025 from NOAA station `USW00003144`. Keep the daily quality flags and spacing. |

From the repository root, install the dependencies with `python -m pip install -r requirements.txt`. Open the notebook in Jupyter or VS Code with that Python environment and run all cells in order. The early cells create the seasonal table that the final cell reads.
