"""Rebuild portfolio figures 4–7 and their supporting tables from prepared local inputs."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
import rasterio
from rasterio.crs import CRS
from rasterio.windows import Window, from_bounds
from rasterio.warp import reproject, Resampling, transform, transform_bounds

ROOT = Path(__file__).resolve().parent
DATA, TABLES, FIGURES = (ROOT / folder for folder in ("data", "tables", "figures"))
EVENT_YEAR, MAIN = 2024, 0.80
BASE_YEARS, YEARS = range(2008, 2024), range(2008, 2026)
DAYS = range(1, 354, 16)
DARK, MUTED, TEAL = "#193f37", "#536960", "#08786b"


def read_window(year, day, band):
    """Read one MODIS composite and verify its day-of-year tag."""
    with rasterio.open(DATA / "modis" / f"{year}-{band}.tif") as src:
        slot = DAYS.index(day) + 1
        if src.tags(slot).get("DOY") != str(day):
            raise ValueError(f"Unexpected composite in {src.name}, band {slot}")
        return src.read(slot, masked=True).filled(-9999)


def alfalfa_cover(year, reference):
    """Average USDA alfalfa classifications over each native MODIS cell."""
    with rasterio.open(DATA / f"cdl-{year}.tif") as src:
        if src.tags().get("crop_year") != str(year):
            raise ValueError(f"Incorrect crop year in {src.name}")
        bounds = transform_bounds(reference.crs, src.crs, *reference.bounds, densify_pts=41)
        rough = from_bounds(*bounds, transform=src.transform)
        x0, y0 = np.floor([rough.col_off, rough.row_off]).astype(int) - 2
        x1, y1 = np.ceil([rough.col_off + rough.width, rough.row_off + rough.height]).astype(int) + 2
        window = Window(x0, y0, x1 - x0, y1 - y0)
        if window.intersection(Window(0, 0, src.width, src.height)) != window:
            raise ValueError(f"Crop map does not cover the sample in {year}")
        cover = np.zeros(reference.shape, dtype="float32")
        reproject((src.read(1, window=window, masked=True).filled(0) == 36).astype("uint8"), cover,
                  src_transform=src.window_transform(window), src_crs=src.crs,
                  dst_transform=reference.transform, dst_crs=reference.crs, resampling=Resampling.average)
    return cover


def plot_july_ranking(july_results):
    """Rank the July change using the alfalfa mapped in each year."""
    ranked = july_results.sort_values("change_in_group_median").reset_index(drop=True)
    typical = ranked.loc[ranked.year.isin(BASE_YEARS), "change_in_group_median"].median()
    fig, ax = plt.subplots(figsize=(8.2, 6.2), layout="constrained")
    for pos, row in ranked.iterrows():
        color = TEAL if row.year == EVENT_YEAR else "#72867e"
        ax.hlines(pos, row.change_in_group_median, 0, color=color, lw=2)
        ax.scatter(row.change_in_group_median, pos, c=color, s=52, zorder=3)
    ax.axvline(typical, ls="--", lw=1.5, color="#925127", label=f"2008–2023 median change   {typical:.3f}")
    ax.set_yticks(range(len(ranked)), ranked.year.astype(str))
    ax.invert_yaxis()
    ax.set(xlim=(-.19, .004), xlabel="Change in median NDVI for land mapped as alfalfa in each year")
    ax.set_title("2024 had the largest July decline in 18 years", loc="left", fontsize=17, weight="bold", color=DARK, pad=12)
    ax.get_yticklabels()[0].set_weight("bold")
    ax.get_yticklabels()[0].set_color(TEAL)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(length=0, pad=6)
    ax.legend(loc="lower left", frameon=False, fontsize=10)
    fig.savefig(FIGURES/"04-july-ranking.png", dpi=170, facecolor="white")
    plt.close(fig)


def map_july_change(reference, crop_mask):
    """Map later minus earlier NDVI for cells with good readings on both July dates."""
    utm = CRS.from_epsg(32611)
    grid, native_crs, shape = reference.transform, reference.crs, reference.shape
    bx, by = transform("EPSG:4326", utm, [-115.53], [32.98])
    early_2024 = read_window(EVENT_YEAR, 193, "ndvi")
    late_2024 = read_window(EVENT_YEAR, 209, "ndvi")
    matched = crop_mask.copy()
    for day, raw in [(193, early_2024), (209, late_2024)]:
        matched &= (read_window(EVENT_YEAR, day, "pixel_reliability") == 0) & (raw >= -2000) & (raw <= 10000)
    change = np.full(shape, np.nan)
    change[matched] = (late_2024[matched].astype("int32") - early_2024[matched].astype("int32")) / 10000

    def projected_grid(rows, cols):
        """Convert native-grid indices to UTM coordinates in kilometers."""
        xs, ys = grid * (cols, rows)
        eastings, northings = transform(native_crs, utm, xs.ravel(), ys.ravel())
        return np.array(eastings).reshape(rows.shape) / 1000, np.array(northings).reshape(rows.shape) / 1000

    rows, cols = np.indices(shape)
    centers_x, centers_y = projected_grid(rows + .5, cols + .5)
    town_x, town_y = bx[0] / 1000, by[0] / 1000
    north_side, east_side = centers_y >= town_y, centers_x >= town_x
    sectors = {"Whole sample": matched, "Northwest": matched & north_side & ~east_side,
               "Northeast": matched & north_side & east_side, "Southwest": matched & ~north_side & ~east_side,
               "Southeast": matched & ~north_side & east_side}
    rows_out = []
    for label, mask in sectors.items():
        values = change[mask]
        rows_out.append(dict(area=label, matched_cells=len(values), decreased=int((values < 0).sum()),
                             unchanged=int((values == 0).sum()), increased=int((values > 0).sum()),
                             fraction_decreased=(values < 0).mean(), median_cell_change=np.median(values)))
    spatial = pd.DataFrame(rows_out)
    spatial.to_csv(TABLES/"july-2024-spatial-change.csv", index=False)

    rows, cols = np.indices((shape[0] + 1, shape[1] + 1))
    edges_x, edges_y = projected_grid(rows, cols)
    fig, ax = plt.subplots(figsize=(8.6, 6.2), layout="constrained")
    ax.set_facecolor("#e9edeb")
    palette = LinearSegmentedColormap.from_list("July change", ["#903411", "#d78449", "#fff9ec", "#66b3a3", "#005653"])
    mesh = ax.pcolormesh(edges_x, edges_y, change, cmap=palette, vmin=-.4, vmax=.4, shading="flat", rasterized=True)
    for x_edge, y_edge in [(edges_x[0], edges_y[0]), (edges_x[-1], edges_y[-1]),
                           (edges_x[:, 0], edges_y[:, 0]), (edges_x[:, -1], edges_y[:, -1])]:
        ax.plot(x_edge, y_edge, color="#a4afa8", lw=.8)
    ax.scatter(town_x, town_y, c=DARK, edgecolor="white", linewidth=1, s=42)
    ax.annotate("Brawley", (town_x, town_y), xytext=(5, 5), textcoords="offset points", color=DARK,
                bbox=dict(facecolor="white", alpha=.9, edgecolor="none", pad=1.5))
    ax.set_aspect("equal")
    ax.set(xlabel="UTM easting (km)", ylabel="UTM northing (km)")
    ax.set_title("Where alfalfa lost greenness near Brawley", loc="left", color=DARK, fontsize=16, weight="bold", pad=23)
    ax.text(0, 1.012, "July 11–26 to July 27–August 11, 2024  |  Gray areas have no matched alfalfa reading",
            transform=ax.transAxes, fontsize=9, color=MUTED)
    bar = fig.colorbar(mesh, ax=ax, orientation="horizontal", shrink=.78, pad=.10, aspect=40,
                       extend="both", ticks=[-.4, -.2, 0, .2, .4])
    bar.set_label("Change in NDVI (later minus earlier)")
    fig.savefig(FIGURES/"05-july-change-map.png", dpi=185, facecolor="white")
    plt.close(fig)


def plot_july_heat(july_results):
    """Fit the temperature comparison on 2008–2023 and evaluate 2024 separately."""
    daily_records = []
    for line in (DATA/"imperial-airport-july-tmax.dly").read_text(encoding="ascii").splitlines():
        assert line[:11] == "USW00003144" and line[15:21] == "07TMAX"
        year = int(line[11:15])
        for day in range(1, 32):
            start = 21 + 8 * (day - 1)
            value = int(line[start:start + 5])
            quality_flag = line[start + 6]
            temperature = value / 10 if value != -9999 and quality_flag == " " else np.nan
            daily_records.append((year, day, temperature))
    daily = pd.DataFrame(daily_records, columns=["year", "day", "tmax_c"]).pivot(index="day", columns="year", values="tmax_c")
    assert list(daily.columns) == list(YEARS)
    common_days = daily.dropna()
    weather = pd.DataFrame({"valid_days": daily.count(), "mean_tmax_c": daily.mean().where(daily.count() >= 25),
                            "common_days": len(common_days), "common_days_tmax_c": common_days.mean()})
    weather = weather.join(july_results.set_index("year")["change_in_group_median"], validate="one_to_one")
    fits = []
    for metric in ["mean_tmax_c", "common_days_tmax_c"]:
        train = weather.loc[list(BASE_YEARS)].dropna(subset=[metric, "change_in_group_median"])
        slope, intercept = np.polyfit(train[metric], train.change_in_group_median, 1)
        prediction = slope * weather.loc[EVENT_YEAR, metric] + intercept
        fits.append(dict(metric=metric, baseline_years=len(train), slope_ndvi_per_c=slope, intercept=intercept,
                         pearson_r=train[metric].corr(train.change_in_group_median), predicted_2024=prediction,
                         observed_minus_predicted=weather.loc[EVENT_YEAR, "change_in_group_median"] - prediction))
    fits = pd.DataFrame(fits).set_index("metric")
    weather.to_csv(TABLES/"july-temperature-and-ndvi.csv")
    fits.to_csv(TABLES/"july-temperature-fit.csv")

    fig, ax = plt.subplots(figsize=(8.4, 5), layout="constrained")
    base = weather.loc[list(BASE_YEARS)]
    ax.scatter(base.mean_tmax_c, base.change_in_group_median, c="#788b81", s=50, label="2008–2023")
    fit = fits.loc["mean_tmax_c"]
    xline = np.linspace(base.mean_tmax_c.min(), weather.mean_tmax_c.max(), 90)
    ax.plot(xline, fit.intercept + fit.slope_ndvi_per_c * xline, color="#57695f", ls="--", label="2008–2023 fit")
    for year, color, marker in [(2024, TEAL, "D"), (2025, "#875328", "s")]:
        x, y = weather.loc[year, ["mean_tmax_c", "change_in_group_median"]]
        ax.scatter(x, y, c=color, s=75, marker=marker, label=str(year), zorder=4)
    for year, dx, dy in [(2024,-35,0),(2023,-33,5),(2013,6,-2),(2009,-30,-13)]:
        x, y = weather.loc[year, ["mean_tmax_c", "change_in_group_median"]]
        ax.annotate(str(year), (x,y), xytext=(dx,dy), textcoords="offset points", fontsize=10, color=DARK)
    ax.set(xlabel="July mean daily maximum temperature at Imperial County Airport (°C)",
           ylabel="July change in median NDVI (each year's alfalfa)", ylim=(-.19, .0))
    ax.set_title("Two very hot Julys had very different declines", loc="left", fontsize=16, weight="bold", color=DARK, pad=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=.18)
    ax.legend(frameon=False, loc="lower left", ncol=2, fontsize=9)
    fig.savefig(FIGURES/"06-july-heat.png", dpi=175, facecolor="white")
    plt.close(fig)


def check_crop_history(reference, crop_mask):
    """Repeat the seasonal comparisons on alfalfa mapped in all three years, 2022–2024."""
    persistent = crop_mask.copy()
    for year in (2022, 2023):
        persistent &= alfalfa_cover(year, reference) >= MAIN
    persist_rows = []
    for year in YEARS:
        medians = {}
        counts = {}
        for day in (193, 209, 241):
            raw = read_window(year, day, "ndvi")
            keep = persistent & (read_window(year, day, "pixel_reliability") == 0) & (raw >= -2000) & (raw <= 10000)
            counts[day] = int(keep.sum())
            medians[day] = np.median(raw[keep]) / 10000 if counts[day] >= max(5, .2 * persistent.sum()) else np.nan
        persist_rows.append(dict(year=year, eligible_cells=int(persistent.sum()), july_early_n=counts[193],
                                 july_late_n=counts[209], shared_period_n=counts[241], july_early_ndvi=medians[193],
                                 july_late_ndvi=medians[209], july_change=medians[209]-medians[193], shared_period_ndvi=medians[241]))
    recent = pd.DataFrame(persist_rows).set_index("year")
    recent.to_csv(TABLES/"three-year-alfalfa.csv")


def check_annual_crop_maps(reference, event_crop):
    """Compare each year's mapped alfalfa and the land it shares with 2024."""
    def readings(year):
        """Stack the two July readings and the common late-August period after screening."""
        values = []
        for doy in (193, 209, 241):
            raw = read_window(year, doy, "ndvi")
            good = (read_window(year, doy, "pixel_reliability") == 0) & (raw >= -2000) & (raw <= 10000)
            values.append(np.where(good, raw, np.nan))
        return np.stack(values)

    def median(raw, mask):
        """Return scaled median NDVI for the selected cells."""
        return np.nanmedian(raw[mask]) / 10000

    event = readings(EVENT_YEAR)
    annual_rows, paired_rows = [], []
    for year in YEARS:
        crop = alfalfa_cover(year, reference) >= MAIN
        obs = readings(year) if year != EVENT_YEAR else event
        good = np.isfinite(obs)
        annual = dict(year=year, eligible_cells=int(crop.sum()))
        for idx, period in enumerate(("july_early", "july_late", "late_august")):
            keep = crop & good[idx]
            if keep.sum() < max(5, .20 * crop.sum()):
                raise ValueError(f"Insufficient coverage for {year}, {period}")
            annual[period + "_n"] = int(keep.sum())
            annual[period + "_ndvi"] = median(obs[idx], keep)
        annual["july_change"] = annual["july_late_ndvi"] - annual["july_early_ndvi"]
        annual_rows.append(annual)
        if year == EVENT_YEAR:
            continue
        overlap = crop & event_crop
        july = overlap & np.all(good[:2] & np.isfinite(event[:2]), axis=0)
        august = overlap & good[2] & np.isfinite(event[2])
        if min(july.sum(), august.sum()) < max(5, .20 * overlap.sum()):
            raise ValueError(f"Insufficient matched observations for {year}")
        paired_rows.append(dict(year=year, mapped_in_both=int(overlap.sum()), july_matched_n=int(july.sum()),
                                july_change_year=median(obs[1], july)-median(obs[0], july),
                                july_change_2024=median(event[1], july)-median(event[0], july),
                                late_august_matched_n=int(august.sum()), late_august_ndvi_year=median(obs[2], august),
                                late_august_ndvi_2024=median(event[2], august)))
    annual = pd.DataFrame(annual_rows)
    annual.to_csv(TABLES/"annual-alfalfa.csv", index=False, float_format="%.5f")
    pd.DataFrame(paired_rows).to_csv(TABLES/"alfalfa-matched-to-2024.csv", index=False, float_format="%.5f")
    return annual


def plot_crop_baselines(annual):
    """Compare each historical crop selection with the same three 2024 readings."""
    from matplotlib.lines import Line2D
    fixed = pd.read_csv(TABLES / "seasonal-ndvi-and-coverage.csv")
    fixed = fixed[(fixed.group_2024 == "Alfalfa") & (fixed.minimum_cover == MAIN) & fixed.year.isin(BASE_YEARS)]
    baseline = annual[annual.year.isin(BASE_YEARS)]
    event = annual.set_index("year").loc[EVENT_YEAR]
    periods = [(193, "july_early_ndvi"), (209, "july_late_ndvi"), (241, "late_august_ndvi")]
    fig, ax = plt.subplots(figsize=(9, 4.6), layout="constrained")
    colors = ["#85877d", "#a8542c"]
    for pos, (day, col) in enumerate(periods):
        y = 2-pos
        groups = (fixed.loc[fixed.doy == day, "median_ndvi"], baseline[col])
        for values, offset, color in zip(groups, (.14, -.14), colors):
            ax.hlines(y+offset, values.min(), values.max(), color=color, lw=3)
            ax.scatter(values, np.full(len(values), y+offset), facecolor="white", edgecolor=color, s=22, zorder=3)
            ax.scatter(values.median(), y+offset, marker="|", color=color, s=160, lw=2, zorder=4)
        ax.scatter(event[col], y, color=TEAL, marker="D", s=80, zorder=5)
    ax.set_yticks((2,1,0), ["July 11–26", "July 27–August 11", "August 28–September 12"])
    ax.set(xlim=(.18,.70), ylim=(-.48,2.5), xlabel="Median greenness (NDVI)")
    ax.set_title("What counted as alfalfa changed the comparison", loc="left", color=DARK,
                 weight="bold", fontsize=17, pad=12)
    handles = [Line2D([],[],color=c, marker="o", markerfacecolor="white", label=l) for c,l in
               zip(colors, ["Same locations as in 2024", "Alfalfa in each earlier year"])]
    handles.append(Line2D([],[],color=TEAL,marker="D",ls="",label="2024"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0,-.18), ncol=3, frameon=False, fontsize=9)
    ax.grid(axis="x", alpha=.16)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.tick_params(axis="y",length=0)
    fig.savefig(FIGURES / "07-crop-baselines.png", dpi=180, facecolor="white")
    plt.close(fig)


def main():
    """Rebuild the portfolio figures and crop-history, spatial and temperature tables."""
    with rasterio.open(DATA / "modis" / "2024-ndvi.tif") as reference:
        crop_mask = alfalfa_cover(EVENT_YEAR, reference) >= MAIN
        map_july_change(reference, crop_mask)
        check_crop_history(reference, crop_mask)
        annual = check_annual_crop_maps(reference, crop_mask)
    july = annual.rename(columns={"july_change":"change_in_group_median"})
    plot_july_ranking(july)
    plot_july_heat(july)
    plot_crop_baselines(annual)


if __name__ == "__main__":
    main()
