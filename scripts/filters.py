import numpy as np
import pandas as pd

def doodson_filter(series_hourly):
    """Applies Doodson X0 39-hour filter to isolate non-tidal surge."""

    DOODSON_WEIGHTS = np.array([
        1, 0, 1, 0, 0, 1, 0, 1, 1, 0,
        2, 0, 1, 1, 0, 2, 1, 1, 2, 0,
        2, 1, 1, 2, 0, 1, 1, 0, 2, 0,
        1, 1, 0, 1, 0, 0, 1, 0, 1
    ], dtype=float) / 30.0

    surge = np.convolve(series_hourly.values, DOODSON_WEIGHTS, mode='valid')
    valid_times = series_hourly.index[19:-19]
    surge_series = pd.Series(surge, index=valid_times)
    desurged_series = series_hourly.loc[valid_times] - surge_series

    return desurged_series, surge_series, valid_times
