import argparse
import datetime
from fort61analysis import Fort61Analysis

gauge_station_nums = {
    'hans': [8,6,7],
    'sept2022':[31,29,30],
    'jan2025':[31,29,30],
    'jul2025':[31,29,30]
}
labels = {
    'hans': {8:'Viker',6:'Oscarsborg',7:'Oslo'},
    'sept2022': {31:'Viker',29:'Oscarsborg',30:'Oslo'},
    'jan2025': {31:'Viker',29:'Oscarsborg',30:'Oslo'},
    'jul2025': {31:'Viker',29:'Oscarsborg',30:'Oslo'}
}
starttimes = {
    'sept2022' : datetime.datetime(2022, 9, 5, 0, 0, 0, tzinfo=datetime.timezone.utc), # maybe no tz shift on this one
    'hans'     : datetime.datetime(2023, 8, 7, 0, 0, 0, tzinfo=datetime.timezone.utc), # maybe no tz shift on this one
    'jan2025'  : datetime.datetime(2025, 1, 1, 0, 0, 0, tzinfo=datetime.timezone.utc),
    'jul2025'  : datetime.datetime(2025, 7, 1, 0, 0, 0, tzinfo=datetime.timezone.utc)
}

def main():

    for period in starttimes.keys():
        print(f'starting {period}')
        f = Fort61Analysis(starttimes[period], period, 'major8', gauge_station_nums[period], labels[period])
        f.calculate_rmse()
        f.plot_gauges(showgauge=False)
        f.harmonic_analysis()
        f.plot_gauges_with_residuals()

        if period in ['jan2025', 'jul2025']:
            print('    starting fjordos')
            g = Fort61Analysis(starttimes[period], period, 'fjordos', gauge_station_nums[period], labels[period])
            g.calculate_rmse()
            g.plot_gauges(showgauge=False)
            g.harmonic_analysis()
            g.plot_gauges_with_residuals()

            print('    starting all')
            h = Fort61Analysis(starttimes[period], period, 'all', gauge_station_nums[period], labels[period])
            h.calculate_rmse()
            h.plot_gauges(showgauge=False)
            h.harmonic_analysis()
            h.plot_gauges_with_residuals()


    return

if __name__ == '__main__':
    main()
