import datetime
from fort61analysis import Fort61Analysis

gauge_station_nums = [8,6,7]
labels = {
    8:'Viker',
    6:'Oscarsborg',
    7:'Oslo'
}

def main():

    # hans only 
    starttime = datetime.datetime(2023, 8, 7, 0, 0, 0, tzinfo=datetime.timezone.utc) # maybe no tz shift on this one
    f = F61Analysis(starttime, 'hans', 'stofs', gauge_station_nums, labels)

    f.calculate_rmse()
    f.plot_gauges()
    f.plot_stofs()
    f.savefig()
    #f.plot_rmse()

    return

if __name__ == '__main__':
    main()
