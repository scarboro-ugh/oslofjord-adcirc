import datetime

from fort61analysis import Fort61Analysis
from fort63 import Fort63

gauge_station_nums = [8,6,7]
labels = {
    8:'Viker',
    6:'Oscarsborg',
    7:'Oslo'
}
station_coords = {
    8:(59.033739, 10.954232),
    6:(59.677365, 10.606997),
    7:(59.899075, 10.710473)
}
nodes = {
    8: 5984726, # 0.546 km
    6: 5841654, # 21.1 km
    7: 5841654  # 45.9 km
}

def extract_stofs_data(starttime, station_coords, days=1):
    # extract stofs data at each gauge location

    stofstimes = {}
    stofselevs = {}

    date_str = starttime.strftime('%Y%m%d%H')

    # First, calculate the closest STOFS mesh nodes
    #with Fort63(f'/Users/ms/workspace/work/oslofjord/mesh/hans_f63/stofs_{date_str}.63.nc') as stofs_f63:
    #    for station in station_coords.keys():
    #        # find lat, lon from fort.14
    #        nodes[station] = stofs_f63.find_closest_node(station_coords[station], node_range=(5800000, 6200000))
    #        print(f'Closest node to {labels[station]}: {nodes[station]} ^^dist')
        
    # Then, extract the timeseries for each relevant fort.63 file
    for station in station_coords.keys():
        stofstimes[station] = []
        stofselevs[station] = []
        for i in range(days*4+1):
            date = starttime + datetime.timedelta(hours=i*6)
            date_str = date.strftime('%Y%m%d%H')

            #with Fort63(f'/Users/ms/workspace/work/oslofjord/mesh/hans_f63/stofs_{date_str}.63.nc') as stofs_f63:
            #with Fort63(f'/scratch2/05112/mattscar/hans_f63/stofs_{date_str}.63.nc') as stofs_f63:
            with Fort63(f'../../hans_f63/stofs_{date_str}.63.nc') as stofs_f63:
                times, elevs = stofs_f63.get_timeseries_elev_at_node(nodes[station])
                stofstimes[station] += times
                stofselevs[station] += elevs

    stofstimes_tz = []
    for time in stofstimes[6]:
        stofstimes_tz.append(time + datetime.timedelta(hours=3))

    return stofstimes_tz, stofselevs

def main():
    # hans only 
    starttime = datetime.datetime(2023, 8, 7, 0, 0, 0, tzinfo=datetime.timezone.utc)
    f = Fort61Analysis(starttime, 'hans', 'stofs', gauge_station_nums, labels)

    # gather extra data from the STOFS-2D-Global Model at the gauges
    stofstimes, stofselevs = extract_stofs_data(starttime, station_coords, days=3)
    f.plot_stofs(stofstimes, stofselevs, met=True)

    f.calculate_rmse()
    #f.plot_rmse()

    f.harmonic_analysis()

    return

if __name__ == '__main__':
    main()
