import geopy.distance

from datetime import datetime, timedelta
from netCDF4 import Dataset 

class Fort63:
    def __init__(self, filename):
        self.filename = filename
        self.data = Dataset(filename, 'r', format="NETCDF4")
        self.inittime = datetime.strptime(' '.join(self.data.variables['time'].units.split()[2:4]), '%Y-%m-%d %H:%M:%S')
        self.num_nodes = self.data.variables['x'].shape[0]
        
        self.times = {}
        for i in range(6):
            delta = timedelta(seconds=int(self.data.variables['time'][i].data))
            self.times[i] = self.inittime + delta

    def find_closest_node(self, point, node_range=None):
        # finds the closest stofs node number to a point
        # 
        # args:
        #     point (tuple(float, float)): coordinates (latitude and longitude) of a point in degrees
        #     node_range (tuple(int, int)): node number range to search between
        #
        # returns:
        #     node (int): nearest stofs node number

        # calculate distances and select the shortest one
        min_distance = 1000
        best_node = 0
        coord = None

        if node_range:
            node_range = range(node_range[0], node_range[1])
        else:
            node_range = range(1, self.num_nodes + 1)

        for node in node_range:
            lon = self.data.variables['x'][node].data
            lat = self.data.variables['y'][node].data

            # don't bother calculating if not in this range
            if not (lon > 9.5 and lon < 11.5):
                continue
            if not (lat > 58.5 and lat < 59.5):
                continue

            dist = geopy.distance.distance(point, (lat, lon)).km
            if dist < min_distance:
                min_distance = dist
                best_node = node
                coord = (lat,lon)
                #print(dist, best_node)

        print(f'Distance = {min_distance}')
        #print(f'Coordinates: {coord}')
        return best_node


    def get_timeseries_elev_at_nodes(self, nodestring):
        # returns elevations at a nodestring for a time series

        timeseries = {}
        for time_index, time in self.times.items():
            timeseries[time] = {}
            for node in nodestring:
                timeseries[time][node] = self.data.variables['zeta'][time_index][int(node)]

        return timeseries

    def get_timeseries_elev_at_node(self, node):
        # returns elevations at a single nodestring for the whole timespan

        timelist = []
        elevlist = []

        for time_index, time in self.times.items():
            timelist.append(time)
            elevlist.append(self.data.variables['zeta'][time_index][int(node)])

        return timelist, elevlist

    def cleanup(self):
        self.data.close()

    def __enter__(self):
        return self
    def __exit__(self, exc_type, exc_val, exc_tb):
        self.data.close()
        del self.data
        del self.filename
        del self.inittime
        del self.num_nodes
        del self.times

