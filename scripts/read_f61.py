from datetime import datetime, timedelta 

class fort61:
    def __init__(self, start_datetime, filename='fort.61'):
        self.filename = filename
        self.start_datetime = start_datetime
        self.sort_data()

    def sort_data(self):
        with open(self.filename, 'r') as f:
            # extract metadata
            heading = f.readline().rstrip().split()
            self.run_description = heading[0]
            self.run_id = heading[1]
            self.mesh_id = heading[2]

            line2 = f.readline().rstrip().split()
            self.num_timesteps = int(line2[0])
            self.num_stations = int(line2[1])
            self.time_between_datapoints = float(line2[2])
            self.timesteps_between_datapoints = int(line2[3])
            self.record_type = int(line2[4])
            
            # initialize data types to store the file data
            self.times = []
            self.elevs = {}
            # assign station names based on fort.14?
            for station in range(1, self.num_stations+1):
                self.elevs[station] = []

            # extract data
            for output_datapoint in range(self.num_timesteps):
                point_heading = f.readline().rstrip().split()
                time = float(point_heading[0])
                self.times.append(self.start_datetime + timedelta(seconds=time))

                for i in range(self.num_stations):
                    station_data = f.readline().rstrip().split()
                    station = int(station_data[0])
                    elev = float(station_data[1])
                    self.elevs[station].append(elev)


    def getdata(self, gauge_number):
        return self.times, self.elevs[gauge_number]

    def gettimes(self):
        return self.times

    def getelevs(self, gauge_number):
        return self.elevs[gauge_number]
