import xml.etree.ElementTree as ET
from datetime import datetime


class XML:
    def __init__(self, filename='tideapi.php.xml'):
        self.filename = filename
        self.tree = ET.parse(filename)
        root = self.tree.getroot()
        self.stationdata = root[0]


    def getdata(self, location, datatype='observation'):

        times = []
        elevs = []

        for station in self.stationdata:
            if station.attrib['name'] == location:
                for obs in station:
                    if obs.attrib['type'] == datatype:
                        for timestep in obs:
                            time = datetime.strptime(timestep.attrib['time'], '%Y-%m-%dT%H:%M:%S%z')
                            waterlevel = float(timestep.attrib['value']) / 100 # convert to m

                            times.append(time)
                            elevs.append(waterlevel)
                        return times, elevs
                    else:
                        continue
            else:
                continue

        return None;
