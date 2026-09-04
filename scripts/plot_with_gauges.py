import argparse
import datetime
import os

import matplotlib.pyplot as plt
import numpy as np

#from scipy.interpolate import PchipInterpolator, interp1d
from sklearn.metrics import r2_score
from zoneinfo import ZoneInfo

from read_xml import XML
from read_f61 import fort61

gauge_station_nums = [29,30,31]
labels = {
    29:'Oscarsborg',
    30:'Oslo',
    31:'Viker'
}
starttimes = {
    'sept2022' : datetime.datetime(2022, 9, 5, 0, 0, 0, tzinfo=datetime.timezone.utc) # maybe no tz shift on this one
    'hans'     : datetime.datetime(2023, 8, 7, 0, 0, 0, tzinfo=datetime.timezone.utc) # maybe no tz shift on this one
    'jan2025'  : datetime.datetime(2025, 1, 1, 0, 0, 0, tzinfo=datetime.timezone.utc)
    'jul2025'  : datetime.datetime(2025, 7, 1, 0, 0, 0, tzinfo=datetime.timezone.utc)
}

class F61Analysis:

    ## INITIALIZATION ----------------------------------------

    def __init__(self, starttime, period, tides, station_nums, labels):
        self.starttime = starttime
        self.gauge_station_nums = station_nums
        self.labels = labels
        self.period = period
        self.tides = tides
        
        self.infile = os.path.dirname(os.path.realpath(__file__)) + f'/../61/{period}_{tides}.py'
        self.xmlfile = os.path.dirname(os.path.realpath(__file__)) + f'/../gauge_data/{period}.xml'
        self.outdir = os.path.dirname(os.path.realpath(__file__)) + f'/../out/'

        self.plotfile = self.outdir + f'plots/{period}_{tides}.png'
        self.errplotfile = self.outdir + f'plots/{period}_{tides}_error.png'
        self.rmsefile = self.outdir + f'rmse/{period}_{tides}.txt'

        if not os.path.exists(os.path.dirname(os.path.realpath(__file__)) + f'/../out/rmse'):
            os.makedirs(os.path.dirname(os.path.realpath(__file__)) + f'/../out/rmse')
        if not os.path.exists(os.path.dirname(os.path.realpath(__file__)) + f'/../out/plots'):
            os.makedirs(os.path.dirname(os.path.realpath(__file__)) + f'/../out/plots')

        # create dictionaries for results
        self.adcelevs = {}
        self.preelevs = {}
        self.pretimes = {}
        self.obselevs = {}
        self.obstimes = {}

        # read and sort files
        self.read_data()

        # extract data
        self.extract_data()


    ## METHODS ------------------------------------------------

    def read_data(self):
        self.f61 = fort61(self.starttime, filename=self.infile)
        self.adctimes = self.f61.gettimes()

        self.gauge_file = XML(filename=self.xmlfile)


    def extract_data(self):
        if not self.gauge_station_nums:
            raise Exception('Gauge station numbers not specified! Exiting')

        for gauge in self.gauge_station_nums:
            adcelevs = self.f61.getelevs(gauge)
            self.adcelevs[gauge] = []
            for elev in adcelevs:
                if elev == -99999.0:
                    self.adcelevs[gauge].append(0.0)
                else:
                    self.adcelevs[gauge].append(elev)
            self.obstimes[gauge], self.obselevs[gauge] = self.gauge_file.getdata(self.labels[gauge], 'observation')
            self.pretimes[gauge], self.preelevs[gauge] = self.gauge_file.getdata(self.labels[gauge], 'prediction')
        
        self.interpolate_to_obstimes()
        self.convert_to_np()


    def interpolate_to_obstimes(self):
        # interpolate adcelevs to the same timestamps as in obstimes
        self.adcelevs_interpolated = {}
        for gauge in self.gauge_station_nums:

            # convert datetimes to timestamps for interpolation
            adctimes = []
            obstimes = []
            for adctime in self.adctimes:
                adctimes.append(adctime.timestamp())
            for obstime in self.obstimes[gauge]:
                obstimes.append(obstime.timestamp())

            # create np arrays for the data
            adctimes = np.array(adctimes)
            obstimes = np.array(obstimes)
            adcelevs = np.array(self.adcelevs[gauge])

            # perform interpolation
            self.adcelevs_interpolated[gauge] = np.interp(obstimes, adctimes, adcelevs)


    def convert_to_np(self):
        for gauge in self.gauge_station_nums:
            self.adctimes = np.array(self.adctimes)
            self.obstimes[gauge] = np.array(self.obstimes[gauge])
            self.obselevs[gauge] = np.array(self.obselevs[gauge])
            self.pretimes[gauge] = np.array(self.pretimes[gauge])
            self.preelevs[gauge] = np.array(self.preelevs[gauge])


    def calculate_rmse(self):
        self.adcrmse = {}
        self.adccorr = {}
        self.prermse = {}
        self.precorr = {}
        self.tidermse = {}
        self.tidermse = {}
        for gauge in self.gauge_station_nums:
            tideresiduals = self.preelevs[gauge] - self.adcelevs_interpolated[gauge]
            self.tidermse[gauge] = np.sqrt(np.mean(tideresiduals**2))
            self.tidecorr[gauge] = np.corrcoef(self.preelevs[gauge], self.adcelevs_interpolated[gauge])[0,1]

            adcresiduals = self.obselevs[gauge] - self.adcelevs_interpolated[gauge]
            self.adcrmse[gauge] = np.sqrt(np.mean(adcresiduals**2))
            self.adccorr[gauge] = np.corrcoef(self.obselevs[gauge], self.adcelevs_interpolated[gauge])[0,1]

            preresiduals = self.obselevs[gauge] - self.preelevs[gauge]
            self.prermse[gauge] = np.sqrt(np.mean(preresiduals**2))
            self.precorr[gauge] = np.corrcoef(self.obselevs[gauge], self.preelevs[gauge])[0,1]

            with open(rmsefile, 'w') as o:
                o.write(f'{labels[gauge]} Gauge\n')
                o.write(f'  ADCIRC results:\n')
                o.write(f'    RMSE: {self.adcrmse[gauge]:.4f} m\n')
                o.write(f'    Corr: {self.adccorr[gauge]:.4f}\n')
                o.write(f'  Tidal Predictions:\n')
                o.write(f'    RMSE: {self.prermse[gauge]:.4f} m\n')
                o.write(f'    Corr: {self.precorr[gauge]:.4f}\n')
                o.write(f'  ADCIRC vs tidal predictions:\n')
                o.write(f'    RMSE: {self.tidermse[gauge]:.4f} m\n')
                o.write(f'    Corr: {self.tidecorr[gauge]:.4f} m\n')


    def plot_rmse(self):
        # Creates plots showing observed vs. predicted water levels at each gauge
        for gauge in self.gauge_station_nums:
            plt.figure()
            ax = plt.gca()

            # calculate relative error
            rel_err = []
            for adc, obs in zip(self.adcelevs_interpolated[gauge], self.obselevs[gauge]):
                rel_err.append(abs((adc - obs)) / obs)
            rel_err = np.array(rel_err)

            observed = self.obselevs[gauge][:,np.newaxis]
            measured = self.adcelevs_interpolated[gauge][:,np.newaxis]
            a, _, _, _ = np.linalg.lstsq(observed, measured, rcond=None)
            r2 = r2_score(observed, measured)

            # text box info
            textstr = '\n'.join((
                    f'y = {round(a[0][0], 4)}x',
                    f'R^2 = {round(r2, 4)}',
                    f'RMSE = {round(self.adcrmse[gauge], 4)}',
                    #f'Count = {len(self.adcelevs_interpolated[gauge])}'))
                    f'Corr = {round(self.adccorr[gauge], 4)}'))
            props = props = dict(boxstyle='round', facecolor='wheat', alpha=0.5)

            cmap = plt.get_cmap("RdYlBu")
            sc = plt.scatter(self.adcelevs_interpolated[gauge], self.obselevs[gauge], c=rel_err, label=rel_err, cmap=cmap, vmin=-1, vmax=1)
            plt.xlabel('Modeled water level')
            plt.ylabel('Measured water level')
            
            plt.colorbar(sc, label='Relative error')
            plt.grid(True)

            ax.text(0.05, 0.95, textstr, transform=ax.transAxes, fontsize=14, verticalalignment='top', bbox=props)
            x = np.linspace(1,2)
            plt.plot(x, a[0]*x, label='best fit', color='#dd0d00')

            plt.savefig(errplotfile, dpi=300)
            


    def plot_gauges(self):
        # Creates plot for each gauge, showing observed, predicted, and calculated water levels
        for gauge in self.gauge_station_nums:
            plt.figure()
            ax = plt.gca()

            plt.plot(self.adctimes, self.adcelevs[gauge], label='adcirc')
            plt.plot(self.obstimes[gauge], self.obselevs[gauge], label='observed')
            plt.plot(self.pretimes[gauge], self.preelevs[gauge], label='predicted')

            plt.xlabel('date')
            plt.ylabel('elevation (m)')
            plt.legend()
            plt.grid(True)
            plt.title(f'Surface elevation near {self.labels[gauge]} gauge')
            for label in ax.xaxis.get_ticklabels()[::2]:
                label.set_visible(False)

            out = self.outfile.split('.')
            out[0] += self.labels[gauge]
            out_new = 'plots/' + '.'.join(out)
            if not os.path.exists('plots'):
                os.makedirs('plots')
            plt.savefig(out_new, dpi=300)



def main(period, tides):

    starttime = starttimes[period]
    f = F61Analysis(starttime, period, tides, gauge_station_nums, labels)

    f.calculate_rmse()
    f.plot_gauges()

    if tides == 'stofs':
        f.plot_rmse()

    return

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Plot desired data from fort.61 file')
    parser.add_argument('-t', '--tides', dest='tides', type=str, default='major8')
    parser.add_argument('-p', '--period', dest='period', type=str, default=None)

    args = parser.parse_args()

    if args.period not in starttimes.keys():
        raise Exception('Period must be sept2022, hans, jan2025, or jul2025.')
    if args.tides not in ['major8', 'fjordos', 'all', 'stofs']:
        raise Exception('Period must be major8, fjordos, all, or stofs.')

    main(args.period, args.tides)
