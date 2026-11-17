import datetime
import os
import utide

import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import numpy as np
import pandas as pd

from sklearn.metrics import r2_score

from read_xml import XML
from read_f61 import fort61
from netCDF4 import Dataset
from filters import doodson_filter

# use TeX for figures
#plt.rcParams.update({'text.usetex': True})


two_constituents     = ['M2','K1']
four_constituents    = ['M2','S2','K1','O1']
major8_constituents  = ['M2','S2','N2','K2','K1','O1','P1','Q1']
fjordos_constituents = ['M2','S2','N2','K1','O1','Q1','M4','MS4','MN4']
all_constituents     = ['M2','S2','N2','K2','K1','O1','P1','Q1','Mf','Mm','M4','MS4','MN4','2N2','S1']

class Fort61Analysis:
    '''Helper class for plotting and error analysis of fort.61'''

    ## INITIALIZATION ----------------------------------------

    def __init__(self, starttime, period, tides, station_nums, labels):
        self.starttime = starttime
        self.gauge_station_nums = station_nums
        self.labels = labels
        self.period = period
        self.tides = tides
        
        self.infile = os.path.dirname(os.path.realpath(__file__)) + f'/../61/{period}_{tides}.61'
        self.xmlfile = os.path.dirname(os.path.realpath(__file__)) + f'/../gauge_data/{period}.xml'
        self.metfile = os.path.dirname(os.path.realpath(__file__)) + f'/../met/kyststasjoner_norge.nc2023080600'
        self.outdir = os.path.dirname(os.path.realpath(__file__)) + f'/../out/'

        self.plotfile = self.outdir + f'plots/{period}_{tides}_nogauge.png'
        self.errplotfile = self.outdir + f'plots/{period}_{tides}_error.png'
        self.stofsplotfile = self.outdir + f'plots/{period}_{tides}_STOFS.png'
        self.rmsefile = self.outdir + f'rmse/{period}_{tides}.txt'
        self.harmonicplotfile = self.outdir + f'harmonic/{period}_{tides}_ha.png'
        self.harmonicfile = self.outdir + f'harmonic/{period}_{tides}_ha.csv'
        self.adctidefile = self.outdir + f'harmonic/{period}_{tides}_tides.csv'
        self.residualfile = self.outdir + f'residual/{period}_{tides}_r.csv'
        self.plotresidualfile = self.outdir + f'residual/{period}_{tides}_r.png'

        if not os.path.exists(self.outdir + 'rmse'):
            os.makedirs(self.outdir + 'rmse')
        if not os.path.exists(self.outdir + 'plots'):
            os.makedirs(self.outdir + 'plots')
        if not os.path.exists(self.outdir + 'harmonic'):
            os.makedirs(self.outdir + 'harmonic')
        if not os.path.exists(self.outdir + 'residual'):
            os.makedirs(self.outdir + 'residual')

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
        
        self.adcelevs_interpolated = self.interpolate_to_obstimes(self.adctimes, self.adcelevs)
        self.convert_to_np()


    def interpolate_to_obstimes(self, times, elevs):
        # interpolate simulated elevs (from ADCIRC or STOFS) to the same timestamps as in obstimes
        interpolated = {}

        # convert datetimes to timestamps for interpolation
        newtimes = np.array([x.timestamp() for x in times])

        for gauge in self.gauge_station_nums:

            # convert datetimes to timestamps for interpolation
            obstimes = np.array([x.timestamp() for x in self.obstimes[gauge]])

            # convert elevs to np array
            newelevs = np.array(elevs[gauge])

            # perform interpolation
            interpolated[gauge] = np.interp(obstimes, newtimes, newelevs)

        return interpolated


    def convert_to_np(self):
        self.adctimes = np.array(self.adctimes)
        for gauge in self.gauge_station_nums:
            self.obstimes[gauge] = np.array(self.obstimes[gauge])
            self.obselevs[gauge] = np.array(self.obselevs[gauge])
            self.pretimes[gauge] = np.array(self.pretimes[gauge])
            self.preelevs[gauge] = np.array(self.preelevs[gauge])


    def calculate_rmse(self):
        # initialize dictionaries for RMSE and Corr. Coeffs
        self.adcrmse = {}
        self.adccorr = {}
        self.prermse = {}
        self.precorr = {}
        self.tidermse = {}
        self.tidecorr = {}
        if self.tides == 'stofs':
            self.stofsrmse = {}
            self.stofscorr = {}
            self.stofsadcrmse = {}
            self.stofsadccorr = {}

        with open(self.rmsefile, 'w') as o:
            o.write('     gauge, adc_obs_rmse, adc_obs_corr, tide_obs_rmse, tide_obs_corr, adc_tide_rmse, adc_tide_corr')
            if self.tides == 'stofs':
                o.write(', stofs_obs_rmse, stofs_obs_corr, adc_stofs_rmse, adc_stofs_corr')
            o.write(', (RMSE given in meters)\n')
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
            
            if self.tides == 'stofs':
                stofsresiduals = self.obselevs[gauge] - self.stofselevs_interpolated[gauge]
                self.stofsrmse[gauge] = np.sqrt(np.mean(stofsresiduals**2))
                self.stofscorr[gauge] = np.corrcoef(self.obselevs[gauge], self.stofselevs_interpolated[gauge])[0,1]

                stofsadcresiduals = self.adcelevs_interpolated[gauge] - self.stofselevs_interpolated[gauge]
                self.stofsadcrmse[gauge] = np.sqrt(np.mean(stofsadcresiduals**2))
                self.stofsadccorr[gauge] = np.corrcoef(self.adcelevs_interpolated[gauge], self.stofselevs_interpolated[gauge])[0,1]

            with open(self.rmsefile, 'a') as o:
                o.write('{: >11}'.format(f'{self.labels[gauge]},'))
                o.write('{: >14}'.format(f' {self.adcrmse[gauge]:.4f},'))
                o.write('{: >14}'.format(f' {self.adccorr[gauge]:.4f},'))
                o.write('{: >15}'.format(f' {self.prermse[gauge]:.4f},'))
                o.write('{: >15}'.format(f' {self.precorr[gauge]:.4f},'))
                o.write('{: >15}'.format(f' {self.tidermse[gauge]:.4f},'))
                o.write('{: >15}'.format(f' {self.tidecorr[gauge]:.4f},'))
                if self.tides == 'stofs':
                    o.write('{: >16}'.format(f' {self.stofsrmse[gauge]:.4f},'))
                    o.write('{: >16}'.format(f' {self.stofscorr[gauge]:.4f},'))
                    o.write('{: >16}'.format(f' {self.stofsadcrmse[gauge]:.4f},'))
                    o.write('{: >16}'.format(f' {self.stofsadccorr[gauge]:.4f}'))
                o.write('\n')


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

            plt.savefig(self.errplotfile, dpi=300)
            


    def plot_gauges(self, showgauge=True):
        # Creates plot for each gauge, showing predicted tides, simulated water levels, and optionally, observed data

        fig, axs = plt.subplots(1, 3, figsize=(20,5))
        for i, gauge in enumerate(self.gauge_station_nums):

            axs[i].plot(self.adctimes, self.adcelevs[gauge], label='ADCIRC')
            axs[i].plot(self.pretimes[gauge], self.preelevs[gauge], label='NMA Tide Preds')
            if showgauge:
                axs[i].plot(self.obstimes[gauge], self.obselevs[gauge], 'k', linestyle='--', label='Observed TWL')

            axs[i].grid(True)
            axs[i].set_title(self.labels[gauge], fontsize=20)
            axs[i].set_xlabel('Date', fontsize=20)

            axs[i].tick_params(labelsize=18)
            axs[i].xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
            for label in axs[i].xaxis.get_ticklabels()[::2]:
                label.set_visible(False)

        axs[0].set_ylabel('Surface elevation $\\zeta$ (m)', fontsize=20)
        axs[2].legend(fontsize=18)
        fig.tight_layout(rect=[0, 0.03, 1, 0.95])
        plt.savefig(self.plotfile, dpi=300)

    def plot_gauges_with_residuals(self):
        # Creates plot for each gauge, showing predicted tides, simulated water levels, and optionally, observed data

        if not hasattr(self, 'obs_residual'):
            self.harmonic_analysis()

        fig, axs = plt.subplots(1, 3, figsize=(20,5))
        for i, gauge in enumerate(self.gauge_station_nums):

            axs[i].plot(self.pretimes[gauge], self.preelevs[gauge], label='NMA Tide Preds')
            axs[i].plot(self.adctimes, self.adcelevs[gauge], label='ADCIRC Results')
            #axs[i].plot(self.obstimes[gauge], self.obs_residual[gauge], label='Observed Resids')
            #axs[i].plot(self.adctimes, self.adc_residual[gauge], label='Modeled Resids')
            axs[i].plot(self.resid_times, self.obs_residual[gauge], label='Observed Resids')
            axs[i].plot(self.resid_times, self.adc_residual_interpolated[gauge], label='Modeled Resids')

            axs[i].grid(True)
            axs[i].set_title(self.labels[gauge], fontsize=20)
            axs[i].set_xlabel('Date', fontsize=20)

            axs[i].tick_params(labelsize=18)
            axs[i].xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
            for label in axs[i].xaxis.get_ticklabels()[::2]:
                label.set_visible(False)

        axs[0].set_ylabel('Surface elevation $\\zeta$ (m)', fontsize=20)
        handles, labels = axs[0].get_legend_handles_labels()
        fig.legend(handles, labels, fontsize=18, ncol=4, loc=[0.37,0.91])
        fig.tight_layout(rect=[0, 0.03, 1, 0.91])
        plt.savefig(self.plotresidualfile, dpi=300)

    def plot_stofs(self, stofstimes, stofselevs, met=False):
        # Creates plot for each gauge, showing simulated water levels from STOFS and ADCIRC (with STOFS forcing), along with observed data

        if met:
            self.gather_met_data()

        self.stofstimes = np.array(stofstimes)
        self.stofselevs = stofselevs

        newstofstimes = []
        for time in self.stofstimes:
            newstofstimes.append(time - datetime.timedelta(hours=5))

        self.stofselevs_interpolated = self.interpolate_to_obstimes(newstofstimes, stofselevs)
        #self.stofselevs_interpolated = self.interpolate_to_obstimes(stofstimes, stofselevs)

        fig, axs = plt.subplots(1, 3, figsize=(20,5))
        for i, gauge in enumerate(self.gauge_station_nums):

            axs[i].plot(self.adctimes, self.adcelevs[gauge], label='Oslofjord (STOFS forcing)')
            axs[i].plot(self.stofstimes, self.stofselevs[gauge], label='STOFS model')
            if met:
                axs[i].plot(self.mettimes, self.metelevs[gauge], label='MET forecast')
            axs[i].plot(self.obstimes[gauge], self.obselevs[gauge], 'k', linestyle='--', label='Observed TWL')

            axs[i].grid(True)
            axs[i].set_title(self.labels[gauge], fontsize=20)
            axs[i].set_xlabel('Date', fontsize=20)

            axs[i].tick_params(labelsize=18)
            axs[i].xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
            for label in axs[i].xaxis.get_ticklabels()[::2]:
                label.set_visible(False)

        axs[0].set_ylabel('Surface elevation $\\zeta$ (m)', fontsize=20)
        axs[2].legend(fontsize=18)
        fig.tight_layout(rect=[0, 0.03, 1, 0.95])
        plt.savefig(self.plotfile, dpi=300)

    def gather_met_data(self):
        metdata = Dataset(self.metfile, 'r', format="NETCDF4")
        self.mettimes = []
        self.metelevs = {}
        self.metelevs[7] = [] # osl
        self.metelevs[6] = [] # osc
        self.metelevs[8] = [] # vik
        for i in range(121):
            time = datetime.datetime(1970,1,1) + datetime.timedelta(seconds=float(metdata.variables['time'][i].data)) #+ datetime.timedelta(hours=5)
            if time > datetime.datetime(2023,8,6,22) and time < datetime.datetime(2023,8,10,2):
                twl = metdata.variables['totalwater'][i][51][0]
                self.mettimes.append(time)
                self.metelevs[7].append(twl[2])
                self.metelevs[6].append(twl[1])
                self.metelevs[8].append(twl[0])


    def harmonic_analysis_orig(self, plot=False):

        if self.tides == 'all':
            constituents = all_constituents
        elif self.tides == 'fjordos':
            constituents = fjordos_constituents
        elif self.tides == 'major8':
            constituents = major8_constituents

        # Write constituents list to file
        amplitudes_modeled = {}
        phases_modeled     = {}
        amplitudes_observed = {}
        phases_observed     = {}
        with open(self.harmonicfile, 'w') as h:
            h.write('  constituent, ')
            h.write('viker_obs_amp, viker_mod_amp, viker_obs_phase, viker_mod_phase, ')
            h.write('  osc_obs_amp,   osc_mod_amp,   osc_obs_phase,   osc_mod_phase, ')
            h.write(' oslo_obs_amp,  oslo_mod_amp,  oslo_obs_phase,  oslo_mod_phase\n')

        # Convert times to pandas Timestamp for easier handling
        times_pd   = pd.to_datetime(self.adctimes, utc=True)
        times_np64 = times_pd.values.astype("datetime64")
        
        if plot:
            # Create polar plot axis to show complex constituent values
            fig = plt.figure()
            ax = fig.add_subplot(projection='polar')

        # Perform harmonic analysis at each gauge
        self.adctides = {}
        with open(self.adctidefile, 'w') as tidefile:
            tidefile.write('adc reconstructed tides\n')
        for gauge in self.gauge_station_nums:
            print("\nPerforming harmonic analysis with pytide...")

            # Harmonic analysis of ADCIRC results
            wt = pytide.WaveTable(constituents)
            f, vu = wt.compute_nodal_modulations(times_np64)
            w = wt.harmonic_analysis(self.adcelevs[gauge], f, vu)
            hp = wt.tide_from_tide_series(times_np64, w)
            self.adctides[gauge] = hp
            with open(self.adctidefile, 'a') as tidefile:
                tidefile.write(','.join(str(x) for x in self.adctides[gauge]) + '\n')
            amplitudes_modeled[gauge] = [np.abs(x) * 100       for x in w] # convert to cm
            phases_modeled[gauge]     = [np.angle(x, deg=True) for x in w]

            # Convert times to pandas Timestamp for easier handling
            times_pd_o   = pd.to_datetime(self.obstimes[gauge], utc=True)
            times_np64_o = times_pd_o.values.astype("datetime64")
            # Harmonic analysis of gauge data
            wt_o = pytide.WaveTable(constituents)
            f_o, vu_o = wt_o.compute_nodal_modulations(times_np64_o)
            w_o = wt_o.harmonic_analysis(self.obselevs[gauge], f_o, vu_o)
            amplitudes_observed[gauge] = [np.abs(x) * 100       for x in w_o] # convert to cm
            phases_observed[gauge]     = [np.angle(x, deg=True) for x in w_o]

            # Display constituents on plot, and annotate those with largest amplitude
            if plot:
                ax.scatter(phases_modeled[gauge], amplitudes_modeled[gauge], label=self.labels[gauge])
                for i, txt in enumerate(constituents):
                    if amplitudes_modeled[gauge][i] > np.mean(amplitudes_modeled[gauge]):
                        ax.annotate(txt, (phases_modeled[gauge][i], amplitudes_modeled[gauge][i]))

        # Write these to file
        with open(self.harmonicfile, 'a') as h:
            for i, constituent in enumerate(constituents):
                line = constituent
                for gauge in self.gauge_station_nums:
                    line += ' & '
                    line += ' & '.join(str(round(x,2)) for x in [amplitudes_observed[gauge][i], amplitudes_modeled[gauge][i], phases_observed[gauge][i], phases_modeled[gauge][i]])
                h.write(line + ' \\\\ \n')

        if plot:
            plt.legend()
            plt.savefig(self.harmonicplotfile)
            
    def harmonic_analysis(self):
        # calculates statistics of residuals (differences between total water level and predicted tides)

        # only four satisfy our rayleigh condition
        constituents = four_constituents
        if self.tides == 'stofs':
            constituents = two_constituents

        self.adctides = {}

        gauge_lats = {'Viker': 59.036046, 'Oscarsborg': 59.678073, 'Oslo': 59.908559}

        self.adc_residual_interpolated = {}
        self.obs_residual = {}
        self.resid_rmse = {}
        self.resid_corr = {}
        for gauge in self.gauge_station_nums:
            lat = gauge_lats[self.labels[gauge]]

            # Load raw observations and astronomical prediction
            t_raw, e_obs_raw = self.gauge_file.getdata(self.labels[gauge], 'observation')
            _, e_pred_raw = self.gauge_file.getdata(self.labels[gauge], 'prediction')

            t_obs_utc = pd.to_datetime(t_raw, utc=True)
            s_obs = pd.Series(self.obselevs[gauge], index=t_obs_utc)
            s_pred = pd.Series(e_pred_raw, index=t_obs_utc)

            # Hourly resample
            s_obs_hr = s_obs.resample('1h').mean()
            s_pred_hr = s_pred.resample('1h').mean()

            # Doodson filter
            e_obs_desurged, e_surge, t_common = doodson_filter(s_obs_hr)
            e_pred_common = s_pred_hr.loc[t_common]

            # Load ADCIRC model elevations
            _, e_adc_raw = self.f61.getdata(gauge)
            e_adc_clean = [0.0 if x == -99999.0 else x for x in e_adc_raw]
            s_adc = pd.Series(e_adc_clean, index=pd.to_datetime(self.f61.gettimes(), utc=True))
            s_adc_hr = s_adc.resample('1h').mean()
            e_adc_common = s_adc_hr.loc[t_common]
            
            e_adc_desurged, e_adc_surge, _ = doodson_filter(s_adc_hr)

            # only for STOFS analysis
            t_common = t_common[1:-2]
            e_obs_desurged = e_obs_desurged[1:-2]
            e_adc_common = e_adc_common[1:-2]
            e_pred_common = e_pred_common[1:-2]

            # Direct inversion without inference (M2, S2, K1, O1)
            sol_obs_dir = utide.solve(
                t_common, e_obs_desurged.values, lat=lat, constit=constituents,
                method='ols', conf_int='none', verbose=False
            )

            sol_adc_dir = utide.solve(
                t_common, e_adc_common.values, lat=lat, constit=constituents,
                method='ols', conf_int='none', verbose=False
            )
            sol_adc_dir_desurged = utide.solve(
                t_common, e_adc_desurged.values, lat=lat, constit=constituents,
                method='ols', conf_int='none', verbose=False
            )

            # Reconstruct tides
            if self.tides == 'stofs':
                self.adctides[gauge] = utide.reconstruct(t_common, sol_adc_dir_desurged).h
                self.adcelevs_r = np.array(e_adc_common.loc[t_common])
            else:
                self.adctides[gauge] = utide.reconstruct(t_common, sol_adc_dir).h
                self.adcelevs_r = np.array(e_adc_common.values)
            adcelevs_interp = utide.reconstruct(t_common, sol_obs_dir).h

            #self.obselevs_r = np.array(e_obs_desurged.values)
            #self.obselevs_r = np.array(e_surge.values)
            self.obselevs_r = np.array(s_obs_hr.loc[t_common])

            self.adc_residual_interpolated[gauge] = self.adcelevs_r - np.array(self.adctides[gauge])
            self.obs_residual[gauge] = self.obselevs_r - np.array(e_pred_common.values)

            self.resid_times = t_common

            resid_resids = self.obs_residual[gauge] - self.adc_residual_interpolated[gauge]
            self.resid_rmse[gauge] = np.sqrt(np.mean(resid_resids**2))
            self.resid_corr[gauge] = np.corrcoef(self.obs_residual[gauge], self.adc_residual_interpolated[gauge])[0,1]
            #fig = plt.figure()
            #ax = plt.gca()
            #plt.plot(self.resid_times, self.adctides[gauge], label='adctides')
            #plt.plot(self.resid_times, self.obselevs_r, label='obs_TWL')
            #plt.plot(self.resid_times, self.adc_residual_interpolated[gauge], label='adc residual')
            #plt.plot(self.resid_times, self.obs_residual[gauge], label='obs residual')
            #plt.text(0.5, 0.1, f'corr: {round(self.resid_corr[gauge], 2)}\nrmse: {round(100*self.resid_rmse[gauge])}', transform=ax.transAxes)
            #plt.legend()
            #plt.grid(True)
            #plt.show()
            print(f'{self.labels[gauge]} residual RMSE: {self.resid_rmse[gauge]} m')
            print(f'{self.labels[gauge]} residual Corr: {self.resid_corr[gauge]}')

        # write to output file
        with open(self.residualfile, 'w') as r:
            r.write('gauge,rmse,corr\n')
            for gauge in self.gauge_station_nums:
                r.write(f'{self.labels[gauge]},{round(self.resid_rmse[gauge], 2)},{round(self.resid_corr[gauge], 2)}\n')

