import argparse
import datetime
import os

import matplotlib.pyplot as plt
import matplotlib as mpl

from read_xml import XML
from read_f61 import fort61

gauge_station_nums = [8,6,7]
labels = {
        6:'Oscarsborg',
        7:'Oslo',
        8:'Viker'
        }

def main(infile, outfile):

    starttime = datetime.datetime(2023, 8, 7, 0, 0, 0)

    # read files
    f61         = fort61(starttime, filename=infile)
    gauge_file  = XML(filename='tideapi.php.xml')

    f61_2 = fort61(starttime, filename='fort.61.tides')

    adctimes = f61.gettimes()
    fig, axs = plt.subplots(1, 3)
    fig.set_size_inches(14, 4)
    counter = 0
    for gauge in gauge_station_nums:
        adcelevs = f61.getelevs(gauge)
        adcelevsnew = []
        for elev in adcelevs:
            if elev == -99999.0:
                adcelevsnew.append(0.0)
            else:
                adcelevsnew.append(elev)

        adcelevs2 = f61_2.getelevs(gauge)
        adcelevsnew2 = []
        for elev in adcelevs2:
            if elev == -99999.0:
                adcelevsnew2.append(0.0)
            else:
                adcelevsnew2.append(elev)

        obstimes, obselevs = gauge_file.getdata(labels[gauge], 'observation')
        pretimes, preelevs = gauge_file.getdata(labels[gauge], 'prediction')
    
        # plot
        axs[counter].plot(adctimes, adcelevsnew, label='ADCIRC with STOFS forcing')
        axs[counter].plot(obstimes, obselevs, label='Gauge data')
        axs[counter].plot(pretimes, preelevs, label='MET operational model')
        axs[counter].plot(adctimes, adcelevsnew2, label='ADCIRC with tidal forcing')

        axs[counter].set_xlabel('date')
        if counter == 0:
            axs[counter].set_ylabel('elevation (m)')
        axs[counter].grid(True)
        axs[counter].set_title(f'{labels[gauge]}')

        for label in axs[counter].xaxis.get_ticklabels()[::2]:
            label.set_visible(False)
        counter += 1

        #plt.plot(adctimes, adcelevsnew, label='ADCIRC')
        #plt.plot(obstimes, obselevs, label='Gauge data')
        #plt.plot(pretimes, preelevs, label='MET operational model')

        #plt.xlabel('date')
        #plt.ylabel('elevation (m)')
        #plt.legend()
        #plt.grid(True)
        #plt.title(f'Surface elevation near {labels[gauge]} gauge')
        #for label in ax.xaxis.get_ticklabels()[::2]:
        #    label.set_visible(False)

        #out = outfile.split('.')
        #out[0] += labels[gauge]
        #out_new = 'plots/' + '.'.join(out)
        #plt.savefig(out_new, dpi=300)

    plt.legend(loc='lower right')
    #plt.suptitle('Surface elevation, September 2022')
    plt.savefig('subplots.png', dpi=500, bbox_inches='tight')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Plot desired data from fort.61 file')
    parser.add_argument('-i', '--infile', dest='infile', type=str, default='fort.61')
    parser.add_argument('-o', '--outfile', dest='outfile', type=str, default='plot.png')

    args = parser.parse_args()
    main(args.infile, args.outfile)
