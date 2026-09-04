import os

from fort14 import Fort14
from fort63 import Fort63
from datetime import datetime, timedelta


timeseries = {}

stofs_nearest_nodes_file = '/Users/ms/workspace/work/oslofjord/mesh/stofs_nearest_nodes.txt'
stofs_nodestring = []

f19_filename = 'fort.19.minus3.jan25'
with open(f19_filename, 'w') as f:
    f.write('3600\n')

# get list of datetimes for fort.63s
dates = []
#start_date = datetime(2023, 8, 7, 0)
#end_date = datetime(2023, 8, 10, 18)
#start_date = datetime(2022, 9, 5, 0)
#end_date = datetime(2022, 9, 15, 00)
start_date = datetime(2025, 1, 1, 0)
end_date = datetime(2025, 1, 16, 00)

date_temp = start_date
while date_temp <= end_date:
    dates.append(date_temp)
    date_temp += timedelta(hours=6)

# get open boundary node list from fort.14
f14 = Fort14('/Users/ms/workspace/work/oslofjord/mesh/fort.14')
open_boundaries = [bc.nodes for bc in f14.get_bcs(bctype='open')]
open_boundary_indices = [[node.index for node in bc] for bc in open_boundaries]
open_boundary_indices_flat = open_boundary_indices[0] + open_boundary_indices[1]


# get stofs nodestring
date_str = dates[0].strftime('%Y%m%d%H')
#with Fort63(f'/Users/ms/workspace/work/oslofjord/mesh/hans_f63/stofs_{date_str}.63.nc') as stofs_f63:
#with Fort63(f'/Users/ms/workspace/work/oslofjord/mesh/sept22_f63/stofs_{date_str}.63.nc') as stofs_f63:
with Fort63(f'/Users/ms/workspace/work/oslofjord/mesh/jan25_f63/stofs_{date_str}.63.nc') as stofs_f63:
    # on the first pass, calculate the closest STOFS mesh nodes
    if not os.path.exists(stofs_nearest_nodes_file):
        with open(stofs_nearest_nodes_file, 'w') as f:
            f.write('boundary node | corresponding stofs boundary node\n')
        for open_boundary in open_boundaries:
            for node in open_boundary:
                # find lat, lon from fort.14
                point = (node.lat, node.lon)
                stofs_node = stofs_f63.find_closest_node(point, node_range=(5800000, 6200000))
                with open(stofs_nearest_nodes_file, 'a') as f:
                    f.write(str(node.index) + ',' + str(stofs_node) + '\n')
                stofs_nodestring.append(stofs_node)
    else:
        with open(stofs_nearest_nodes_file, 'r') as f:
            next(f)
            bc_to_stofs_map = {}
            for line in f:
                split = line.rstrip().split(',')
                bc_node = int(split[0])
                stofs_node = int(split[1])

                stofs_nodestring.append(stofs_node)
                bc_to_stofs_map[bc_node] = stofs_node

# convert to adcirc node for each f63 and timestep
for date in dates:
    startlooptime = datetime.now()
    print(startlooptime, date_str)
    date_str = date.strftime('%Y%m%d%H')
    with Fort63(f'/Users/ms/workspace/work/oslofjord/mesh/hans_f63/stofs_{date_str}.63.nc') as stofs_f63:

        # small series of 6 timesteps
        timeseries= stofs_f63.get_timeseries_elev_at_nodes(stofs_nodestring)

    # write to fort.19 file
    with open(f19_filename, 'a') as f:
        for hour, hour_dict in timeseries.items():
            if hour < start_date - timedelta(hours=3): # 6 hour timezone offset for Norway
                continue
            print(hour)
            for bc_node in open_boundary_indices_flat:
                f.write(str(hour_dict[bc_to_stofs_map[bc_node]]) + '\n')

    loop_duration = datetime.now() - startlooptime
    print(f'Loop took {loop_duration} seconds')
