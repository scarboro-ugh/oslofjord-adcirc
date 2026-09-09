import datetime

from fort14 import Fort14
from fort63 import Fort63

# get stofs nodes within the domain
nodes_in_oslofjord = []
with Fort14(f'/Users/ms/workspace/work/oslofjord/mesh/hans_f63/stofs_2d_glo_grid') as f14:
    for node in f14.nodes.values():
        # save some time
        #if node.index < 5800000:
        #    continue
        #if node.index > 6200000:
        #    continue

        # add node in domain to list
        if node.lat > 58.7 and node.lat < 60 and node.lon > 9.9 and node.lon < 11.3:
            nodes_in_oslofjord.append(node.index)
num_nodes = len(nodes_in_oslofjord)
print(f'{num_nodes} nodes...')


# calculate max (std?) of each of them over the whole time period
max_at_nodes = {}
for i in range(16):
    date = datetime.datetime(2023, 8, 7, 0, 0) + datetime.timedelta(hours=i*6)
    date_str = date.strftime('%Y%m%d%H')

    print(f'calculating max for {date_str}\n')
    counter = 0
    with Fort63(f'/Users/ms/workspace/work/oslofjord/mesh/hans_f63/stofs_{date_str}.63.nc') as stofs_f63:
        for node in nodes_in_oslofjord:
            times, elevs = stofs_f63.get_timeseries_elev_at_node(node)

            new_max = max(elevs)
            if node in max_at_nodes:
                new_max = max(max_at_nodes[node], new_max)

            # store
            max_at_nodes[node] = new_max

    
            # print some updates

            if node == 6870930:
                print(f'New max for node 6870930: {new_max}')
            counter += 1
            if counter % 50 == 0:
                print(f'    {counter} / {num_nodes}')

# if max == -99999.0: max = 0
for node in max_at_nodes.keys():
    if max_at_nodes[node] == -99999.0:
        max_at_nodes[node] = 0


# write maxele.63 file (other nodes can just be anything)
with open('maxele.stofs.63', 'w') as m:
    m.write('  Hans_20230808\n')
    m.write('        1    12785004   0.18000000E+04   1800     1\n')
    m.write('    1.0                         999\n')

    for node in range(1,12785004+1):
        if node in max_at_nodes:
            m.write(f'        {node}    {max_at_nodes[node]}\n')
        else:
            m.write(f'        {node}    {0.0}\n')
