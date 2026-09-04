from datetime import datetime

filename = 'run.timing'
folders = ['all','major8','nine']
runtimes = {}

print('\n')
for folder in folders:
    filepath = folder + '/' + filename
    with open(filepath, 'r') as f:
        start = f.readline().rstrip()
        end   = f.readline().rstrip()
        start = datetime.strptime(start, '%a %b %d %H:%M:%S %Z %Y')
        end   = datetime.strptime(end,   '%a %b %d %H:%M:%S %Z %Y')
        
        runtime = end - start
        runtimes[folder] = runtime.total_seconds()

    print(f'Runtime for {folder}: {runtime}')

print('\n')

slowdown_mfmm  = round(100 * (runtimes['nine'] - runtimes['major8']) / runtimes['major8'], 1)
slowdown_all   = round(100 * (runtimes['all']  - runtimes['major8']) / runtimes['major8'], 1)

print(f'Slowdown caused by adding Mf and Mm: {slowdown_mfmm}%')
print(f'Slowdown caused by adding all available tidal constituents: {slowdown_all}%')
print('\n')
