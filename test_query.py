#same as all sky query, but specific date and saves all oid that pass quality thresh

from filter_funcs import *
from antares_devkit.models import DevKitLocus
import itertools
import os
from astropy.time import Time

oid_sample = 0
trigger_targets = 0
too_targets = 0
ra_s = np.arange(0, 360, 10)
dec_s = np.arange(-90, 90, 10)
count = 0
start = 61380.5
start_query = Time.now().mjd
broken = False
for ra, dec in list(itertools.product(ra_s, dec_s)):
    RA_MIN = float(ra)
    RA_MAX = float(RA_MIN + 10)
    DEC_MIN = float(dec)
    DEC_MAX = float(DEC_MIN + 10)
    
    loci = query_by_chunk(RA_MIN, RA_MAX, DEC_MIN, DEC_MAX)
##                          mjd_start = start, mjd_end=start+1)
    if isinstance(loci, list):
        print(f'({RA_MIN} - {RA_MAX}, {DEC_MIN} - {DEC_MAX}) : {len(loci)}')
        count += len(loci)
        for locus in loci:
            oid_here = pd.DataFrame(oid_get_info(locus.alerts), index = [-1])
            if isinstance(oid_here, dict):
                oid_here['id'] = locus.locus_id

                if abs(oid_here['delta_m']) >= 1.:
                    trigger_here = pd.DataFrame(get_trigger_info(locus, oid_here), index=[0])
                    too_here = pd.DataFrame(get_too_info(locus, oid_here), index=[0])
                    if isinstance(too_targets, int) == 1:
                        too_targets = too_here
                    else:
                        too_targets = pd.concat([too_targets, too_here]).reset_index(drop=True)
                    if isinstance(trigger_targets, int) == 1:
                        trigger_targets = trigger_here
                    else:
                        trigger_targets = pd.concat([trigger_targets, trigger_here]).reset_index(drop=True)
                
                if isinstance(oid_sample, int):
                    oid_sample = oid_here.reset_index()
                else:
                    oid_sample = pd.concat([oid_sample, oid_here]).reset_index(drop=True)

    if isinstance(loci, str):
        broken = [True, ra, dec]
        break
mjd = int(start_query)
end_query = Time.now().mjd
metadata = {'selector': 'trig_antares_highvar',
            'repo': '',
            'tag': '',
            'time_started': start_query,
            'time_datafile': end_query,
            'chpc_username': 'u6071886',
            'mode': 'singular',
            'datafile': f'${DUE_ROOT}/selectors/u6064534/trig_antares_highvar/{mjd}/trig_antares_highvar_{mjd}_targets.csv',
            'query_stats': {'total': count, 'quality_cut': len(oid_sample), 'highvar_cut': len(trigger_targets)}
            }
if broken[0] == True:
    metadata['broken_query'] = f'query ended at {broken[1]} - {broken[2]}'
    
cwd = os.getcwd()
oid_sample.to_csv(f'{cwd}/test_data/oid_sample_{mjd}.csv')
 
if isinstance(too_targets, int) == 0:
    too_targets.to_csv(f'{cwd}/test_data/too_targets_{mjd}.csv')
if isinstance(trigger_targets, int) == 0:
    trigger_target.to_csv(f'{cwd}/test_data/trigger_targets_{mjd}.csv')
    yaml.dump(metadata,
              open(f'{cwd}/test_data/trig_antares_highvar_{mjd}_meta.yaml', 'w'),
              default_flow_style=False)
    
print(count, len(oid_sample), len(too_targets))
