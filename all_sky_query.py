from filter_funcs import *
from antares_devkit.models import DevKitLocus
import itertools
from astropy.time import Time
import yaml
import pickle

trigger_targets = 0
too_targets = 0
ra_s = np.arange(0, 360, 10)
dec_s = np.arange(-90, 90, 10)
count = 0
q_count = 0
start_query = Time.now().mjd

#query by chunk, gets list of loci w/ alerts w/in last 24 hrs and mag<21
#check loci 1 by 1 for pass quality and variability thresholds
#create target list
for ra, dec in list(itertools.product(ra_s, dec_s)):
    RA_MIN = float(ra)
    RA_MAX = float(RA_MIN + 10)
    DEC_MIN = float(dec)
    DEC_MAX = float(DEC_MIN + 10)
        
    loci = query_by_chunk(RA_MIN, RA_MAX, DEC_MIN, DEC_MAX)
    if isinstance(loci, list):
        print(f'({RA_MIN} - {RA_MAX}, {DEC_MIN} - {DEC_MAX}) : {len(loci_ids)}')
        count += len(loci)
        for locus in loci:
            oid_here = oid_get_info(locus.alerts)
                
            if isinstance(oid_here, dict) == 1
                q_count += 1
            else:
                continue

            if abs(oid_here['delta_m']) >= 1:
                if isinstance(trigger_targets, int) == 1:
                    trigger_targets = pd.DataFrame(get_trigger_info(locus, oid_here), index=[0])
                    too_targets = pd.DataFrame(get_too_info(locus, oid_here), index=[0])
                else:
                    trigger_here = pd.DataFrame(get_trigger_info(locus, oid_here), index=[-1])
                    trigger_targets = pd.concat([trigger_targets, trigger_here]).reset_index(drop=True)
                    
                    too_here = pd.DataFrame(get_target_info(locus, oid_here), index=[-1])
                    too_targets = pd.concat([too_targets, too_here]).reset_index(drop=True)
                    
mjd = int(start_query)

end_query = Time.now().mjd
metadata = {'selector': 'trig_antares_highvar',
            'repo': '',
            'tag': '',
            'time_started': start_query,
            'time_datafile': end_query,
            'chpc_username': 'u6071886',
            'mode': 'singular',
            'datafile': f'${DUE_ROOT}/selectors/u6064534/trig_antares_highvar/{mjd}/trig_antares_highvar_{mjd}_targets.csv'
            'query_stats': {'total': count, 'quality_cut': count_q, 'highvar_cut': len(trigger_targets)}
            }


if isinstance(trigger_targets, int) == 0:
    pickle.dump(trigger_targets,
                open(f'${DUE_ROOT}/selectors/u6064534/trig_antares_highvar/trig_antares_highvar_{mjd}_targets.pkl', 'wb'))
    yaml.dump(metadata,
              open(f'${DUE_ROOT}/selectors/u6064534/trig_antares_highvar/trig_antares_highvar_{mjd}_meta.yaml', 'w'),
              default_flow_style=False)

if isinstance(too_target, int) == 0:
    too_target.to_csv(f'/uufs/chpc.utah.edu/common/home/sdss50/sdsswork/mos/too/targets/trig_antares_highvar_{mjd}_targets.csv')

