# helper modules
import argparse
import os

# eophis API
import eophis
import numpy as np


def do_something_with_nemo_fields(temperature, salinity):
    '''
    Simplified linear equation of state.

    Dummy function to illustrate how to process a field received from NEMO.
    In practice, this function should be replaced by the actual ML model or processing logic that you want to apply to the data received from NEMO.
    '''
    rho_0    = 1027.0   # Reference density of seawater in kg/m^3
    T_0      = 283.0    # Reference temperature in K
    S_0      = 35.0     # Reference salinity in ppt
    beta_T   = 1.67e-4  # Thermal expansion coefficient in K^-1
    beta_S   = 7.84e-4  # Saline contraction coefficient in ppt^-1 
    # Compute the density anomaly (simplified linear equation of state)
    output = rho_0 * (1 - beta_T * (temperature - T_0) + beta_S * (salinity - S_0))

    return output


class RunningMeanCollector:
    def __init__(self):
        self.count = 0
        self.mean_rho = None

    def update(self, density):
        rho = np.asarray(density)

        if self.mean_rho is None:
            self.mean_rho = np.zeros_like(rho, dtype=np.float64)

        self.mean_rho = (self.mean_rho * self.count + rho) / (self.count + 1)
        self.count += 1

    def save(self, path):
        np.save(path, self.mean_rho)
        

def ocean_info():
    # ocean namelist
    nemo_nml = eophis.FortranNamelist(os.path.join(os.getcwd(),'namelist_ref'))
    step, = nemo_nml.get('rn_Dt')
    vertical_levels = 31

    # coupling config
    tunnel_config = []
    tunnel_config.append( { 'label' : 'TO_NEMO_FIELDS', \
                            'grids' : { 'ORCA2' : {'npts' : (180,148) , 'halos' : 3, 'bnd' : ('cyclic','NFold'), 'folding' : ('T','T')} }, \
                            'exchs' : [ {'freq' : step, 'grd' : 'ORCA2', 'lvl' : vertical_levels, \
                                         'in'  : ['temperature', 'salinity'],
                                         'out' : []} ]}
                                         #'out' : ['rho']} ]} # In case you want to send back the density to NEMO
    )
                        
    return tunnel_config, nemo_nml


def preproduction():
    eophis.info('========= MORAYS : Pre-Production =========')
    eophis.info('  Aim: write coupling namelist\n')

    # ocean info
    tunnel_config, nemo_nml = ocean_info()
    step, it_end, it_0 = nemo_nml.get('rn_Dt','nn_itend','nn_it000')
    total_time = (it_end - it_0 + 1) * step

    # tunnel registration (lazy) compulsory to update namelist
    eophis.register_tunnels( tunnel_config )
    
    # write updated namelist
    eophis.write_coupling_namelist( simulation_time=total_time )


def production():
    eophis.info('========= MORAYS : Production =========')
    eophis.info('  Aim: execute coupled simulation\n')

    #  Ocean Coupling
    # ++++++++++++++++
    tunnel_config, nemo_nml = ocean_info()
    step, it_end, it_0 = nemo_nml.get('rn_Dt','nn_itend','nn_it000')
    niter = it_end - it_0 + 1

    # tunnel registration (lazy)
    nemo, = eophis.register_tunnels( tunnel_config )

    # link all tunnels (beware, dormant errors will likely appear here)
    eophis.open_tunnels()

    #  Assemble
    # ++++++++++
    running_mean = RunningMeanCollector()

    @eophis.all_in_all_out(geo_model=nemo, step=step, niter=niter)
    def loop_core(**inputs):
        temperature = inputs['temperature']
        salinity = inputs['salinity']
        density = do_something_with_nemo_fields( temperature, salinity )
        running_mean.update(density)
        
        outputs = {}
        # outputs['rho'] = density # in case you want to send back the density to NEMO
        
        return outputs

    #  Run
    # +++++
    eophis.starter(loop_core)

    # Write collected mean
    out_path = os.path.join(os.getcwd(), 'eophis_running_means.npy')
    running_mean.save(out_path)
    eophis.info(f'Wrote running mean to {out_path}')
    
# ============================ #
if __name__=='__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('--exec', dest='exec', type=str, default='prod', help='Execution type: preprod or prod')
    args = parser.parse_args()

    eophis.set_mode(args.exec)

    if args.exec == 'preprod':
        preproduction()
    elif args.exec == 'prod':
        production()
    else:
        eophis.abort(f'Unknown execution mode {args.exec}, use "preprod" or "prod"')
