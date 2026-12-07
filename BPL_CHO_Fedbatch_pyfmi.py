# Setup applicateion data BPL_CHO_Fedbatch_pyfmi 
# Author: Jan Peter Axelsson
#------------------------------------------------------------------------------------------------------------------
# 2026-08-21 - Created
# 2026-09-09 - Drop global prevFinalTime and let it be just internal to fmu_explore_pyfmi
# 2026-09-14 - Move definition of stateValue to the fmu_explore_pyfmi module ver 1.2.0
# 2026-09-17 - Decrease the framework to what is necessary and move matlotlib to the other setup-file
# 2026-09-22 - Change indentaiton from 3 spaces to 4
# 2026-12-07 - Keep model just for option, and extract MSL_usage, MSL_version, and BPL_version
# 2026-12-07 - Change to time_discrete_states and introduce clean-up section at the end
#------------------------------------------------------------------------------------------------------------------

#--------------------------------------------------------------------------------------------------
#  Framework
#--------------------------------------------------------------------------------------------------

# Setup framework
import platform
import locale
from pyfmi import load_fmu

# Set the environment - for Linux a JSON-file in the FMU is read
if platform.system() == 'Linux': locale.setlocale(locale.LC_ALL, 'en_US.UTF-8')

#--------------------------------------------------------------------------------------------------
#  Setup application FMU
#--------------------------------------------------------------------------------------------------

# Provde the right FMU and load for different platforms in user dialogue:
if platform.system() == 'Windows':
    print('Windows - run FMU pre-compiled JModelica 2.14')
    flag_vendor = 'JM'
    flag_type = 'CS'
    fmu_model ='BPL_CHO_Fedbatch_windows_jm_cs.fmu'        
    model = load_fmu(fmu_model, log_level=0)  
elif platform.system() == 'Linux':   
    flag_vendor = 'OM'
    flag_type = 'ME'
    if flag_vendor in ['OM','om']:
        print('Linux - run FMU pre-compiled OpenModelica') 
        if flag_type in ['CS','cs']:         
            fmu_model ='BPL_CHO_Fedbatch_linux_om_cs.fmu'    
            model = load_fmu(fmu_model, log_level=0) 
        if flag_type in ['ME','me']:         
            fmu_model ='BPL_CHO_Fedbatch_linux_om_me.fmu'    
            model = load_fmu(fmu_model, log_level=0)
    else:    
        print('There is no FMU for this platform')

# Provide various opts-profiles
if flag_type in ['CS', 'cs']:
    opts_std = model.simulate_options()
    opts_std['silent_mode'] = True
    opts_std['ncp'] = 500 
    opts_std['result_handling'] = 'binary'     
elif flag_type in ['ME', 'me']:
    opts_std = model.simulate_options()
    opts_std["CVode_options"]["verbosity"] = 50 
    opts_std['ncp'] = 500 
    opts_std['result_handling'] = 'binary'  
else:    
    print('There is no FMU for this platform')
  
# Provide various MSL and BPL versions
if flag_vendor in ['JM', 'jm']:
    MSL_usage = model.get('MSL.usage')[0]
    MSL_version = model.get('MSL.version')[0]
    BPL_version = model.get('BPL.version')[0]
elif flag_vendor in ['OM', 'om']:
    MSL_usage = '4.1.0 - used components: RealInput, RealOutput. CombiTimeTable, Types' 
    MSL_version = '4.1.0'
    BPL_version = 'Bioprocess Library version 2.3.2' 
else:    
    print('There is no FMU for this platform')

#--------------------------------------------------------------------------------------------------   

# Simulation time
simulationTime = 120.0

# Dictionary of time discrete states
time_discrete_states = {} 

# Define a minimal compoent list of the model as a starting point for describe('parts')
component_list_minimum = ['bioreactor', 'bioreactor.culture', 'bioreactor.broth_decay']

# Process diagram
fmu_process_diagram ='BPL_CHO_Fedbatch_process_diagram_om.png'

#--------------------------------------------------------------------------------------------------
#  Specific application constructs: parValue, parLocation, parCheck, diagrams, ax, lines
#--------------------------------------------------------------------------------------------------
   
# Create parValue
parValue = {}

# Create dictionary of parameters full name - to get values in the notebook
parLocation = {}

# Extra only for describe()

# Parameter value check - especially for hysteresis to avoid runtime error
parCheck = []

# Create list of diagrams to be plotted by simu()
diagrams = []

# Create an empty list axes to be defined in newplot() and plotted by simu() or show()
ax = []

# Create list of pens for the diagrams
lines = ['-','--',':','-.']

#------------------------------------------------------------------------------------------------------------------
#  Clean-up
#------------------------------------------------------------------------------------------------------------------

del model

