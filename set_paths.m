% Set all required paths

% Remove all unnecessary dependencies to avoid mismatches
restoredefaultpath;
addpath('matlab_tools')
addpath('external')
addpath ~/matlab/hbf_lc_p-master
hbf_SetPaths();
addpath('~/matlab/fieldtrip-master')
addpath('/work/modules/Ubuntu/14.04/amd64/common/mne/MNE-2.7.4-3434-Linux-x86_64/share/matlab')
addpath(genpath('~/matlab/iso2mesh'));

ft_defaults;
clear tools
clear RESTOREDEFAULTPATH_EXECUTED