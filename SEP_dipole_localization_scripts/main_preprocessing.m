% Setup all the dependencies;
set_paths
%% Load data

clear
close all

subject_dir = '...';
cond = '...'; %left or right

% Directories
fwd_dir = ['SEP_dipole_localization_files/forward_models/', subject_dir];
seeg_dir = ['SEP_dipole_localization_files/seeg/', subject_dir];
results_dir = ['SEP_dipole_localization_files/results/', subject_dir];

% Raw seeg
load([seeg_dir, 'raw_', cond]);

% Meshes
load([fwd_dir, 'skull'])
load([fwd_dir, 'elecs'])

% Remove electrodes outside skull as a sanity check.
c = find_compartment(elecs.p, {skull});
include = c==1;
model_elecs = elecs.labels(include);
recording_elecs = strtrim(raw.ChannelNames);

[~, id, ~] = intersect(recording_elecs, model_elecs, 'stable');

% Define a fieldtrip struct for the continuous recording

seeg.label = recording_elecs(id)';
seeg.trial{1} = raw.Data(:, id)';
seeg.time{1} = raw.Time;

%% Explore data

% Visual inspection of the data
cfg = [];
cfg.viewmode = 'vertical';
cfg.continuous = 'yes';
cfg.channel = 1:20;
ft_databrowser(cfg, seeg)

%% Check if there are any bad channels

cfg        = [];
cfg.metric = 'maxabs';  
cfg.method = 'channel';
seeg    = ft_rejectvisual(cfg, seeg);

%% (1) Re-reference and hp-filter

cfg                 = [];
cfg.reref           = 'yes';
cfg.refchannel      = 'all';
cfg.refmethod       = 'avg';
cfg.implicitref     = raw.refChName;
cfg.bpfilter        = 'yes';
cfg.bpfilttype      = 'but';
cfg.bpfiltdir       = 'onepass';
cfg.bpfiltord       = 2;
cfg.bpfreq          = [20 200];
cfg.dftfilter       = 'yes';
cfg.dftfreq         = [50 100 150];

seeg = ft_preprocessing(cfg, seeg);
seeg.triggers = raw.TriggerEvents;


%% Independent component analysis
% Define the SEP interval lenght
t_pre = -0.5;
t_post = 0.5;

% Compute ICs
cfg        = [];
cfg.method = 'runica';
cfg.runica.pca = rank(seeg.trial{1}); % Number of principal components
cfg.randomseed = 69;
comp = ft_componentanalysis(cfg, seeg);
comp.triggers = seeg.triggers;

% Divide the data into segments according to triggers
comp_epoched = create_epochs(comp, t_pre, t_post);

% Plot segments of the IC time-series
clrs = repmat('k', [rank(seeg.trial{1})  1]);
cfg = [];
cfg.viewmode = 'vertical';
cfg.continuous = 'yes';
cfg.channel = 1:20;
cfg.blocksize = 18;
cfg.linecolor = clrs;
ft_databrowser(cfg, comp)

% Plot trial-wise plot
cfg = [];
cfg.viewmode = 'vertical';
cfg.continuous = 'no';
cfg.channel = 1:10;
ft_databrowser(cfg, comp_epoched)


%% Reject if ICA is able to separate interictal spikes
close all
reject = []; % Indices of components to be removed

cfg = [];
cfg.component = reject;
seeg = ft_rejectcomponent(cfg, comp, seeg);

%% Divide into epochs
t_pre = -0.5;
t_post = 0.5;
seeg = create_epochs(seeg, t_pre, t_post);

cfg = [];
cfg.viewmode = 'vertical';
cfg.continuous = 'no';
cfg.channel = 1:20;
ft_databrowser(cfg, seeg)

cfg        = [];
cfg.metric = 'maxabs';  
cfg.method = 'summary';
seeg = ft_rejectvisual(cfg, seeg);


%% Compute evoked responses

% Get trial averaged event related potentials 
cfg                   = [];
cfg.removemean        = 'yes';
cfg.covariance        = 'yes'; 
cfg.covariancewindow  = [-0.5 -0.002]; 
cfg.keeptrials        = 'no';
SEP = ft_timelockanalysis(cfg, seeg);
SEP.N_trials = length(seeg.trial);


%% Check
figure
subplot(2,1,1)
plot(SEP.time, SEP.avg, 'k')
subplot(2,1,2)
plot(SEP.time, std(SEP.avg,0,1), 'k')


%% Save
save([seeg_dir, 'SEP_', cond], 'SEP')