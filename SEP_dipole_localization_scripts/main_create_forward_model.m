set_paths
%% Load meshes and electrode coordinates
clear
subject_dir = '18/';
fwd_dir = ['SEP_dipole_localization_files/forward_models/', subject_dir];
seeg_dir = ['SEP_dipole_localization_files/seeg/', subject_dir];
fs_dir = ['SEP_dipole_localization_files/Freesurfer/', subject_dir];
load([fwd_dir, 'skull'])
load([fwd_dir, 'elecs'])
load([seeg_dir, 'SEP_left'])

%% Compute the forward models (1C and IHM)

meshes = {skull};
sigma = [0.33 0];
D = hbf_BEMOperatorsPhi_LC(meshes);
T_surf = hbf_TM_Phi_LC(D, sigma(1), sigma(2));

% Find the recorded electrodes
[~, ~, i_elecs] = intersect(SEP.label, elecs.labels, 'stable');
[T, sigma_fp] = TM_vol_LC(T_surf, meshes, sigma, elecs.p(i_elecs,:));

bem.type = 'vol';
bem.meshes = meshes;
bem.T = T;
bem.sigma_fpos = sigma_fp;
bem.fpos = elecs.p(i_elecs,:);
bem.labels = elecs.labels(i_elecs);
unit = eye(length(bem.labels));
bem.ref = unit - mean(unit,1);
save([fwd_dir, 'bem'], 'bem')


% Define a corresponding infinite homogeneous model
ihm.type = 'ihm';
ihm.sigma = sigma(1);
ihm.fpos = elecs.p(i_elecs,:);
ihm.labels = elecs.labels(i_elecs)';
ihm.ref = unit - mean(unit,1);
save([fwd_dir, 'ihm'], 'ihm')


%% Read Freesurfer wm-boundary 
I = ft_read_mri([fs_dir, 'mri/T1.mgz']);
vox2scn = I.hdr.vox2ras1; 
vox2tkr = I.hdr.tkrvox2ras; % assumes zero-based voxel indices

% Translate the position of the corner voxel for 1-based indexing
vox2tkr(1:3, 4) = vox2tkr(1:3, 4)-vox2tkr(1:3,1)-vox2tkr(1:3,2)-vox2tkr(1:3,3);
tkr2scn = vox2scn/vox2tkr;

% Read smooth white matter surface
[wm_lh.p, wm_lh.e] = mne_read_surface([fs_dir, 'surf/', 'lh.smoothwm']);
wm_lh.nop = size(wm_lh.p, 1); wm_lh.noe = size(wm_lh.e, 1);
[wm_rh.p, wm_rh.e] = mne_read_surface([fs_dir, 'surf/', 'rh.smoothwm']);
wm_rh.nop = size(wm_rh.p, 1); wm_rh.noe = size(wm_rh.e, 1);

% Downsample to roughly 10000 vertices
Nv = 5000;
[wm_lh.p, wm_lh.e] = meshresample(wm_lh.p, wm_lh.e, Nv/wm_lh.nop);
wm_lh.nop = size(wm_lh.p, 1); wm_lh.noe = size(wm_lh.e, 1);
[wm_rh.p, wm_rh.e] = meshresample(wm_rh.p, wm_rh.e, Nv/wm_rh.nop);
wm_rh.nop = size(wm_rh.p, 1); wm_rh.noe = size(wm_rh.e, 1);
wm = combine_meshes({wm_lh, wm_rh});
[wm.p, wm.e] = meshcheckrepair(wm.p, wm.e, 'fixmesh');

% Transform vertices to native space
wm.p = 1e-3*affine_tform(1e3*wm.p, tkr2scn, true);
wm_tri = triangulation(wm.e, wm.p);

% Compute normals
wm.n = vertexNormal(wm_tri);
save([fwd_dir, 'wm'], 'wm')

%% Compute lead field for the grid search

G_wm = bem.ref*gain_vol_LC_dir(bem.T, bem.sigma_fpos, bem.meshes, bem.fpos, wm.p, wm.n);
save([fwd_dir, 'G_wm'], 'G_wm')

G_wm_ihm = ihm.ref*gain_inf_dir(ihm.sigma, ihm.fpos, wm.p, wm.n);
save([fwd_dir, 'G_wm_ihm'], 'G_wm_ihm')
