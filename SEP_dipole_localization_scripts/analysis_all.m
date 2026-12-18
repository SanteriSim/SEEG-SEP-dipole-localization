set_paths
%% Create a table and .csv file to gather all results in a single data structure
clear
close all

subject_label = [2 4 6 7:18]'; %Subject labels
N = length(subject_label);

left_hemi = false(N,1); right_hemi = false(N,1);
ref_L = nan(N,3); d_L = nan(N,1);
ref_R = nan(N,3); d_R = nan(N,1);

r_L = nan(N,3); ori_L = nan(N,3); err_L = nan(N,1); gof_L = nan(N,1); snr_L = nan(N,1); 
r_R = nan(N,3); ori_R = nan(N,3); err_R = nan(N,1); gof_R = nan(N,1); snr_R = nan(N,1); 
amp_peak_L = nan(N,1); amp_peak_R = nan(N,1);
noise_std_L = nan(N,1); noise_std_R = nan(N,1);
n_chan = nan(N,1); n_shafts = nan(N,1); t_peak = nan(N,1);
r_orig_L = nan(N,3); r_orig_R = nan(N,3);
r_bip_L = nan(N,3); r_bip_R = nan(N,3); err_bip_L = nan(N,1); err_bip_R = nan(N,1);
results_n20 = table(subject_label, left_hemi, right_hemi,...
                ref_L, r_L, ori_L, err_L, gof_L, snr_L, d_L,...
                ref_R, r_R, ori_R, err_R, gof_R, snr_R, d_R,...
                n_chan, t_peak, amp_peak_L, amp_peak_R, noise_std_L, ...
                noise_std_R, r_orig_L, r_orig_R, r_bip_L, r_bip_R, err_bip_L, err_bip_R);

results_n20_ihm = results_n20;

clear left_hemi right_hemi ref_L ref_R d_L d_R r_L r_R ori_L ori_R...
      err_L err_R gof_L gof_R n_chan t_peak amp_peak_L amp_peak_R r_orig_L...
      r_orig_R r_bip_L r_bip_R err_bip_L err_bip_R;


for i = 1:N
    % Load subject-specific files
    subject_id = subject_label(i);
    if subject_id < 10
        subject_dir = sprintf('0%d/', subject_id);
    else
        subject_dir = sprintf('%d/', subject_id);
    end
    results_dir = ['SEP_dipole_localization_files/results/', subject_dir];
    fwd_dir = ['SEP_dipole_localization_files/forward_models/', subject_dir];
    seeg_dir = ['SEP_dipole_localization_files/seeg/', subject_dir];
    tform_dir = ['SEP_dipole_localization_files/transformations/', subject_dir];

    load([fwd_dir, 'bem'])
    load([fwd_dir, 'ihm'])
    load([results_dir 'elec_side'])
    load([results_dir, 'N20_ground_truth'])
    load([tform_dir, 'scn2mni'])
    load([seeg_dir, 'raw_left'])

    % Ground truth sources (for checking the morph)
    results_n20.ref_L(i,:) = affine_tform(ref_righthm, scn2mni, true);
    results_n20.ref_R(i,:) = affine_tform(ref_lefthm, scn2mni, true);
    results_n20_ihm.ref_L(i,:) = affine_tform(ref_righthm, scn2mni, true);
    results_n20_ihm.ref_R(i,:) = affine_tform(ref_lefthm, scn2mni, true);

    %           ***** fits *****
    % LEFT
    load([seeg_dir, 'SEP_left'])
    load([results_dir, 'fit_N20_left'])
    load([results_dir, 'r_bip_left'])
    results_n20.r_L(i,:) = affine_tform(1e3*r, scn2mni, true);
    results_n20.r_bip_L(i,:) = affine_tform(1e3*r_bip, scn2mni, true);
    results_n20.r_orig_L(i,:) = 1e3*r;
    results_n20.ori_L(i,:) = ori*scn2mni(1:3,1:3)'/norm(ori*scn2mni(1:3,1:3)');
    results_n20.err_L(i) = norm(1e3*r - ref_righthm);
    results_n20.err_bip_L(i) = norm(1e3*r_bip - ref_righthm);
    results_n20.gof_L(i) = gof(end);
    C = diag(SEP.cov)/SEP.N_trials; % Noise variance
    G = bem.ref*gain_vol_LC_dir(bem.T,bem.sigma_fpos,bem.meshes,bem.fpos,r,ori);
    Ps = (G'*G)*Q(end)^2; % Total signal power
    Pn = sum(C); % Total noise power
    results_n20.snr_L(i) = 10*log10(Ps/Pn);
    [~, ti] = min(abs(SEP.time-t_peak));
    results_n20.amp_peak_L(i) = max(abs(SEP.avg(:, ti)));
    results_n20.t_peak(i) = t_peak;
    results_n20.noise_std_L(i) = sqrt(max(C));

    load([results_dir, 'fit_N20_left_ihm'])
    results_n20_ihm.r_L(i,:) = affine_tform(1e3*r, scn2mni, true);
    results_n20_ihm.ori_L(i,:) = ori*scn2mni(1:3,1:3)'/norm(ori*scn2mni(1:3,1:3)');
    results_n20_ihm.err_L(i) = norm(1e3*r - ref_righthm);
    results_n20_ihm.gof_L(i) = gof(end);
    C = diag(SEP.cov)/SEP.N_trials; % Noise variance
    G = ihm.ref*gain_inf_dir(ihm.sigma, ihm.fpos, r, ori);
    Ps = (G'*G)*Q(end)^2; % Total signal power
    Pn = sum(C); % Total noise power
    results_n20_ihm.snr_L(i) = 10*log10(Ps/Pn);



    % RIGHT
    load([seeg_dir, 'SEP_right'])
    load([results_dir, 'fit_N20_right'])
    load([results_dir, 'r_bip_right'])
    results_n20.r_R(i,:) = affine_tform(1e3*r, scn2mni, true);
    results_n20.r_bip_R(i,:) = affine_tform(1e3*r_bip, scn2mni, true);
    results_n20.r_orig_R(i,:) = 1e3*r;
    results_n20.ori_R(i,:) = ori*scn2mni(1:3,1:3)'/norm(ori*scn2mni(1:3,1:3)');
    results_n20.err_R(i) = norm(1e3*r - ref_lefthm);
    results_n20.err_bip_R(i) = norm(1e3*r_bip - ref_lefthm);
    results_n20.gof_R(i) = gof(end);
    C = diag(SEP.cov)/SEP.N_trials; % Noise variance
    G = bem.ref*gain_vol_LC_dir(bem.T,bem.sigma_fpos,bem.meshes,bem.fpos,r,ori);
    Ps = (G'*G)*Q(end)^2; % Total signal power
    Pn = sum(C); % Total noise power
    results_n20.snr_R(i) = 10*log10(Ps/Pn);
    [~, ti] = min(abs(SEP.time-t_peak));
    results_n20.amp_peak_R(i) = max(abs(SEP.avg(:, ti)));
    results_n20.noise_std_R(i) = sqrt(max(C));

    load([results_dir, 'fit_N20_right_ihm'])
    results_n20_ihm.r_R(i,:) = affine_tform(1e3*r, scn2mni, true);
    results_n20_ihm.ori_R(i,:) = ori*scn2mni(1:3,1:3)'/norm(ori*scn2mni(1:3,1:3)');
    results_n20_ihm.err_R(i) = norm(1e3*r - ref_lefthm);
    results_n20_ihm.gof_R(i) = gof(end);
    C = diag(SEP.cov)/SEP.N_trials; % Noise variance
    G = ihm.ref*gain_inf_dir(ihm.sigma, ihm.fpos, r, ori);
    Ps = (G'*G)*Q(end)^2; % Total signal power
    Pn = sum(C); % Total noise power
    results_n20_ihm.snr_R(i) = 10*log10(Ps/Pn);

    %***** Define additional variables of interest
    results_n20.n_chan(i) = length(raw.labels);
    % Find coordinates of each contact
    N_elec = size(bem.fpos, 1);
    
    % Determine the distance to nearest contact
    d_left = zeros(N_elec, 1);
    d_right = zeros(N_elec, 1);
    for j = 1:N_elec
        d_left(j) = norm(bem.fpos(j,:)-1e-3*ref_righthm);
        d_right(j) = norm(bem.fpos(j,:)-1e-3*ref_lefthm);
    end
    results_n20.d_L(i) = 1e3*min(d_left);
    results_n20.d_R(i) = 1e3*min(d_right);

    results_n20_ihm.d_L(i) = 1e3*min(d_left);
    results_n20_ihm.d_R(i) = 1e3*min(d_right);

    % Implantation laterality
    if strcmp(elec_side, 'left')
        results_n20.left_hemi(i) = true;
        results_n20_ihm.left_hemi(i) = true;
    elseif strcmp(elec_side, 'right')
        results_n20.right_hemi(i) = true;
        results_n20_ihm.right_hemi(i) = true;
    else
        results_n20.left_hemi(i) = true;
        results_n20.right_hemi(i) = true;
        results_n20_ihm.left_hemi(i) = true;
        results_n20_ihm.right_hemi(i) = true;
    end
end

writetable(results_n20, 'SEP_dipole_localization_files/results_n20.csv')
writetable(results_n20_ihm, 'SEP_dipole_localization_files/results/results_n20_ihm.csv')
save('SEP_dipole_localization_files/results/results_n20.mat', 'results_n20')
save('SEP_dipole_localization_files/results/results_n20_ihm.mat', 'results_n20_ihm')


%% Load template brain
clear; close all
% Read fsaverage template brain
fsavg = 'SEP_dipole_localization_files/forward_models/simulations/fsavg/';
[lh.p, lh.e] = mne_read_surface([fsavg, 'lh.pial']);
[rh.p, rh.e] = mne_read_surface([fsavg, 'rh.pial']);
lh.nop = size(lh.p,1); lh.noe = size(lh.e,1);
rh.nop = size(rh.p,1); rh.noe = size(rh.e,1);
pial_template = combine_meshes({lh, rh}); % This is in MNI152 coordinates

load('SEP_dipole_localization_files/results/results_n20.mat');
T = results_n20;
clear results_n20

r_contra_L = T.r_L(T.right_hemi,:);
r_contra_R = T.r_R(T.left_hemi,:);
r_ipsi_L = T.r_L(~T.right_hemi,:);
r_ipsi_R = T.r_R(~T.left_hemi,:);

ori_contra_L = T.ori_L(T.right_hemi,:);
ori_contra_R = T.ori_R(T.left_hemi,:);
ori_ipsi_L = T.ori_L(~T.right_hemi,:);
ori_ipsi_R = T.ori_R(~T.left_hemi,:);

err_contra_L = T.err_L(T.right_hemi,:);
err_contra_R = T.err_R(T.left_hemi,:);
err_ipsi_L = T.err_L(~T.right_hemi,:);
err_ipsi_R = T.err_R(~T.left_hemi,:);

gof_contra_L = T.gof_L(T.right_hemi,:);
gof_contra_R = T.gof_R(T.left_hemi,:);
gof_ipsi_L = T.gof_L(~T.right_hemi,:);
gof_ipsi_R = T.gof_R(~T.left_hemi,:);

amp_contra_L = T.amp_peak_L(T.right_hemi,:);
amp_contra_R = T.amp_peak_R(T.left_hemi,:);
amp_ipsi_L = T.amp_peak_L(~T.right_hemi,:);
amp_ipsi_R = T.amp_peak_R(~T.left_hemi,:);

noise_std_contra_L = T.noise_std_L(T.right_hemi,:);
noise_std_contra_R = T.noise_std_R(T.left_hemi,:);
noise_std_ipsi_L = T.noise_std_L(~T.right_hemi,:);
noise_std_ipsi_R = T.noise_std_R(~T.left_hemi,:);

sub_contra_L = T.subject_label(T.right_hemi,:);
sub_contra_R = T.subject_label(T.left_hemi,:);
sub_contra = [sub_contra_L; sub_contra_R];

err_contra = [err_contra_L; err_contra_R];
err_ipsi = [err_ipsi_L; err_ipsi_R];
gof_contra = [gof_contra_L; gof_contra_R];
gof_ipsi = [gof_ipsi_L; gof_ipsi_R];
amp_contra = [amp_contra_L; amp_contra_R];
amp_ipsi = [amp_ipsi_L; amp_ipsi_R];
sub_contra = [sub_contra_L; sub_contra_R];
noise_std_contra = [noise_std_contra_L; noise_std_contra_R];
noise_std_ipsi = [noise_std_ipsi_L; noise_std_ipsi_R];
err_contra_bip = [T.err_bip_L(T.right_hemi,:); T.err_bip_R(T.left_hemi,:)];

%%
[R,P] = corr(gof_contra(~isnan(err_contra)), err_contra(~isnan(err_contra)), 'Type','Spearman');

median(err_contra, 'omitnan')
quantile(err_contra(~isnan(err_contra)), 0.25)
quantile(err_contra(~isnan(err_contra)), 0.75)

median(err_ipsi, 'omitnan')
quantile(err_ipsi(~isnan(err_ipsi)), 0.25)
quantile(err_ipsi(~isnan(err_ipsi)), 0.75)

median(gof_contra)
quantile(gof_contra, 0.25)
quantile(gof_contra, 0.75)

%% Plot 
arr_length = 20; msize = 70; lw = 1.5; f_alpha = 0.3; f_color = [0.7 0.7 0.7];

f1 = figure;
f1.Position = [633,380,503,568];
% ***Contralateral implantation***
r_left = r_contra_L; r_right = r_contra_R;
ori_left = arr_length*ori_contra_L; ori_right = arr_length*ori_contra_R;

% Template brain mesh
patch('Faces',pial_template.e,'Vertices', 1e3*pial_template.p,'FaceColor',...
      f_color, 'EdgeColor', 'none', 'FaceAlpha', f_alpha);
light('Position', [0 0 1])
light('Position', [-1 0.5 0])
axis tight equal off; material dull; lighting gouraud; hold on
Xlim = get(gca, 'xlim');
Ylim = get(gca, 'ylim');
Zlim = get(gca, 'zlim');

% Left median nerve stimulus
scatter3(r_left(:,1), r_left(:,2), r_left(:,3),...
         msize, 'markerfacecolor', 'g','markeredgecolor', 'k')
quiver3(r_left(:,1), r_left(:,2), r_left(:,3),...
        ori_left(:,1), ori_left(:,2), ori_left(:,3), ...
        'off', 'g', 'ShowArrowHead', 'off', 'linewidth', lw)
% Right median nerve stimulus
scatter3(r_right(:,1), r_right(:,2), r_right(:,3),...
         msize, 'markerfacecolor', 'm','markeredgecolor', 'k')
quiver3(r_right(:,1), r_right(:,2), r_right(:,3),...
        ori_right(:,1), ori_right(:,2), ori_right(:,3), ...
        'off', 'm', 'ShowArrowHead', 'off', 'linewidth', lw)


lg = legend('', 'Left median nerve N20', '', 'Right median nerve N20','');
%lg = legend('', 'Left median nerve N20', 'Right median nerve N20');
lg.Location = 'northwest';
lg.FontSize = 16;
fontname('Arial')

% ***Ipsilateral implantation***
r_left = r_ipsi_L; r_right = r_ipsi_R;
ori_left = arr_length*ori_ipsi_L; ori_right = arr_length*ori_ipsi_R;

f2 = figure;
f2.Position = [633,380,503,568];
% Template brain mesh
patch('Faces',pial_template.e,'Vertices', 1e3*pial_template.p,'FaceColor',...
      f_color, 'EdgeColor', 'none', 'FaceAlpha', f_alpha);
light('Position', [0 0 1])
light('Position', [-1 0.5 0])
axis tight equal off; material dull; lighting gouraud; hold on
set(gca, 'xlim', Xlim)
set(gca, 'ylim', Ylim)
set(gca, 'zlim', Zlim)
% Left median nerve stimulus
scatter3(r_left(:,1), r_left(:,2), r_left(:,3),...
         msize, 'markerfacecolor', 'g','markeredgecolor', 'k')
quiver3(r_left(:,1), r_left(:,2), r_left(:,3),...
        ori_left(:,1), ori_left(:,2), ori_left(:,3), ...
        'off', 'g', 'ShowArrowHead', 'off', 'linewidth', lw)
% Right median nerve stimulus
scatter3(r_right(:,1), r_right(:,2), r_right(:,3),...
         msize, 'markerfacecolor', 'm', 'markeredgecolor', 'k')
quiver3(r_right(:,1), r_right(:,2), r_right(:,3),...
        ori_right(:,1), ori_right(:,2), ori_right(:,3), ...
        'off', 'm', 'ShowArrowHead', 'off', 'linewidth', lw)
fontname('Arial')

%%
d = [T.d_L; T.d_R];
err = [T.err_L; T.err_R];
gof = [T.gof_L; T.gof_R];
snr = [T.snr_L; T.snr_R];

id = err < 10;
d(id)

d_sim = linspace(0, 70, 100);
load('results/p_sim')
err_sim = 10^p(2)*d_sim.^p(1);
label_fs = 20;
ax_fs = 20;
f1 = figure;
f1.Position = [689,428,558,460];
hold on
plot(d, err, '.', 'markersize', 20)
plot(d_sim, err_sim, 'k--')
xlabel('Distance to nearest contact (mm)', 'fontsize', label_fs)
ylabel('Localization error (mm)', 'fontsize', label_fs)
grid on
ax = gca();
ax.FontSize = ax_fs;
fontname('Arial')
lg = legend('SEP fits', 'Simulation');
lg.Location = 'northwest';

f2 = figure; 
f2.Position = [689,428,558,460];
hold on
plot(snr, err, '.', 'markersize', 20)
xlabel('Signal-to-noise ratio (dB)', 'fontsize', label_fs)
ylabel('Localization error (mm)', 'fontsize', label_fs)
xlim([-10, 20])
grid on
ax = gca();
ax.FontSize = ax_fs;
fontname('Arial')


%% Calculate interesting quantities:
load('results/results_n20_ihm.mat');
T = results_n20_ihm;
clear results

err_contra_ihm = [T.err_L(T.right_hemi,:); T.err_R(T.left_hemi,:)];
gof_contra_ihm = [T.gof_L(T.right_hemi,:); T.gof_R(T.left_hemi,:)];

median(err_contra_ihm, 'omitnan')
quantile(err_contra_ihm(~isnan(err_contra_ihm)), 0.25)
quantile(err_contra_ihm(~isnan(err_contra_ihm)), 0.75)

median(gof_contra_ihm)
quantile(gof_contra_ihm, 0.25)
quantile(gof_contra_ihm, 0.75)

median(err_contra_bip, 'omitnan')
quantile(err_contra_bip(~isnan(err_contra_bip)), 0.25)
quantile(err_contra_bip(~isnan(err_contra_bip)), 0.75)

signrank(err_contra, err_contra_ihm)
signrank(gof_contra, gof_contra_ihm)

signrank(err_contra_bip, err_contra)
signrank(err_contra_bip, err_contra_ihm)

%% Compare between models and localization methods
load('results/results_n20.mat');
T = results_n20;
clear results_n20

G_bem = cell(size(err_contra));
G_bem(:) = {'1C-BEM'};
G_ihm = cell(size(err_contra));
G_ihm(:) = {'IHM'};
G_bip = cell(size(err_contra));
G_bip(:) = {'Maximum diff.'};
err = [err_contra err_contra_ihm err_contra_bip];
grp = categorical([G_bem G_ihm G_bip]);
grp = reordercats(grp,{'1C-BEM' 'IHM' 'Maximum diff.'});

f1 = figure;
f1.Position = [603,444,542,481];
b = boxchart(grp(:), err(:), 'Notch','off'); hold on;
b.MarkerStyle = '.';
b.MarkerSize = 10;
b.BoxFaceAlpha = 0.07;
p = parallelcoords(err, 'Color', 0.6*[1 1 1], 'LineStyle', '--',...
  'Marker', '.', 'MarkerSize', 10);
ax = gca();
ax.FontSize = 14;
fontname('Arial')
ylabel(ax, 'Localization error (mm)')
grid on;

gof = [gof_contra gof_contra_ihm];
grp = categorical([G_bem G_ihm]);

f2 = figure;
f2.Position = [603,444,542,481];
b = boxchart(grp(:), 100*gof(:), 'Notch','off'); hold on;
b.MarkerStyle = '.';
b.MarkerSize = 10;
b.BoxFaceAlpha = 0.07;
p = parallelcoords(100*gof, 'Color', 0.6*[1 1 1], 'LineStyle', '--',...
  'Marker', '.', 'MarkerSize', 10);
ax = gca();
ax.FontSize = 14;
fontname('Arial')
ylabel(ax, 'Goodness-of-fit (%)')
grid on;

