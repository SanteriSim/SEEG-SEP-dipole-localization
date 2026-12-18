set_paths
%%
clear
close all

subject_dir = '...'; % Subject label
cond = '...'; % left or right

fwd_dir = ['SEP_dipole_localization_files/forward_models/', subject_dir];
tform_dir = ['SEP_dipole_localization_files/transformations/', subject_dir];
seeg_dir = ['SEP_dipole_localization_files/seeg/', subject_dir];
results_dir = ['SEP_dipole_localization_files/results/', subject_dir];
fsavg_dir = 'SEP_dipole_localization_files/forward_models/simulations/fsavg/';
load([fwd_dir, 'bem'])
load([tform_dir, 'scn2mni'])
load([results_dir, 'N20_ground_truth'])

% Ref. coordinates are in mm
ref_left = ref_righthm*1e-3;
ref_left_mni = 1e-3*affine_tform(1e3*ref_left, scn2mni, true);
ref_right = ref_lefthm*1e-3;
ref_right_mni = 1e-3*affine_tform(1e3*ref_right, scn2mni, true);

if strcmp(cond, 'right')
    ref = ref_right;
    ref_mni = ref_right_mni;
else
    ref = ref_left;
    ref_mni = ref_left_mni;
end

% Dipole fit
load([results_dir, 'fit_N20_', cond])
err = 1e3*norm(r-ref);
r_mni = 1e-3*affine_tform(1e3*r, scn2mni, true);
ori_mni = (scn2mni(1:3,1:3)*ori')';

% Dipole amplitude (extrapolated over modeled interval
load([seeg_dir, 'SEP_', cond, '.mat'])
G = gain_vol_LC_dir(bem.T, bem.sigma_fpos, bem.meshes, bem.fpos, r, ori);
Q_amp = (G'*G)\G'*SEP.avg;

% fsavg template
[lh.p, lh.e] = mne_read_surface([fsavg_dir, 'lh.pial']);
[rh.p, rh.e] = mne_read_surface([fsavg_dir, 'rh.pial']);
lh.nop = size(lh.p,1); lh.noe = size(lh.e,1);
rh.nop = size(rh.p,1); rh.noe = size(rh.e,1);
pial_template = combine_meshes({lh, rh});

elecs_mni = 1e-3*affine_tform(1e3*bem.fpos, scn2mni, true);

% FIT
arr_length = 1e-3*20; msize = 70; lw = 1.5; f_alpha = 0.3; f_color = [0.7 0.7 0.7];
f1 = figure;
f1.Position = [633,345,609,603];
hold on
patch('Faces',pial_template.e,'Vertices',pial_template.p,'FaceColor',...
      f_color, 'EdgeColor','none','FaceAlpha', f_alpha)
scatter3(elecs_mni(:,1), elecs_mni(:,2), elecs_mni(:,3), 12, 'MarkerFaceColor', 'k', ...
    'markeredgecolor', 'k')
axis tight equal off; material dull; lighting gouraud;
scatter3(r_mni(1), r_mni(2), r_mni(3), msize, 'markerfacecolor', 'm',...
         'markeredgecolor', 'k')
scatter3(ref_mni(1), ref_mni(2), ref_mni(3), msize, 'markerfacecolor', 'none',...
         'MarkerEdgeColor', 'g', 'linewidth', lw)
quiver3(r_mni(1), r_mni(2), r_mni(3),...
       ori_mni(1), ori_mni(2), ori_mni(3), arr_length,...
       'm', 'ShowArrowHead', 'off', 'linewidth', 1.5)
view(85, 30)
light('Position', [0 0 1])
light('Position', [1 0.5 0])
ax = gca();
ax.FontSize = 14;
lg = legend('', '', 'Source estimate', 'Ground truth reference', '');
lg.Location = 'north';
lg.FontSize = 14;
fontname('Arial')

% Signal
f2 = figure;
f2.Position = [613,353,829,475];
tinds = 1e3*SEP.time > -40 & 1e3*SEP.time < 100; 
[~, i_peak] = min(abs(1e3*SEP.time - 1e3*t_peak));
plot(1e3*SEP.time(tinds), SEP.avg(:,tinds), 'linewidth', 1, 'Color', [0 0 0 0.3])
xlabel('Time (ms)', 'fontsize', 16)
ylabel('Voltage (\muV)', 'fontsize', 16)
ax = gca();
ax.FontSize = 18;
grid on; hold on
clr = [1 0 0];
t1 = 1e3*SEP.time(i_peak-1);
t2 = 1e3*SEP.time(i_peak);
yl = [-46 46];
ylim(yl)
x_points = [t1 t1 t2 t2];
y_points = [yl(1) yl(2) yl(2) yl(1)];
a = fill(x_points, y_points, clr);
a.FaceAlpha = 0.2;
a.EdgeColor = 'k';
a.EdgeAlpha = 0.1;
N_lg = size(SEP.avg,1)+1;
lg_string = cell(N_lg, 1);
for i = 1:N_lg-1
    lg_string{i} = '';
end
lg_string{N_lg} = 'Modeled interval';
lg = legend(lg_string);
lg.FontSize = 17;

% Dipole moment
f3 = figure;
f3.Position = [613,353,829,475];
tinds = 1e3*SEP.time >= -40 & 1e3*SEP.time < 100;
plot(1e3*SEP.time(tinds), 1e3*Q_amp(tinds), 'm', 'linewidth', 1.5);
xlabel('Time (ms)', 'fontsize', 16)
ylabel('Dipole moment (nAm)', 'fontsize', 16)
ax = gca();
ax.FontSize = 18;
grid on;
ylim([-30, 30])
