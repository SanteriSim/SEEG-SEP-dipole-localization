set_paths
%%
clear
close all
subject_dir = '...';
cond = '...'; % left or right

fwd_dir = ['SEP_dipole_localization_files/forward_models/', subject_dir];
seeg_dir = ['SEP_dipole_localization_files/seeg/', subject_dir];
results_dir = ['SEP_dipole_localization_files/results/', subject_dir];

load([results_dir, 'N20_ground_truth'])
load([fwd_dir, 'bem']);
load([fwd_dir, 'ihm']);
load([fwd_dir, 'wm']);
load([fwd_dir, 'G_wm']);
load([fwd_dir, 'G_wm_ihm']);
load([fwd_dir, 'elecs']);
load([seeg_dir, 'SEP_', cond])

switch cond
    case 'left'
        ref = ref_righthm;
    case 'right'
        ref = ref_lefthm;
end

% Check N20 onset
figure
id = SEP.time >= -0.05 & SEP.time <= 0.10;
plot(1e3*SEP.time(id), SEP.avg(:,id), 'k')

%% Dipole fits

t_peak = 23.5e-3;
[~, tind] = min(abs(SEP.time - t_peak));
V = SEP.avg(:, tind-1:tind);
Cinv = eye(size(SEP.cov,1));

% BEM
% Grid search
Ns = size(G_wm, 2);
err = zeros(Ns, 1);
for i = 1:Ns
    j = (G_wm(:,i)'*Cinv*G_wm(:,i))\G_wm(:,i)'*Cinv*V;
    dif = V - G_wm(:,i)*j;
    err_t = diag(dif'*Cinv*dif);
    err(i) = sum(err_t);
end
[~, min_id] = min(err);
spos_init = wm.p(min_id, :);
sdir_init = wm.n(min_id, :);

% Simplex search
[r, Q, ori, gof] = fit_fixed_ECD(bem,V,Cinv,spos_init,sdir_init, 10000);
save([results_dir, 'fit_N20_', cond], 'r', 'Q', 'ori', 'gof', 't_peak')

% IHM:
% Grid search
Ns = size(G_wm_ihm, 2);
err = zeros(Ns, 1);
for i = 1:Ns
    j = (G_wm_ihm(:,i)'*Cinv*G_wm_ihm(:,i))\G_wm_ihm(:,i)'*Cinv*V;
    dif = V - G_wm_ihm(:,i)*j;
    err_t = diag(dif'*Cinv*dif);
    err(i) = sum(err_t);
end
[~, min_id] = min(err);
spos_init = wm.p(min_id, :);
sdir_init = wm.n(min_id, :);

% Simplex search
[r, Q, ori, gof] = fit_fixed_ECD(ihm,V,Cinv,spos_init,sdir_init, 10000);
save([results_dir, 'fit_N20_', cond, '_ihm'], 'r', 'Q', 'ori', 'gof', 't_peak')

