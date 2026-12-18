set_paths
%% Load reference model and simulate cortical dipoles
clear
fwd_dir = 'SEP_dipole_localization_files/forward_models/simulations/';
load('SEP_dipole_localization_files/seeg/<subject>/SEP_right')
load([fwd_dir, 'geometry-m2ref.mat'])
load([fwd_dir, 'LFM-m2ref-sn10000-tLG.mat']) % Linear Galerkin
spos = cortex.p;
sdir = VertexNormals(cortex.p, cortex.e);
Ns = size(spos,1);

% Simulate gaussian noise based on real recordings:
[~, ~, i_lead] = intersect(labels_fp, SEP.label, 'stable');
Cn = 1e-12*SEP.cov(i_lead, i_lead)/SEP.N_trials; % Noise covariance
R = rank(Cn);
[U,Lambda] = eig(Cn); 
[~, ord] = sort(diag(Lambda),'descend');
U = U(:,ord);
Lambda = Lambda(ord,ord);
% Simulate uncorrelated noise and transform
N = U(:,1:R)*mvnrnd(zeros(R,1), Lambda(1:R, 1:R), Ns)';

% Sanity check
test = cov(N');
figure; scatter(Cn, cov(N'), '.')

% Simulate measurement
Q = 20e-9;
V = LFM*Q + N;

clear bmeshes cortex LFM
%% Create test models
load([fwd_dir, 'geometry-m2test'])
cortex.n = VertexNormals(cortex.p, cortex.e);

% 1. Resampled 2-compartment model with LC BEM
sigma = [0.33 1.79 0]; %brain, csf, out
D = hbf_BEMOperatorsPhi_LC(bmeshes);
T_surf = hbf_TM_Phi_LC(D, sigma(1:2), sigma(2:3));
[T, sigma_fp] = TM_vol_LC(T_surf, bmeshes, sigma, fp);

bem_2C.type = 'vol';
bem_2C.meshes = bmeshes;
bem_2C.T = T;
bem_2C.sigma_fpos = sigma_fp;
bem_2C.fpos = fp;
bem_2C.labels = labels_fp;
unit = eye(size(fp, 1));
bem_2C.ref = unit - mean(unit,1);

% 1-compartment model with LC BEM
sigma = [0.33 0];
D = hbf_BEMOperatorsPhi_LC(bmeshes(2));
T_surf = hbf_TM_Phi_LC(D, sigma(1), sigma(2));
[T, sigma_fp] = TM_vol_LC(T_surf, bmeshes(2), sigma, fp);

bem_1C.type = 'vol';
bem_1C.meshes = bmeshes(2);
bem_1C.T = T;
bem_1C.sigma_fpos = sigma_fp;
bem_1C.fpos = fp;
bem_1C.labels = labels_fp;
unit = eye(size(fp, 1));
bem_1C.ref = unit - mean(unit,1);

% Infinite homogeneous
sigma = 0.33;
ihm.type = 'ihm';
ihm.sigma = sigma;
ihm.fpos = fp;
ihm.labels = labels_fp;
ihm.ref = unit - mean(unit,1);

clear T T_surf D
%% Fit dipoles

G_2C = bem_2C.ref*gain_vol_LC_dir(bem_2C.T, bem_2C.sigma_fpos,...
                    bem_2C.meshes, bem_2C.fpos, cortex.p, cortex.n);

G_1C = bem_1C.ref*gain_vol_LC_dir(bem_1C.T, bem_1C.sigma_fpos,...
                    bem_1C.meshes, bem_1C.fpos, cortex.p, cortex.n);

G_ihm = ihm.ref*gain_inf_dir(ihm.sigma, ihm.fpos, cortex.p, cortex.n);

N_test = size(cortex.p, 1);
r0_2C = zeros(Ns, 3);
r0_1C = zeros(Ns, 3);
r0_ihm = zeros(Ns, 3);

for i_spos = 1:Ns
    fprintf("Source: %d\n", i_spos)
    eps_2C = zeros(N_test, 1);
    eps_1C = zeros(N_test, 1);
    eps_ihm = zeros(N_test, 1);
    for i_test = 1:N_test
        g = G_2C(:, i_test);
        Q_est = (g'*g)\g'*V(:, i_spos);
        dif = g*Q_est - V(:, i_spos);
        eps_2C(i_test) = vecnorm(dif,2,1);
    
        g = G_1C(:, i_test);
        Q_est = (g'*g)\g'*V(:, i_spos);
        dif = g*Q_est - V(:, i_spos);
        eps_1C(i_test) = vecnorm(dif,2,1);
    
        g = G_ihm(:, i_test);
        Q_est = (g'*g)\g'*V(:, i_spos);
        dif = g*Q_est - V(:, i_spos);
        eps_ihm(i_test) = vecnorm(dif,2,1);
    end
    [~, i_min] = min(eps_2C);
    r0_2C(i_spos, :) = cortex.p(i_min,:);

    [~, i_min] = min(eps_1C);
    r0_1C(i_spos, :) = cortex.p(i_min,:);

    [~, i_min] = min(eps_ihm);
    r0_ihm(i_spos, :) = cortex.p(i_min,:);
end

Cinv = eye(size(V,1));

[r_2C, Q_2C, gof_2C] = fit_moving_ECD(bem_2C, V, Cinv, r0_2C, 10000);
[r_1C, Q_1C, gof_1C] = fit_moving_ECD(bem_1C, V, Cinv, r0_1C, 10000);
[r_ihm, Q_ihm, gof_ihm] = fit_moving_ECD(ihm, V, Cinv, r0_ihm, 10000);

save('SEP_dipole_localization_files/results/head_model_sim')


%%
load([fwd_dir, 'geometry-m2ref.mat'])

err = vecnorm(r_1C-spos, 2, 2);
msize = 25;
d = zeros(Ns, 1);
for i = 1:Ns
    d(i) = min(vecnorm(spos(i,:) - bem_1C.fpos, 2, 2));
end
id = err > 1;
err(id) = nan;


f1 = figure;
f1.Position = [603 341 549 624];
hold on
patch('Faces',cortex.e,'Vertices',cortex.p, 'FaceVertexCData', 1e3*err,...
          'FaceColor','interp', 'EdgeColor', 'none', 'FaceAlpha', 0.4);
light('Position', [0 0 1])
light('Position', [1 0.5 0])
colormap(gca, brewermap(20, 'YlGnBu'))
set(gca, 'ColorScale', 'log')
cb = colorbar;
cb.FontSize = 13;
cb.Label.String = 'Localization error (mm)';
cb.Location = 'westoutside';
cb.Ticks = [0.1 1 10 100];
cb.TickLabels = {'0.1' '1' '10' '100'};
cb.FontSize = 17;
axis tight equal off; material dull; lighting gouraud;
p = bem_1C.fpos;
scatter3(p(:,1), p(:,2), p(:,3),msize, 'MarkerFaceColor', 'k', ...
    'markeredgecolor', 'k')
fontname('arial')

% W.r.t. distance
inds = ~isnan(err);
p = polyfit(log10(1e3*d(inds)), log10(1e3*err(inds)), 1);
save('p_sim.mat', 'p')

f2 = figure;
f2.Position = [572 393 629 453];
loglog(1e3*d, 1e3*err, 'b.')
hold on; grid on
d_tmp = 1e3*logspace(-3, -1, 100);
loglog(d_tmp, 10^p(2)*d_tmp.^p(1),'k--', 'LineWidth', 1.2)
lg = legend('Dipole fits', [' \alpha = ',sprintf('%.2f', p(1))]);
lg.FontSize = 15;
lg.Location = 'northwest';
ax = gca();
ax.FontSize = 17;
ax.FontName = 'Arial';
xlabel('Distance to nearest contact (mm)', 'fontsize', 16)
ylabel('Localization error (mm)', 'fontsize', 16)
xlim([1, 100])
ylim([0.2, 210])
ax.YTick = ([1 10 100]);
ax.YTickLabels = {'1', '10', '100'};
ax.XTick = ([1 10 100]);
ax.XTickLabels = {'1', '10', '100'};

%%
rad = 0.01; % averaging radius
rho = zeros(Ns, 1); % density of estimate
mask = double(err > 1e-2);
for i = 1:Ns
    ds = vecnorm(r_1C-cortex.p(i,:), 2, 2);
    rho(i) = sum(ds < rad & mask)/(4/3*pi*(1e2*rad)^3);
end

p_elec = bem_1C.fpos;
msize = 25;
lpos = [0 0 1];
cb_fsize = 17;
f1 = figure;
f1.Position = [603 341 549 624];
axis equal tight off
hold on
scatter3(p_elec(:,1), p_elec(:,2), p_elec(:,3), msize, 1e12*diag(Cn), 'filled');
colormap(gca(), 'hot')
patch('Faces',cortex.e,'Vertices', cortex.p,'FaceColor','k', 'EdgeColor', 'none', 'FaceAlpha', 0.1);
light('Position', lpos)
lighting gouraud
cb = colorbar;
cb.FontSize = cb_fsize;
cb.Label.String = 'Noise variance (\muV^2)';
cb.Label.FontSize = cb_fsize;
cb.Location = 'westoutside';

f2 = figure;
f2.Position = [603 341 549 624];
axis equal tight off
hold on
patch('Faces',cortex.e,'Vertices', cortex.p, 'FaceVertexCData', rho,...
          'FaceColor','interp', 'EdgeColor', 'none', 'FaceAlpha', 0.7);
light('Position', lpos)
lighting gouraud
view(0, 90)
colormap(gca, 'hot')
cb = colorbar;
cb.FontSize = cb_fsize;
cb.Label.String = 'Density (1/cm^{3})';
cb.Label.FontSize = cb_fsize;
cb.Location = 'westoutside';

%%

id = d < 1e-2;

err_2C = vecnorm(r_2C-spos, 2, 2);
err_1C = vecnorm(r_1C-spos, 2, 2);
err_ihm = vecnorm(r_ihm-spos, 2, 2); 
amp_2C = vecnorm(Q_2C, 2, 2);
amp_1C = vecnorm(Q_1C, 2, 2);
amp_ihm = vecnorm(Q_ihm, 2, 2); 

grp_2C = zeros(size(err_2C));
grp_2C(:) = 1;
grp_1C = zeros(size(err_1C));
grp_1C(:) = 2;
grp_ihm = zeros(size(err_ihm));
grp_ihm(:) = 3;

err = [err_2C(id) err_1C(id) err_ihm(id)];
gof = [gof_2C(id) gof_1C(id) gof_ihm(id)];
amp = [amp_2C(id) amp_1C(id) amp_ihm(id)];
grp = ([grp_2C(id) grp_1C(id) grp_ihm(id)]);

RGB = orderedcolors("glow");

msz = 5;
f1 = figure;
f1.Position = [502,437,661,502];
eps = 0.2; % Parameter controlling how the width of the median line is calculated
med = 1e3*median(err, 1);
hold on
axis tight
s = swarmchart(grp(:), 1e3*err(:), msz);
s.MarkerFaceColor = RGB(1,:);
s.MarkerEdgeColor = 'none';
s.MarkerFaceAlpha = 0.5;

% Plot medians
s_raw = struct(s); % Create a struct to access hidden variables
x_data = s_raw.XData;
y_data = s_raw.YData;
jitters = s_raw.XYZJitter(:,1);
for i = 1:3
    dx = max(abs(jitters(x_data == i & abs(y_data-med(i)) < eps)));
    plot([i-dx i+dx], [med(i) med(i)], 'k-', 'LineWidth', 2)
end
ax = gca();
ax.FontSize = 16;
ax.XTick = [1 2 3];
ax.XTickLabel = {'2C-BEM', '1C-BEM', 'IHM'};
ylabel(ax, 'Localization error (mm)')
grid on;
ylim([-1 25])
xlim([0.4 3.6])

f2 = figure;
f2.Position = [502,437,661,502];
eps = 0.2; % Parameter controlling how the width of the median line is calculated
med = 1e2*median(gof, 1);
hold on
axis tight
s = swarmchart(grp(:), 1e2*gof(:), msz);
s.MarkerFaceColor = RGB(2,:);
s.MarkerEdgeColor = 'none';
s.MarkerFaceAlpha = 0.5;

% Plot medians
s_raw = struct(s); % Create a struct to access hidden variables
x_data = s_raw.XData;
y_data = s_raw.YData;
jitters = s_raw.XYZJitter(:,1);
for i = 1:3
    dx = max(abs(jitters(x_data == i & abs(y_data-med(i)) < eps)));
    plot([i-dx i+dx], [med(i) med(i)], 'k-', 'LineWidth', 2)
end
ax = gca();
ax.FontSize = 16;
ax.XTick = [1 2 3];
ax.XTickLabel = {'2C-BEM', '1C-BEM', 'IHM'};
ylabel(ax, 'Goodness-of-fit (%)')
grid on
xlim([0.4 3.6])
ylim([0 100])

%%
1e3*median(err, 1)
1e3*quantile(err, 0.25, 1) 
1e3*quantile(err, 0.75, 1) 

1e2*median(gof, 1)
1e2*quantile(gof, 0.25, 1) 
1e2*quantile(gof, 0.75, 1)
 
p1 = signrank(err(:,1),err(:,2));
p2 = signrank(err(:,1),err(:,3));
p3 = signrank(err(:,2),err(:,3));

[rho1, p1] = corr(gof(:,1), err(:,1), 'Type', 'Spearman');
[rho2, p2] = corr(gof(:,2), err(:,2), 'Type', 'Spearman');
[rho3, p3] = corr(gof(:,3), err(:,3), 'Type', 'Spearman');

