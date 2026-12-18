set_paths
%% Define a single electrode shaft with 7 contacts. The shaft is centered in origin and oriented along z-axis.
clear

% Shaft parameters
Nc = 7;
assert(mod(Nc,2) == 1)

L_contact = 2e-3;
L_insulation = 1.5e-3;
radius = 0.4e-3;	  
D = L_contact + L_insulation;
Ndiv = 30;

% Define the centers of electrode contacts in 3D space
z_contact = (-(Nc-1)/2*D : D : (Nc-1)/2*D)';
p_contact = zeros(Nc,3); p_contact(:,3) = z_contact;

% Define the centers of insulation pieces
z_insulation = (-D/2-(Nc-1)/2*D : D: D/2+(Nc-1)/2*D)';
p_insulation = zeros(Nc+1,3); p_insulation(:,3) = z_insulation;
%% Define a contact mesh
[contact.p, contact.e] = meshacylinder([0,0,-L_contact/2], [0,0,L_contact/2],...
                                       radius, 1, 1, Ndiv);
contact.e = contact.e(:,1:3);
[contact.p, contact.e] = meshcheckrepair(contact.p, contact.e);
hbf_CheckMesh(contact);

figure;
f_alpha = 0.3; f_color = [0.7 0.7 0.7];
hold on
patch('Faces',contact.e,'Vertices',contact.p,'FaceColor',...
      f_color, 'EdgeColor','k','FaceAlpha', f_alpha)
axis equal
%% Define a mesh for a realistic shaft

% Divide the contact mesh into insulation interfaces and side
eps = 1e-10;
id_side = abs(face_normals(contact)*[0; 0; 1]) < eps;

interf = contact;
interf.e = contact.e(~id_side,:);
interf = mesh_clean(interf);

S_contact = contact;
S_contact.e = contact.e(id_side,:);
S_contact = mesh_clean(S_contact);

% Define an insulation mesh
[insulation.p, insulation.e] = meshacylinder([0,0,-L_insulation/2], [0,0,L_insulation/2],...
                                             radius, 1, 1, Ndiv);
insulation.e = insulation.e(:,1:3);
[insulation.p, insulation.e] = meshcheckrepair(insulation.p, insulation.e);
hbf_CheckMesh(insulation);

% Insulation mesh for the insulation cap on the negative side
id_interf = abs(face_normals(insulation)*[0; 0; 1]-1) < eps;
S_insulation_ncap = insulation;
S_insulation_ncap.e = insulation.e(~id_interf,:);
S_insulation_ncap = mesh_clean(S_insulation_ncap);

% Insulation mesh for the insulation cap on the positive side
id_interf = abs(face_normals(insulation)*[0; 0; 1]+1) < eps;
S_insulation_pcap = insulation;
S_insulation_pcap.e = insulation.e(~id_interf,:);
S_insulation_pcap = mesh_clean(S_insulation_pcap);

% Insulation mesh for the middle pieces:
id_side = abs(face_normals(insulation)*[0; 0; 1]) < eps;
S_insulation_mid = insulation;
S_insulation_mid.e = insulation.e(id_side,:);
S_insulation_mid = mesh_clean(S_insulation_mid);

% Translate and combine the contact meshes
Se = cell(Nc, 1);
Sa = cell(Nc, 1);
for i = 1:Nc
    tmp = S_contact;
    tmp.p = tmp.p + p_contact(i,:);
    Se{i} = tmp;

    tmp = interf;
    tmp.p = tmp.p + p_contact(i,:);
    Sa{i} = tmp;
end
Se = combine_meshes(Se);
Sa = combine_meshes(Sa);

% Translate and combine insulations
Si = cell(Nc+1, 1);

tmp = S_insulation_ncap;
tmp.p = tmp.p + p_insulation(1,:);
Si{1} = tmp;

tmp = S_insulation_pcap;
tmp.p = tmp.p + p_insulation(Nc+1,:);
Si{Nc+1} = tmp;

for i = 2:Nc
    tmp = S_insulation_mid;
    tmp.p = tmp.p + p_insulation(i,:);
    Si{i} = tmp;
end
Si = combine_meshes(Si);

% Meshes
mesh_A = {Se, Si, Sa};

%% Check
f_alpha = 0.3;
figure;
hold on
patch('Faces',Se.e,'Vertices',Se.p,'FaceColor',...
      [1 0 0], 'EdgeColor','none','FaceAlpha', f_alpha)
patch('Faces',Si.e,'Vertices',Si.p,'FaceColor',...
      [0 1 0], 'EdgeColor','none','FaceAlpha', f_alpha)
patch('Faces',Sa.e,'Vertices',Sa.p,'FaceColor',...
      [0 0 1], 'EdgeColor','none','FaceAlpha', f_alpha)
axis equal

tmp = combine_meshes(mesh_A);

corner_1 = tmp.p(tmp.e(:,1), :);
corner_2 = tmp.p(tmp.e(:,2), :);
corner_3 = tmp.p(tmp.e(:,3), :);

edges_1 = vecnorm(corner_2-corner_1, 2, 2);
edges_2 = vecnorm(corner_3-corner_2, 2, 2);
edges_3 = vecnorm(corner_1-corner_3, 2, 2);

edges = [edges_1; edges_2; edges_3];
1e3*mean(edges)

%% Compute the BEM transfer matrix for model A

sigma_e = 1000; % contacts
sigma = 0.33; % medium

% Compute the bem transfer matrix
a = [sigma_e-sigma -sigma sigma_e];
b = [sigma_e+sigma sigma sigma_e]/2;
Tinv = cell(3,3);
for i = 1:3
    for j = 1:3
        D = D_CC(face_centroids(mesh_A{i}), mesh_A{j});
        % Set auto solid angle to zero
        if i==j
            D = D-diag(diag(D));
            Tinv{i,j} = a(j)*D + b(j)*eye(size(D));
        else
            Tinv{i,j} = a(j)*D;
        end
    end
end
Tinv = cell2mat(Tinv);
T_surf_A = inv(Tinv);

% Transfer matrix for the lead voltage (far away reference)
T_lead_A = zeros(Nc, size(T_surf_A, 2));
Ne = cellfun(@(m)size(m.e,1), mesh_A);
end_e = cumsum(Ne);
start_e = end_e - Ne + 1;

tmp = combine_meshes(mesh_A);
c = face_centroids(tmp);

for i = 1:Nc
    id_e = (start_e(1)-1) + (mesh_A{1}.start_e(i):mesh_A{1}.end_e(i))';
    id_a = (start_e(3)-1) + (mesh_A{3}.start_e(i):mesh_A{3}.end_e(i))';
    T_lead_A(i,:) = mean(T_surf_A([id_e; id_a], :), 1);
end

%% Model B

% Define a shaft mesh without insulation
mesh_B = cell(Nc, 1);
for i = 1:Nc
    tmp = contact;
    tmp.p = tmp.p + p_contact(i,:);
    mesh_B{i} = tmp;
end

mesh_B = combine_meshes(mesh_B);

% Check that everything looks ok
figure; hold on; axis equal tight
patch('Faces',mesh_B.e,'Vertices',mesh_B.p,'FaceColor',...
      'k', 'EdgeColor','none','FaceAlpha', f_alpha)

% Compute the BEM transfer matrix
D = hbf_BEMOperatorsPhi_LC({mesh_B});
T_surf_B = hbf_TM_Phi_LC(D, sigma_e, sigma, 0);

T_lead_B = zeros(Nc, size(T_surf_B,2));
for i = 1:Nc
    T_lead_B(i,:) = mean(T_surf_B(mesh_B.start_p(i):mesh_B.end_p(i), :), 1);
end

%% Compute potential when a source is 1cm from the shaft

% Dipole parameters (one parallel, one perpendicular)
spos = [1e-2 0 0;
        1e-2 0 0];
sdir = [0 0 1; 
        1 0 0];
Q = 10e-9;


% Define the evaluation grid for volume potential
step = 1e-4;
x_max = 0.5e-2;
x = -x_max:step:x_max;
z_max = 0.013;
z = -z_max:step:z_max;
[X,Z] = meshgrid(x,z);
Y = zeros(size(X));
fpos = [X(:) Y(:) Z(:)]; 

% Potential with realistic electrodes:
phi_surf_A = gain_surf_CC_dir(T_surf_A, mesh_A, spos, sdir)*Q;
T_vol_A = -[(sigma_e/sigma-1)*D_CC(fpos, mesh_A{1})...
                -D_CC(fpos, mesh_A{2})...
                sigma_e/sigma*D_CC(fpos, mesh_A{3})];
phi_vol_A = gain_inf_dir(sigma, fpos, spos, sdir)*Q + T_vol_A*phi_surf_A;

% Potential with contacts only
[T_vol_B, ~] = TM_vol_LC(T_surf_B, {mesh_B}, [sigma_e sigma], fpos);
phi_vol_B = gain_vol_LC_dir(T_vol_B, sigma, {mesh_B}, fpos, spos, sdir)*Q;

% Potential with point approximation
phi_vol_C = gain_inf_dir(sigma, fpos, spos, sdir)*Q;

% Find those points that are within electrodes or on the surface.

tmp = combine_meshes(mesh_A);
Z_ex = max(abs(tmp.p(:,3)));
eps = 1e-6;
i_ex = abs(X(:)) <= radius + eps & abs(Z(:)) <= Z_ex + eps;
phi_vol_A(i_ex, :) = NaN;

i_ex = false(size(X(:)));
for i = 1:7
    i_ex = i_ex | (abs(X(:)) <= radius + eps & abs(Z(:)-z_contact(i)) <= L_contact/2+eps);
end
phi_vol_B(i_ex, :) = NaN;


%% Visualize
addpath("~/matlab/ColorBrewer")
% ColorBrewer:
%   Code and Implementation:
%   Copyright (c) 2014-2024 Stephen Cobeldick
%   Color Values Only:
%   Copyright (c) 2002 Cynthia Brewer, Mark Harrower, and The Pennsylvania State University.

%%
gap = 0.1;
offset = [0.08 0.05];
leftover = [0 0.1];
contact_fill_x = 1e3*[p_contact(:,1)-radius ...
                      p_contact(:,1)-radius ...
                      p_contact(:,1)+radius ...
                      p_contact(:,1)+radius];

contact_fill_z = 1e3*[p_contact(:,3)+L_contact/2 ...
                      p_contact(:,3)-L_contact/2 ...
                      p_contact(:,3)-L_contact/2 ...
                      p_contact(:,3)+L_contact/2];

insulation_fill_x = 1e3*[p_insulation(:,1)-radius ...
                         p_insulation(:,1)-radius ...
                         p_insulation(:,1)+radius ...
                         p_insulation(:,1)+radius];

insulation_fill_z = 1e3*[p_insulation(:,3)+L_insulation/2 ...
                         p_insulation(:,3)-L_insulation/2 ...
                         p_insulation(:,3)-L_insulation/2 ...
                         p_insulation(:,3)+L_insulation/2];

plot_dir = '...';
f1_name = {'...pdf', '...pdf'};
f2_name = {'...pdf', '...pdf'};

for si = 1:2
    Phi_A = reshape(phi_vol_A(:, si), size(X));
    Phi_B = reshape(phi_vol_B(:, si), size(X));
    Phi_C = reshape(phi_vol_C(:, si), size(X));
    phi_max = max(abs(Phi_C), [], 'all');
   
    f1 = figure;
    f1.Position = [482,262,529,665];
    dc = 2;

    % Contacts and insulations
    h1 = subplot(1,2,1);
    h2 = subplot(1,2,1);
    contourf(h1, 1e3*X,1e3*Z,1e6*Phi_C, -1e6*phi_max:dc:1e6*phi_max)
    colormap(h1, brewermap(100, '*RdBu'))
    hold(h1, 'on'); axis(h1, 'equal')
    hold(h2, 'on'); axis(h2, 'equal')
    if si == 1
        set(h1, 'XTickLabels', {})
    else
        xlabel(h1, 'x (mm)')
    end
    ylabel(h1, 'z (mm)')
    set(h1, 'fontsize', 15)
    clim(h1, 1e6*[-phi_max, phi_max])
    for i = 1:Nc
        fill(h2, contact_fill_x(i,:), contact_fill_z(i,:), 'k', 'facealpha', 0.1);
    
        fill(h2, insulation_fill_x(i,:), insulation_fill_z(i,:), 'y', 'facealpha', 0.1)
    end
    fill(h2, insulation_fill_x(i+1,:), insulation_fill_z(i+1,:), 'y', 'facealpha', 0.1)
    set(h2, 'visible', 'off');
    set(h2, 'XTick', []);
    set(h2, 'YTick', []);
    set(h2, 'XLim', h1.XLim)
    set(h2, 'YLim', h1.YLim)

    ax = subplot(1,2,2);
    cb = colorbar;
    cb.Location = 'west';
    cb.FontSize = 15;
    cb.Label.String = '\phi_0 (\muV)';
    cb.Label.FontSize = 18;
    clim(1e6*[-phi_max, phi_max])
    colormap(brewermap(100, '*RdBu'))
    set(ax, 'visible', 'off')
    a = annotation('rectangle',[0 0 1 1],'Color','w');
    exportgraphics(f1,[plot_dir, f1_name{si}],'ContentType','vector');
    delete(a)
    % ---------------------------------------------------

    % Contribution of boundary charges
    D_phi_A = Phi_A - Phi_C;
    D_phi_B = Phi_B - Phi_C;
    D_max = 2.1;
    dc = 0.2;
    f2 = figure;
    f2.Position = [482,262,791,665];

    % Panel for realistic shaft model
    h1 = subplot(1,3,1);
    h2 = subplot(1,3,1);
    contourf(h1, 1e3*X,1e3*Z,1e6*D_phi_A, -D_max:dc:D_max)
    colormap(h1, brewermap(100, '*RdBu'))
    hold(h1, 'on'); axis(h1, 'equal')
    hold(h2, 'on'); axis(h2, 'equal')
    set(h1, 'fontsize', 15)
    clim(h1, [-D_max, D_max])
    set(h1, 'YTickLabels', {})
    if si == 1
        set(h1, 'XTickLabels', {})
    else
        xlabel(h1, 'x (mm)')
    end

    for i = 1:Nc
        fill(h2, contact_fill_x(i,:), contact_fill_z(i,:), 'k', 'facealpha', 0.3);
    
        fill(h2, insulation_fill_x(i,:), insulation_fill_z(i,:), 'y', 'facealpha', 0.3)
    end
    fill(h2, insulation_fill_x(i+1,:), insulation_fill_z(i+1,:), 'y', 'facealpha', 0.3)
    set(h2, 'visible', 'off');
    set(h2, 'XTick', []);
    set(h2, 'YTick', []);
    set(h2, 'XLim', h1.XLim)
    set(h2, 'YLim', h1.YLim)

    % Panel for contacts only
    h1 = subplot(1,3,2);
    h2 = subplot(1,3,2);
    contourf(h1, 1e3*X,1e3*Z,1e6*D_phi_B, -D_max:dc:D_max)
    colormap(h1, brewermap(100, '*RdBu'))
    hold(h1, 'on'); axis(h1, 'equal')
    hold(h2, 'on'); axis(h2, 'equal')
    set(h1, 'fontsize', 15)
    clim(h1, [-D_max, D_max])
    set(h1, 'YTickLabels', {})
    if si == 1
        set(h1, 'XTickLabels', {})
    else
        xlabel(h1, 'x (mm)')
    end
    for i = 1:Nc
        fill(h2, contact_fill_x(i,:), contact_fill_z(i,:), 'k', 'facealpha', 0.3);
    end
    set(h2, 'visible', 'off');
    set(h2, 'XTick', []);
    set(h2, 'YTick', []);
    set(h2, 'XLim', h1.XLim)
    set(h2, 'YLim', h1.YLim)

    % Add colorbar to separate axes because otherwise it fucks up the overlay
    ax = subplot(1,3,3);
    cb = colorbar;
    cb.Location = 'west';
    cb.FontSize = 15;
    cb.Label.String = '\phi_S (\muV)';
    cb.Label.FontSize = 18;
    clim([-D_max, D_max])
    colormap(brewermap(100, '*RdBu'))
    set(ax, 'visible', 'off')
    a = annotation('rectangle',[0 0 1 1],'Color','w');
    exportgraphics(f2,[plot_dir, f2_name{si}],'ContentType','vector');
    delete(a)
end

%% Simulate parallel and perpendicular dipoles at different distances
Q = 10e-9;
D = linspace(1e-3, 10e-3, 100);

err_B = zeros(length(D), 2);
err_C1 = zeros(length(D), 2);
err_C2 = zeros(length(D), 2);
for i = 1:length(D)
    % Constrain sources on X,Z plane.
    spos = [D(i) 0 0;
            D(i) 0 0];
    sdir = [0 0 1;
            1 0 0];
    V_A = gain_surf_CC_dir(T_lead_A, mesh_A, spos, sdir)*Q;
    V_B = gain_surf_LC_dir(T_lead_B, {mesh_B}, spos, sdir)*Q;
    V_C = gain_inf_dir(sigma, p_contact, spos, sdir)*Q;
    % Averaged point approximation
    V_tmp = gain_inf_dir(sigma, mesh_B.p, spos, sdir)*Q;
    V_C2 = zeros(Nc, 2);
    for j = 1:Nc
        V_C2(j,:) = mean(V_tmp(mesh_B.start_p(j):mesh_B.end_p(j), :), 1);
    end
    err_B(i,:) = vecnorm(V_B-V_A, 2, 1)./vecnorm(V_A, 2, 1);
    err_C1(i,:) = vecnorm(V_C-V_A, 2, 1)./vecnorm(V_A, 2, 1);
    err_C2(i,:) = vecnorm(V_C2-V_A, 2, 1)./vecnorm(V_A, 2, 1);

end

%% Localization error
Q = 10e-9;
N_fit = 10000;
N = length(D);
D_fit = linspace(0.5e-3, 10.5e-3, N_fit);

spos_fit = [D_fit' zeros(N_fit,1) zeros(N_fit,1)];
spos = [D' zeros(N,1) zeros(N,1)];
sdir = [0 0 1;
        1 0 0];
dr_B = zeros(N,2);
dr_C1 = zeros(N,2);
dr_C2 = zeros(N,2);
rv_B = zeros(N,2);
rv_C1 = zeros(N,2);
rv_C2 = zeros(N,2);


for i = 1:2
    V_A = gain_surf_CC_dir(T_lead_A, mesh_A, spos, repmat(sdir(i,:), [N, 1]))*Q;
    V_B = gain_surf_LC_dir(T_lead_B, {mesh_B}, spos_fit, repmat(sdir(i,:), [N_fit, 1]))*Q;
    V_C1 = gain_inf_dir(sigma, p_contact, spos_fit, repmat(sdir(i,:), [N_fit, 1]))*Q;
    V_tmp = gain_inf_dir(sigma, mesh_B.p, spos_fit, repmat(sdir(i,:), [N_fit, 1]))*Q;
    V_C2 = zeros(Nc, N_fit);
    for j = 1:Nc
        V_C2(j,:) = mean(V_tmp(mesh_B.start_p(j):mesh_B.end_p(j), :), 1);
    end
    for j = 1:N
        [res, ind] = min(vecnorm(repmat(V_A(:,j), [1, N_fit]) - V_B, 2, 1));
        dr_B(j,i) = D_fit(ind)-D(j);
        rv_B(j,i) = res/vecnorm(V_A(:,j), 2 ,1);

        [res, ind] = min(vecnorm(repmat(V_A(:,j), [1, N_fit]) - V_C1, 2, 1));
        dr_C1(j,i) = D_fit(ind)-D(j);
        rv_C1(j,i) = res/vecnorm(V_A(:,j), 2 ,1);

        [res, ind] = min(vecnorm(repmat(V_A(:,j), [1, N_fit]) - V_C2, 2, 1));
        dr_C2(j,i) = D_fit(ind)-D(j);
        rv_C2(j,i) = res/vecnorm(V_A(:,j), 2 ,1);
    end
end

%%
plot_dir = '...';
f = figure;
f.Position = [532,261,886,753];
gap = 0.1;
for i = 1:2
    subplot(2,2,i)
    hold on
    grid on
    plot(1e3*D, 100*err_B(:,i), 'k--', 'LineWidth', 1.5)
    plot(1e3*D, 100*err_C1(:,i), 'k:', 'LineWidth', 1.5)
    plot(1e3*D, 100*err_C2(:,i), 'k-', 'LineWidth', 1.5)
    xlim([0, 10])
    ylim([0, 50])
    ax = gca();
    ax.FontSize = 15;
    ax.XTickLabels = {};
    if i == 1
        lg = legend('Conductive cylinder', 'Point approximation', 'Surface average');
        lg.FontSize = 15;
        ylabel('RMSE (%)')
        title('Parallel dipole', 'FontSize', 15)
    else
        title('Perpendicular dipole', 'FontSize', 15)
        ax.YTickLabels = {};
    end
end
for i = 1:2
    subplot(2,2,2+i)
    hold on
    grid on
    plot(1e3*D, 1e3*dr_B(:,i), 'k--', 'LineWidth', 1.5)
    plot(1e3*D, 1e3*dr_C1(:,i), 'k:', 'LineWidth', 1.5)
    plot(1e3*D, 1e3*dr_C2(:,i), 'k-', 'LineWidth', 1.5)
    xlim([0, 10])
    ylim([-0.4, 1.4])
    ax = gca();
    ax.FontSize = 15;
    xlabel('x (mm)')
    if i == 1
        ylabel('\Deltax (mm)')
    else
        ax.YTickLabels = {};
    end
end

exportgraphics(f,[plot_dir, '...'],'ContentType','vector')