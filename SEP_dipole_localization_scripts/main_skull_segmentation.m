set_paths
%% Load files
clear
subject_dir = '...';
images_dir = ['SEP_dipole_localization_files/images/', subject_dir];
tforms_dir = ['SEP_dipole_localization_files/transformations/', subject_dir];
fwd_dir = ['SEP_dipole_localization_files/forward_models', subject_dir];
load([images_dir, 'ct'])

%% Normalize (could be hounsfield units but doesn't really matter)
im = double(ct.anatomy);
imax = max(im, [], 'all');
imin = min(im, [], 'all');
im = (im-imin)./(imax-imin);

%% Sanity check that the affine transform is correct
% Check that the electrode map matches with the coordinate frame
load([fwd_dir, 'elecs'])
elec_vox = round(affine_tform(1e3*elecs.p, inv(ct.transform), true));
plot_volume(im, elec_vox)

% Image histogram
figure;
histogram(im(:),200);

%% Resample to isotropic 1x1x1mm voxel resolution
im_size = size(im);
voxel_size = vecnorm(ct.transform(1:3, 1:3), 2, 1);
target_voxel_size = [1 1 1]; % 1x1x1 mm target voxels

% Calculate vox2ras transformation for the resized volume
scale = voxel_size./target_voxel_size;
target_im_size = round(scale.*im_size);
im_resized = imresize3(im, target_im_size);
new_voxel_size = (im_size./target_im_size).*voxel_size;
vox2ras_resized = ct.transform;
for i = 1:3
    v = ct.transform(1:3, i)/voxel_size(i);
    vox2ras_resized(1:3, i) = v*new_voxel_size(i);
end

%% Create a mask and make manual corrections

b_range = [0.60 0.775];
bin = im_resized >= b_range(1) & im_resized <= b_range(2);
mask_edit(im_resized, bin, images_dir) % Corrections at mastoid cells & electrodes in case they cause problems
%save skull_mask.mat
%% Surface segmentation
load([images_dir, 'skull_mask.mat']) % Corrected skull mask

% Create initial mesh
addpath('~/matlab/spheretri')
[sph.p, sph.e] = spheretri(5000);

% Flip triangle orientation to CW
for i = 1:size(sph.e, 1)
    face_old = sph.e(i,:);
    face_new = zeros(1,3);
    face_new(1) = face_old(2);
    face_new(2) = face_old(1);
    face_new(3) = face_old(3);
    sph.e(i,:) = face_new;
end

%% Adjust position
R = 40;
O = [110 120 87];
p = round(R*sph.p + O);
plot_volume(bin, p)

%%
addpath('~/matlab/Snake') % Active contour algorithm by Dirk-Jan Kroon (MATLAB Central File Exchange)

init.vertices = R*sph.p+O;
init.faces = sph.e;

Options.Verbose     = true;    % Show the progress (Slow!)
Options.Gamma       = 1;       % Time step (1)
Options.Iterations  = 1500;    % The max number of iteration steps (100)
Options.StopThresh  = 0.2e-3;  % Vol difference, when we stop

Options.Sigma1      = 2;       % Sigma for image derivatives (2.0)
Options.Wedge       = 2;       % Attraction to edges (2.0)
Options.Wline       = 0;    % Attraction to lines (0.04)
Options.Sigma2      = 2;       % Sigma for gradient of edge energy (2.0)

Options.Alpha       = 0.5;       % Membrane energy (0.2)
Options.Beta        = 0.5;       % Thin plate energy (0.2)
Options.Delta       = 0.05;    % Inflation force (0.1)
Options.Kappa       = 3;       % Weight of image force (2)
Options.Lambda      = 0.8;

[res, ~] = Snake3D(double(bin), init, Options);

%% Check 
plot_volume(im_resized, round(res.vertices))

%% Transform to spatial coordinate frame

skull.p = 1e-3*affine_tform(res.vertices, vox2ras_resized, true);
skull.e = res.faces;
% Flip triangles back to CCW
skull = CheckMesh(skull);
PlotMesh(skull, 'edgecolor', 'none', 'facecolor', [0.8 0.8 0.8])

%% Save
save([fwd_dir, 'skull'], 'skull')


