set_paths
%%
clear
close all

subject_dir = '...';
tform_dir = ['SEP_dipole_localization_files/transformations/', subject_dir];
fs_dir = ['SEP_dipole_localization_files/Freesurfer/', subject_dir];
I_scn = ft_read_mri([fs_dir, 'mri/T1.mgz']);
I_mni = ft_read_mri('SEP_dipole_localization_files/Freesurfer/fsaverage/mri/T1.mgz');

im_scn = I_scn.anatomy;
im_mni = I_mni.anatomy;
vox2ras = I_scn.hdr.vox2ras1; % 1-based voxel indices
vox2ras_mni = I_mni.hdr.vox2ras1; 
tkrvox2ras = I_scn.hdr.tkrvox2ras; % assumes zero-based voxel indices

% Translate the position of the corner voxel for 1-based indexing
tkrvox2ras(1:3,4) = tkrvox2ras(1:3,4)-tkrvox2ras(1:3,1)-tkrvox2ras(1:3,2)-tkrvox2ras(1:3,3);

% Tkreg to mni152 transformation
tkr2mni = freesurfer_read_talxfm([fs_dir, 'mri/transforms/talairach.xfm']);

% Voxel to voxel transformation
V_scn_2_V_mni = vox2ras_mni\tkr2mni*tkrvox2ras;

%{
Affine transform in matlab image toolbox is defined in world coordinate system.
With this spatial reference voxel (i,j,k) center corresponds to world
coordinates (j,i,k). 
%}

% Permutation
P = [0 1 0 0;
     1 0 0 0;
     0 0 1 0;
     0 0 0 1];

%% Check initial transformation
init_tform = affinetform3d(P*V_scn_2_V_mni*P);
imref = imref3d(size(im_mni));
im_reg = imwarp(im_scn, init_tform, 'OutputView',imref);

figure
i = 128; j = 128; k = 128;
subplot(1,3,1)
slice_mni = squeeze(im_mni(i,:,:));
slice_reg = squeeze(im_reg(i,:,:));
imshowpair(slice_mni, slice_reg)

subplot(1,3,2)
slice_mni = squeeze(im_mni(:,j,:));
slice_reg = squeeze(im_reg(:,j,:));
imshowpair(slice_mni, slice_reg)

subplot(1,3,3)
slice_mni = squeeze(im_mni(:,:,k));
slice_reg = squeeze(im_reg(:,:,k));
imshowpair(slice_mni, slice_reg)

%% Coregistration

[optimizer,metric] = imregconfig("multimodal");
optimizer.InitialRadius = 1e-4;
optimizer.Epsilon = 1e-5;
optimizer.GrowthFactor = 1.01;
optimizer.MaximumIterations = 1200;
tform = imregtform(im_scn,im_mni,"affine",optimizer,metric,'DisplayOptimization',true,'InitialTransformation', init_tform);
im_reg = imwarp(im_scn, tform, 'OutputView', imref);

% Check the result
figure
i = 128; j = 128; k = 128;
subplot(1,3,1)
slice_mni = squeeze(im_mni(i,:,:));
slice_reg = squeeze(im_reg(i,:,:));
imshowpair(slice_mni, slice_reg)

subplot(1,3,2)
slice_mni = squeeze(im_mni(:,j,:));
slice_reg = squeeze(im_reg(:,j,:));
imshowpair(slice_mni, slice_reg)

subplot(1,3,3)
slice_mni = squeeze(im_mni(:,:,k));
slice_reg = squeeze(im_reg(:,:,k));
imshowpair(slice_mni, slice_reg)
%%
% Find a transformation from scanner space to mni152
scn2mni = vox2ras_mni*(P*tform.A*P)/vox2ras;
save([tform_dir, 'scn2mni.mat'], 'scn2mni')


