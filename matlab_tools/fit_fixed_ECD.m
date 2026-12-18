function [r_fit, Q_fit, ori_fit, gof] = fit_fixed_ECD(bem, V, Cinv, r_init, ori_init, max_iter)
% Wrapper for fixed dipole simplex search
% bem: struct with fields:
%   .type: "surf", "vol" or "ihm"
%   .T: Transfer matrix
%   .meshes: boundary meshes.
%   .ref: reference (as a projection matrix)
%   .fpos: evaluation points of potential (only for "vol")
%   .sigma_fpos: conductivities at the field points (only for "vol")
% V: measured lead voltages
% Cinv: inverse noise covariance
% r_init: initial value for dipole position
% ori_init: intial value for dipole orientation
% maxiter: maximum number of iterations
% @ Santeri Simanainen

    % Simplex search for dipole parameters
    opt = optimset('TolX',1e-10,'TolFun',1e-10,...
        'Display', 'iter',... 
        'MaxIter',max_iter,...
        'MaxFunEvals',6*max_iter);
    
    % Transform to spherical coordinates
    [az, elev, ~] = cart2sph(ori_init(1), ori_init(2), ori_init(3));
    dip_init = [r_init'; az; elev];

    % Minimize residual
    error_fun = @(dip)fixed_ECD_residual(dip, bem, V, Cinv);
    [dip_fit, ~, ~, ~] = fminsearch(error_fun, dip_init, opt);
    [~, eps_t, Q_fit] = fixed_ECD_residual(dip_fit, bem, V, Cinv);
    
    gof = 1 - eps_t./diag(V'*Cinv*V);

    % Transform back to cartesian basis
    r_fit = dip_fit(1:3)';
    az = dip_fit(4);
    elev = dip_fit(5);
    
    ori_fit = zeros(1,3);
    [ori_fit(1), ori_fit(2), ori_fit(3)] = sph2cart(az, elev, 1);

end
