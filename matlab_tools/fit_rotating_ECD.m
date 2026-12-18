function [r_fit, Q_fit, gof] = fit_rotating_ECD(bem, V, Cinv, r_init, max_iter)
% Wrapper for rotating dipole simplex search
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

    % Minimize Mahalanobis norm of the residual
    error_fun = @(r)regional_ECD_residual(r, bem, V, Cinv);
    [r_fit, ~, ~, ~] = fminsearch(error_fun, r_init, opt);
    [~, eps_t, Q_fit] = regional_ECD_residual(r_fit, bem, V, Cinv);
    gof = 1 - eps_t./diag(V'*Cinv*V);
end
