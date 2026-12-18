function [r_fit, Q_fit, gof] = fit_moving_ECD(bem, V, Cinv, r_init, max_iter)
% Wrapper for moving dipole simplex search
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
% maxiter: maximum number of iterations
% @ Santeri Simanainen

    % Options for simplex algorithm
    opt = optimset('TolX',1e-10,'TolFun',1e-10,...
        'MaxIter',max_iter,...
        'MaxFunEvals',6*max_iter,...
        'Display', 'iter');

    Nt = size(V, 2);
    r_fit = zeros(Nt, 3);
    Q_fit = zeros(Nt, 3);
    gof = zeros(Nt, 1);

    for i = 1:Nt
        % Define objective function
        error_fun = @(r)regional_ECD_residual(r, bem, V(:,i), Cinv);

        % Fit dipole
        [r_tmp, ~, ~, ~] = fminsearch(error_fun, r_init(i,:), opt);
        [eps, ~, Q_tmp] = error_fun(r_tmp);

        % Dipole parameters
        r_fit(i,:) = r_tmp;
        Q_fit(i,:) = Q_tmp';
        gof(i) = 1 - eps/(V(:,i)'*Cinv*V(:,i)); 
    end
   
end

