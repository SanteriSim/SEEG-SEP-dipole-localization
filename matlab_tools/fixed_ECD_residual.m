function [eps, eps_t, Q] = fixed_ECD_residual(dip, bem, V, Cinv)
% Helper function for simplex search. Returns the residual for fixed dipole
% given by parameter vector dip.
% @ Santeri Simanainen

    % Extract position and orientation parametersa
    r = dip(1:3)'; az = dip(4); elev = dip(5);
    ori = zeros(1,3);
    [ori(1), ori(2), ori(3)] = sph2cart(az, elev, 1);
    
    % Compute source topography:
    switch bem.type
        case 'surf'
            g = bem.ref*gain_surf_LC_dir(bem.T, bem.meshes, r, ori);
        case 'vol'
            g = bem.ref*gain_vol_LC_dir(bem.T, bem.sigma_fpos, bem.meshes, bem.fpos, r, ori);
        case 'ihm'
            g = bem.ref*gain_inf_dir(bem.sigma, bem.fpos, r, ori);
        case 'surf CC'
            g = bem.ref*gain_surf_CC_dir(bem.T, bem.meshes, r, ori);
    end
    
    % Solve the linear part of the problem
    Q = (g'*Cinv*g)\g'*Cinv*V;
    dif = V - g*Q;
    
    % Mahalanobis distance
    eps_t = diag(dif'*Cinv*dif);
    eps = sum(eps_t);
    
end

