function [eps, eps_t, Q] = regional_ECD_residual(r, bem, V, Cinv)
% Helper function for simplex search. Returns the residual for a rotating dipole at fixed position r.
% @ Santeri Simanainen

    % Compute source topography:
    switch bem.type
        case 'surf'
            G = bem*ref*gain_surf_LC_xyz(bem.T, bem.meshes, r);
        case 'vol'
            G = bem.ref*gain_vol_LC_xyz(bem.T, bem.sigma_fpos, bem.meshes, bem.fpos, r);
        case 'ihm'
            G = bem.ref*gain_inf_xyz(bem.sigma, bem.fpos, r);
        case 'surf CC'
            G = bem.ref*gain_surf_CC_xyz(bem.T, bem.meshes, r);
    end
    
    % Find the best fitting dipole
    Q = (G'*Cinv*G)\G'*Cinv*V;
    dif = V - G*Q;
    eps_t = diag(dif'*Cinv*dif);
    eps = sum(eps_t);
end

