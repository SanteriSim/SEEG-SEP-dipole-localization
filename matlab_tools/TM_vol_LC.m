function [T, sigma_fpos] = TM_vol_LC(T_surf, meshes, sigma, fpos)
% LC-BEM transfer matrix for internal field points. Checks and returns also the
% conductivity at each field point.

% Parameters
%   T_surf: BEM transfer matrix for surface potentials
%   meshes: meshes in the forward model (innermost first)
%   sigma: conductivities (innermost first)
%   fpos: internal points

% @ Santeri Simanainen

    N_surf = length(meshes);
    N_pos = size(fpos,1);
    N_vertices = cellfun(@(m)size(m.p, 1), meshes);
    
    % Check which compartment fpos belong to
    comp = find_compartment(fpos, meshes);

    % Represent as a vector or scalar to save memory
    if all(comp == comp(1))
        sigma_fpos = sigma(comp(1));
    else
        sigma_fpos = sigma(comp);
        sigma_fpos = reshape(sigma_fpos, N_pos, 1);
    end

    % Start and end indices of each surface
    end_surf = cumsum(N_vertices);
    start_surf = end_surf - N_vertices + 1;
    
    C = zeros(N_pos, sum(N_vertices));
    for i = 1:N_surf
        B = (sigma(i+1)-sigma(i))./sigma_fpos;
        C(:, start_surf(i):end_surf(i)) = B.*hbf_D_LinPhi(fpos, meshes{i});
    end
    
    T = C*T_surf;
  
end