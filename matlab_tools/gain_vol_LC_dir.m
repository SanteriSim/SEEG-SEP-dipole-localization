function G = gain_vol_LC_dir(T, sigma_fpos, meshes, fpos, spos, sdir)
% Gain ([lead voltage]/[dipole moment] in given field points for a directed dipole in LC-BEM model. 
% @ Santeri Simanainen    
    N_surf = length(meshes);
    N_vertices = cellfun(@(m)size(m.p,1), meshes);
    end_surf = cumsum(N_vertices);
    start_surf = end_surf - N_vertices + 1;
    
    fpos_surf = zeros(sum(N_vertices), 3);
    for i = 1:N_surf
        fpos_surf(start_surf(i):end_surf(i), :) = meshes{i}.p;
    end
    
    G_inf_vol = gain_inf_dir(1, fpos, spos, sdir);
    G_inf_surf = gain_inf_dir(1, fpos_surf, spos, sdir);
    
    G = G_inf_vol./sigma_fpos + T*G_inf_surf;
end

