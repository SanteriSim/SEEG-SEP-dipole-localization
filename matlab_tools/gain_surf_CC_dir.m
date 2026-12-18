function G = gain_surf_CC_dir(T_surf, meshes, spos, sdir)
% Gain ([lead voltage]/[dipole moment] over CC-BEM surfaces (centroids) for a directed dipole. 
% @ Santeri Simanainen    
    N_surf = length(meshes);
    N_elem = cellfun(@(m)size(m.e,1), meshes);
    end_surf = cumsum(N_elem);
    start_surf = end_surf - N_elem + 1;
    
    fpos_surf = zeros(sum(N_elem), 3);
    for i = 1:N_surf
        fpos_surf(start_surf(i):end_surf(i), :) = face_centroids(meshes{i});
    end
    
    G = T_surf*gain_inf_dir(1, fpos_surf, spos, sdir);  

end

