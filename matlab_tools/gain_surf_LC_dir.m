function G = gain_surf_LC_dir(T_surf, meshes, spos, sdir)
% Gain ([lead voltage]/[dipole moment] over LC-BEM surfaces (vertices) for a directed dipole. 
% @ Santeri Simanainen    
    N_surf = length(meshes);
    N_vertices = cellfun(@(m)size(m.p,1), meshes);
    end_surf = cumsum(N_vertices);
    start_surf = end_surf - N_vertices + 1;
    
    fpos_surf = zeros(sum(N_vertices), 3);
    for i = 1:N_surf
        fpos_surf(start_surf(i):end_surf(i), :) = meshes{i}.p;
    end
    
    G = T_surf*gain_inf_dir(1, fpos_surf, spos, sdir);  

end

