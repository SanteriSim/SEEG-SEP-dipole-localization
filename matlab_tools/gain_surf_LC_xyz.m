function G = gain_surf_LC_xyz(T, meshes, spos)
% Gains ([lead voltage]/[dipole moment] over LC-BEM surfaces (vertices) for three perpendicular dipoles. 
% @ Santeri Simanainen    
    N_surf = length(meshes);
    N_vertices = cellfun(@(m)size(m.p,1), meshes);
    end_surf = cumsum(N_vertices);
    start_surf = end_surf - N_vertices + 1;
    
    fpos_surf = zeros(sum(N_vertices), 3);
    for i = 1:N_surf
        fpos_surf(start_surf(i):end_surf(i), :) = meshes{i}.p;
    end
    
    G = T*gain_inf_xyz(1, fpos_surf, spos);  

end

