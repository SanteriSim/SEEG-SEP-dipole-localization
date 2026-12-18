function cmesh = mesh_clean(mesh)
% Removes extra vertices from a mesh and updates the elements accordingly
    
    N_elem = size(mesh.e, 1);
    % Find which vertices are part of the mesh
    id_mesh = unique(mesh.e(:));
    cmesh.p = mesh.p(id_mesh, :);
    cmesh.e = zeros(N_elem, 3);

    for i = 1:N_elem
        p1 = mesh.p(mesh.e(i,1),:);
        p2 = mesh.p(mesh.e(i,2),:);
        p3 = mesh.p(mesh.e(i,3),:);

        e1 = find(sum((cmesh.p-p1).^2, 2) == 0);
        e2 = find(sum((cmesh.p-p2).^2, 2) == 0);
        e3 = find(sum((cmesh.p-p3).^2, 2) == 0);
        cmesh.e(i,:) = [e1 e2 e3];
    end
end

