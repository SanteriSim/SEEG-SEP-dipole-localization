function cmesh = combine_meshes(meshes)
% Combines two meshes into a single struct.
% @ Santeri Simanainen
    N_meshes = length(meshes);
    Np = cellfun(@(m)size(m.p,1), meshes);
    Ne = cellfun(@(m)size(m.e,1), meshes);

    end_p = cumsum(Np);
    start_p = end_p - Np + 1;
    end_e = cumsum(Ne);
    start_e = end_e - Ne + 1;

    cmesh.p = zeros(sum(Np), 3);
    cmesh.e = zeros(sum(Ne), 3);
    for i = 1:N_meshes
        cmesh.p(start_p(i):end_p(i), :) = meshes{i}.p;
        if i == 1
            cmesh.e(start_e(i):end_e(i), :) = meshes{i}.e;
        else
            cmesh.e(start_e(i):end_e(i), :) = meshes{i}.e + end_p(i-1);
        end
    end
    cmesh.start_p = start_p;
    cmesh.start_e = start_e;
    cmesh.end_p = end_p;
    cmesh.end_e = end_e;
end

