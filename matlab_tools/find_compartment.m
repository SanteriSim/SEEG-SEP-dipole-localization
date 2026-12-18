function c = find_compartment(fpos, meshes)
% Finds the compartment in which fpos belongs to.
% fpos: N x 3 matrix of coordinates of interest
% meshes: N_surf x 1 cell of nested meshes ordered from innermost to outermost. 

% Returns:
% c: N x 1 vector where c(i) in {1,..., N_surf+1} represents the comparment index fpos(i,:) belongs to.
% @ Santeri Simanainen
    eps = 1e-10;
    Np = size(fpos, 1);
    Ns = length(meshes);
    c = zeros(Np, 1);
    for ip = 1:Np
        is = 1;
        found = false;
        while ~found
            omega = sum(hbf_SolidAngles(meshes{is}.e, meshes{is}.p, fpos(ip,:)));
            if abs(omega) < eps
                is = is+1;
                if is == Ns+1
                    found = true;
                    c(ip) = is;
                end
            else
                found = true;
                c(ip) = is;
            end
            
        end
    end
end

