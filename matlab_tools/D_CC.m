function D = D_CC(fpos, mesh)
%D_CC Computes double layer matrix for constant basis functions.
% ith row represents the double layer integral evaluated over each
% triangle of the mesh. Assumes that fpos are not at the surface! (If this
% is the case, handle these cases separately outside the function.)
% @ Santeri Simanainen
    N_fpos = size(fpos, 1);
    N_elem = size(mesh.e, 1);
    D = zeros(N_fpos, N_elem);
    for i = 1:N_fpos
        D(i,:) = hbf_SolidAngles(mesh.e, mesh.p, fpos(i,:))'/(4*pi);
    end
end
