function n = face_normals(mesh)
% @ Santeri Simanainen
    P1 = mesh.p(mesh.e(:,1),:);
    P2 = mesh.p(mesh.e(:,2),:);  
    P3 = mesh.p(mesh.e(:,3),:);
    n = cross(P2-P1, P3-P1, 2);
    n = n./vecnorm(n,2,2);
end

