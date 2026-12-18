function c = face_centroids(mesh)
% @ Santeri Simanainen
    P1 = mesh.p(mesh.e(:,1),:);
    P2 = mesh.p(mesh.e(:,2),:);
    P3 = mesh.p(mesh.e(:,3),:);

    c = (P1+P2+P3)/3;
end

