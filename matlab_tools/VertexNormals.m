function vn = VertexNormals(vertices, faces)
%VERTEXNORMALS produces unit-length vertex normals for a CCW mesh.
%vn = VertexNormals(vertices, faces)
%vn = VertexNormals(mesh)
%
% produces vertex unit normals for a CCW oriented mesh
% 
% mesh = mesh struct with mesh.p = vertices and mesh.e = faces.
%
% v251022 (c) Matti Stenroos
if nargin == 1
    faces = vertices.e;
    vertices = vertices.p;
end

s1 = vertices(faces(:,1),:);
s2 = vertices(faces(:,2),:);
s3 = vertices(faces(:,3),:);
enormals = cross(s2-s1,s3-s1);

Nv = size(vertices,1);
Nf = size(faces,1);

vn = zeros(Nv,3);
for I = 1:Nf
    vn(faces(I,:),:) = vn(faces(I,:),:) + enormals(I,:);
end
vn = vn./vecnorm(vn,2,2);
