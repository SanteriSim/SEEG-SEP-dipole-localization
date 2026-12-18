function G = gain_inf_xyz(sigma, fpos, spos)
% Gains ([lead voltage]/[dipole moment] for three perpendicular dipoles in infinite homogeneous medium
% @ Santeri Simanainen
    Nf = size(fpos, 1);
    Ns = size(spos, 1);
    G = zeros(Nf, 3*Ns);
    k = 1/(4*sigma*pi);
    for i = 1:Ns
        R = fpos - spos(i,:);
        G(:,3*i-2:3*i) = k*R./vecnorm(R, 2, 2).^3;
    end
end
