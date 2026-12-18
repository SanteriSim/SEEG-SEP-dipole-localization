function G = gain_inf_dir(sigma, fpos, spos, sdir)
% Gain ([lead voltage]/[dipole moment] for directed dipole in infinite homogeneous medium
% @ Santeri Simanainen
    Nf = size(fpos, 1);
    Ns = size(spos, 1);
    G = zeros(Nf, Ns);
    k = 1/(4*sigma*pi);
    for i = 1:Ns
        R = fpos - spos(i,:);
        G(:,i) = k*R./vecnorm(R, 2, 2).^3*sdir(i,:)';
    end
end

