function p_tfm = affine_tform(p, A, row_op)

% Performs affine transformation A to a pointset p_in and returns the
% transformed pointset
%    Parameters:
%    p: 3 x N (or N x 3) matrix where ith column (or row) represent the
%          3D coordinate of the ith point
%    A: affine transformation matrix (4x4)
%    row_op (optional): true/1 if you want to transform rows and false/0
%    (default) if columns.
% @ Santeri Simanainen

    if nargin == 2
        row_op = false;
    end
    % Row-wise transformation
    if row_op
        N = size(p, 1);
        tmp = [p ones(N, 1)]';
        tmp = A*tmp;
        p_tfm = tmp(1:3, :)';

    % Column-wise transformation
    else 
        N = size(p, 2);
        tmp = [p; ones(1, N)];
        tmp = A*tmp;
        p_tfm = tmp(1:3, :);
    end

end
