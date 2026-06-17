function [gp, gw] = gauss_quad(n, dim)
% Return Gaussian quadrature points and weights for 1D or 2D integration
% Input:
%   n   - number of points (1D) or number of points per dimension (2D)
%   dim - '1D' or '2D' (default)
% Output:
%   gp  - quadrature points: column vector for 1D, n^2×2 matrix for 2D
%   gw  - quadrature weights: column vector for 1D, n^2×1 for 2D

    if nargin < 2, dim = '2D'; end
    [gp1d, w1d] = gauss1d(n);

    switch upper(dim)
        case '1D'
            gp = gp1d(:);
            gw = w1d(:);
        case '2D'
            [xi, eta] = meshgrid(gp1d);
            [wi, wj] = meshgrid(w1d);
            gp = [xi(:), eta(:)];
            gw = wi(:) .* wj(:);
    end
end

function [x, w] = gauss1d(n)
% 1D Gauss-Legendre quadrature points and weights on [-1, 1]
    switch n
        case 1
            x = 0; w = 2;
        case 2
            x = [-1/sqrt(3); 1/sqrt(3)];
            w = [1; 1];
        case 3
            x = [-sqrt(0.6); 0; sqrt(0.6)];
            w = [5/9; 8/9; 5/9];
        otherwise
            error('Unsupported number of Gauss points.');
    end
end