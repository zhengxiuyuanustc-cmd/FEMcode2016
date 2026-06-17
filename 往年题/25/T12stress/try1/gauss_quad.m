function [gp, gw] = gauss_quad(n, dim)
% 返回高斯-勒让德积分点坐标和权重。
% 输入：
%   n   - 积分点数（一维时的点数；二维时每个方向的点数）
%   dim - 维度，可选 '1D'（默认）或 '2D'
% 输出：
%   gp  - 积分点坐标，1D时是列向量；2D时是 n^2×2 矩阵（xi, eta）
%   gw  - 对应权重，1D时是列向量；2D时是 n^2×1 向量（权重乘积）
%
% 示例：
%   [gp, gw] = gauss_quad(2, '2D');   % 2×2 高斯积分
%   [gp, gw] = gauss_quad(2, '1D');   % 两点线积分

    if nargin < 2
        dim = '2D';          % 默认用于二维单元
    end

    % 生成一维高斯点与权重
    [x1d, w1d] = gauss_legendre_1d(n);

    switch upper(dim)
        case '1D'
            gp = x1d(:);     % 列向量
            gw = w1d(:);

        case '2D'
            % 构造二维积分点：张量积
            [xi, eta] = meshgrid(x1d, x1d);
            [wi, wj] = meshgrid(w1d, w1d);
            gp = [xi(:), eta(:)];
            gw = wi(:) .* wj(:);

        otherwise
            error("dim 参数必须为 '1D' 或 '2D'。");
    end
end

function [x, w] = gauss_legendre_1d(n)
% 一维高斯-勒让德积分点与权重（区间 [-1, 1]）
% 支持点数：1, 2, 3
    switch n
        case 1
            x = 0;
            w = 2;
        case 2
            x = [-1/sqrt(3); 1/sqrt(3)];
            w = [1; 1];
        case 3
            x = [-sqrt(3/5); 0; sqrt(3/5)];
            w = [5/9; 8/9; 5/9];
        otherwise
            error('目前只支持 n = 1, 2, 3 点的高斯积分。');
    end
end