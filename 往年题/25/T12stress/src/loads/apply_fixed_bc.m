function [K_bc, F_bc] = apply_fixed_bc(K, F, fixed_nodes, fixed_vals)
% 施加固定位移约束（乘大数法）
% 输入：
%   K, F         : 原始刚度矩阵和载荷向量
%   fixed_nodes  : 固定节点编号列表 (p×1)
%   fixed_vals   : 对应位移值，大小为 (p×2) 或 (2p×1)
% 输出：
%   K_bc, F_bc   : 施加约束后的矩阵和向量

    K_bc = K;
    F_bc = F;
    n_dof = size(K,1);
    big = 1e15 * max(abs(diag(K)));   % 大数

    if size(fixed_vals,2) == 2
        % p×2 形式 [ux, uy]
        fixed_vals = fixed_vals';
        fixed_vals = fixed_vals(:);
    end

    for i = 1:length(fixed_nodes)
        nid = fixed_nodes(i);
        dof = [2*nid-1, 2*nid];
        for j = 1:2
            idx = dof(j);
            K_bc(idx, idx) = big;
            F_bc(idx) = fixed_vals(2*(i-1)+j) * big;
        end
    end
end