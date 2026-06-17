function [K_bc, F_bc] = apply_fixed_bc(K, F, fixed_nodes, fixed_vals)
% Apply fixed displacement constraints (penalty method / large number method)
% Input:
%   K, F         : original stiffness matrix and load vector
%   fixed_nodes  : list of fixed node indices (p×1)
%   fixed_vals   : corresponding displacement values, size (p×2) or (2p×1)
% Output:
%   K_bc, F_bc   : modified matrix and vector after applying constraints

    K_bc = K;
    F_bc = F;
    n_dof = size(K,1);
    big = 1e15 * max(abs(diag(K)));   % large number

    if size(fixed_vals,2) == 2
        % p×2 form [ux, uy]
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