function [K_bc, F_bc] = apply_fixed_bc_elim(K, F, fixed_nodes, fixed_vals)
% Apply displacement constraints by row/column elimination (no big number)
% Input:
%   K, F         : original stiffness matrix and load vector
%   fixed_nodes  : vector of fixed node IDs (p x 1)
%   fixed_vals   : prescribed displacements (p x 2), each row [ux, uy]
% Output:
%   K_bc, F_bc   : modified matrix and vector

K_bc = K;
F_bc = F;
for i = 1:length(fixed_nodes)
    nid = fixed_nodes(i);
    dofs = [2*nid-1, 2*nid];   % x and y DOFs
    for j = 1:2
        d = dofs(j);
        K_bc(d, :) = 0;
        K_bc(:, d) = 0;
        K_bc(d, d) = 1;
        F_bc(d) = fixed_vals(i, j);
    end
end
end