function [K_bc, F_bc] = apply_mixed_bc_elim(K, F, fixed_dofs, fixed_vals)
% Apply displacement constraints on specified DOFs by row/column elimination
% Input:
%   K, F        : original stiffness matrix and load vector
%   fixed_dofs  : column vector of DOF indices to be fixed
%   fixed_vals  : column vector of prescribed displacement values (same length)
% Output:
%   K_bc, F_bc  : modified matrix and vector

K_bc = K;
F_bc = F;
for i = 1:length(fixed_dofs)
    d = fixed_dofs(i);
    K_bc(d, :) = 0;
    K_bc(:, d) = 0;
    K_bc(d, d) = 1;
    F_bc(d) = fixed_vals(i);
end
end