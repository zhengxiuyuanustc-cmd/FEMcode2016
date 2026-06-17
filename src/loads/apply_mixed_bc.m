function [K_bc, F_bc] = apply_mixed_bc(K, F, fixed_dofs, fixed_vals)
% Apply displacement constraints to specified degrees of freedom (penalty method)
%
% Input:
%   K, F         : original stiffness matrix and load vector
%   fixed_dofs   : column vector of degree-of-freedom indices to be constrained
%   fixed_vals   : column vector of corresponding displacement values (same length as fixed_dofs)
%
% Output:
%   K_bc, F_bc   : modified matrix and vector after applying constraints

    K_bc = K;
    F_bc = F;
    n_dof = size(K, 1);
    big = 1e15 * max(abs(diag(K)));   % large number

    for i = 1:length(fixed_dofs)
        idx = fixed_dofs(i);
        K_bc(idx, idx) = big;
        F_bc(idx) = fixed_vals(i) * big;
    end
end