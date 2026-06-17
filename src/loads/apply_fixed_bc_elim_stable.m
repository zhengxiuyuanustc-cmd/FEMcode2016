function [K_bc, F_bc] = apply_fixed_bc_elim_stable(K, F, fixed_nodes, fixed_vals)
% Apply displacement constraints by stable row/column elimination (preserving symmetry)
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
        u0 = fixed_vals(i, j);
        % 1) Move the effect of known displacement to right-hand side
        %    F = F - K(:,d) * u0
        F_bc = F_bc - K_bc(:, d) * u0;
        % 2) Zero out the column d (except diagonal)
        %    K_bc(:, d) = 0
        K_bc(:, d) = 0;
        % 3) Set diagonal to 1, and enforce u_d = u0
        K_bc(d, :) = 0;   % zero out the row (already column zeroed)
        K_bc(d, d) = 1;
        F_bc(d) = u0;
        % IMPORTANT: For the symmetric case, the row was also zeroed, but the
        % contribution from K(d,:) was already moved? Not needed if we zero the row.
        % The step K_bc(d, :) = 0 after column zero ensures symmetry.
    end
end
end