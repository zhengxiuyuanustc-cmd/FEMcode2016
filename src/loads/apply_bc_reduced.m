function [U, K_free, F_free] = apply_bc_reduced(K, F, fixed_nodes, fixed_vals)
% Solve KU = F with displacement constraints using matrix reduction.
% Input:
%   K, F         : original stiffness matrix and load vector (before BC)
%   fixed_nodes  : vector of fixed node IDs (p x 1)
%   fixed_vals   : prescribed displacements (p x 2), each row [ux, uy]
% Output:
%   U            : full displacement vector (all DOFs)
%   K_free, F_free : for inspection (optional)
%
% The method removes rows/cols of constrained DOFs, solving a smaller system.

n_dof = size(K,1);
% Convert fixed nodes to DOF indices and values
fixed_dofs = [];
fixed_uvals = [];   % column vector
for i = 1:length(fixed_nodes)
    nid = fixed_nodes(i);
    fixed_dofs = [fixed_dofs; 2*nid-1; 2*nid];
    fixed_uvals = [fixed_uvals; fixed_vals(i,1); fixed_vals(i,2)];
end

% Ensure uniqueness and sorted (setdiff expects sorted, unique already sorted)
[fixed_dofs, idx_unique] = unique(fixed_dofs);
fixed_uvals = fixed_uvals(idx_unique);

% All DOFs
all_dofs = (1:n_dof)';
free_dofs = setdiff(all_dofs, fixed_dofs);

% Build reduced system
K_free = K(free_dofs, free_dofs);
F_free = F(free_dofs) - K(free_dofs, fixed_dofs) * fixed_uvals;

% Solve
U_free = K_free \ F_free;

% Assemble full U
U = zeros(n_dof, 1);
U(free_dofs) = U_free;
U(fixed_dofs) = fixed_uvals;
end