function U = apply_bc_reduced_general(K, F, fixed_dofs, fixed_vals)
% Solve KU = F with prescribed DOFs using reduced matrix method
% Input:
%   K          : global stiffness matrix (n x n)
%   F          : global load vector (n x 1)
%   fixed_dofs : vector of DOF indices with known displacement
%   fixed_vals : vector of prescribed displacement values (same length)
% Output:
%   U          : full displacement vector (n x 1) including fixed values

n = size(K, 1);
all_dofs = (1:n)';
free_dofs = setdiff(all_dofs, fixed_dofs);

% Partition K and F into free and fixed parts
K_ff = K(free_dofs, free_dofs);
K_fc = K(free_dofs, fixed_dofs);
F_f = F(free_dofs);
U_c = fixed_vals(:);   % ensure column vector

% Solve for free DOFs: K_ff * U_f = F_f - K_fc * U_c
RHS = F_f - K_fc * U_c;
U_f = K_ff \ RHS;

% Assemble full displacement vector
U = zeros(n, 1);
U(fixed_dofs) = U_c;
U(free_dofs) = U_f;
end