function sigma_elem = compute_element_stresses(nodes, elems, dom, materials, Uxy, analysis_type)
% Compute stress for each triangular element (at the element center)
%
% Input:
%   nodes         : N×2
%   elems         : M×3
%   dom           : M×1  element domain indices
%   materials     : struct array indexed by domain, fields E, nu
%   Uxy           : N×2  nodal displacements [ux, uy]
%   analysis_type : 'plane_strain' or 'plane_stress'
%
% Output:
%   sigma_elem    : M×3 matrix, each row is [sigma_xx, sigma_yy, tau_xy]

    M = size(elems, 1);
    sigma_elem = zeros(M, 3);

    for e = 1:M
        idx = elems(e, :);
        xy = nodes(idx, :);
        ue = Uxy(idx, :)';   % 2×3
        ue_vec = ue(:);      % 6×1

        % Material
        mat = materials(dom(e));
        D = material_matrix(mat.E, mat.nu, analysis_type);  % elastic matrix

        % Area and B matrix (same as in stiffness assembly)
        x = xy(:,1); y = xy(:,2);
        A = 0.5 * abs(det([xy'; 1,1,1]));
        b = [y(2)-y(3); y(3)-y(1); y(1)-y(2)];
        c = [x(3)-x(2); x(1)-x(3); x(2)-x(1)];
        B = zeros(3,6);
        for i = 1:3
            B(1, 2*i-1) = b(i);
            B(2, 2*i)   = c(i);
            B(3, 2*i-1) = c(i);
            B(3, 2*i)   = b(i);
        end
        B = B / (2*A);

        % Stress = D * B * u_e
        sigma = D * B * ue_vec;
        sigma_elem(e, :) = sigma';   % [sxx, syy, sxy]
    end
end