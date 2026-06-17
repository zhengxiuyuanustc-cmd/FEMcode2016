function K = assemble_stiffness(nodes, elems, dom, materials, analysis_type, thickness)
% Assemble global stiffness matrix for plane strain/stress triangular elements (linear triangle)
% Input:
%   nodes     : N×2
%   elems     : M×3
%   dom       : M×1 element domain indices
%   materials : struct array indexed by domain, fields E, nu
%   analysis_type : 'plane_strain' (default) or 'plane_stress'
%   thickness     : thickness (default 1), effective only for plane stress
% Output:
%   K         : 2N×2N sparse matrix

    if nargin < 5, analysis_type = 'plane_strain'; end
    if nargin < 6, thickness = 1; end

    N = size(nodes, 1);
    M = size(elems, 1);
    K = sparse(2*N, 2*N);

    % Gaussian quadrature points (2D, 2 points sufficient for linear triangle)
    % For simplicity, use one-point quadrature at centroid (weight = area/2)
    gp_tri = [1/3, 1/3];
    gw_tri = 1/2;

    for e = 1:M
        idx = elems(e,:);          % indices of the three vertices of the element
        xy = nodes(idx,:);         % coordinates of the three nodes

        % Material properties
        mat = materials(dom(e));
        D = material_matrix(mat.E, mat.nu, analysis_type);

        % Triangle area
        A = 0.5 * det([xy'; 1,1,1]);   % take absolute value
        A = abs(A);

        % Gradient matrix B (strain-displacement matrix, geometric matrix)
        % For linear triangle, B is constant:
        % B = 1/(2A) * [b1 0 b2 0 b3 0; 0 c1 0 c2 0 c3; c1 b1 c2 b2 c3 b3]
        x = xy(:,1); y = xy(:,2);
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

        % Element stiffness matrix (6×6)
        Ke = B' * D * B * A * thickness;   % constant B, integration is simply times area

        % Assemble into global matrix
        dof = zeros(1,6);
        for i = 1:3
            dof(2*i-1) = 2*idx(i)-1;
            dof(2*i)   = 2*idx(i);
        end
        K(dof, dof) = K(dof, dof) + Ke;
    end
end