function F = apply_distributed_pressure(F, nodes, edge_seq, stress_func, ref_point, ref_normal_out, thickness)
% Apply normal stress on an ordered boundary edge sequence (tension positive, compression negative)
% The user must explicitly provide a reference point, reference outward normal, and thickness.
%
% Input:
%   F              : 2N×1 current load vector
%   nodes          : N×2 node coordinates
%   edge_seq       : P×2 ordered edge list [n1, n2]
%   stress_func    : function handle @(x,y) returning normal stress σ (tension positive)
%   ref_point      : 1×2 reference point, should lie on the boundary
%   ref_normal_out : 1×2 reference outward normal (pointing outside the domain), e.g., [-1,0] for left edge
%   thickness      : thickness (unit thickness = 1)
%
% Output:
%   F              : updated load vector

    % Compute outward normals for all edges (pointing outside the domain)
    n_out = compute_edge_normals(edge_seq, nodes, ref_point, ref_normal_out);

    % Two-point Gauss line integration
    [gp1d, gw1d] = gauss_quad(2, '1D');

    for i = 1:size(edge_seq, 1)
        n1 = edge_seq(i, 1);
        n2 = edge_seq(i, 2);
        p1 = nodes(n1, :)';
        p2 = nodes(n2, :)';
        vec = p2 - p1;
        L = norm(vec);
        n_vec = n_out(i, :);          % outward normal of the current edge (row vector)

        for k = 1:length(gw1d)
            xi = gp1d(k);
            N = [(1-xi)/2, (1+xi)/2]; % shape functions
            xy_mid = N * [p1'; p2'];
            sigma = stress_func(xy_mid(1), xy_mid(2));  % normal stress (tension positive)

            % traction vector = σ * n_out (tension points outward, compression points inward)
            t_face = sigma * n_vec;

            % equivalent nodal force contribution (thickness already included)
            fe = N' * t_face * (L/2) * gw1d(k) * thickness;

            % assemble into global load vector
            F(2*n1-1) = F(2*n1-1) + fe(1,1);
            F(2*n1)   = F(2*n1)   + fe(1,2);
            F(2*n2-1) = F(2*n2-1) + fe(2,1);
            F(2*n2)   = F(2*n2)   + fe(2,2);
        end
    end
end