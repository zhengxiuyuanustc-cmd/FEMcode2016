function F = apply_boundary_traction(F, nodes, edge_seq, traction_func, thickness)
% Apply arbitrary-direction surface traction on an ordered boundary edge sequence
% (equivalent nodal forces are computed via Gauss quadrature)
%
% Input:
%   F             : 2N×1 current load vector
%   nodes         : N×2 node coordinates
%   edge_seq      : P×2 ordered edge list [n1, n2]
%   traction_func : function handle @(x,y) returning [tx, ty] (N/m²), traction vector
%   thickness     : thickness (default 1)
% Output:
%   F             : updated load vector

    if nargin < 5, thickness = 1; end

    [gp1d, gw1d] = gauss_quad(2, '1D');

    for i = 1:size(edge_seq,1)
        n1 = edge_seq(i,1);
        n2 = edge_seq(i,2);
        p1 = nodes(n1,:)';
        p2 = nodes(n2,:)';
        vec = p2 - p1;
        L = norm(vec);

        for k = 1:length(gw1d)
            xi = gp1d(k);
            N = [(1-xi)/2, (1+xi)/2];   % 1×2 shape functions
            xy_mid = N * [p1'; p2'];
            t_face = traction_func(xy_mid(1), xy_mid(2));   % 1×2 row vector
            % equivalent nodal force contribution
            fe = N' * t_face * (L/2) * gw1d(k) * thickness;   % 2×2
            F(2*n1-1) = F(2*n1-1) + fe(1,1);
            F(2*n1)   = F(2*n1)   + fe(1,2);
            F(2*n2-1) = F(2*n2-1) + fe(2,1);
            F(2*n2)   = F(2*n2)   + fe(2,2);
        end
    end
end