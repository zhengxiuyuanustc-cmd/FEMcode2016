function F = apply_shear_traction(F, nodes, edge_seq, shear_func, direction, ref_point, ref_normal_out, thickness)
% Apply shear traction on an ordered boundary edge sequence
% Input:
%   F              : 2N×1 load vector
%   nodes          : N×2 node coordinates
%   edge_seq       : P×2 ordered edge list [n1, n2]
%   shear_func     : function handle @(x,y) returning shear stress magnitude
%   direction      : 'clockwise' or 'counterclockwise' (relative to boundary traversal direction)
%   ref_point      : 1×2 reference point on the boundary
%   ref_normal_out : 1×2 reference outward normal (pointing outside domain)
%   thickness      : thickness (default 1)
% Output:
%   F              : updated load vector

    if nargin < 7, thickness = 1; end
    n_out = compute_edge_normals(edge_seq, nodes, ref_point, ref_normal_out);
    [gp1d, gw1d] = gauss_quad(2, '1D');
    for i = 1:size(edge_seq,1)
        n1 = edge_seq(i,1); n2 = edge_seq(i,2);
        p1 = nodes(n1,:)'; p2 = nodes(n2,:)';
        vec = p2 - p1; L = norm(vec);
        t = vec / L;
        if strcmpi(direction, 'clockwise')
            shear_sign = 1;
        else
            shear_sign = -1;
        end
        t_shear = shear_sign * t;
        for k = 1:length(gw1d)
            xi = gp1d(k);
            N = [(1-xi)/2, (1+xi)/2];
            xy_mid = N * [p1'; p2'];
            tau = shear_func(xy_mid(1), xy_mid(2));
            t_face = tau * t_shear;
            fe = N' * t_face * (L/2) * gw1d(k) * thickness;
            F(2*n1-1) = F(2*n1-1) + fe(1,1);
            F(2*n1)   = F(2*n1)   + fe(1,2);
            F(2*n2-1) = F(2*n2-1) + fe(2,1);
            F(2*n2)   = F(2*n2)   + fe(2,2);
        end
    end
end