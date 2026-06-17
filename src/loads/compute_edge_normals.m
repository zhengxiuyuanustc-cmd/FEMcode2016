function n_out = compute_edge_normals(edge_seq, nodes, ref_point, ref_normal_out)
% Compute unit outward normal vectors for each edge in an ordered boundary sequence (pointing outside the domain)
%
% Input:
%   edge_seq       : P×2 ordered edge list [n1, n2]
%   nodes          : N×2 node coordinates
%   ref_point      : 1×2 reference point, should lie near the boundary
%   ref_normal_out : 1×2 reference outward normal (pointing outside the domain)
%
% Output:
%   n_out          : P×2 matrix, each row is the unit outward normal of the corresponding edge

    if size(edge_seq,1) < 1
        n_out = [];
        return;
    end

    % Find the edge closest to the reference point
    edge_mid = (nodes(edge_seq(:,1),:) + nodes(edge_seq(:,2),:)) / 2;
    % d = sum((edge_mid - ref_point).^2, 2);
    diff = bsxfun(@minus, edge_mid, ref_point);
    d = sum(diff.^2, 2);
    [~, iedge] = min(d);

    % Determine rotation sign so that the candidate outward normal dots positively with the reference normal
    p1 = nodes(edge_seq(iedge,1),:);
    p2 = nodes(edge_seq(iedge,2),:);
    vec = p2 - p1;
    t = vec / norm(vec);
    n_candidate = [-t(2), t(1)];   % rotate tangent vector 90° counterclockwise
    if dot(n_candidate, ref_normal_out) > 0
        sign_rot = 1;
    else
        sign_rot = -1;
    end

    % Compute outward normals for all edges
    P = size(edge_seq,1);
    n_out = zeros(P, 2);
    for i = 1:P
        p1 = nodes(edge_seq(i,1),:);
        p2 = nodes(edge_seq(i,2),:);
        vec = p2 - p1;
        t = vec / norm(vec);
        n_out(i,:) = sign_rot * [-t(2), t(1)];
    end
end