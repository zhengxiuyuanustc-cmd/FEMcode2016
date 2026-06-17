function results = extract_results(nodes, elems, dom, materials, U, points)
% Extract displacement and element stress at specified points
% Input:
%   nodes, elems, dom, materials, U : mesh and solution
%   points : K×2 matrix, each row [x, y] specifies a location for output
% Output:
%   results : structure with fields:
%       .disp  : K×2 matrix [u, v]
%       .stress: K×3 matrix [sigma_xx, sigma_yy, tau_xy]
%       .max_ux_info : coordinates and displacement of node with max absolute ux

    K = size(points, 1);
    disp = zeros(K, 2);
    stress = zeros(K, 3);

    % First compute stresses of all elements (if not already computed, call internally)
    [sigma_xx_all, sigma_yy_all, tau_xy_all] = compute_element_stresses(nodes, elems, dom, materials, U);

    for i = 1:K
        pt = points(i, :);
        % Find the nearest node to obtain displacement
        dist2 = (nodes(:,1)-pt(1)).^2 + (nodes(:,2)-pt(2)).^2;
        [~, nid] = min(dist2);
        u_node = U(2*nid-1);
        v_node = U(2*nid);
        disp(i, :) = [u_node, v_node];

        % Find the element containing the point (use barycentric coordinates to determine if point is inside triangle)
        inside_elem = [];
        for e = 1:size(elems,1)
            xy = nodes(elems(e,:), :);
            [alpha, beta, gamma] = barycentric_coords(xy, pt);
            if all([alpha, beta, gamma] >= -1e-12)  % non-negative within tolerance
                inside_elem = e;
                break;
            end
        end
        if isempty(inside_elem)
            % If not inside any element (may be on boundary), use the nearest element
            % By computing distance to element centers?
            [~, inside_elem] = min(sum(( (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:))/3 - pt).^2, 2));
        end
        stress(i, :) = [sigma_xx_all(inside_elem), sigma_yy_all(inside_elem), tau_xy_all(inside_elem)];
    end

    % Maximum absolute horizontal displacement
    [max_ux_abs, idx_max] = max(abs(U(1:2:end)));
    max_ux_info.node = idx_max;
    max_ux_info.coord = nodes(idx_max, :);
    max_ux_info.ux = U(2*idx_max-1);

    results.disp = disp;
    results.stress = stress;
    results.max_ux_info = max_ux_info;
end

function [alpha, beta, gamma] = barycentric_coords(vert, pt)
    % Compute barycentric coordinates of point pt with respect to triangle vert (3×2)
    v0 = vert(3,:) - vert(1,:);
    v1 = vert(2,:) - vert(1,:);
    v2 = pt - vert(1,:);
    d00 = dot(v0, v0);
    d01 = dot(v0, v1);
    d11 = dot(v1, v1);
    d20 = dot(v2, v0);
    d21 = dot(v2, v1);
    denom = d00 * d11 - d01 * d01;
    beta  = (d11 * d20 - d01 * d21) / denom;
    gamma = (d00 * d21 - d01 * d20) / denom;
    alpha = 1.0 - beta - gamma;
end