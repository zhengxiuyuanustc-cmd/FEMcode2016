function elem_id = find_element_for_point(nodes, elems, point)
% Find the index of the triangular element containing a given point (using barycentric coordinates)
%
% Input:
%   nodes : N×2
%   elems : M×3
%   point : 1×2 [xp, yp]
%
% Output:
%   elem_id : element index (NaN if not found)

    elem_id = NaN;
    for e = 1:size(elems,1)
        idx = elems(e, :);
        xy = nodes(idx, :);
        % barycentric coordinates
        v0 = xy(3,:) - xy(1,:);
        v1 = xy(2,:) - xy(1,:);
        v2 = point - xy(1,:);
        d00 = dot(v0, v0);
        d01 = dot(v0, v1);
        d11 = dot(v1, v1);
        d20 = dot(v2, v0);
        d21 = dot(v2, v1);
        denom = d00 * d11 - d01 * d01;
        v = (d11 * d20 - d01 * d21) / denom;
        w = (d00 * d21 - d01 * d20) / denom;
        u = 1.0 - v - w;
        if u >= -1e-12 && v >= -1e-12 && w >= -1e-12
            elem_id = e;
            return;
        end
    end
end