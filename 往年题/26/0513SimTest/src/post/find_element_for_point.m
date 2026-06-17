function elem_id = find_element_for_point(nodes, elems, point)
% 查找包含给定点的三角形单元索引（用重心坐标法）
%
% 输入：
%   nodes : N×2
%   elems : M×3
%   point : 1×2 [xp, yp]
%
% 输出：
%   elem_id : 单元索引（若未找到返回 NaN）

    elem_id = NaN;
    for e = 1:size(elems,1)
        idx = elems(e, :);
        xy = nodes(idx, :);
        % 重心坐标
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