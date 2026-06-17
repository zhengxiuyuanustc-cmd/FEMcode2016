function results = extract_results(nodes, elems, dom, materials, U, points)
% 提取指定点的位移和单元应力
% 输入：
%   nodes, elems, dom, materials, U : 网格及解
%   points : K×2 矩阵，每行 [x, y] 需要输出结果的位置
% 输出：
%   results : 结构体，字段：
%       .disp  : K×2 矩阵 [u, v]
%       .stress: K×3 矩阵 [sigma_xx, sigma_yy, tau_xy]
%       .max_ux_info : 水平位移绝对值最大节点的坐标和位移

    K = size(points, 1);
    disp = zeros(K, 2);
    stress = zeros(K, 3);

    % 先计算所有单元的应力（若未计算，可内部调用 compute_element_stresses）
    [sigma_xx_all, sigma_yy_all, tau_xy_all] = compute_element_stresses(nodes, elems, dom, materials, U);

    for i = 1:K
        pt = points(i, :);
        % 找最近节点获取位移
        dist2 = (nodes(:,1)-pt(1)).^2 + (nodes(:,2)-pt(2)).^2;
        [~, nid] = min(dist2);
        u_node = U(2*nid-1);
        v_node = U(2*nid);
        disp(i, :) = [u_node, v_node];

        % 找包含该点的单元（使用重心坐标判断点是否在三角形内）
        inside_elem = [];
        for e = 1:size(elems,1)
            xy = nodes(elems(e,:), :);
            [alpha, beta, gamma] = barycentric_coords(xy, pt);
            if all([alpha, beta, gamma] >= -1e-12)  % 容差内非负
                inside_elem = e;
                break;
            end
        end
        if isempty(inside_elem)
            % 如果不在任何单元内（可能在边界上），使用最近单元
            % 通过计算到单元中心距离？
            [~, inside_elem] = min(sum(( (nodes(elems(:,1),:) + nodes(elems(:,2),:) + nodes(elems(:,3),:))/3 - pt).^2, 2));
        end
        stress(i, :) = [sigma_xx_all(inside_elem), sigma_yy_all(inside_elem), tau_xy_all(inside_elem)];
    end

    % 最大水平位移绝对值
    [max_ux_abs, idx_max] = max(abs(U(1:2:end)));
    max_ux_info.node = idx_max;
    max_ux_info.coord = nodes(idx_max, :);
    max_ux_info.ux = U(2*idx_max-1);

    results.disp = disp;
    results.stress = stress;
    results.max_ux_info = max_ux_info;
end

function [alpha, beta, gamma] = barycentric_coords(vert, pt)
    % 计算点 pt 在三角形 vert(3×2) 中的重心坐标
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