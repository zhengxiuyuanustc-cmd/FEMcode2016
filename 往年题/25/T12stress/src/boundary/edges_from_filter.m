function [edge_seq, node_seq] = edges_from_filter(nodes, elems, boundary_edges, filter_func)
% 从自由边集合中筛选满足区域函数的边，并连接成有序链
%
% 输入：
%   nodes          : N×2 节点坐标
%   elems          : M×3 三角形单元（目前保留，以备后续自动法向使用）
%   boundary_edges : B×2 所有自由边（由 find_boundary_edges 返回）
%   filter_func    : 函数句柄，接受边的中点坐标 (x_mid, y_mid)，返回 logical
%
% 输出：
%   edge_seq       : P×2 矩阵，按连接顺序排列的边（方向始终保持从前到后）
%   node_seq       : Q×1 向量，按顺序排列的边界节点（edge_seq 所对应的路径）

    if isempty(boundary_edges)
        edge_seq = [];
        node_seq = [];
        return;
    end

    % 1. 计算每条自由边的中点坐标
    p1 = nodes(boundary_edges(:,1), :);
    p2 = nodes(boundary_edges(:,2), :);
    mid = (p1 + p2) / 2;

    % 2. 筛选边
    mask = filter_func(mid(:,1), mid(:,2));
    selected_edges = boundary_edges(mask, :);

    if isempty(selected_edges)
        edge_seq = [];
        node_seq = [];
        warning('没有边满足筛选条件。');
        return;
    end

    % 3. 将边连接成链
    [edge_seq, node_seq] = chain_boundary_edges(selected_edges);
end