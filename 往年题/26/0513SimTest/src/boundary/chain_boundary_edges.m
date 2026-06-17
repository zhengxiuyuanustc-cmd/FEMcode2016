function [edge_chain, node_chain] = chain_boundary_edges(edges)
% 将无序的边集合连接成连续的有向链（适用于开放或闭合的边界）
%
% 输入：
%   edges      : E×2 矩阵，每条边两个节点（无序）
% 输出：
%   edge_chain : E×2 矩阵，按连接顺序排列的边（方向已调整为从起点到终点）
%   node_chain : (E+1)×1 向量，顺序排列的边界节点（若边界闭合，首尾相同；否则开放）

    if isempty(edges)
        edge_chain = [];
        node_chain = [];
        return;
    end

    E = size(edges,1);
    Nmax = max(edges(:));
    adj_edges = cell(Nmax, 1);
    for e = 1:E
        n1 = edges(e,1);
        n2 = edges(e,2);
        adj_edges{n1} = [adj_edges{n1}, e];
        adj_edges{n2} = [adj_edges{n2}, e];
    end

    % 找到端点（出现次数为1的节点），若没有则为闭合环
    degree = cellfun(@length, adj_edges);
    endpoints = find(degree == 1);
    if ~isempty(endpoints)
        start_node = endpoints(1);
    else
        start_node = edges(1,1);  % 闭合环，任取一个节点开始
    end

    visited_edges = false(E, 1);
    edge_chain = zeros(E, 2);
    node_chain = zeros(E+1, 1);
    node_chain(1) = start_node;
    current_node = start_node;

    for k = 1:E
        e_candidates = adj_edges{current_node};
        next_edge_idx = [];
        for idx = 1:length(e_candidates)
            eid = e_candidates(idx);
            if ~visited_edges(eid)
                next_edge_idx = eid;
                break;
            end
        end
        if isempty(next_edge_idx)
            % 可能已闭合但未遍历所有边？或者边界不连通
            warning('边界边未能形成完整链，可能不连通。');
            edge_chain = edge_chain(1:k-1, :);
            node_chain = node_chain(1:k);
            break;
        end

        visited_edges(next_edge_idx) = true;
        edge_nodes = edges(next_edge_idx, :);
        if edge_nodes(1) == current_node
            next_node = edge_nodes(2);
            edge_chain(k, :) = [current_node, next_node];
        else
            next_node = edge_nodes(1);
            edge_chain(k, :) = [current_node, next_node];
        end
        node_chain(k+1) = next_node;
        current_node = next_node;
    end
end