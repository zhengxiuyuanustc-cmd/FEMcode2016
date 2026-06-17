function [edge_chain, node_chain] = chain_boundary_edges(edges)
% Connect a set of unordered edges into a continuous directed chain (for open or closed boundaries)
%
% Input:
%   edges      : E×2 matrix, each row contains two node indices (unordered)
% Output:
%   edge_chain : E×2 matrix, edges sorted in traversal order (direction from start to end)
%   node_chain : (E+1)×1 vector, ordered boundary nodes (if closed, first = last; otherwise open)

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

    % Find endpoints (nodes with degree 1); if none, it is a closed loop
    degree = cellfun(@length, adj_edges);
    endpoints = find(degree == 1);
    if ~isempty(endpoints)
        start_node = endpoints(1);
    else
        start_node = edges(1,1);  % closed loop, start from an arbitrary node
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
            % Possibly closed but not all edges traversed, or boundary is disconnected
            warning('Boundary edges could not form a complete chain; possibly disconnected.');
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