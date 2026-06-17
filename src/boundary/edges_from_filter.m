function [edge_seq, node_seq] = edges_from_filter(nodes, elems, boundary_edges, filter_func)
% Select edges from the set of free edges that satisfy a filter function, and chain them into an ordered sequence
%
% Input:
%   nodes          : N×2 node coordinates
%   elems          : M×3 triangle elements (kept for potential future use, e.g., automatic normal calculation)
%   boundary_edges : B×2 all free edges (returned by find_boundary_edges)
%   filter_func    : function handle that accepts edge midpoint coordinates (x_mid, y_mid) and returns logical
%
% Output:
%   edge_seq       : P×2 matrix, edges sorted in traversal order (direction preserved from start to end)
%   node_seq       : Q×1 vector, ordered boundary nodes (the path corresponding to edge_seq)

    if isempty(boundary_edges)
        edge_seq = [];
        node_seq = [];
        return;
    end

    % 1. Compute midpoint coordinates of each free edge
    p1 = nodes(boundary_edges(:,1), :);
    p2 = nodes(boundary_edges(:,2), :);
    mid = (p1 + p2) / 2;

    % 2. Filter edges
    mask = filter_func(mid(:,1), mid(:,2));
    selected_edges = boundary_edges(mask, :);

    if isempty(selected_edges)
        edge_seq = [];
        node_seq = [];
        warning('No edges satisfy the filter condition.');
        return;
    end

    % 3. Chain edges into a continuous sequence
    [edge_seq, node_seq] = chain_boundary_edges(selected_edges);
end