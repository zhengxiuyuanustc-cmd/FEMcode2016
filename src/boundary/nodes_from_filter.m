function node_ids = nodes_from_filter(nodes, filter_func)
% Select nodes based on a user-supplied region function
%
% Input:
%   nodes      : N×2 matrix, node coordinates (x,y)
%   filter_func: function handle, e.g. @(x,y) logical_condition
%                Example: @(x,y) abs(x + 3) < 1e-6 & y >= 0
%
% Output:
%   node_ids   : column vector of node indices (1-based) that satisfy the condition

    if isempty(nodes)
        node_ids = [];
        return;
    end

    x = nodes(:, 1);
    y = nodes(:, 2);
    mask = filter_func(x, y);

    node_ids = find(mask);
end