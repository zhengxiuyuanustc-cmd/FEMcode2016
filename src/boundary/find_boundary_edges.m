function boundary_edges = find_boundary_edges(elems)
% Extract all exterior free edges of a triangle mesh (edges used by only one element)
%
% Input:
%   elems : M×3 integer matrix, triangle element connectivity (node indices, 1-based)
%
% Output:
%   boundary_edges : B×2 integer matrix, each row contains the two node indices of a boundary edge
%                    (node indices are sorted in ascending order, i.e. n1 < n2)

    if size(elems,2) ~= 3
        error('Currently only triangle elements (3 columns) are supported.');
    end

    % Extract all edges: three edges per triangle, always put the smaller node index first
    edges = [
        sort(elems(:,[1,2]), 2);
        sort(elems(:,[2,3]), 2);
        sort(elems(:,[3,1]), 2)
    ];  % (3M)×2

    % Count the occurrences of each edge
    [unique_edges, ~, ic] = unique(edges, 'rows', 'stable');
    counts = accumarray(ic, 1);

    % Free edges: those appearing exactly once
    is_boundary = (counts == 1);
    boundary_edges = unique_edges(is_boundary, :);
end