function boundary_edges = find_boundary_edges(elems)
% 提取三角形网格的所有外部自由边（仅被一个单元使用的边）
%
% 输入：
%   elems : M×3 整数矩阵，三角形单元连接（节点索引，1-based）
%
% 输出：
%   boundary_edges : B×2 整数矩阵，每行代表一条边界边的两个节点编号
%                    （节点编号已按升序排列，即 n1 < n2）

    if size(elems,2) ~= 3
        error('当前只支持三角形单元（3 列）。');
    end

    % 提取所有边：每个三角形三条边，统一把节点序号小的放在前面
    edges = [
        sort(elems(:,[1,2]), 2);
        sort(elems(:,[2,3]), 2);
        sort(elems(:,[3,1]), 2)
    ];  % (3M)×2

    % 统计每条边出现的次数
    [unique_edges, ~, ic] = unique(edges, 'rows', 'stable');
    counts = accumarray(ic, 1);

    % 自由边：出现次数 == 1
    is_boundary = (counts == 1);
    boundary_edges = unique_edges(is_boundary, :);
end