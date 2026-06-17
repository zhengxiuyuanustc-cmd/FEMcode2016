function node_ids = nodes_from_filter(nodes, filter_func)
% 根据用户提供的区域函数筛选节点
%
% 输入：
%   nodes      : N×2 矩阵，节点坐标 (x,y)
%   filter_func: 函数句柄，形如 @(x,y) logical_condition
%                例：@(x,y) abs(x + 3) < 1e-6 & y >= 0
%
% 输出：
%   node_ids   : 列向量，满足条件的节点索引（1-based）

    if isempty(nodes)
        node_ids = [];
        return;
    end

    

    x = nodes(:, 1);
    y = nodes(:, 2);
    mask = filter_func(x, y);

    node_ids = find(mask);
end