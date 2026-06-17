function F = apply_boundary_loads(nodes, elements, p0, F_conc, a, b)
    nn = size(nodes,1);
    F = zeros(2*nn, 1);
    
    % 辅助：1D高斯积分
    [gp1, gw1] = gauss_quad(1, '1D'); % 两点线积分
    
    % 遍历所有单元，检查其四条边是否位于左右边界
    for e = 1:size(elements,1)
        idx = elements(e,:);
        x = nodes(idx,1);
        y = nodes(idx,2);
        % 左边界 (x == -a)：边 4-1 (局部节点4,1, 顺序需和单元一致)
        if all(abs(x([4,1]) + a) < 1e-10)
            % 在边41上积分，压力 p(y) = p0*(b-y)/b （假设上小下大）
            % 实现时注意符号：压力作用方向为正x（向右为正，左边界压力向右推）
            % 实际应力矢量：如果有外法线，左边界压力指向正x，故等效节点力在x分量上
            ...
        end
        % 右边界 (x == a)：边 2-3
        if all(abs(x([2,3]) - a) < 1e-10)
            ...
        end
    end
    
    % 集中力施载（下边界中点）
    mid_node = find_closest_node(nodes, 0, 0);
    F(2*mid_node) = F_conc;   % y方向载荷向量
end