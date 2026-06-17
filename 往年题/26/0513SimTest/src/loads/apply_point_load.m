function F = apply_point_load(F, nodes, pos, force_vec)
% 在离作用点最近的节点上施加集中力
% 输入：
%   F         : 2N×1 当前载荷向量
%   nodes     : N×2
%   pos       : [x0, y0] 作用点坐标
%   force_vec : [Fx, Fy] 力矢量
% 输出：
%   F         : 更新后的载荷向量

    dist2 = (nodes(:,1)-pos(1)).^2 + (nodes(:,2)-pos(2)).^2;
    [~, nid] = min(dist2);
    % 自由度映射
    dof_x = 2*nid - 1;
    dof_y = 2*nid;
    F(dof_x) = F(dof_x) + force_vec(1);
    F(dof_y) = F(dof_y) + force_vec(2);
end