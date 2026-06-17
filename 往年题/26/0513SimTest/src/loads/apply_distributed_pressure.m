function F = apply_distributed_pressure(F, nodes, edge_seq, stress_func, varargin)
% 对有序边界边施加分布面力（法向应力），自动或半自动确定外法向
%
% 输入：
%   F             : 2N×1 载荷向量（初始或已含其他载荷）
%   nodes         : N×2 节点坐标
%   edge_seq      : P×2 有序边列表（每行 [n1, n2]，方向沿边界链）
%   stress_func   : 函数句柄 @(x,y)，返回法向应力（拉为正，压为负）
%
% 可选（推荐用于非竖直/水平边界）：
%   ref_point     : 1×2 参考点坐标，应位于该边界附近
%   ref_normal_out: 1×2 参考外法向量（指向域外），如左边界用 [-1,0]
%
% 若无参考法向，则自动根据边界平均坐标判断外法向（左、右、上、下）。
%
% 输出：
%   F             : 更新后的载荷向量

    % ---------- 确定各边的外法向量 ----------
    if isempty(varargin)
        % 自动模式：根据边界平均坐标判断是左/右/上/下边界
        x_all = nodes(:,1);
        y_all = nodes(:,2);
        x_min = min(x_all); x_max = max(x_all);
        y_min = min(y_all); y_max = max(y_all);
        tol = 1e-6 * max(x_max - x_min, y_max - y_min);
        mid_x = mean(nodes(edge_seq(:),1));
        mid_y = mean(nodes(edge_seq(:),2));
        if abs(mid_x - x_min) < tol
            n_ref_out = [-1, 0];   % 左边界外法向 -x
        elseif abs(mid_x - x_max) < tol
            n_ref_out = [1, 0];    % 右边界外法向 +x
        elseif abs(mid_y - y_min) < tol
            n_ref_out = [0, -1];   % 下边界外法向 -y
        elseif abs(mid_y - y_max) < tol
            n_ref_out = [0, 1];    % 上边界外法向 +y
        else
            error('自动外法向判断失败，请提供参考点和参考外法向量。');
        end
        % 确定旋转符号：使所有边的外法向与参考外法向一致
        sign_rot = determine_rotation_sign(nodes, edge_seq(1,:), n_ref_out);
    else
        ref_point = varargin{1};
        ref_normal_out = varargin{2};
        % 找到参考点所在的边（距边中点最近）
        edge_mid = (nodes(edge_seq(:,1),:) + nodes(edge_seq(:,2),:)) / 2;
        d = sum((edge_mid - ref_point).^2, 2);
        [~, iedge] = min(d);
        sign_rot = determine_rotation_sign(nodes, edge_seq(iedge,:), ref_normal_out);
    end

    % 对所有边计算外法向量（指向域外）
    n_edges = zeros(size(edge_seq,1), 2);
    for i = 1:size(edge_seq,1)
        p1 = nodes(edge_seq(i,1),:);
        p2 = nodes(edge_seq(i,2),:);
        vec = p2 - p1;
        t = vec / norm(vec);
        % 外法向 = sign_rot * 切向量逆时针转90°
        n_edges(i,:) = sign_rot * [-t(2), t(1)];
    end

    % ---------- 两点高斯线积分 ----------
    [gp1d, gw1d] = gauss_quad(2, '1D');
    for i = 1:size(edge_seq,1)
        n1 = edge_seq(i,1);
        n2 = edge_seq(i,2);
        p1 = nodes(n1,:)';
        p2 = nodes(n2,:)';
        vec = p2 - p1;
        L = norm(vec);
        n_out = n_edges(i,:)';   % 该边的外法向列向量

        % 顺时针旋转90度
        n_out = [0;-1];
        

        for k = 1:length(gw1d)
            xi = gp1d(k);
            N = [(1-xi)/2, (1+xi)/2];   % 形函数
            xy_mid = N * [p1'; p2'];
            sigma = stress_func(xy_mid(1), xy_mid(2));   % 拉为正，压为负
            % 面力矢量 = sigma * n_out  (拉时指向域外，压时指向域内)
            t_face = sigma * n_out;
            % 等效节点力累加
            fe = N' * (L/2) * gw1d(k);
            F(2*n1-1) = F(2*n1-1) + fe(1) * t_face(1);
            F(2*n1)   = F(2*n1)   + fe(1) * t_face(2);
            F(2*n2-1) = F(2*n2-1) + fe(2) * t_face(1);
            F(2*n2)   = F(2*n2)   + fe(2) * t_face(2);
        end
    end
end

function sign_rot = determine_rotation_sign(nodes, edge, ref_normal_out)
    p1 = nodes(edge(1),:);
    p2 = nodes(edge(2),:);
    vec = p2 - p1;
    t = vec / norm(vec);
    % 候选外法向（切向量逆时针转90°）
    n_candidate = [-t(2), t(1)];
    % 使候选外法向与参考外法向点积为正，否则反转
    if dot(n_candidate, ref_normal_out) > 0
        sign_rot = +1;
    else
        sign_rot = -1;
    end
end