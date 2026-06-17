function K = assemble_stiffness(nodes, elems, dom, materials)
% 组装平面应变三角形单元的总体刚度矩阵（线性三角形）
% 输入：
%   nodes     : N×2
%   elems     : M×3
%   dom       : M×1 单元域号
%   materials : 结构体数组，按域号索引，字段 E, nu
% 输出：
%   K         : 2N×2N 稀疏矩阵

    N = size(nodes, 1);
    M = size(elems, 1);
    K = sparse(2*N, 2*N);

    % 获取高斯积分点（2D，2点即可精确积分线性单元）
    [gp, gw] = gauss_quad(2, '2D');   % 2×2点，对三角形实际用1点就够，这里简化
    % 但我们需将四边形高斯点映射到三角形（等参坐标）。为简化，直接使用三角形面积坐标的一阶积分（1点）。
    % 一阶三角形精确，就1点：重心，权重=1/2
    gp_tri = [1/3, 1/3];
    gw_tri = 1/2;

    for e = 1:M
        idx = elems(e,:); % idx: 1x3 代表该元素的三个顶点的下标
        xy = nodes(idx,:); % xy: 3x2 三个节点的xy坐标

        % 材料属性
        mat = materials(dom(e));
        D = material_matrix(mat.E, mat.nu, 'plane_strain');

        % 三角形面积
        A = 0.5 * det([xy'; 1,1,1]);   % 注意符号，取绝对值
        A = abs(A);

        % 梯度矩阵 B (应变-位移矩阵、几何矩阵)
        % 对于线性三角形，B 为常量：B = 1/(2A) * [b1 0 b2 0 b3 0; 0 c1 0 c2 0 c3; c1 b1 c2 b2 c3 b3]
        x = xy(:,1); y = xy(:,2);
        b = [y(2)-y(3); y(3)-y(1); y(1)-y(2)];
        c = [x(3)-x(2); x(1)-x(3); x(2)-x(1)];

        B = zeros(3,6);
        for i = 1:3
            B(1, 2*i-1) = b(i);
            B(2, 2*i)   = c(i);
            B(3, 2*i-1) = c(i);
            B(3, 2*i)   = b(i);
        end
        B = B / (2*A);

        % 单元刚度矩阵 (6×6)
        Ke = B' * D * B * A;   % 常量B，积分即乘以面积

        % 组装到全局
        dof = zeros(1,6);
        for i = 1:3
            dof(2*i-1) = 2*idx(i)-1;
            dof(2*i)   = 2*idx(i);
        end
        K(dof, dof) = K(dof, dof) + Ke;
    end
end