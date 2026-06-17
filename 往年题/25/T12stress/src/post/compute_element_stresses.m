function sigma_elem = compute_element_stresses(nodes, elems, dom, materials, Uxy)
% 计算每个三角形单元的应力（在单元中心）
%
% 输入：
%   nodes     : N×2
%   elems     : M×3
%   dom       : M×1  单元域号
%   materials : 结构体数组，按域号索引材料属性 (E, nu)
%   Uxy       : N×2  节点位移 [ux, uy]
%
% 输出：
%   sigma_elem : M×3 矩阵，每行为 [sigma_xx, sigma_yy, tau_xy]

    M = size(elems, 1);
    sigma_elem = zeros(M, 3);

    for e = 1:M
        idx = elems(e, :);
        xy = nodes(idx, :);
        ue = Uxy(idx, :)';   % 2×3
        ue_vec = ue(:);      % 6×1

        % 材料
        mat = materials(dom(e));
        D = material_matrix(mat.E, mat.nu, 'plane_strain');

        % 面积和 B 矩阵（与刚度组装中相同）
        x = xy(:,1); y = xy(:,2);
        A = 0.5 * abs(det([xy'; 1,1,1]));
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

        % 应力 = D * B * u_e
        sigma = D * B * ue_vec;
        sigma_elem(e, :) = sigma';   % [sxx, syy, sxy]
    end
end