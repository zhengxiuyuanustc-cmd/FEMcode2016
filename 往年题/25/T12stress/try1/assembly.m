function K = assembly(nodes, elements, matID, E1, nu1, E2, nu2)
    nn = size(nodes,1);
    K = sparse(2*nn, 2*nn);
    
    % 高斯点
    [gp, gw] = gauss_quad(2);
    
    for e = 1:size(elements,1)
        idx = elements(e,:);
        xe = nodes(idx,1);
        ye = nodes(idx,2);
        
        % 材料赋予
        if matID(e) == 1
            D = material_matrix(E1, nu1);
        else
            D = material_matrix(E2, nu2);
        end
        
        Ke = zeros(8,8);   % 4节点 × 2自由度
        for ig = 1:length(gw)
            xi = gp(ig,1); eta = gp(ig,2);
            % 形函数导数及雅可比
            [N, dN_dxi] = shape_func(xi, eta);
            J = dN_dxi * [xe, ye];   % 2x2
            dN_dx = J \ dN_dxi;
            % B矩阵 (3x8)
            B = zeros(3,8);
            for i = 1:4
                B(1, 2*i-1) = dN_dx(1,i);
                B(2, 2*i)   = dN_dx(2,i);
                B(3, 2*i-1) = dN_dx(2,i);
                B(3, 2*i)   = dN_dx(1,i);
            end
            Ke = Ke + B' * D * B * det(J) * gw(ig);
        end
        
        % 自由度映射
        dof = zeros(1,8);
        for i=1:4
            dof(2*i-1) = 2*idx(i)-1;
            dof(2*i)   = 2*idx(i);
        end
        K(dof, dof) = K(dof, dof) + Ke;
    end
end