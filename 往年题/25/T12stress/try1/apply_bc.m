function K_bc = apply_bc(K, F_vec, bc_nodes, u_fixed, v_fixed)
    K_bc = K;
    F_bc = F_vec;
    % 假设 bc_nodes 是两行的数组，每行一个节点号
    for i = 1:length(bc_nodes)
        nid = bc_nodes(i);
        dof_x = 2*nid-1;
        dof_y = 2*nid;
        
        % 乘大数法
        big = 1e15;
        K_bc(dof_x, dof_x) = K_bc(dof_x, dof_x) * big;
        F_bc(dof_x) = u_fixed(i) * K_bc(dof_x, dof_x);  % 通常为0
        
        K_bc(dof_y, dof_y) = K_bc(dof_y, dof_y) * big;
        F_bc(dof_y) = v_fixed(i) * K_bc(dof_y, dof_y);
    end
    % 返回包含载荷修正后的向量，或直接在函数外求解
    % 这里采用乘大数法后，方程变为 K_bc * U = F_bc
end