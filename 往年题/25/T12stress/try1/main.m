clear; clc;
% 参数（根据实际图修改）
a = 1.0;          % 半宽
b = 1.0;          % 高
E1 = 205e9; nu1 = 0.3;
E2 = 100e9; nu2 = 0.25;   % 第二问时替换
p0 = 1e6;         % 载荷幅值
F  = -1000;       % 集中力（向下）

% 网格参数
nx = 20; ny = 20; % 可调细

% 生成网格
[nodes, elements, matID] = mesh_generation(a, b, nx, ny);

% 组装刚度矩阵
K = assembly(nodes, elements, matID, E1, nu1, E2, nu2);

% 组装载荷向量
F_vec = apply_boundary_loads(nodes, elements, p0, F, a, b);

% 处理位移边界条件（固定C、D点）
bc_nodes = [find_closest_node(nodes, -a, 0);
            find_closest_node(nodes,  a, 0)];
K_bc = apply_bc(K, F_vec, bc_nodes, [0;0], [0;0]);

% 求解
U = solver(K_bc);

% 后处理：求A、B位移、应力，最大水平位移等
postprocess(nodes, elements, matID, U, E1, nu1, E2, nu2);