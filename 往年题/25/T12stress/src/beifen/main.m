% ============================================================
% main.m  ——  平面应变有限元分析主程序
% 功能：读取 COMSOL 网格、定义材料、组装刚度、施加边界条件、
%        求解、输出结果
% from: Xiuyuan Zheng 
% github: https://zhengxiuyuanustc-cmd.github.io
% ============================================================

%% 0. 初始化
% 清除命令行窗口和残留变量
clear; clc;

% 获取 main.m 所在目录
main_dir = fileparts(mfilename('fullpath'));

% 将所有子文件夹（如 mesh_io/, boundary/, loads/ 等）加入路径
addpath(genpath(main_dir));

%% 1. 读取网格
filename = './mesh_mphtxt/mesh_comsol.mphtxt';
mesh = read_comsol_mphtxt(filename);
nodes = mesh.nodes;
elems = mesh.elems;
dom = mesh.dom;

% 可选：检查网格
% fprintf('网格信息：节点数 = %d，单元数 = %d\n', size(nodes,1), size(elems,1));

%% 2. 材料定义（按域号）
% 域号 1：右侧，域号 2：左侧（根据之前验证，dom 来自几何面索引）
% 题目（1）两侧材料相同，可先运行此情况；切换第二问时修改参数即可
E1 = 205e9;  nu1 = 0.3;    % 右侧材料（原题 E1）
E2 = 205e9;  nu2 = 0.3;    % 左侧材料（原题 E2） 第一问时相同
% E2 = 100e9; nu2 = 0.25; % 第二问时取消注释

materials = struct('E', {E1, E2}, 'nu', {nu1, nu2});  % 索引1->域1, 2->域2

%% 3. 组装总体刚度矩阵 K（平面应变）
K = assemble_stiffness(nodes, elems, dom, materials);
n_dof = size(nodes,1) * 2;
F = zeros(n_dof, 1);   % 初始载荷向量

%% 4. 提取自由边界边
bedges = find_boundary_edges(elems);   % 返回 B×2 矩阵，每行是[节点i,节点j] (i<j)

%% 5. 定义边界筛选函数（基于坐标的区域函数）
% 获取模型边界范围（用于自动设定容差，也可手动指定）
x_min = min(nodes(:,1));  x_max = max(nodes(:,1));
y_min = min(nodes(:,2));  y_max = max(nodes(:,2));
tol   = 1e-6 * max(x_max - x_min, y_max - y_min);   % 相对容差

% 左边界：x ≈ x_min
left_filter  = @(x,y) abs(x - x_min) < tol;

% 右边界：x ≈ x_max
right_filter = @(x,y) abs(x - x_max) < tol;

% 下边界（暂时仅用于辅助找中点，也可以用来施加其他载荷）
bottom_filter = @(x,y) abs(y - y_min) < tol;

%% 6. 获取有序边界边列（用于分布压力积分）
% 左右边界的连续边列
[left_edges, left_nodes_seq] = edges_from_filter(nodes, elems, bedges, left_filter);
[right_edges, right_nodes_seq] = edges_from_filter(nodes, elems, bedges, right_filter);

%% 7. 施加分布压力载荷
% 压力函数：按题目要求"线性变化"，这里假设 p(y) = p0 * (1 - y/H)，从上向下线性增大？
% 需根据题目示意图确定。此处示例：最大压力 p0，线性从0到 p0（顶部小，底部大）
% 用户可按需修改 pressure_func
p0 = 1e6;          % 最大压力幅值，单位 Pa（需根据题目设定）
H   = y_max - y_min;   % 模型高度
pressure_func = @(x,y) p0 * (y - y_min) / H;   % 从下到上线性增大？ 示例：底部0，顶部p0
% 如需要相反，用 @(x,y) p0 * (1 - (y-y_min)/H);

% 左边界：外法线指向 +x，压力方向应指向域内（即 +x）
% 'auto' 模式会根据单元位置自动确定法向指向域内
F = apply_distributed_pressure(F, nodes, left_edges, pressure_func, 'auto');

% 右边界：外法线指向 -x，压力依旧指向域内（-x方向）
F = apply_distributed_pressure(F, nodes, right_edges, pressure_func, 'auto');

%% 8. 施加集中力（下边界中点，向下）
% 中点坐标
x_mid = 0;   % y轴为分界
y_mid = y_min;
force_magnitude = -1000;   % 向下为负（题目图示为向下集中力）
F = apply_point_load(F, nodes, [x_mid, y_mid], [0, force_magnitude]);

%% 9. 固定约束：左下角 C 和右下角 D
% C 点：左边界与下边界交点
C_filter = @(x,y) abs(x - x_min) < tol & abs(y - y_min) < tol;
C_node = nodes_from_filter(nodes, C_filter);
if isempty(C_node)
    error('未找到左下角点 C');
end
% D 点：右边界与下边界交点
D_filter = @(x,y) abs(x - x_max) < tol & abs(y - y_min) < tol;
D_node = nodes_from_filter(nodes, D_filter);
if isempty(D_node)
    error('未找到右下角点 D');
end
fixed_nodes = [C_node(1); D_node(1)];   % 取第一个匹配节点

% 固定所有自由度 (u=0, v=0)
fixed_values = zeros(length(fixed_nodes), 2);   % 每行 [ux, uy]
[K_bc, F_bc] = apply_fixed_bc(K, F, fixed_nodes, fixed_values);

%% 10. 求解位移
U = K_bc \ F_bc;
% 将位移整理为每行一个节点： [ux, uy]
Uxy = reshape(U, 2, [])';   % N×2 矩阵

%% 11. 后处理：输出指定点结果
% 假设点 A、B 的坐标根据图示已知（需用户根据实际图指定）
% 此处用示例坐标，实际使用时请更换为真实坐标
% A点位置：大概在材料界面附近？题目图中标注，需手动设定
A_pos = [0.0, 0.5*H];   % 仅为占位
B_pos = [0.5*(x_max), 0.5*H]; % 占位

% 寻找最近节点（以便输出）
A_node = find_closest_node(nodes, A_pos(1), A_pos(2));
B_node = find_closest_node(nodes, B_pos(1), B_pos(2));

% 输出位移
uA = Uxy(A_node, :);
uB = Uxy(B_node, :);
fprintf('A 处位移: u = %.6e, v = %.6e\n', uA(1), uA(2));
fprintf('B 处位移: u = %.6e, v = %.6e\n', uB(1), uB(2));

% 输出单元应力（需要计算单元应力函数，此处调用暂未编写，可先注释或写占位）
% [sigma_xx_A, sigma_yy_A] = compute_element_stress(nodes, elems, dom, materials, Uxy, A_pos);
% [sigma_xx_B, sigma_yy_B] = compute_element_stress(nodes, elems, dom, materials, Uxy, B_pos);
% fprintf('A 处单元应力: sx = %.6e, sy = %.6e\n', sigma_xx_A, sigma_yy_A);
% fprintf('B 处单元应力: sx = %.6e, sy = %.6e\n', sigma_xx_B, sigma_yy_B);

% 查找水平位移绝对值最大的节点
[~, idx_max_ux] = max(abs(Uxy(:,1)));
max_ux = Uxy(idx_max_ux, 1);
node_max_ux = nodes(idx_max_ux, :);
fprintf('水平位移绝对值最大值: %e, 所在节点坐标: (%.4f, %.4f)\n', max_ux, node_max_ux(1), node_max_ux(2));

%% 12. 结束
fprintf("end\n");

%% 13. 辅助函数定义（若未单独成文件，可暂时放在此处）
% 寻找最近节点的简单实现
function nid = find_closest_node(nodes, x0, y0)
    dist2 = (nodes(:,1)-x0).^2 + (nodes(:,2)-y0).^2;
    [~, nid] = min(dist2);
end

