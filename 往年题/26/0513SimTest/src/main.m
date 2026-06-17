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

%% 2. 材料定义（按域号）
% 域号 1：右侧，域号 2：左侧（根据之前验证，dom 来自几何面索引）
% 题目（1）两侧材料相同，可先运行此情况；切换第二问时修改参数即可
E1 = 200e9; nu1 = 0.3; % 第二问时取消注释
% E1 = 205e9;  nu1 = 0.3;    % 右侧材料（原题 E1）
% E2 = 205e9;  nu2 = 0.3;    % 左侧材料（原题 E2） 第一问时相同


% materials = struct('E', {E1, E2}, 'nu', {nu1, nu2});  % 索引1->域1, 2->域2
materials = struct('E', {E1}, 'nu', {nu1});  % 索引1->域1, 2->域2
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

% 上边界
up_filter = @(x,y) abs(y-y_max) < tol;

%% 6. 获取有序边界边列（用于分布压力积分）
% 左右边界的连续边列
[left_edges, left_nodes_seq] = edges_from_filter(nodes, elems, bedges, left_filter);
[right_edges, right_nodes_seq] = edges_from_filter(nodes, elems, bedges, right_filter);

%% 7. 施加分布压力载荷
% 压力函数：按题目要求"线性变化"，这里假设 p(y) = p0 * (1 - y/H)，从上向下线性增大？
% 需根据题目示意图确定。此处示例：最大压力 p0，线性从0到 p0（顶部小，底部大）
% 用户可按需修改 pressure_func
p0 = 10;   % 最大压力幅值
H = y_max - y_min;
% stress_func = @(x,y) -p0 * (1 - (y - y_min)/H);   % 压应力为负
stress_func = @(x,y)  p0;

% 左边界：参考点 (x_min, y_mid)，参考外法向 [-1,0] (指向左，即域外)
% ref_pt_left = [x_min, (y_min+y_max)/2];
% ref_normal_out_left = [-1, 0];
% F = apply_distributed_pressure(F, nodes, left_edges, stress_func, ...
%                                 ref_pt_left, ref_normal_out_left);

% 右边界：参考点 (x_max, y_mid)，参考外法向 [1,0]
ref_pt_right = [x_max, (y_min+y_max)/2];
ref_normal_out_right = [1, 0];
F = apply_distributed_pressure(F, nodes, right_edges, stress_func, ...
                                ref_pt_right, ref_normal_out_right);
%% 8. 施加集中力（下边界中点，向下）
% 中点坐标
% x_mid = 0;   % y轴为分界
% y_mid = y_min;
% force_magnitude = -300;   % 向下为负（题目图示为向下集中力）
% F = apply_point_load(F, nodes, [x_mid, y_mid], [0, force_magnitude]);

%% 9. 固定约束：左上角 C 和右上角 D
% C 点：左边界与下边界交点
% C_filter = @(x,y) abs(x - x_min) < tol & abs(y - y_max) < tol;
% C_node = nodes_from_filter(nodes, C_filter);
% if isempty(C_node)
%     error('未找到左下角点 C');
% end
% % D 点：右边界与下边界交点
% D_filter = @(x,y) abs(x - x_max) < tol & abs(y - y_max) < tol;
% D_node = nodes_from_filter(nodes, D_filter);
% if isempty(D_node)
%     error('未找到右下角点 D');
% end
% fixed_nodes = [C_node(1); D_node(1)];   % 取第一个匹配节点
% 
% % 固定所有自由度 (u=0, v=0)
% fixed_values = zeros(length(fixed_nodes), 2);   % 每行 [ux, uy]
% [K_bc, F_bc] = apply_fixed_bc(K, F, fixed_nodes, fixed_values);
% 

fixed_nodes = nodes_from_filter(nodes, left_filter);

if isempty(fixed_nodes)
    error('未找到右边界');
end

% 固定所有自由度 (u=0, v=0)
fixed_values = zeros(length(fixed_nodes), 2);   % 每行 [ux, uy]
[K_bc, F_bc] = apply_fixed_bc(K, F, fixed_nodes, fixed_values);



%% 10. 求解位移
U = K_bc \ F_bc;
% 将位移整理为每行一个节点： [ux, uy]
Uxy = reshape(U, 2, [])';   % N×2 矩阵

%% 11. 后处理：输出指定点结果
% 计算所有单元应力
sigma_elems = compute_element_stresses(nodes, elems, dom, materials, Uxy);

% 定义 A、B 坐标（根据题目示意图设定，这里仅为示例，实际需根据模型调整）
% 假设 A 位于分界线上，B 位于右侧内部
% 请根据实际坐标替换

% A_pos = [0.0, 0.5 * (y_max - y_min) + y_min];   % 例如 x=0, y 中部
% B_pos = [0.4 * (x_max - x_min) + x_min, 0.5 * (y_max - y_min) + y_min];

A_pos = [30.0,1.5];   
B_pos = [0,1];

% 寻找包含 A、B 的单元
elemA = find_element_for_point(nodes, elems, A_pos);
elemB = find_element_for_point(nodes, elems, B_pos);

% left_filter  = @(x,y) abs(x - x_min) < tol;
mid_filter = @(x,y) abs(x- 10) <20e-2;

left_nodes = nodes_from_filter(nodes, left_filter);
mid_nodes = nodes_from_filter(nodes, mid_filter);

% lsize = size(left_nodes);   
left_x = nodes(left_nodes,1);
left_y = nodes(left_nodes,2);

% for i= 1:lsize(1)
%     [left_x(i),left_y(i) ]= nodes(node);
% end

mid_x = nodes(mid_nodes,1);
mid_y = nodes(mid_nodes,2);


for i = 1:size(left_x,1)
    elem_left(i) = find_element_for_point( nodes, elems, [left_x(i),left_y(i)]);
end

for i = 1:size(mid_x,1)
    elem_mid(i) = find_element_for_point(nodes,elems,[mid_x(i),mid_y(i)]);
end

% elem_left = find_element_for_point( nodes, elems, [left_x,left_y]);
%elem_mid = find_element_for_point(nodes, elems, [mid_x,mid_y]);

stress_left = sigma_elems(elem_left, 1);
stress_mid = sigma_elems(elem_mid, 1);


% 输出 A 点结果
if ~isnan(elemA)
    % 位移取最近节点（简单处理）
    [~, nidA] = min((nodes(:,1)-A_pos(1)).^2 + (nodes(:,2)-A_pos(2)).^2);
    uA = Uxy(nidA, :);
    stressA = sigma_elems(elemA, :);
    fprintf('A 处位移: u = %.6e, v = %.6e\n', uA(1), uA(2));
    fprintf('A 处单元应力: sx = %.6e, sy = %.6e, sxy = %.6e\n', stressA(1), stressA(2), stressA(3));
    mises = sqrt(3*(stressA(1)*stressA(1)+ stressA(2)*stressA(2)+ stressA(3)*stressA(3)));
    fprintf('A 处单元mises应力: sigma = %.6e\n', mises);

else
    warning('未找到包含 A 点的单元');
end

% 输出 B 点结果
if ~isnan(elemB)
    [~, nidB] = min((nodes(:,1)-B_pos(1)).^2 + (nodes(:,2)-B_pos(2)).^2);
    uB = Uxy(nidB, :);
    stressB = sigma_elems(elemB, :);
    fprintf('B 处位移: u = %.6e, v = %.6e\n', uB(1), uB(2));
    fprintf('B 处单元应力: sx = %.6e, sy = %.6e, sxy = %.6e\n', stressB(1), stressB(2), stressB(3));
else
    warning('未找到包含 B 点的单元');
end

% 水平位移绝对值最大节点
[abs_ux_max, idx_max] = max(abs(Uxy(:,1)));
ux_max = Uxy(idx_max, 1);
node_max_pos = nodes(idx_max, :);
fprintf('水平位移绝对值最大值: %e, 所在节点坐标: (%.4f, %.4f)\n', abs_ux_max, node_max_pos(1), node_max_pos(2));

%% ---- 可视化 ----
% 位移幅值云图
figure('Name','位移幅值');
patch('Faces', elems, 'Vertices', nodes, ...
      'FaceVertexCData', sqrt(Uxy(:,1).^2 + Uxy(:,2).^2), ...
      'FaceColor', 'interp', 'EdgeColor', 'none');
colorbar; axis equal; colormap jet; title('位移幅值 (m)');
xlabel('x'); ylabel('y');

% 应力云图 (单元中心值)
figure('Name','应力云图');
subplot(1,3,1);
patch('Faces', elems, 'Vertices', nodes, ...
      'FaceVertexCData', sigma_elems(:,1), 'FaceColor', 'flat', 'EdgeColor', 'none');
colorbar; axis equal; colormap jet; title('\sigma_{xx} (Pa)');
xlabel('x'); ylabel('y');

subplot(1,3,2);
patch('Faces', elems, 'Vertices', nodes, ...
      'FaceVertexCData', sigma_elems(:,2), 'FaceColor', 'flat', 'EdgeColor', 'none');
colorbar; axis equal; colormap jet; title('\sigma_{yy} (Pa)');
xlabel('x'); ylabel('y');

subplot(1,3,3);
patch('Faces', elems, 'Vertices', nodes, ...
      'FaceVertexCData', sigma_elems(:,3), 'FaceColor', 'flat', 'EdgeColor', 'none');
colorbar; axis equal; colormap jet; title('\tau_{xy} (Pa)');
xlabel('x'); ylabel('y');



x = linspace(-1.5,1.5,3000);
y = 600/2.25*x;
plot(x,y,'b-', 'LineWidth',2.5); hold on;
plot(mid_y-1.5,stress_mid,'ko', 'MarkerSize',10, 'MarkerFaceColor','b'); 

x2 = linspace(-1.5,1.5,3000);
y2= 900/2.25*x;
plot(x2,y2,'g-', 'LineWidth',2.5); hold on;
plot(left_y-1.5,stress_left,'ko', 'MarkerSize',10, 'MarkerFaceColor','g'); 

% figure('Color','w');







%% 12. 结束
fprintf("end\n");

%% 13. 辅助函数定义（若未单独成文件，可暂时放在此处）
% 寻找最近节点的简单实现
function nid = find_closest_node(nodes, x0, y0)
    dist2 = (nodes(:,1)-x0).^2 + (nodes(:,2)-y0).^2;
    [~, nid] = min(dist2);
end

