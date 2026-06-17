% 清除并关闭
clear; clc;

%% 1. 从 COMSOL 导入数据
% 文件格式：第一列为弧长 (m)，第二列为温度 (K)
% 注意：请根据您的实际文件名修改
file_name = "temperature.txt";
data = readtable(file_name, 'NumHeaderLines', 1);  % 跳过第一行表头
arc = data{:, 1};      % 弧长 (m)
T_comsol = data{:, 2}; % 温度 (K)

%% 2. 将弧长转换为半径 (轴对称模型)
a = 5;   % 内半径 (m)
b = 10;  % 外半径 (m)
r_comsol = a + arc;    % 半径 (m)

%% 3. 解析解计算
T_a = 360;  % 内壁温度 (K)
T_b = 320;  % 外壁温度 (K)

% 计算在 COMSOL 径向点上的解析解
T_exact = T_a + (T_b - T_a) * (log(r_comsol / a) / log(b / a));

% 可选：生成光滑曲线用于绘图
r_fine = linspace(a, b, 200);
T_fine = T_a + (T_b - T_a) * (log(r_fine / a) / log(b / a));

%% 4. 计算误差
abs_error = abs(T_comsol - T_exact);
rel_error_percent = abs_error ./ T_exact * 100;

fprintf('最大绝对误差: %.6f K\n', max(abs_error));
fprintf('最大相对误差: %.6f %%\n', max(rel_error_percent));

%% 5. 绘图对比
figure('Position', [100 100 800 600]);

subplot(2,1,1);
plot(r_comsol, T_comsol, 'bo-', 'LineWidth', 1.5, 'MarkerSize', 4, ...
     'DisplayName', 'COMSOL 数值解');
hold on;
plot(r_fine, T_fine, 'r-', 'LineWidth', 2, ...
     'DisplayName', '解析解 (对数分布)');
xlabel('半径 r (m)');
ylabel('温度 T (K)');
title('厚壁圆筒温度分布：COMSOL vs 解析解');
legend('Location', 'best');
grid on;
xlim([a b]);

subplot(2,1,2);
plot(r_comsol, abs_error, 'k-s', 'LineWidth', 1.5, 'MarkerSize', 4);
xlabel('半径 r (m)');
ylabel('绝对误差 (K)');
title('绝对误差');
grid on;
xlim([a b]);

% 可选：输出每个点的相对误差详细表格
fprintf('\n各点相对误差明细:\n');
for i = 1:length(r_comsol)
    fprintf('r = %.4f m, T_numeric = %.4f K, T_exact = %.4f K, 相对误差 = %.4f %%\n', ...
            r_comsol(i), T_comsol(i), T_exact(i), rel_error_percent(i));
end