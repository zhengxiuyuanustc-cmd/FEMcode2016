% ============================================================
% main.m  --  Plane strain finite element analysis main program
% Function: Read COMSOL mesh, define materials, assemble stiffness,
%           apply boundary conditions, solve, output results
% from: Xiuyuan Zheng
% github: https://zhengxiuyuanustc-cmd.github.io
% ============================================================

%% 0. Initialization
% Clear command window and variables
clear; clc;

% Get main.m directory
main_dir = fileparts(mfilename('fullpath'));

% Output directory
outdir = 'results';
if ~exist(outdir, 'dir'), mkdir(outdir); end

% Add all subfolders (mesh_io/, boundary/, loads/, etc.) to path
addpath(genpath(main_dir));

% Plane stress / plane strain assumption
analysis_type = 'plane_strain';   % Plane strain
% analysis_type = 'plane_stress';   % Plane stress

%% 1. Read mesh
filename = './mesh_mphtxt/mesh.mphtxt';
mesh = read_comsol_mphtxt(filename);
nodes = mesh.nodes;
elems = mesh.elems;
dom = mesh.dom;

%% 2. Material definition by domain
% Domain 1: right side, Domain 2: left side (dom comes from geometric face index)
% Case (1): same material on both sides (current); switch for case (2) if needed
% E1 = 100e9; nu1 = 0.25; % Uncomment for case 2
E1 = 200e9;  nu1 = 0.3;    % Right material (E1)
E2 = 205e9;  nu2 = 0.3;    % Left material (E2) - same as case 1
thickness = 1.0;   % Use 1.0 for plane strain; actual thickness for plane stress

materials = struct('E', {E1, E2}, 'nu', {nu1, nu2});  % Index 1 -> domain 1, 2 -> domain 2

%% 3. Assemble global stiffness matrix K (plane strain)
K = assemble_stiffness(nodes, elems, dom, materials, analysis_type, thickness);
n_dof = size(nodes,1) * 2;
F = zeros(n_dof, 1);   % Initial load vector
fprintf('--- K (before BC) ---\n');
fprintf('  size: %d x %d\n', size(K));
fprintf('  nonzeros: %d\n', nnz(K));
diagK = diag(K);
fprintf('  min diag: %.4e\n', full(min(diagK)));
fprintf('  max diag: %.4e\n', full(max(diagK)));
fprintf('  symmetry check: %d\n', issymmetric(K));
% Check symmetry of K
K_sym_error = norm(K - K', 'fro') / norm(K, 'fro');
fprintf('K symmetry error (relative Frobenius norm): %.4e\n', K_sym_error);
if K_sym_error > 1e-10
    warning('K is not symmetric! Assembly error.');
end
%% 4. Extract free boundary edges
bedges = find_boundary_edges(elems);   % Returns Bx2 matrix, each row [node_i, node_j] (i<j)

%% 5. Define boundary filter functions (based on coordinate regions)
% Get model extents (for automatic tolerance or manual specification)
x_min = min(nodes(:,1));  x_max = max(nodes(:,1));
y_min = min(nodes(:,2));  y_max = max(nodes(:,2));
tol   = 1e-6 * max(x_max - x_min, y_max - y_min);   % Relative tolerance

% Left boundary: x â‰?x_min
left_filter  = @(x,y) abs(x - x_min) < tol;

% Right boundary: x â‰?x_max
right_filter = @(x,y) abs(x - x_max) < tol;

% Bottom boundary (mainly used to locate midpoint, can also apply other loads)
bottom_filter = @(x,y) abs(y - y_min) < tol;

up_filter = @(x,y) abs(y-y_max) < tol;

%% 6. Get ordered boundary edge sequences (for distributed pressure integration)
% Left and right boundary edge chains
[left_edges, left_nodes_seq] = edges_from_filter(nodes, elems, bedges, left_filter);
[right_edges, right_nodes_seq] = edges_from_filter(nodes, elems, bedges, right_filter);
[up_edges, up_nodes_seq] = edges_from_filter(nodes, elems, bedges, up_filter);

%% 7. Apply distributed pressure
% Pressure function: linear variation as required by the problem; assumed p(y) = p0 * (1 - y/H)
% Adjust according to the problem diagram. Example: maximum pressure p0, linear from 0 to p0 (top small, bottom large)
% User can modify pressure_func as needed
p0 = 5000;   % Maximum pressure amplitude
H = y_max - y_min;
stress_func = @(x,y) p0 * (x/3.2);   % Compressive stress is negative

% Left boundary: reference point (x_min, y_mid), outward normal [-1,0] (pointing left, i.e. outside domain)
ref_pt_left = [x_min, (y_min+y_max)/2];
ref_normal_out_left = [-1, 0];

% Right boundary: reference point (x_max, y_mid), outward normal [1,0]
ref_pt_right = [x_max, (y_min+y_max)/2];
ref_normal_out_right = [1, 0];

ref_pt_up = [1.6,y_max];
ref_normal_out_up = [0,1];

% Pass thickness when applying load
F = apply_distributed_pressure(F, nodes, up_edges, stress_func, ref_pt_up, ref_normal_out_up, thickness);

%% 8. Apply concentrated force (mid-bottom, downward)
% Midpoint coordinates
% x_mid = 0;   % y-axis is the interface
% y_mid = y_min;
% force_magnitude = -300;   % Downward is negative (as shown in the problem diagram)
% F = apply_point_load(F, nodes, [x_mid, y_mid], [0, force_magnitude]);

%% 9. Fixed constraint: top-left C and top-right D
% Point C: intersection of left and top boundaries
% C_filter = @(x,y) abs(x - x_min) < tol & abs(y - y_max) < tol;
% C_node = nodes_from_filter(nodes, C_filter);
% if isempty(C_node)
%     error('Point C not found');
% end
% % Point D: intersection of right and top boundaries
% D_filter = @(x,y) abs(x - x_max) < tol & abs(y - y_max) < tol;
% D_node = nodes_from_filter(nodes, D_filter);
% if isempty(D_node)
%     error('Point D not found');
% end
% fixed_nodes = [C_node(1); D_node(1)];   % Take first matching node
fixed_dofs = [];
fixed_vals = [];

fixed_nodes = nodes_from_filter(nodes,bottom_filter);
fixed_vals = zeros(length(fixed_nodes), 2);   % ux=0, uy=0

if isempty(fixed_nodes)
    error('cannot find bottom');
end
for i = 1:length(fixed_nodes)
    nid = fixed_nodes(i);
    fixed_dofs = [fixed_dofs; 2*nid - 1; 2*nid];
    fixed_vals = [fixed_vals; 0,0];
end


% Example: mixed bc
left_nodes = nodes_from_filter(nodes, left_filter);
if ~isempty(left_nodes)
    fixed_dofs = [fixed_dofs; 2*left_nodes - 1];
    fixed_vals = [fixed_vals; zeros(length(left_nodes), 2)];
else
    error('left point is not found');
end
[fixed_dofs, ia] = unique(fixed_dofs);  % integrate two types of boundary
fixed_vals = fixed_vals(ia);

% Use reduced method to solve directly
U = apply_bc_reduced_general(K, F, fixed_dofs, fixed_vals);

% % Fix all DOFs (u=0, v=0)
% fixed_values = zeros(length(fixed_nodes), 2);   % Each row [ux, uy]
% % [K_bc, F_bc] = apply_fixed_bc(K, F, fixed_nodes, fixed_values);
% % [K_bc, F_bc] = apply_fixed_bc_elim(K, F, fixed_nodes, fixed_values);
% [K_bc, F_bc] = apply_fixed_bc_elim_stable(K, F, fixed_nodes, fixed_values);
% 
% fprintf('--- K_bc (after BC) ---\n');
% fprintf('  size: %d x %d\n', size(K_bc));
% fprintf('  nonzeros: %d\n', nnz(K_bc));
% diagKbc = diag(K_bc);
% fprintf('  min diag: %.4e\n', full(min(abs(diagKbc))));
% fprintf('  max diag: %.4e\n', full(max(abs(diagKbc))));
% fixed_dofs_found = find(full(diag(K_bc)) == 1);
% fprintf('  constrained DOFs (diag=1): %d\n', length(fixed_dofs_found));

% try
%     rankKbc = rank(full(K_bc));
%     fprintf('  rank: %d (should be %d)\n', rankKbc, size(K_bc,1));
% catch
%     fprintf('  rank: could not compute\n');
% end
% fprintf('  first 10 constrained DOFs: ');
% fprintf('%d ', fixed_dofs_found(1:min(10,end))); fprintf('\n');
% fprintf('  F_bc min/max: %.4e / %.4e\n', min(F_bc), max(F_bc));
% if exist('condest', 'builtin')
%     c = condest(K_bc);
%     fprintf('  condest: %.2e\n', c);
% end
%% ---- Load visualization (generic) ----
% Initialize load struct array (include all possible fields, unused ones set to [])
loads = struct('type', {}, ...
               'edge_seq', {}, ...
               'stress_func', {}, ...
               'ref_point', {}, ...
               'ref_normal_out', {}, ...
               'traction_func', {}, ...
               'pos', {}, ...
               'force_vec', {});

% Add left boundary normal pressure
loads(1) = struct('type', 'pressure', ...
                  'edge_seq', up_edges, ...
                  'stress_func', stress_func, ...
                  'ref_point', ref_pt_up, ...
                  'ref_normal_out', ref_normal_out_up, ...
                  'traction_func', [], ...
                  'pos', [], ...
                  'force_vec', []);
              
% % Add right boundary normal pressure
% loads(2) = struct('type', 'pressure', ...
%                   'edge_seq', right_edges, ...
%                   'stress_func', stress_func, ...
%                   'ref_point', ref_pt_right, ...
%                   'ref_normal_out', ref_normal_out_right, ...
%                   'traction_func', [], ...
%                   'pos', [], ...
%                   'force_vec', []);
% % Add concentrated force
% loads(3) = struct('type', 'point', ...
%                   'edge_seq', [], ...
%                   'stress_func', [], ...
%                   'ref_point', [], ...
%                   'ref_normal_out', [], ...
%                   'traction_func', [], ...
%                   'pos', [x_mid, y_mid], ...
%                   'force_vec', [0, force_magnitude]);

% Call generic visualization
visualize_loads(nodes, elems, loads, ...
                'boundary_edges', bedges, ...
                'fixed_nodes', fixed_nodes);

%% 10. Solve for displacements
% try
%     U = K_bc \ F_bc;
% catch
%     warning('Direct solver failed, trying PCG...');
%     L = ichol(K_bc, struct('type','ict','droptol',1e-4));
%     [U, flag] = pcg(K_bc, F_bc, 1e-8, 1000, L, L');
%     if flag ~= 0
%         error('PCG solver failed, matrix may be non-positive definite');
%     end
% end


% U = K_bc \ F_bc;
% Reshape displacements to Nx2: [ux, uy]
Uxy = reshape(U, 2, [])';   % NÃ—2 matrix

%% 11. Post-process: output at specified points
% Compute element stresses
sigma_elems = compute_element_stresses(nodes, elems, dom, materials, Uxy, analysis_type);

% Compute von Mises stress
sigma_vm = compute_von_mises(sigma_elems);

% Compute principal stresses
[sigma1, sigma2] = compute_principal_stresses(sigma_elems);

% Find global max/min and their elements
[max_mises, emax] = max(sigma_vm);
[min_mises, emin] = min(sigma_vm);
% Output element centroid coordinates
x_centers = mean(nodes(elems,1), 2);
y_centers = mean(nodes(elems,2), 2);
fprintf('Max Mises stress: %.6e Pa, at element center (%.4f, %.4f)\n', ...
    max_mises, x_centers(emax), y_centers(emax));
fprintf('Min Mises stress: %.6e Pa, at element center (%.4f, %.4f)\n', ...
    min_mises, x_centers(emin), y_centers(emin));

% Define coordinates of A and B (set according to the problem diagram; modify as needed)
% Here A is on the dividing line, B inside the right part
% Replace with actual coordinates if necessary
A_pos = [-3,0];
B_pos = [0,1];

% Find elements containing A and B
elemA = find_element_for_point(nodes, elems, A_pos);
elemB = find_element_for_point(nodes, elems, B_pos);

% Output results for point A
if ~isnan(elemA)
    % Displacement at nearest node (simple approach)
    [~, nidA] = min((nodes(:,1)-A_pos(1)).^2 + (nodes(:,2)-A_pos(2)).^2);
    uA = Uxy(nidA, :);
    stressA = sigma_elems(elemA, :);
    fprintf('Point A displacement: u = %.6e, v = %.6e\n', uA(1), uA(2));
    fprintf('Point A stress: sx = %.6e, sy = %.6e, sxy = %.6e\n', stressA(1), stressA(2), stressA(3));
else
    warning('No element found containing point A');
end

% Output results for point B
if ~isnan(elemB)
    [~, nidB] = min((nodes(:,1)-B_pos(1)).^2 + (nodes(:,2)-B_pos(2)).^2);
    uB = Uxy(nidB, :);
    stressB = sigma_elems(elemB, :);
    fprintf('Point B displacement: u = %.6e, v = %.6e\n', uB(1), uB(2));
    fprintf('Point B stress: sx = %.6e, sy = %.6e, sxy = %.6e\n', stressB(1), stressB(2), stressB(3));
else
    warning('No element found containing point B');
end

% Node with maximum absolute horizontal displacement
[abs_ux_max, idx_max] = max(abs(Uxy(:,1)));
ux_max = Uxy(idx_max, 1);
node_max_pos = nodes(idx_max, :);
fprintf('Max absolute ux: %e, at node (%.4f, %.4f)\n', abs_ux_max, node_max_pos(1), node_max_pos(2));

%% ---- Visualization ----
% Displacement magnitude contour
figure('Name','Displacement magnitude');
patch('Faces', elems, 'Vertices', nodes, ...
      'FaceVertexCData', sqrt(Uxy(:,1).^2 + Uxy(:,2).^2), ...
      'FaceColor', 'interp', 'EdgeColor', 'none');
colorbar; axis equal; colormap jet; title('Displacement magnitude (m)');
xlabel('x'); ylabel('y');

% Stress contours (element center values)
figure('Name','Stress contours');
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

% Mises stress contour
figure('Name','Mises stress');
patch('Faces', elems, 'Vertices', nodes, ...
      'FaceVertexCData', sigma_vm, 'FaceColor', 'flat', 'EdgeColor', 'none');
colorbar; axis equal; colormap jet; title('von Mises stress (Pa)');
xlabel('x'); ylabel('y');

%% ---- Line plot: stress distribution along y = y_min ----
% Define line endpoints
p1_line = [x_min, y_min];
p2_line = [x_max, y_min];
num_samples = 200;   % Number of sampling points

% Quantities to extract
quantities_line = {'sxx', 'syy', 'sxy', 'mises'};

% Extract section data
sec_data = extract_section_data(nodes, elems, Uxy, sigma_elems, p1_line, p2_line, num_samples, quantities_line);

% Save individual quantities to files
for q = 1:length(quantities_line)
    qname = quantities_line{q};
    data_to_save = [sec_data.s, sec_data.(qname)];
    dlmwrite(fullfile(outdir, ['section_bottom_' qname '.txt']), data_to_save, 'precision', '%.10e', 'delimiter', '\t');
end

% Plot directly (without closing other figures)
figure('Name','Stress on bottom edge');
plot(sec_data.s, sec_data.sxx, 'b-', 'LineWidth',1.5); hold on;
plot(sec_data.s, sec_data.syy, 'r--', 'LineWidth',1.5);
plot(sec_data.s, sec_data.sxy, 'g-.', 'LineWidth',1.5);
plot(sec_data.s, sec_data.mises, 'k-', 'LineWidth',2);
xlabel('Arc length s (m)'); ylabel('Stress (Pa)');
legend('\sigma_{xx}', '\sigma_{yy}', '\tau_{xy}', 'Mises');
title('Stress distribution along bottom edge (y = y_{min})');
grid on;

%% Output results to files

% 1) Save nodal displacements (for later plotting or inspection)
dlmwrite(fullfile(outdir, 'displacements.txt'), [nodes, Uxy], 'precision', '%.10e', 'delimiter', '\t');

% 2) Save element stresses (center coordinates + stress components + Mises + principal)
% Force correct centroid calculation (eliminate any previously wrong size)
clear x_centers y_centers
x_centers = mean(reshape(nodes(elems,1), size(elems)), 2);
y_centers = mean(reshape(nodes(elems,2), size(elems)), 2);

M = size(elems,1);
% Size check
if size(x_centers,1) ~= M || size(y_centers,1) ~= M
    error('Length of element center coordinates does not match number of elements');
end

% Ensure stress vectors are column vectors
sigma_vm = sigma_vm(:);
sigma1   = sigma1(:);
sigma2   = sigma2(:);

% Concatenate
stress_table = [x_centers, y_centers, sigma_elems, sigma_vm, sigma1, sigma2];

% Write to file with header
header = 'x_center y_center sigma_xx sigma_yy tau_xy Mises sigma1 sigma2';
fid = fopen(fullfile(outdir, 'element_stresses.txt'), 'w');
fprintf(fid, '%s\n', header);
fclose(fid);
dlmwrite(fullfile(outdir, 'element_stresses.txt'), stress_table, 'precision', '%.10e', 'delimiter', '\t', '-append');

% 3) Save point A/B results
fid = fopen(fullfile(outdir, 'point_results.txt'), 'w');
fprintf(fid, 'Point A (%.4f,%.4f):\n', A_pos);
fprintf(fid, 'Displacement: ux=%.6e, uy=%.6e\n', uA(1), uA(2));
fprintf(fid, 'Stress: sxx=%.6e, syy=%.6e, sxy=%.6e\n', stressA(1), stressA(2), stressA(3));
fprintf(fid, 'Point B (%.4f,%.4f):\n', B_pos);
fprintf(fid, 'Displacement: ux=%.6e, uy=%.6e\n', uB(1), uB(2));
fprintf(fid, 'Stress: sxx=%.6e, syy=%.6e, sxy=%.6e\n', stressB(1), stressB(2), stressB(3));
fclose(fid);

% 4) Save boundary averages (example: left and right boundaries)
avg_left = compute_boundary_average(nodes, elems, left_edges, sigma_elems, Uxy, {'sxx','syy','sxy','mises','sigma1','sigma2'});
avg_right = compute_boundary_average(nodes, elems, right_edges, sigma_elems, Uxy, {'sxx','syy','sxy','mises','sigma1','sigma2'});
fid = fopen(fullfile(outdir, 'boundary_averages.txt'), 'w');
fprintf(fid, 'Left boundary averages:\n');
print_avg(fid, avg_left);
fprintf(fid, 'Right boundary averages:\n');
print_avg(fid, avg_right);
fclose(fid);

% 5) Save global extremes to file
diary(fullfile(outdir, 'global_extremes.txt'));
extremes = global_extremes(nodes, elems, sigma_elems, Uxy);
diary off;

%% 12. End
fprintf('end\n');