% plot_from_file.m
% Standalone plotting script: read result files saved by main.m,
% plot cross-section stress curves and a global stress scatter plot.
% Prerequisite: main.m has been run and generated files in the results/ folder.

clear; clc;

%% Set result folder
result_dir = 'results';
if ~exist(result_dir, 'dir')
    error('Result folder '%s' does not exist. Run main.m first to generate data.', result_dir);
end

%% 1. Read and plot bottom edge cross-section stress distribution
% Corresponding files: section_bottom_sxx.txt, section_bottom_syy.txt, etc.
quantities = {'sxx', 'syy', 'sxy', 'mises'};
colors = {'b-', 'r--', 'g-.', 'k-'};
figure('Name', 'Bottom edge stress (from file)');
hold on;
legend_entries = {};
for i = 1:length(quantities)
    qname = quantities{i};
    filename = fullfile(result_dir, ['section_bottom_' qname '.txt']);
    if exist(filename, 'file')
        data = readmatrix(filename);   % automatically read numeric data
        s = data(:,1);
        val = data(:,2);
        plot(s, val, colors{i}, 'LineWidth', 1.5);
        % Generate legend label based on quantity name
        switch qname
            case 'sxx'
                lbl = '\sigma_{xx}';
            case 'syy'
                lbl = '\sigma_{yy}';
            case 'sxy'
                lbl = '\tau_{xy}';
            case 'mises'
                lbl = 'Mises';
            otherwise
                lbl = qname;   % use original name
        end
        legend_entries{end+1} = lbl;
    else
        warning('File '%s' not found, skipped.', filename);
    end
end
xlabel('Arc length s (m)');
ylabel('Stress (Pa)');
title('Stress distribution along bottom edge (y = y_{min})');
legend(legend_entries);
grid on;
hold off;

% Optional: save figure
saveas(gcf, fullfile(result_dir, 'plot_bottom_stress.png'));
fprintf('Bottom edge stress curve saved to %s\n', fullfile(result_dir, 'plot_bottom_stress.png'));

%% 2. Read element stress file and plot a Mises stress scatter (pseudo-color)
%    Demonstrates reading file and creating a simple color scatter plot.
filename_stress = fullfile(result_dir, 'element_stresses.txt');
if exist(filename_stress, 'file')
    % File has header line, skip first row
    opts = detectImportOptions(filename_stress, 'NumHeaderLines', 1);
    data = readmatrix(filename_stress, opts);
    % Column order: x_center, y_center, sigma_xx, sigma_yy, tau_xy, Mises, sigma1, sigma2
    xc = data(:,1);
    yc = data(:,2);
    mises = data(:,6);  % Mises is in column 6 (1-based)
    figure('Name', 'Mises stress scatter (from file)');
    scatter(xc, yc, 20, mises, 'filled');
    colorbar; colormap jet; axis equal;
    xlabel('x'); ylabel('y');
    title('von Mises stress (element center values)');
    saveas(gcf, fullfile(result_dir, 'plot_mises_scatter.png'));
    fprintf('Mises scatter plot saved to %s\n', fullfile(result_dir, 'plot_mises_scatter.png'));
else
    warning('File '%s' not found, cannot plot stress contour.', filename_stress);
end

%% 3. Read and print global extremes (optional)
filename_extremes = fullfile(result_dir, 'global_extremes.txt');
if exist(filename_extremes, 'file')
    fid = fopen(filename_extremes, 'r');
    disp('========== Global extremes (from file) ==========');
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line)
            disp(line);
        end
    end
    fclose(fid);
end