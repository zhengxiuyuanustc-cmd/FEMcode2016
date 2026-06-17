function plot_section_data(data, save_name)
% Plot section data and save figures to results/ folder
%
% Input:
%   data      : structure returned by extract_section_data
%   save_name : prefix for the saved file names

    if ~exist('results', 'dir')
        mkdir('results');
    end

    fields = fieldnames(data);
    for i = 1:length(fields)
        fname = fields{i};
        if strcmp(fname, 's'), continue; end
        figure('Visible', 'off');
        plot(data.s, data.(fname), 'LineWidth', 1.5);
        xlabel('Arc length s'); ylabel(fname);
        title(['Section plot - ', fname]); grid on;
        filename = fullfile('results', [save_name '_' fname '.png']);
        saveas(gcf, filename);
        close(gcf);
    end
end