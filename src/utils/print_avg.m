function print_avg(fid, avg)
    fields = fieldnames(avg);
    for i = 1:length(fields)
        fprintf(fid, '%s: %.6e\n', fields{i}, avg.(fields{i}));
    end
end