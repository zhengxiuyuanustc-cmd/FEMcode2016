function extremes = global_extremes(nodes, elems, sigma_elems, Uxy)
% Compute and print global maxima/minima of displacement and stress components and their locations
% Output extremes structure containing extreme values and coordinates

    % Displacement magnitude
    disp_amp = sqrt(Uxy(:,1).^2 + Uxy(:,2).^2);
    [max_disp, imax] = max(disp_amp);
    [min_disp, imin] = min(disp_amp);
    extremes.max_disp = struct('value', max_disp, 'node', imax, 'coord', nodes(imax,:));
    extremes.min_disp = struct('value', min_disp, 'node', imin, 'coord', nodes(imin,:));

    fprintf('Global displacement magnitude: Max %.6e (node %d, coord %.4f,%.4f)\n', ...
            max_disp, imax, nodes(imax,1), nodes(imax,2));
    fprintf('                              Min %.6e (node %d, coord %.4f,%.4f)\n', ...
            min_disp, imin, nodes(imin,1), nodes(imin,2));

    % Stress components
    comp = {'sxx','syy','sxy','mises','sigma1','sigma2'};
    for k = 1:length(comp)
        switch comp{k}
            case 'sxx'
                vals = sigma_elems(:,1);
            case 'syy'
                vals = sigma_elems(:,2);
            case 'sxy'
                vals = sigma_elems(:,3);
            case 'mises'
                vals = compute_von_mises(sigma_elems);
            case 'sigma1'
                [vals,~] = compute_principal_stresses(sigma_elems);
            case 'sigma2'
                [~,vals] = compute_principal_stresses(sigma_elems);
        end
        [maxv, imax] = max(vals);
        [minv, imin] = min(vals);
        center = (nodes(elems(imax,1),:) + nodes(elems(imax,2),:) + nodes(elems(imax,3),:))/3;
        extremes.(['max_' comp{k}]) = struct('value', maxv, 'elem', imax, 'coord', center);
        center_min = (nodes(elems(imin,1),:) + nodes(elems(imin,2),:) + nodes(elems(imin,3),:))/3;
        extremes.(['min_' comp{k}]) = struct('value', minv, 'elem', imin, 'coord', center_min);
        fprintf('%s : Max %.6e (elem %d, center %.4f,%.4f)\n', comp{k}, maxv, imax, center);
        fprintf('       Min %.6e (elem %d, center %.4f,%.4f)\n', minv, imin, center_min);
    end
end