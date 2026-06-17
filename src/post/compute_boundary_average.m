function avg_vals = compute_boundary_average(nodes, elems, edge_seq, sigma_elems, Uxy, quantities)
% Compute length-weighted average of specified physical quantities along an ordered boundary
% Input:
%   nodes, elems     : mesh
%   edge_seq         : P×2 ordered boundary edges
%   sigma_elems      : element stresses (M×3)
%   Uxy              : nodal displacements (N×2)
%   quantities       : cell array, e.g., {'sxx','mises','disp'}
% Output:
%   avg_vals         : structure, fields same as quantities, values are scalars

    num_edges = size(edge_seq, 1);
    lengths = zeros(num_edges, 1);
    s_mid = zeros(num_edges, 3);   % stress components at edge midpoints
    u_mid = zeros(num_edges, 2);   % displacements at edge midpoints
    for i = 1:num_edges
        n1 = edge_seq(i,1); n2 = edge_seq(i,2);
        p1 = nodes(n1,:); p2 = nodes(n2,:);
        lengths(i) = norm(p2 - p1);
        mid = (p1 + p2) / 2;
        % find element containing the midpoint
        elem_id = find_element_for_point(nodes, elems, mid);
        if ~isnan(elem_id)
            s_mid(i,:) = sigma_elems(elem_id, :);
        else
            s_mid(i,:) = nan;
        end
        % displacement is average of the two end nodes
        u_mid(i,:) = (Uxy(n1,:) + Uxy(n2,:)) / 2;
    end

    % valid edges (those where an element was found)
    valid = ~isnan(s_mid(:,1));
    L_valid = lengths(valid);
    total_L = sum(L_valid);
    if total_L == 0
        avg_vals = struct();
        for q = 1:length(quantities)
            avg_vals.(quantities{q}) = NaN;
        end
        return;
    end

    for q = 1:length(quantities)
        switch lower(quantities{q})
            case 'sxx'
                vals = s_mid(valid,1);
            case 'syy'
                vals = s_mid(valid,2);
            case 'sxy'
                vals = s_mid(valid,3);
            case 'mises'
                vals = compute_von_mises(s_mid(valid,:));
            case 'sigma1'
                [s1,~,~] = compute_principal_stresses(s_mid(valid,:));
                vals = s1;
            case 'sigma2'
                [~,s2,~] = compute_principal_stresses(s_mid(valid,:));
                vals = s2;
            case 'disp'
                vals = sqrt(u_mid(valid,1).^2 + u_mid(valid,2).^2);
            case 'ux'
                vals = u_mid(valid,1);
            case 'uy'
                vals = u_mid(valid,2);
            otherwise
                error('Unknown physical quantity: %s', quantities{q});
        end
        avg_vals.(quantities{q}) = sum(vals .* L_valid) / total_L;
    end
end