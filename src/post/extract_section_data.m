function data = extract_section_data(nodes, elems, Uxy, sigma_elems, p1, p2, num_samples, quantities)
% Extract physical quantities along a line segment (displacements, stresses, etc.)
%
% Input:
%   nodes, elems, Uxy : mesh and displacements
%   sigma_elems       : element stress matrix (M×3), pass [] if not available
%   p1, p2            : coordinates of the line segment endpoints
%   num_samples       : number of sample points
%   quantities        : cell array of strings, e.g., {'ux','uy','disp','sxx','syy','sxy','mises'}
%
% Output:
%   data : structure containing .s (arc length) and fields for each requested quantity

    t_vec = linspace(0, 1, num_samples)';
%     sample_points = p1 + t_vec * (p2 - p1);
    sample_points = bsxfun(@plus, p1, t_vec*(p2-p1));
%     s_vals = sqrt(sum((sample_points - p1).^2, 2));
    s_vals = sqrt(sum(bsxfun(@minus, sample_points, p1).^2,2));
    data.s = s_vals;
    has_stress = ~isempty(sigma_elems);
    for q = 1:length(quantities)
        data.(quantities{q}) = nan(num_samples, 1);
    end

    for i = 1:num_samples
        pt = sample_points(i,:);
        elem_id = find_element_for_point(nodes, elems, pt);
        if isnan(elem_id)
            continue;   % keep NaN
        end

        idx = elems(elem_id,:);
        xy = nodes(idx,:);
        ue = Uxy(idx,:);   % 3×2

        % Barycentric coordinates
        v0 = xy(3,:) - xy(1,:);
        v1 = xy(2,:) - xy(1,:);
        v2 = pt - xy(1,:);
        d00 = dot(v0,v0); d01 = dot(v0,v1); d11 = dot(v1,v1);
        d20 = dot(v2,v0); d21 = dot(v2,v1);
        denom = d00*d11 - d01*d01;
        v = (d11*d20 - d01*d21) / denom;
        w = (d00*d21 - d01*d20) / denom;
        u_coord = 1 - v - w;

        ux = u_coord*ue(1,1) + v*ue(2,1) + w*ue(3,1);
        uy = u_coord*ue(1,2) + v*ue(2,2) + w*ue(3,2);

        for q = 1:length(quantities)
            switch lower(quantities{q})
                case 'ux'
                    data.ux(i) = ux;
                case 'uy'
                    data.uy(i) = uy;
                case 'disp'
                    data.disp(i) = sqrt(ux^2 + uy^2);
                case {'sxx','syy','sxy','mises'}
                    if ~has_stress, continue; end
                    svec = sigma_elems(elem_id,:);
                    if strcmpi(quantities{q}, 'sxx')
                        data.sxx(i) = svec(1);
                    elseif strcmpi(quantities{q}, 'syy')
                        data.syy(i) = svec(2);
                    elseif strcmpi(quantities{q}, 'sxy')
                        data.sxy(i) = svec(3);
                    elseif strcmpi(quantities{q}, 'mises')
                        data.mises(i) = compute_von_mises(svec);
                    end
                otherwise
                    error('Unknown physical quantity: %s', quantities{q});
            end
        end
    end
end