function visualize_loads(nodes, elems, loads, varargin)
% Generic load visualization: plot distributed tractions (arrows) and concentrated forces (arrows),
% as well as fixed constraints (markers)
%
% Input:
%   nodes : N×2 node coordinates
%   elems : M×3 triangle connectivity (used only for background mesh, can be [] to skip)
%   loads : struct array, each element describes a load with the following fields:
%       .type       - string, 'pressure' (normal stress), 'traction' (arbitrary-direction surface force),
%                     'point' (concentrated force)
%       .edge_seq   - (only for pressure / traction) P×2 ordered edge list (node indices)
%       .traction_func - (only for traction) function handle @(x,y) returning [tx, ty] (N/m²)
%       .stress_func   - (only for pressure) function handle @(x,y) returning σ (tension positive)
%       .ref_point     - (only for pressure) reference point to determine outward normal
%       .ref_normal_out- (only for pressure) reference outward normal vector
%       .pos        - (only for point) 1×2 coordinates of the application point
%       .force_vec  - (only for point) 1×2 force vector [Fx, Fy] (unit N)
%   varargin      : optional, e.g., 'arrow_scale', scale (default auto-computed),
%                   'fixed_nodes', fixed_node_ids (plot constraint markers),
%                   'boundary_edges', bedges (plot boundary edges)
%
% Example:
%   loads(1) = struct('type','pressure','edge_seq',left_edges,...
%       'stress_func',stress_func,'ref_point',ref_pt_left,...
%       'ref_normal_out',ref_normal_left);
%   loads(2) = struct('type','point','pos',[0,0],'force_vec',[0,-1000]);
%   visualize_loads(nodes, elems, loads, 'fixed_nodes', fixed_nodes);

    p = inputParser;
    addParameter(p, 'arrow_scale', 0);
    addParameter(p, 'fixed_nodes', []);
    addParameter(p, 'boundary_edges', []);
    parse(p, varargin{:});
    arrow_scale = p.Results.arrow_scale;
    fixed_nodes = p.Results.fixed_nodes;
    bedges = p.Results.boundary_edges;

    % Draw background mesh
    figure('Name','Loads and boundary conditions');
    if ~isempty(elems)
        patch('Faces', elems, 'Vertices', nodes, ...
              'FaceColor', [0.95 0.95 0.95], 'EdgeColor', 'none'); hold on;
    end

    % Draw boundary edges (if provided)
    if ~isempty(bedges)
        for i = 1:size(bedges,1)
            plot(nodes(bedges(i,:),1), nodes(bedges(i,:),2), 'k-', 'LineWidth',1.2);
        end
    end

    % Automatically compute arrow scale so that the maximum arrow length is about 5% of the domain size
    if arrow_scale == 0
        if ~isempty(nodes)
            span = max(max(nodes) - min(nodes));
        else
            span = 1;
        end
        max_force_mag = 0;
        for i = 1:length(loads)
            ld = loads(i);
            if strcmp(ld.type, 'point')
                max_force_mag = max(max_force_mag, norm(ld.force_vec));
            else
                % Estimate the maximum traction magnitude using a few sampling points
                if strcmp(ld.type, 'pressure')
                    % Need to compute outward normal first; use the midpoint of the first edge
                    if ~isempty(ld.edge_seq)
                        n_out = compute_edge_normals(ld.edge_seq, nodes, ld.ref_point, ld.ref_normal_out);
                        mid = (nodes(ld.edge_seq(1,1),:) + nodes(ld.edge_seq(1,2),:)) / 2;
                        sigma0 = ld.stress_func(mid(1), mid(2));
                        max_force_mag = max(max_force_mag, abs(sigma0));
                    end
                elseif strcmp(ld.type, 'traction')
                    if ~isempty(ld.edge_seq)
                        mid = (nodes(ld.edge_seq(1,1),:) + nodes(ld.edge_seq(1,2),:)) / 2;
                        t0 = ld.traction_func(mid(1), mid(2));
                        max_force_mag = max(max_force_mag, norm(t0));
                    end
                end
            end
        end
        if max_force_mag > 0
            arrow_scale = 0.05 * span / max_force_mag;
        else
            arrow_scale = 0.1 * span;
        end
    end

    % Iterate over loads and draw arrows
    for i = 1:length(loads)
        ld = loads(i);
        switch ld.type
            case 'point'
                pos = ld.pos;
                f = ld.force_vec * arrow_scale;
                quiver(pos(1), pos(2), f(1), f(2), 0, 'g', 'LineWidth',2, ...
                       'MaxHeadSize', 1, 'DisplayName', 'Concentrated force');
            case 'pressure'
                edge_seq = ld.edge_seq;
                n_out = compute_edge_normals(edge_seq, nodes, ld.ref_point, ld.ref_normal_out);
                for j = 1:size(edge_seq,1)
                    n1 = edge_seq(j,1); n2 = edge_seq(j,2);
                    mid = (nodes(n1,:) + nodes(n2,:)) / 2;
                    sigma = ld.stress_func(mid(1), mid(2));
                    f = sigma * n_out(j,:) * arrow_scale;
                    quiver(mid(1), mid(2), f(1), f(2), 0, 'b', 'LineWidth',1.5, ...
                           'MaxHeadSize', 0.5, 'DisplayName', 'Normal stress');
                end
            case 'traction'
                edge_seq = ld.edge_seq;
                for j = 1:size(edge_seq,1)
                    n1 = edge_seq(j,1); n2 = edge_seq(j,2);
                    mid = (nodes(n1,:) + nodes(n2,:)) / 2;
                    t = ld.traction_func(mid(1), mid(2)); % 1×2
                    f = t * arrow_scale;
                    quiver(mid(1), mid(2), f(1), f(2), 0, 'r', 'LineWidth',1.5, ...
                           'MaxHeadSize', 0.5, 'DisplayName', 'Surface traction');
                end
            otherwise
                error('Unknown load type: %s', ld.type);
        end
    end

    % Draw fixed constraint markers (red squares)
    if ~isempty(fixed_nodes)
        plot(nodes(fixed_nodes,1), nodes(fixed_nodes,2), 'rs', ...
             'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'Fixed constraint');
    end

    axis equal; xlabel('x'); ylabel('y');
    title('Loads and boundary conditions (arrow direction = force/traction direction, length ∝ magnitude)');
    hold off;
end