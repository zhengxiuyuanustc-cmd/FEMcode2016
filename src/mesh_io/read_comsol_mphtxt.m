function mesh = read_comsol_mphtxt(filename)
% Parse a COMSOL-exported mphtxt mesh file (serialized object format)
% Input: filename - file name, e.g., 'mesh_comsol.mphtxt'
% Output: mesh - structure containing:
%         nodes  : N×2 matrix, node coordinates (x, y)
%         elems  : M×3 matrix, triangle connectivity (1‑based indices)
%         dom    : M×1 vector, geometric entity (domain) index for each element

    fid = fopen(filename, 'r');
    assert(fid ~= -1, 'Cannot open file: %s', filename);

    % Initialize output
    nodes = [];
    elems = [];
    dom = [];

    % State definition
    mode = 'null';  % initial state
    sdim = 2;       % default 2D
    num_verts = 0;
    num_types = 0;
    type_count = 0;

    % Main loop
    while ~feof(fid)
        line = strtrim(fgetl(fid));
        if ~ischar(line)
            break;
        end
        % Skip empty lines
        while isempty(line) && ~feof(fid), line = strtrim(fgetl(fid)); end

        % ------ State: null, search for Mesh object ------
        if strcmp(mode, 'null')
            if strncmp(line, '# --------- Object', length('# --------- Object'))
                % Skip empty lines and internal identifier lines (e.g., '0 0 1') until the class name line
                while true
                    tline = fgetl(fid);
                    if ~ischar(tline), break; end
                    tline = strtrim(tline);
                    if isempty(tline)
                        continue;
                    end
                    % If another object marker is encountered, the current object does not contain Mesh; restart
                    if strncmp(tline, '# --------- Object', length('# --------- Object'))
                        mode = 'null';   % start over
                        break;
                    end
                    % Class name line starts with a digit followed by 'Mesh' string
                    if ~isempty(strfind(tline, 'Mesh')) && ~isempty(strfind(tline, '# class'))
                        mode = 'in_mesh';
                        break;
                    end
                    % Other non-comment lines are ignored (e.g., '0 0 1')
                end
            end
            continue;
        end

        % ------ State: in_mesh, read basic properties ------
        if strcmp(mode, 'in_mesh')
            if ~isempty(strfind(line, '# sdim'))
                sdim = sscanf(line, '%d', 1);
            elseif ~isempty(strfind(line, '# number of mesh points'))
                num_verts = sscanf(line, '%d', 1);
            elseif ~isempty(strfind(line, '# Mesh point coordinates'))
                % Coordinate data begins directly; read using the known num_verts and sdim
                if num_verts == 0 || sdim == 0
                    error('Number of vertices or space dimension unknown; cannot read coordinates.');
                end
                coord_flat = read_float_block(fid, num_verts * sdim);
                nodes = reshape(coord_flat, sdim, num_verts)';   % transpose to N×sdim
                nodes = nodes(:, 1:sdim);   % keep first sdim columns (x,y for 2D)
                mode = 'coords_read';
            end
            continue;
        end

        % ------ State: coords_read, prepare to read element types ------
        if strcmp(mode, 'coords_read')
            if ~isempty(strfind(line, '# number of element types'))
                num_types = sscanf(line, '%d', 1);
                if num_types > 0
                    mode = 'elements';
                    type_count = 0;
                else
                    mode = 'elements_done';  % no element types, finish
                end
            end
            continue;
        end

        % ------ State: elements, process each # Type # ------
        if strcmp(mode, 'elements')
            if strncmp(line, '# Type #', length('# Type #'))
                type_count = type_count + 1;
                % Read type name line (e.g., '3 tri # type name')
                tline = strtrim(fgetl(fid));

                % Skip empty lines
                while isempty(tline), tline = strtrim(fgetl(fid)); end
                
                parts = strsplit(tline);
                type_name = '';
                if length(parts) >= 2
                    type_name = parts{2};   % the second part is the type string
                end
                % Read number of vertices per element
                tline = strtrim(fgetl(fid));
                
                while isempty(tline), tline = strtrim(fgetl(fid)); end % skip empty lines

                verts_per_elem = sscanf(tline, '%d', 1);
                % Read number of elements
                tline = strtrim(fgetl(fid));
                while isempty(tline), tline = strtrim(fgetl(fid)); end % skip empty lines
                num_elems = sscanf(tline, '%d', 1);
                % Skip '# Elements' line
                tline = strtrim(fgetl(fid));
                while isempty(tline), tline = strtrim(fgetl(fid)); end % skip empty lines
                if isempty(strfind(tline, '# Elements'))
                    % If not the expected marker, push back one line
                    fseek(fid, -length(tline)-2, 'cof');  % simplified rewind
                end
                % Read element connectivity matrix (verts_per_elem integers per row)
                elem_conn = zeros(num_elems, verts_per_elem);
                for e = 1:num_elems
                    nums = read_next_numbers(fid, verts_per_elem);
                    elem_conn(e, :) = nums;
                end
                % Locate geometric entity indices
                % Skip until '# number of geometric entity indices'
                while ~feof(fid)
                    tline = strtrim(fgetl(fid));
                    if ~ischar(tline), break; end
                    while isempty(tline) && ~feof(fid), tline = strtrim(fgetl(fid)); end % skip empty lines
                    if ~isempty(strfind(tline, '# number of geometric entity indices'))
                        ngeom = sscanf(tline, '%d', 1);
                        % Skip '# Geometric entity indices' line
                        tline = strtrim(fgetl(fid));
                        if ~strncmp(tline, '# Geometric entity indices', length('# Geometric entity indices'))
                            % Possibly no label; push back
                            if ischar(tline), fseek(fid, -(length(tline)+2), 'cof'); end
                        end
                        % Read geometric entity indices
                        geom_idx = zeros(num_elems, 1);
                        for e = 1:num_elems
                            val = read_next_number(fid);
                            geom_idx(e) = val;
                        end
                        % If it is a triangle type, save globally
                        if strcmpi(type_name, 'tri') && verts_per_elem == 3
                            elems = elem_conn + 1;   % convert to 1‑based
                            dom = geom_idx;
                        end
                        break;
                    end
                    if strncmp(tline, '# --------- Object', length('# --------- Object')) || strncmp(tline, '# Type #', length('# Type #'))
                        % No geometric indices; finish current type
                        break;
                    end
                end
                % Check if all types have been processed
                if type_count == num_types
                    mode = 'elements_done';
                end
            elseif strncmp(line, '# --------- Object', length('# --------- Object'))
                % Encountered next object; end Mesh parsing early
                mode = 'elements_done';
            end
            continue;
        end

        % ------ State: elements_done, finish ------
        if strcmp(mode, 'elements_done')
            break;
        end
    end

    fclose(fid);

    % Finalize output
    if isempty(nodes) || isempty(elems)
        warning('Unable to extract complete mesh data (missing nodes or triangle elements).');
    else
        fprintf('Mesh read complete: %d nodes, %d triangle elements\n', size(nodes,1), size(elems,1));
    end

    mesh.nodes = nodes;
    mesh.elems = elems;
    mesh.dom = dom(:);
end

% ============ Helper functions ============

function num = read_next_number(fid)
% Read the next integer from current position (skip empty lines and non-numeric lines)
    while ~feof(fid)
        tline = strtrim(fgetl(fid));
        if ~ischar(tline), break; end
        if isempty(tline), continue; end
        % If line starts with # and is not the expected data, skip
        if strncmp(tline, '#', 1), continue; end
        val = sscanf(tline, '%d', 1);
        if ~isempty(val)
            num = val;
            return;
        end
    end
    num = NaN;
end

function nums = read_next_numbers(fid, n)
% Read the next n integers (may span multiple lines; skip empty lines and comments)
    nums = zeros(1, n);
    count = 0;
    while count < n && ~feof(fid)
        tline = strtrim(fgetl(fid));
        if ~ischar(tline), break; end
        if isempty(tline), continue; end
        if strncmp(tline, '#', 1), continue; end
        vals = sscanf(tline, '%d');
        for i = 1:length(vals)
            if count < n
                count = count + 1;
                nums(count) = vals(i);
            else
                break;
            end
        end
    end
end

function data = read_float_block(fid, n)
% Read n floating-point numbers (across lines; skip empty lines and comment lines)
    data = [];
    while numel(data) < n && ~feof(fid)
        tline = strtrim(fgetl(fid));
        if ~ischar(tline), break; end
        if isempty(tline), continue; end
        if strncmp(tline, '#', 1), continue; end
        vals = sscanf(tline, '%f');
        data = [data; vals(:)];
    end
    data = data(1:n);
end