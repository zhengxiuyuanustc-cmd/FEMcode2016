function mesh = read_comsol_mphtxt(filename)
% 解析 COMSOL 导出的 mphtxt 网格文件（序列化对象格式）
% 输入：filename - 文件名，如 'mesh_comsol.mphtxt'
% 输出：mesh - 结构体，包含：
%         nodes  : N×2 矩阵，节点坐标 (x, y)
%         elems  : M×3 矩阵，三角形单元连接（1-based 索引）
%         dom    : M×1 向量，每个单元所属几何实体（域）编号

    fid = fopen(filename, 'r');
    assert(fid ~= -1, '无法打开文件: %s', filename);

    % 初始化输出
    nodes = [];
    elems = [];
    dom = [];

    % 状态定义
    mode = 'null';  % 初始状态
    sdim = 2;       % 默认二维
    num_verts = 0;
    num_types = 0;
    type_count = 0;

    % 主循环
    while ~feof(fid)
        line = strtrim(fgetl(fid));
        if ~ischar(line)
            break;
        end
        while isempty(line) && ~feof(fid), line = strtrim(fgetl(fid)); end % 跳过空行

        % ------ 状态：null，寻找 Mesh 对象 ------
        if strcmp(mode, 'null')
            if startsWith(line, '# --------- Object')
                % 跳过空行和内部标识行（如 '0 0 1'），直到类名行
                while true
                    tline = fgetl(fid);
                    if ~ischar(tline), break; end
                    tline = strtrim(tline);
                    if isempty(tline)
                        continue;
                    end
                    % 如果遇到另一个对象标记，说明当前对象没有 Mesh，直接跳出
                    if startsWith(tline, '# --------- Object')
                        mode = 'null';   % 重新开始
                        break;
                    end
                    % 类名行以数字开头后跟 Mesh 字符串
                    if contains(tline, 'Mesh') && contains(tline, '# class')
                        mode = 'in_mesh';
                        break;
                    end
                    % 其他非注释行忽略（如 '0 0 1'）
                end
            end
            continue;
        end

        % ------ 状态：in_mesh，读取基本属性 ------
        if strcmp(mode, 'in_mesh')
            if contains(line, '# sdim')
                sdim = sscanf(line, '%d', 1);
            elseif contains(line, '# number of mesh vertices')
                num_verts = sscanf(line, '%d', 1);
            elseif contains(line, '# Mesh vertex coordinates')
                % 坐标数据直接开始，依据已知的 num_verts 和 sdim 读取
                if num_verts == 0 || sdim == 0
                    error('顶点数或空间维数未知，无法读取坐标。');
                end
                coord_flat = read_float_block(fid, num_verts * sdim);
                nodes = reshape(coord_flat, sdim, num_verts)';   % 转置为 N×sdim
                nodes = nodes(:, 1:sdim);   % 保留前 sdim 列（二维时就是 x,y）
                mode = 'coords_read';
            end
            continue;
        end

        % ------ 状态：coords_read，准备读取单元类型 ------
        if strcmp(mode, 'coords_read')
            if contains(line, '# number of element types')
                num_types = sscanf(line, "%d", 1);
                if num_types > 0
                    mode = 'elements';
                    type_count = 0;
                else
                    mode = 'elements_done';  % 无单元类型直接结束
                end
            end
            continue;
        end

        % ------ 状态：elements，循环处理每个 # Type # ------
        if strcmp(mode, 'elements')
            if startsWith(line, '# Type #')
                type_count = type_count + 1;
                % 读取类型名行（如 "3 tri # type name"）
                tline = strtrim(fgetl(fid));

                % 跳过空行
                while isempty(tline), tline = strtrim(fgetl(fid)); end
                
                parts = strsplit(tline);
                type_name = '';
                if length(parts) >= 2
                    type_name = parts{2};   % 第二个部分为类型字符串
                end
                % 读取每单元顶点数
                tline = strtrim(fgetl(fid));
                
                while isempty(tline), tline = strtrim(fgetl(fid)); end % 跳过空行

                verts_per_elem = sscanf(tline, '%d', 1);
                % 读取单元数量
                tline = strtrim(fgetl(fid));
                while isempty(tline), tline = strtrim(fgetl(fid)); end % 跳过空行
                num_elems = sscanf(tline, '%d', 1);
                % 跳过 "# Elements" 行
                tline = strtrim(fgetl(fid));
                while isempty(tline), tline = strtrim(fgetl(fid)); end % 跳过空行
                if ~contains(tline, '# Elements')
                    % 如果不是预期的标记，回退一行
                    fseek(fid, -length(tline)-2, 'cof');  % 回退（简化处理）
                end
                % 读取单元连接矩阵（每行 verts_per_elem 个整数）
                elem_conn = zeros(num_elems, verts_per_elem);
                for e = 1:num_elems
                    nums = read_next_numbers(fid, verts_per_elem);
                    elem_conn(e, :) = nums;
                end
                % 定位几何实体索引
                % 跳过直到 "# number of geometric entity indices"
                while ~feof(fid)
                    tline = strtrim(fgetl(fid));
                    if ~ischar(tline), break; end
                    while isempty(tline) && ~feof(fid), tline = strtrim(fgetl(fid)); end % 跳过空行
                    if contains(tline, '# number of geometric entity indices')
                        ngeom = sscanf(tline, '%d', 1);
                        % 跳过 "# Geometric entity indices" 行
                        tline = strtrim(fgetl(fid));
                        if ~startsWith(tline, '# Geometric entity indices')
                            % 可能没有标签，回退
                            if ischar(tline), fseek(fid, -(length(tline)+2), 'cof'); end
                        end
                        % 读取几何实体索引
                        geom_idx = zeros(num_elems, 1);
                        for e = 1:num_elems
                            val = read_next_number(fid);
                            geom_idx(e) = val;
                        end
                        % 如果是三角形类型，保存到全局
                        if strcmpi(type_name, 'tri') && verts_per_elem == 3
                            elems = elem_conn + 1;   % 转 1-based
                            dom = geom_idx;
                        end
                        break;
                    end
                    if startsWith(tline, '# --------- Object') || startsWith(tline, '# Type #')
                        % 没有几何索引，结束当前类型
                        break;
                    end
                end
                % 检查是否所有类型都读完
                if type_count == num_types
                    mode = 'elements_done';
                end
            elseif startsWith(line, '# --------- Object')
                % 遇到下一个对象，提前结束 Mesh 解析
                mode = 'elements_done';
            end
            continue;
        end

        % ------ 状态：elements_done，结束 ------
        if strcmp(mode, 'elements_done')
            break;
        end
    end

    fclose(fid);

    % 整理输出
    if isempty(nodes) || isempty(elems)
        warning('未能提取到完整网格数据（节点或三角形单元缺失）。');
    else
        fprintf('网格读取完成：%d 个节点，%d 个三角形单元\n', size(nodes,1), size(elems,1));
    end

    mesh.nodes = nodes;
    mesh.elems = elems;
    mesh.dom = dom(:);
end

% ============ 辅助函数 ============

function num = read_next_number(fid)
% 从当前位置读取下一个整数（跳过空行和非数字行）
    while ~feof(fid)
        tline = strtrim(fgetl(fid));
        if ~ischar(tline), break; end
        if isempty(tline), continue; end
        % 若行以 # 开头且不是我们期望的数据，跳过
        if startsWith(tline, '#'), continue; end
        val = sscanf(tline, '%d', 1);
        if ~isempty(val)
            num = val;
            return;
        end
    end
    num = NaN;
end

function nums = read_next_numbers(fid, n)
% 读取下 n 个整数（可能在同一行或多行，跳过空行和注释）
    nums = zeros(1, n);
    count = 0;
    while count < n && ~feof(fid)
        tline = strtrim(fgetl(fid));
        if ~ischar(tline), break; end
        if isempty(tline), continue; end
        if startsWith(tline, '#'), continue; end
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
% 读取 n 个浮点数（跨行，跳过空行和注释行）
    data = [];
    while numel(data) < n && ~feof(fid)
        tline = strtrim(fgetl(fid));
        if ~ischar(tline), break; end
        if isempty(tline), continue; end
        if startsWith(tline, '#'), continue; end
        vals = sscanf(tline, '%f');
        data = [data; vals(:)];
    end
    data = data(1:n);
end