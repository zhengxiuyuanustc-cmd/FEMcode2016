function mesh = read_comsol_mphtxt(filename)
% 解析 COMSOL 导出的 mphtxt 网格文件（序列化对象格式）
% 输入：filename - 文件名，如 'mesh_comsol.mphtxt'
% 输出：mesh - 结构体，包含：
%         nodes  : N×2 矩阵，节点坐标 (x, y)
%         elems  : M×3 矩阵，三角形单元连接（1-based 节点索引）
%         dom    : M×1 向量，每个单元所属几何实体（域）编号
%
% 说明：1) 仅提取三角形单元，忽略点、边等辅助单元类型  
%       2) 节点编号自动加 1，以适应 MATLAB 的 1-based 索引  

    fid = fopen(filename, 'r');
    assert(fid ~= -1, '无法打开文件: %s', filename);

    % ---------- 初始化输出 ----------
    nodes = [];
    elems = [];
    dom = [];

    % ---------- 状态变量 ----------
    in_mesh_object = false;          % 是否进入 Mesh 对象
    num_verts = 0;
    sdim = 0;
    coords_read = false;            % 坐标是否已读取
    num_elem_types = 0;             % 网格中的单元类型数量
    type_count = 0;                 % 已处理的类型计数
    processing_type = false;        % 是否正在处理某个单元类型
    type_name = '';                 % 当前类型名
    verts_per_elem = 0;             % 当前类型每单元顶点数
    num_elems = 0;                  % 当前类型单元数量
    expect_elements = false;        % 期待读取单元连接矩阵
    expect_geom_indices = false;   % 期待读取几何实体索引
    elem_data = [];                 % 暂存单元连接
    geom_idx_data = [];             % 暂存几何实体索引
    read_elem_count = 0;           % 已读单元行数
    read_geom_count = 0;           % 已读几何索引个数

    % ---------- 辅助函数：读取指定数量的浮点数 ----------
    function data = read_floats(fid, n)
        data = [];
        while numel(data) < n
            tline = fgetl(fid);
            if ~ischar(tline), break; end
            vals = sscanf(tline, '%f');
            data = [data; vals(:)];
        end
        data = data(1:n);
    end

    % ---------- 辅助函数：跳过若干行，直到遇到下一个关键行 ----------
    function skip_to_next_section()
        % 不作具体实现，整体采用主循环的状态机跳过无关行
    end

    % ---------- 主循环 ----------
    tline = fgetl(fid);
    while ischar(tline)
        tline = strtrim(tline);

        % 跳过空行
        if isempty(tline)
            tline = fgetl(fid);
            continue;
        end

        % ---- 检测并进入 Mesh 对象 ----
        if ~in_mesh_object
            if contains(tline, '# --------- Object')
                % 下一行是 '0 0 1' 之类的标识，再下一行是类名
                tline = fgetl(fid); % 跳过标识行
                tline = fgetl(fid);
                tline = fgetl(fid);
                if ischar(tline)
                    % 查找类名（格式: "4 Mesh # class" 或类似）
                    parts = strsplit(tline);
                    for k = 1:numel(parts)
                        if strcmp(parts{k}, 'Mesh')
                            in_mesh_object = true;
                            tline = fgetl(fid);
                            break;
                        end
                    end
                end
            end
            tline = fgetl(fid);
            continue;
        end

        % ---- 已在 Mesh 对象内，解析属性 ----
        if in_mesh_object && ~coords_read
            % 读取 sdim
            if contains(tline, '# sdim')
                parts = strsplit(tline);
                sdim = sscanf(parts{1}, '%d');  % 行首数字即值
                tline = fgetl(fid);
                continue;
            end
            % 读取顶点数
            if contains(tline, '# number of mesh vertices')
                parts = strsplit(tline);
                num_verts = sscanf(parts{1}, '%d');
                tline = fgetl(fid);
                continue;
            end
            % 读取顶点坐标矩阵维度并读入数据
            if contains(tline, '# Mesh vertex coordinates')
                % 下一行是维度: rows cols
                % tline = fgetl(fid);
                % dims = sscanf(tline, '%d %d');
                % rows = dims(1); cols = dims(2);
                % % 读取 rows*cols 个浮点数（矩阵按列主序存储）
                % coord_flat = read_floats(fid, rows * cols);
                % % 重塑为 rows×cols，再转置（因为 read_floats 按列读取，COMSOL 也是按列存储）
                % nodes = reshape(coord_flat, cols, rows)';  % 转置后得到 rows×cols
                % % 只保留前 sdim 列（2D时为x,y）
                % nodes = nodes(:, 1:sdim);
                coords_read = true; %开始读坐标

                % 读完坐标后，下一行可能是空行或类型数，不读取，让循环继续
                tline = fgetl(fid);
                continue;
            end
            tline = fgetl(fid);
            continue;
        end

        if coords_read
            if contains(tline, '# number of element types') && num_elem_types == 0
                parts = strsplit(tline);
                num_elem_types = sscanf(parts{1}, '%d');
                type_count = 0;
                coords_read = false; %坐标读取结束
                tline = fgetl(fid);
                continue;
            end
            dims = sscanf(tline, '%d %d');
            rows = dims(1); cols = dims(2);
            % 读取 rows*cols 个浮点数（矩阵按列主序存储）
            coord_flat = read_floats(fid, rows * cols);
            % 重塑为 rows×cols，再转置（因为 read_floats 按列读取，COMSOL 也是按列存储）
            nodes = reshape(coord_flat, cols, rows)';  % 转置后得到 rows×cols
            % 只保留前 sdim 列（2D时为x,y）
            nodes = nodes(:, 1:sdim);
            tline = fgetl;
            continue;
        end

        % while isempty(tline)
        %     tline = fgetl(fid); %跳过空行
        % end

        % 进入一个类型块： # Type #0, # Type #1 等
        if startsWith(tline, '# Type #') && processing_type == false
            type_count = type_count + 1;
            % 下一行是类型名，格式如 "3 vtx # type name"
            while isempty(tline) %跳过空行
                tline = fgetl(fid); 
            end
            % tline = fgetl(fid);
            if ischar(tline)
                parts = strsplit(strtrim(tline));
                % 第一个部分为数字（名称长度），跳过；第二个为类型名
                if numel(parts) >= 2
                    type_name = parts{2};
                else
                    type_name = '';
                end
            end
            % 接着是每单元顶点数（如 "1 # number of vertices per element"）
            while isempty(tline) %跳过空行
                tline = fgetl(fid); 
            end
            verts_per_elem = 0;
            if ischar(tline) && contains(tline, 'number of vertices per element')
                verts_per_elem = sscanf(strtrim(tline), '%d');
            end
            % 再下一行：元素数量
            tline = fgetl(tline);
            while isempty(tline) %跳过空行
                tline = fgetl(fid); 
            end
            num_elems = 0;
            if ischar(tline) && contains(tline, 'number of elements')
                num_elems = sscanf(strtrim(tline), '%d');
            end
            % 紧接着 "# Elements"
            tline = fgetl(fid); % 应当是 "# Elements"
            while isempty(tline) %跳过空行
                tline = fgetl(fid); 
            end
            % 准备开始读取元素连接矩阵
            processing_type = true;
            expect_elements = true;
            expect_geom_indices = false;
            elem_data = [];
            geom_idx_data = [];
            read_elem_count = 0;
            read_geom_count = 0;
            tline = fgetl(fid); % 进入实际数据行
            continue;
        end

        % ---- 坐标已读，处理单元类型 ----
        if in_mesh_object && coords_read
            % 检测单元类型数量
            % if contains(tline, '# number of element types') && num_elem_types == 0
            %     parts = strsplit(tline);
            %     num_elem_types = sscanf(parts{1}, '%d');
            %     type_count = 0;
            %     tline = fgetl(fid);
            %     continue;
            % end

            % % 进入一个类型块： # Type #0, # Type #1 等
            % if startsWith(tline, '# Type #') && processing_type == false
            %     type_count = type_count + 1;
            %     % 下一行是类型名，格式如 "3 vtx # type name"
            %     tline = fgetl(fid);
            %     if ischar(tline)
            %         parts = strsplit(strtrim(tline));
            %         % 第一个部分为数字（名称长度），跳过；第二个为类型名
            %         if numel(parts) >= 2
            %             type_name = parts{2};
            %         else
            %             type_name = '';
            %         end
            %     end
            %     % 接着是每单元顶点数（如 "1 # number of vertices per element"）
            %     tline = fgetl(fid);
            %     verts_per_elem = 0;
            %     if ischar(tline) && contains(tline, 'number of vertices per element')
            %         verts_per_elem = sscanf(strtrim(tline), '%d');
            %     end
            %     % 再下一行：元素数量
            %     tline = fgetl(fid);
            %     num_elems = 0;
            %     if ischar(tline) && contains(tline, 'number of elements')
            %         num_elems = sscanf(strtrim(tline), '%d');
            %     end
            %     % 紧接着 "# Elements"
            %     tline = fgetl(fid); % 应当是 "# Elements"
            %     % 准备开始读取元素连接矩阵
            %     processing_type = true;
            %     expect_elements = true;
            %     expect_geom_indices = false;
            %     elem_data = [];
            %     geom_idx_data = [];
            %     read_elem_count = 0;
            %     read_geom_count = 0;
            %     tline = fgetl(fid); % 进入实际数据行
            %     continue;
            % end

            % 正在处理某个类型的数据
            if processing_type
                % 如果当前行是几何实体索引区开始标记
                if contains(tline, 'number of geometric entity indices')
                    % 完成元素连接读取，转为读取几何实体索引
                    expect_elements = false;
                    % 确认几何索引数量（应与元素数相同）
                    ngeom = sscanf(strtrim(tline), '%d');
                    if ngeom ~= num_elems
                        warning('几何实体索引数量(%d)与元素数(%d)不一致，可能文件有误', ngeom, num_elems);
                    end
                    expect_geom_indices = true;
                    read_geom_count = 0;
                    geom_idx_data = [];
                    tline = fgetl(fid); % 下一行为 "# Geometric entity indices"
                    if ischar(tline) && contains(tline, '# Geometric entity indices')
                        tline = fgetl(fid); % 进入索引数据
                    end
                    continue;
                end

                % 读取元素连接数据
                if expect_elements && read_elem_count < num_elems
                    % 当前行包含顶点索引（可能多个空格分隔）
                    indices = sscanf(tline, '%d');
                    if ~isempty(indices)
                        % 每读取一行就累积到 elem_data
                        elem_data = [elem_data; indices(:)'];
                        read_elem_count = read_elem_count + 1;
                    end
                    if read_elem_count < num_elems
                        tline = fgetl(fid);
                        continue;
                    else
                        % 元素连接读取完毕，等待几何实体索引区
                        expect_elements = false;
                        tline = fgetl(fid);
                        continue;
                    end
                end

                % 读取几何实体索引数据
                if expect_geom_indices && read_geom_count < num_elems
                    idx_val = sscanf(tline, '%d');
                    if ~isempty(idx_val)
                        geom_idx_data = [geom_idx_data; idx_val(:)];
                        read_geom_count = read_geom_count + 1;
                    end
                    if read_geom_count < num_elems
                        tline = fgetl(fid);
                        continue;
                    else
                        % 此类型处理完成
                        % 如果是三角形类型(type_name 'tri')，保存结果
                        if strcmpi(type_name, 'tri') && verts_per_elem == 3
                            elems = elem_data + 1;   % 转 1-based 索引
                            dom = geom_idx_data;      % 几何实体索引作为域号
                        end
                        % 重置类型处理标志
                        processing_type = false;
                        expect_geom_indices = false;
                        type_name = '';
                        % 继续循环，检测是否还有更多类型
                        tline = fgetl(fid);
                        continue;
                    end
                end
            end
        end

        tline = fgetl(fid);
    end

    fclose(fid);

    % 最终检查：如果 elems 仍为空，可能类型名不匹配，尝试放宽条件
    if isempty(elems) && ~isempty(elem_data) && verts_per_elem == 3
        elems = elem_data + 1;
        dom = geom_idx_data;
        warning('未找到明确的 tri 类型名，但根据顶点数=3 自动识别为三角形单元。');
    end

    % 整理输出
    mesh.nodes = nodes;
    mesh.elems = elems;
    mesh.dom = dom(:);

    fprintf('网格读取完成：%d 个节点，%d 个三角形单元\n', size(nodes,1), size(elems,1));
end