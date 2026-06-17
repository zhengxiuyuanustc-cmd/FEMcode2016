function mesh = read_comsol_mesh(filename)
% 读取 COMSOL 导出的 MPHTXT 网格文件
%
% 输入：filename - 网格文件名 (如 'mesh_comsol.mphtxt')
% 输出：mesh      - 结构体，包含以下字段：
%         nodes      : N×2 矩阵，节点坐标 (x, y)（忽略 z）
%         elems      : M×? 矩阵，单元连接，三角形为 3 列，四边形为 4 列
%         dom        : M×1 向量，每个单元所属域（几何面）编号
%         selections : 结构体数组，每个元素包含：
%                       .name   — 选择名称（字符串）
%                       .type   — 'nodes' 或 'elements' 或 'edges'
%                       .ent    — 属于该选择的节点号或单元号列表
%
% 注意：此解析器基于 COMSOL 5.x 导出的 mphtxt 格式，可能需根据实际文件微调。

    fid = fopen(filename, 'r');
    if fid == -1
        error('无法打开文件: %s', filename);
    end

    % 初始化输出
    nodes = [];
    elems = [];
    dom = [];
    selections = struct('name', {}, 'type', {}, 'ent', {});

    % 状态机模式
    mode = 'header';   % 可能值: 'nodes', 'elements', 'selections'
    elem_type = '';    % 当前单元类型 ('tri' 或 'quad')
    sel_name = '';
    sel_type = '';     % 'nodes' 或 'elements' 或 'edges'
    sel_ent = [];

    % 逐行读取
    tline = fgetl(fid);
    while ischar(tline)
        tline = strtrim(tline);

        % 跳过空行和注释行（以 # 开头但非特殊标记的行全部跳过，
        % 但我们需要识别以 # 开始的分段标记）
        if isempty(tline) || (tline(1) == '#' && ~contains(tline, 'Nodes') ...
                && ~contains(tline, 'Elements') && ~contains(tline, 'Selections'))
            tline = fgetl(fid);
            continue;
        end

        % ----- 检测分段头 -----
        if contains(tline, '# Nodes') || contains(tline, '# Mesh point coordinates')
            % 进入节点段
            mode = 'nodes';
            tline = fgetl(fid);
            continue;
        elseif contains(tline, '# Elements') || contains(tline, '# Geometric element')
            % 进入单元段
            mode = 'elements';
            tline = fgetl(fid);
            continue;
        elseif contains(tline, '# Selections') || contains(tline, '# Geometry selections')
            % 进入选择段
            mode = 'selections';
            tline = fgetl(fid);
            continue;
        end

        % ----- 根据当前模式解析数据行 -----
        switch mode
            case 'nodes'
                % 节点行格式: node_id  x  y  z
                data = sscanf(tline, '%f');
                if numel(data) >= 3
                    nodes(end+1, :) = [data(2), data(3)];  % 忽略 z
                end
            case 'elements'
                % 单元行格式取决于类型。
                % 例如三角形: elem_id  v1  v2  v3  dom  (可能还有geom)
                % 四边形:    elem_id  v1  v2  v3  v4  dom
                % 行开头可能是类型关键字 'tri' 或 'quad'（或数字）
                % 简单处理：先用字符串分割
                parts = strsplit(tline);
                % 尝试识别第一列是否为类型关键字
                if ismember(parts{1}, {'tri', 'quad'})
                    % 格式: type  id  v1 v2 ...  dom [geom]
                    elem_type = parts{1};
                    ncol = length(parts);
                    if strcmp(elem_type, 'tri')
                        id = str2double(parts{2});
                        con = str2double(parts(3:5));
                        elems(id, 1:3) = con;
                        % 域号通常是最后一个数字（如果存在）
                        if ncol >= 6
                            dom(id) = str2double(parts{6});
                        else
                            dom(id) = 1; % 缺省域 1
                        end
                    elseif strcmp(elem_type, 'quad')
                        id = str2double(parts{2});
                        con = str2double(parts(3:6));
                        elems(id, 1:4) = con;
                        if ncol >= 7
                            dom(id) = str2double(parts{7});
                        else
                            dom(id) = 1;
                        end
                    end
                else
                    % 可能没有类型关键字，只有数字，此时根据历史元素数判断？
                    % 默认假定为三角形，并猜测列数
                    data = sscanf(tline, '%f');
                    if numel(data) >= 4
                        id = data(1);
                        if elem_type == 'quad'
                            elems(id, :) = data(2:5)';
                            if numel(data) >= 6
                                dom(id) = data(6);
                            end
                        else  % 默认三角形
                            elems(id, :) = data(2:4)';
                            if numel(data) >= 5
                                dom(id) = data(5);
                            end
                        end
                    end
                end

            case 'selections'
                % 选择段格式：
                %   # Selection name
                %   节点/单元列表（每行多个，以空格或逗号分隔）
                %   可能包含 'nodes' 'elements' 关键字
                if startsWith(tline, '#')
                    % 遇到新选择：保存上一个选择，并开始新选择
                    if ~isempty(sel_name) && ~isempty(sel_ent)
                        selections(end+1) = struct('name', sel_name, ...
                            'type', sel_type, 'ent', sort(sel_ent(:))');
                    end
                    % 解析新选择名和类型
                    sel_name = strtrim(tline(2:end)); % 去掉 #
                    sel_ent = [];
                    sel_type = 'nodes';   % 默认
                    % 根据名称中的关键字推断类型
                    if contains(lower(sel_name), 'element')
                        sel_type = 'elements';
                    elseif contains(lower(sel_name), 'edge') || contains(lower(sel_name), 'boundary')
                        sel_type = 'edges';  % 可能以边形式给出
                    end
                    % 检查下一行是否包含 'nodes' 或 'elements' 显式声明
                    % （这里简化处理）
                else
                    % 数据行：读取节点或单元编号
                    data = sscanf(tline, '%f');
                    sel_ent = [sel_ent; data(:)];
                end
        end

        tline = fgetl(fid);
    end

    % 文件读完，保存最后一个选择
    if ~isempty(sel_name) && ~isempty(sel_ent)
        selections(end+1) = struct('name', sel_name, 'type', sel_type, 'ent', sort(sel_ent(:))');
    end

    fclose(fid);

    % 整理输出
    % 节点矩阵可能按 ID 排序，但读取时保持原序；如果需要按 ID 顺序，可排序
    % 单元矩阵行索引对应 elem ID，确保连续
    % 注意：COMSOL 可能不连续编号，需重新映射？为安全，保留原始 ID 作为行索引
    mesh.nodes = nodes;
    mesh.elems = elems;
    mesh.dom = dom(:);
    mesh.selections = selections;

    fprintf('网格读取完成：%d 个节点，%d 个单元\n', size(nodes,1), size(elems,1));
end