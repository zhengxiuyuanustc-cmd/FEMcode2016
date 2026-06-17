function mesh = read_comsol_txt_mesh(filename)
% 读取 COMSOL 导出的纯文本网格文件（无节点编号版本）
%
% 输入：filename - 文件名，例如 'mesh_comsol.txt'
% 输出：mesh - 结构体，包含：
%         nodes      : N×2 矩阵，节点坐标 (按行序自动编号)
%         elems      : M×npe 矩阵，单元连接（三角形或四边形，由数据推断）
%         dom        : M×1 向量，单元域号（若不存在则全为 1）
%         selections : 结构体数组，每个元素包含 .name, .type, .ent 字段
%
% 支持的段标记（大小写不敏感）：
%   % Coordinates  -- 其后每行两个浮点数 x y
%   % Elements     -- 其后每行多个整数：节点1 节点2 ... [域号]
%   % Selections   -- 其后以 % 开头的行视为选择名，下面为节点/单元编号列表

    fid = fopen(filename, 'r');
    if fid == -1
        error('无法打开文件: %s', filename);
    end

    nodes = [];
    elems = [];
    dom = [];
    selections = struct('name', {}, 'type', {}, 'ent', {});

    mode = 'none';       % 当前段类型
    sel_name = '';
    sel_type = 'nodes';  % 默认节点类型
    sel_ent = [];

    tline = fgetl(fid);
    while ischar(tline)
        tline = strtrim(tline);

        % 跳过空行
        if isempty(tline)
            tline = fgetl(fid);
            continue;
        end

        % ---- 检测段标记：% 后紧跟关键字 ----
        if startsWith(tline, '%')
            lower_line = lower(tline(2:end));  % 去掉 % 并转小写
            lower_line = strtrim(lower_line);

            % 检查是否是段起始标记
            if startsWith(lower_line, 'coordinates')
                mode = 'coords';
                tline = fgetl(fid);
                continue;
            elseif startsWith(lower_line, 'elements')
                mode = 'elements';
                tline = fgetl(fid);
                continue;
            elseif startsWith(lower_line, 'selections')
                mode = 'selections';
                tline = fgetl(fid);
                continue;
            else
                % 在 selections 模式下，% 开头的行是新的选择名
                if strcmp(mode, 'selections')
                    % 保存上一个选择
                    if ~isempty(sel_name) && ~isempty(sel_ent)
                        selections(end+1) = struct('name', sel_name, ...
                            'type', sel_type, 'ent', sort(sel_ent(:))');
                    end
                    sel_name = strtrim(lower_line);  % 选择名
                    sel_ent = [];
                    % 推断类型
                    if contains(sel_name, 'element')
                        sel_type = 'elements';
                    elseif contains(sel_name, 'boundary') || contains(sel_name, 'edge')
                        sel_type = 'edges';
                    else
                        sel_type = 'nodes';
                    end
                end
                % 若不是模式标记也不是 selections 模式，则忽略该注释行
                tline = fgetl(fid);
                continue;
            end
        end

        % ---- 根据模式解析数据行 ----
        switch mode
            case 'coords'
                % 每行两个浮点数 x, y
                data = sscanf(tline, '%f');
                if length(data) >= 2
                    nodes(end+1, :) = [data(1), data(2)];
                else
                    warning('坐标行格式异常: %s', tline);
                end

            case 'elements'
                % 每行多个整数：至少3个（三角形）或4个（四边形），可能最后一个为域号
                data = sscanf(tline, '%d');
                if length(data) >= 3
                    % 尝试判断：如果最后一个数不是节点编号的典型范围（比如域号通常为1或2），
                    % 但无法自动可靠区分。我们假设如果长度≥4且最后一个数 <= max_domain_tag，
                    % 则视为域号。更好的方式：根据元素段是否包含域号列来决定。
                    % 由于 COMSOL 导出通常包含域号，我们先将长度处理。
                    % 若 data 长度为 4（tri + domain）或 5（quad + domain），则明显带域号。
                    % 否则按不带域号处理，域号设为1。
                    n = length(data);
                    if n == 4   % 可能是3节点 + 域号，或4节点四边形
                        % 对于三角形，后面跟一个域号；对于四边形，可能没有域号。
                        % 如果全部数据 > 0 且 最后一个可能是域号（很小），则按带域号处理。
                        % 简单规则：如果倒数第二个数看起来也像节点号，则认为是四边形无域号？
                        % 这里采用保守策略：假定用户导出时包含了域号，即最后一列为域号。
                        % 若导出时没选域号，则需用户确认。我们默认包含域号。
                        elems(end+1, 1:3) = data(1:3);
                        dom(end+1) = data(4);
                    elseif n == 5   % 四边形4节点 + 域号
                        elems(end+1, 1:4) = data(1:4);
                        dom(end+1) = data(5);
                    elseif n == 3   % 三角形无域号
                        elems(end+1, 1:3) = data(1:3);
                        dom(end+1) = 1;
                    elseif n == 4 && data(4) > 100  % 可能是四边形无域号，域号通常不会这么大
                        % 如果 data(4) 较大，推测是四边形四个节点，无域号
                        elems(end+1, 1:4) = data(1:4);
                        dom(end+1) = 1;
                    else
                        % 其他情况：当作无域号处理，取前3个作为节点，其余忽略
                        if n >= 3
                            elems(end+1, 1:3) = data(1:3);
                            dom(end+1) = 1;
                        end
                    end
                else
                    warning('元素行数据不足: %s', tline);
                end

            case 'selections'
                % 数据行：整数列表
                vals = sscanf(tline, '%d');
                sel_ent = [sel_ent; vals(:)];

            otherwise
                % 未进入任何段时，忽略数据行
        end

        tline = fgetl(fid);
    end

    % 保存最后一个选择
    if ~isempty(sel_name) && ~isempty(sel_ent)
        selections(end+1) = struct('name', sel_name, ...
            'type', sel_type, 'ent', sort(sel_ent(:))');
    end

    fclose(fid);

    % ---------- 自动后处理：域号修正 & 边界/点选择生成 ----------
    % 若域号未从文件读取到（dom 初始化为 [] 或全 1），基于单元中心 x 坐标重分配
    if isempty(dom) || all(dom == dom(1))
        dom = zeros(size(elems,1), 1);
        for e = 1:size(elems,1)
            xc = mean(nodes(elems(e,:), 1));   % 单元中心 x 坐标
            if xc < 0
                dom(e) = 2;   % 左侧材料 2
            else
                dom(e) = 1;   % 右侧材料 1
            end
        end
    end
    
    % 自动生成边界和特征点选择（若原始未导入任何选择）
    if isempty(selections)
        % 坐标范围
        min_x = min(nodes(:,1)); max_x = max(nodes(:,1));
        min_y = min(nodes(:,2)); max_y = max(nodes(:,2));
        tol = 1e-6 * max(max_x - min_x, max_y - min_y);  % 容差
    
        % 左右边界节点集
        left_nodes = find(abs(nodes(:,1) - min_x) < tol);
        right_nodes = find(abs(nodes(:,1) - max_x) < tol);
        % 下边界节点集
        bottom_nodes = find(abs(nodes(:,2) - min_y) < tol);
    
        % 角点 C (左下) 和 D (右下)
        C_node = intersect(left_nodes, bottom_nodes);
        D_node = intersect(right_nodes, bottom_nodes);
        % 取第一个作为节点号（通常唯一）
        if isempty(C_node), C_node = find_closest(nodes, min_x, min_y); end
        if isempty(D_node), D_node = find_closest(nodes, max_x, min_y); end
    
        % 下边界中点 (x=0 附近)
        mid_x = 0;  % 假设 y 轴为界
        mid_node = bottom_nodes(abs(nodes(bottom_nodes,1) - mid_x) < tol);
        if isempty(mid_node)
            % 若坐标不在节点上，找下边界中 x 最接近 0 的节点
            [~, idx] = min(abs(nodes(bottom_nodes,1) - mid_x));
            mid_node = bottom_nodes(idx);
        end
    
        % 构造 selections 结构体，与标准格式一致
        selections = [
            struct('name', 'LeftBoundary',  'type', 'nodes', 'ent', left_nodes(:)');
            struct('name', 'RightBoundary', 'type', 'nodes', 'ent', right_nodes(:)');
            struct('name', 'BottomBoundary','type', 'nodes', 'ent', bottom_nodes(:)');
            struct('name', 'C_Point',       'type', 'nodes', 'ent', C_node(1));
            struct('name', 'D_Point',       'type', 'nodes', 'ent', D_node(1));
            struct('name', 'MidPoint',      'type', 'nodes', 'ent', mid_node(1));
        ];
    end
    
    % 辅助函数：根据坐标查找最近节点
    function nodeID = find_closest(nodes, x0, y0)
        dist2 = (nodes(:,1)-x0).^2 + (nodes(:,2)-y0).^2;
        [~, nodeID] = min(dist2);
    end
    % ---------- 自动后处理结束 ----------

    % 整理输出
    mesh.nodes = nodes;
    mesh.elems = elems;
    mesh.dom = dom(:);
    mesh.selections = selections;

    fprintf('网格读取完成：%d 个节点，%d 个单元\n', size(nodes,1), size(elems,1));
end