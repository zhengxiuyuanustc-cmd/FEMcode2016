function [nodes, elements, matID] = mesh_generation(a, b, nx, ny)
    % 节点坐标：先 y 后 x 或反之，保证单元编号规律
    x = linspace(-a, a, nx+1);
    y = linspace(0, b, ny+1);
    [X, Y] = meshgrid(x, y);
    nodes = [X(:), Y(:)];   % 节点按列优先排列
    
    % 单元连接（左下-右下-右上-左上顺序，便于形函数）
    elements = zeros(nx*ny, 4);
    matID = zeros(nx*ny, 1);
    e = 1;
    for j = 1:ny
        for i = 1:nx
            n0 = (j-1)*(nx+1) + i;
            elements(e,:) = [n0, n0+1, n0+nx+2, n0+nx+1];
            % 判断单元中心 x 坐标，位于左半侧为材料2
            xc = mean(nodes(elements(e,:), 1));
            if xc <= 0
                matID(e) = 2;
            else
                matID(e) = 1;
            end
            e = e+1;
        end
    end
end

